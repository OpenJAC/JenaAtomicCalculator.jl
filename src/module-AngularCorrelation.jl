"""
`module  JAC.AngularCorrelation`
    ... a submodule of JAC for the directional angular correlation of two successive, sequential photon
        multipole transitions in a decay cascade Ji -> J -> Jf (gamma-gamma in nuclear language, or the
        atomic E1-E1/E2 analogue): the classic Biedenharn & Rose / Ferentz & Rosenzweig / Steffen & Alder
        formalism. This is challenges-list S46's stage 3 worked application: unlike SphericalMultipoles,
        which is a pure angular-coupling ENGINE, this module ties that engine's companion machinery
        (Wigner 3-j/6-j) into a genuine physical observable with standard, independently checkable numbers.

        SCOPE: PHOTON (electromagnetic) multipole cascades only. The formula below fixes one leg of its
        Clebsch-Gordan coupling at rank 1, which is specific to a photon's own spin-1 character (a photon
        carries no monopole, L >= 1 always); a particle-particle or particle-photon correlation (e.g. a
        conversion electron followed by a gamma) needs a different, more general coefficient and is out of
        scope here.

        RELATION TO Statistical.jl: Statistical.jl already carries the GENERAL statistical-tensor (rho_kq,
        alignment/orientation A_kq) machinery for an arbitrary aligned ensemble, under the Blum convention.
        This module does NOT build on it -- the two-step, unpolarized directional correlation has its own,
        older, independently-normalized closed form (the "F_k" orientation coefficient, below) that is
        simpler to state and check for this first worked case, and reconciling the two conventions is left
        open rather than assumed to be free. A later stage that genuinely needs the full density-matrix
        machinery (a perturbed angular correlation, or a step with resolved polarization) is exactly where
        that reconciliation would become worth doing.

        LITERATURE: Biedenharn & Rose, Rev. Mod. Phys. 25, 729 (1953); Ferentz & Rosenzweig, ANL-5324 (1955);
        Steffen & Alder, in "The Electromagnetic Interaction in Nuclear Spectroscopy" (1975).

    STATUS, 29-Nov-2026: new module, S46 stage 3. Implements the standard two-step directional correlation
    W(theta) = Sum_n A_n P_n(cos theta) for a pure or mixed-multipole cascade. Not implemented: triple (or
    higher) correlations, polarization-sensitive correlations, and perturbed (time-dependent) correlations --
    see the challenges-list entry for how each would extend this module without renaming anything here.
"""
module  AngularCorrelation


using   ..AngularMomentum, ..Basics


export  CascadeStep, DirectionalCorrelation, orientationCoefficient, correlationFunction


"""
`struct  AngularCorrelation.CascadeStep`
    ... the multipole content of ONE transition of a cascade: a pure photon multipole of order L, or a
        mixture of L and Lp (e.g. M1+E2) with mixing ratio delta = <Jafter||T^(Lp)||Jbefore> /
        <Jafter||T^(L)||Jbefore> (Krane's convention). delta = 0.0 is a pure multipole L, for which Lp is
        unused (set equal to L).

    + L, Lp     ::Int64      ... the two multipole orders (Lp = L for a pure multipole); each must be >= 1,
                                  since a photon carries no monopole (L = 0) multipole
    + delta     ::Float64    ... the multipole mixing ratio (0.0 for a pure multipole)
"""
struct   CascadeStep
    L           ::Int64
    Lp          ::Int64
    delta       ::Float64
end


"""
`AngularCorrelation.CascadeStep(L::Int64)`
    ... convenience constructor for a PURE photon multipole step of order L. A
        step::AngularCorrelation.CascadeStep is returned, with Lp = L and delta = 0.0.
"""
function CascadeStep(L::Int64)

    return( CascadeStep(L, L, 0.0) )
end


function Base.show(io::IO, step::CascadeStep)
    sa = step.delta == 0.0  ?  "pure L=$(step.L) multipole step"  :
                                "mixed (L=$(step.L), Lp=$(step.Lp)) multipole step, delta = $(step.delta)"
    print(io, sa)
end


"""
`AngularCorrelation.orientationCoefficient(n::Int64, L::Int64, Lp::Int64, j::AngularJ64, J::AngularJ64)`
    ... the Ferentz & Rosenzweig / Biedenharn-Rose orientation coefficient F_n(L,Lp; j,J) of rank n for a
        single photon multipole transition between spin j and spin J (the coefficient a Ferentz-Rosenzweig
        table lists directly, before any mixing-ratio combination):

            F_n(L,Lp; j,J) = (-1)^(j-J-1) sqrt((2L+1)(2Lp+1)(2J+1)(2n+1))
                                 x  (L  Lp  n; 1  -1  0)  x  {J  J  n; L  Lp  j}

        (a Wigner 3-j times a Wigner 6-j), built entirely from AngularMomentum.Wigner_3j/Wigner_6j -- nothing
        here is reimplemented. J plays the role of the SHARED spin whose alignment is created (if j = the
        other, unobserved spin of the first step of a pair) or analyzed (if j = the other, unobserved spin of
        the second step); which role applies is decided by AngularCorrelation.DirectionalCorrelation, not by
        this bare coefficient. F_0(L,L;j,J) = (-1)^(2j) identically for every L,j,J (a provable 3-j/6-j
        identity: +1 for integer j, -1 for half-integer j -- caught empirically on 29-Nov-2026 after first
        wrongly assuming +1 always, which holds only for integer j). The single-step F_0 is therefore NOT a
        normalization in its own right; AngularCorrelation.DirectionalCorrelation's own A_0 = 1 identically
        is the physically meaningful invariant, since the two steps' (-1)^(2j) factors always cancel (see
        its docstring). Every other F_n vanishes outside the triangle |L-Lp| <= n <= L+Lp or n > twice(J),
        which AngularMomentum.Wigner_3j/_6j already enforce. A value::Float64 is returned.
"""
function orientationCoefficient(n::Int64, L::Int64, Lp::Int64, j::AngularJ64, J::AngularJ64)
    L >= 1  &&  Lp >= 1  ||
        error("AngularCorrelation.orientationCoefficient(): L and Lp must each be >= 1 (a photon carries " *
              "no monopole multipole); got L=$L, Lp=$Lp.")

    phase  = (-1.0)^( Basics.twice(j)/2 - Basics.twice(J)/2 - 1 )
    weight = sqrt( (2L+1) * (2Lp+1) * (Basics.twice(J)+1) * (2n+1) )
    w3j    = AngularMomentum.Wigner_3j(L, Lp, n, 1, -1, 0)
    w6j    = AngularMomentum.Wigner_6j(J, J, n, L, Lp, j)

    return( phase * weight * w3j * w6j )
end


"""
`AngularCorrelation.orientationCoefficient(n::Int64, step::AngularCorrelation.CascadeStep, j::AngularJ64,
                                            J::AngularJ64)`
    ... the same F_n, but for a (possibly) mixed-multipole step, weighted by its mixing ratio delta:

            F_n(step; j,J) = [ F_n(L,L;j,J) + 2 delta F_n(L,Lp;j,J) + delta^2 F_n(Lp,Lp;j,J) ] / (1 + delta^2)

        which reduces to the pure-multipole F_n(L,L;j,J) when step.delta = 0.0 (L = Lp then makes the cross
        and Lp-Lp terms identical to the first, and the combination collapses trivially). A value::Float64
        is returned.
"""
function orientationCoefficient(n::Int64, step::CascadeStep, j::AngularJ64, J::AngularJ64)
    pure  = orientationCoefficient(n, step.L,  step.L,  j, J)
    cross = orientationCoefficient(n, step.L,  step.Lp, j, J)
    mixed = orientationCoefficient(n, step.Lp, step.Lp, j, J)

    return( (pure + 2*step.delta*cross + step.delta^2*mixed) / (1 + step.delta^2) )
end


"""
`struct  AngularCorrelation.DirectionalCorrelation`
    ... the two-step, UNPOLARIZED directional angular correlation of a cascade Ji -> J -> Jf (Biedenharn &
        Rose 1953): W(theta) = Sum_{n=0,2,4,...} A_n P_n(cos theta), A_n = F_n(step1;Ji,J) * F_n(step2;Jf,J),
        where theta is the angle between the two detected photon directions and J is the shared INTERMEDIATE
        spin whose alignment step1 creates (relative to the first photon's own direction) and step2 analyzes.
        ONLY EVEN n ENTERS -- caught empirically on 29-Nov-2026: AngularCorrelation.orientationCoefficient is
        a well-defined number at odd n too, but it is not part of THIS observable, since a correlation with
        neither photon's polarization resolved carries no orientation (odd-rank) moment; odd n is left for a
        later, polarization-sensitive stage to use. A_0 = F_0(step1;Ji,J) * F_0(step2;Jf,J) = (-1)^(2Ji) *
        (-1)^(2Jf) = 1 identically -- NOT because either bare F_0 is +1 (it is not, for half-integer spin;
        see AngularCorrelation.orientationCoefficient), but because Ji and Jf are always in the SAME
        integer/half-integer class as the shared intermediate J (an integer-rank photon never changes that
        class), so the two signs always match and cancel. The correlation function is therefore normalized
        to average 1 over the full solid angle, for every cascade.

    + Ji, J, Jf    ::AngularJ64            ... initial, intermediate and final spin
    + step1, step2 ::CascadeStep           ... the two transitions, Ji->J and J->Jf
    + Ak           ::Dict{Int64,Float64}   ... the correlation coefficients, keyed by rank n = 0,2,4,...
"""
struct   DirectionalCorrelation
    Ji          ::AngularJ64
    J           ::AngularJ64
    Jf          ::AngularJ64
    step1       ::CascadeStep
    step2       ::CascadeStep
    Ak          ::Dict{Int64,Float64}
end


"""
`AngularCorrelation.DirectionalCorrelation(Ji::AngularJ64, J::AngularJ64, Jf::AngularJ64,
                                            step1::AngularCorrelation.CascadeStep,
                                            step2::AngularCorrelation.CascadeStep)`
    ... constructor; forms A_n = F_n(step1;Ji,J) * F_n(step2;Jf,J) for every EVEN rank n from 0 up to
        nMax = min(step1.L+step1.Lp, twice(J), step2.L+step2.Lp) -- the exact triangle bound on each side, so
        every term beyond nMax is zero by construction and need not be formed. Odd n is not formed at all
        (see the struct's own docstring for why). A dc::AngularCorrelation.DirectionalCorrelation is
        returned.
"""
function DirectionalCorrelation(Ji::AngularJ64, J::AngularJ64, Jf::AngularJ64, step1::CascadeStep, step2::CascadeStep)
    nMax = min( step1.L + step1.Lp, round(Int64, Basics.twice(J)), step2.L + step2.Lp )
    Ak   = Dict{Int64,Float64}()
    for  n = 0:2:nMax
        Ak[n] = orientationCoefficient(n, step1, Ji, J) * orientationCoefficient(n, step2, Jf, J)
    end

    return( DirectionalCorrelation(Ji, J, Jf, step1, step2, Ak) )
end


"""
`AngularCorrelation.correlationFunction(dc::AngularCorrelation.DirectionalCorrelation, theta::Float64)`
    ... evaluates W(theta) = Sum_n dc.Ak[n] P_n(cos theta), using P_n(cos theta) = sqrt(4*pi/(2n+1)) *
        Y_{n,0}(theta,0) (AngularMomentum.sphericalYlm) rather than a separate Legendre-polynomial
        implementation. A value::Float64 is returned.
"""
function correlationFunction(dc::DirectionalCorrelation, theta::Float64)
    wa = 0.0
    for  (n, Akn)  in  dc.Ak
        Pn = sqrt(4*pi/(2n+1)) * real(AngularMomentum.sphericalYlm(n, 0, theta, 0.0))
        wa = wa + Akn * Pn
    end

    return( wa )
end


function Base.show(io::IO, dc::DirectionalCorrelation)
    sa = "Directional correlation Ji=$(dc.Ji) -> J=$(dc.J) -> Jf=$(dc.Jf):\n"
    for  n  in  sort(collect(keys(dc.Ak)))
        sa = sa * "  A_$n = $(dc.Ak[n])\n"
    end
    print(io, sa)
end

end # module
