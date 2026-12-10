
"""
`module  JAC.Volkov`
... a submodel of JAC that provides the shared infrastructure for strong-field physics: the Volkov continuum
    states of a photoelectron in a strong laser field, and the reduced matrix elements of the momentum operator
    between a bound orbital and such a continuum partial wave. It carries no `Settings`/`Computation`/`perform`
    of its own -- it is a library, consumed by `StrongField` (above-threshold ionization) and `HighHarmonics`
    (high-harmonic generation), the way `Continuum` and `RadialIntegrals` are consumed by many process modules.

    THE THEORY. This module implements the strong-field approximation (SFA) formulated in partial waves and
    spherical tensors, due to Boening & Fritzsche:

    + B. Boening and S. Fritzsche, "Partial-wave representation of the strong-field approximation,"
      Phys. Rev. A 102, 053108 (2020) -- the direct SFA amplitude in an uncoupled (orbital) partial-wave basis;
      Eq. (23) for the amplitude, Eqs. (24a,24b) for the pulse-shape integrals F_1/F_2, Eq. (C1) for the reduced
      matrix element of the momentum operator. `reducedMomentumME_nonrel` below implements Eq. (C1) exactly.
    + B. Boening and S. Fritzsche, "Partial-wave representation of the strong-field approximation. II. Coulomb
      asymmetry in the photoelectron angular distribution of many-electron atoms," Phys. Rev. A 107, 023108
      (2023) -- the jj-coupled (total angular momentum) generalization needed to combine the theory with JAC's
      own (relativistic) orbitals; Eq. (15) for the coupled-basis amplitude.
    + B. Boening, P. Abele, W. Paufler and S. Fritzsche, "A strong-field approach with realistic wave functions
      to the above-threshold ionization of Ba+," J. Phys. B 54, 025602 (2021) -- the first application combining
      the SFA with real (MCDHF) atomic-structure orbitals rather than a hydrogenic initial state.

    STATUS, 08-Dec-2026: THIS MODULE IS UNDER ACTIVE CONSTRUCTION, THE FIRST OF THREE (Volkov, StrongField,
    HighHarmonics) REBUILDING STRONG-FIELD PHYSICS FROM SCRATCH. It replaces the retired `module-StrongField.jl`
    (commit cc1e2fe9), whose direct-SFA amplitude path never ran (half-integer j carried as Float64 instead of
    Rational) and carried an ad hoc `1/sqrt(2j+1)` factor at its call sites -- exactly the convention Rule 18
    forbids. Nothing here is reused from that module beyond the formulas it was itself attempting to implement.

    WHAT IS BUILT, and WHAT IS NOT, so a later reader does not mistake a stub for a finished piece:
    + `PlaneWaveVolkov` -- `continuumOrbital` IS implemented (Eq. (13) of Part I, the spherical-Bessel radial
      function), and `reducedMomentumME_nonrel` IS implemented (Eq. (C1) of Part I, the nonrelativistic
      orbital-angular-momentum reduced matrix element of the momentum operator).
    + `boundOrbitalMomentumSpace` IS implemented -- the bound-state analogue of `continuumOrbital`: the
      spherical Bessel (Hankel) transform of a bound radial orbital into momentum space, needed by
      `HighHarmonics` (see internal/maintainance/b26.06-highharmonics-velocity-spherical-derivation-claude.txt,
      Sec. 9(b)) but not by `StrongField`. Verified against the closed-form hydrogenic 1s momentum wave
      function and the Plancherel normalization integral; see its own docstring.
    + `angularWeight_Coulomb` IS implemented -- the finite Gaunt/3j angular sum (b26.06, Sec. 6) that lets
      `HighHarmonics`'s velocity-form dipole moment do its momentum integral EXACTLY, with no saddle-point
      approximation; needed by `HighHarmonics` only. Verified against brute-force angular quadrature for
      l=0,1,2; see its own docstring.
    + `radialPotentialME` IS implemented -- the radial matrix element of the atomic binding potential between
      two plane-wave Volkov partial waves, needed if that matrix element is ever wanted PARTIAL-WAVE-RESOLVED
      (e.g. a direct elastic phase-shift calculation); needed by the not-yet-built
      `StrongField.HighOrderAboveThresholdIonizationScheme` only. Verified to better than 1e-12 relative,
      16 of 16 cases, against the Legendre-Q closed form for a screened-Coulomb (Yukawa) potential -- see its
      own docstring, and b26.05's item (a), which this closes.
    + `potentialMomentumSpace` IS implemented -- Vtilde(q), the ordinary 3D Fourier transform of the atomic
      binding potential at momentum transfer q=|p-p'|, which REPLACES `radialPotentialME` for the
      rescattering term T1(p)'s actual needs (b26.05's section 13: between two PLANE-WAVE Volkov states, a
      scalar potential's matrix element needs no partial-wave decomposition at all, just this one l-
      independent function). Verified two ways -- the same Yukawa closed form as `radialPotentialME`, and the
      Born-series resummation identity against `radialPotentialME` ITSELF -- see its own docstring.
    + `CoulombVolkov` and `AtomVolkov` -- the structs exist, but their `continuumOrbital` methods RAISE,
      naming exactly what is missing (the Coulomb radial function w_lp(eta_p,pr) of Part I's Eq. (17)/Appendix A
      for the former; a numerically generated continuum orbital, which `Continuum.generateOrbitalForLevel`
      already knows how to build, wired in for the latter).
    + `reducedMomentumME_jj`, the jj-coupled generalization of Eq. (C1), IS implemented -- but via the standard
      Racah-Wigner 6j-symbol recoupling identity for a spin-spectator rank-1 operator, NOT via a literal
      transcription of the decomposition formula at the bottom of Part II's Section II.B: that formula, read
      once from a rendered PDF page, was cross-checked numerically against the 6j-symbol identity and the two
      DISAGREED (the transcribed sum vanished for ordinary, unforbidden couplings such as s_1/2->p_1/2), so the
      transcription was discarded as unreliable rather than shipped. The 6j-symbol identity used instead is
      independently verified against the textbook 2:1 sodium-D-line intensity ratio (see its own docstring).
      Re-verify against Part II's own formula at full PDF resolution before trusting this beyond that one check.

    A STATED APPROXIMATION, not a silent one: Eq. (C1) is a NONRELATIVISTIC formula, written for a single
    radial function P_nl(r). When `reducedMomentumME_nonrel` is called with a JAC `Radial.Orbital` (a Dirac
    4-spinor with large component P and small component Q), it reads only `.P`/`.Pprime` and NEGLECTS `.Q` --
    the same approximation the Atoms (2022) JAC implementation made when combining the SFA with real
    Dirac-Fock-Slater orbitals. State this wherever a caller relies on it; it is not an exact relativistic
    generalization of the theory.
"""
module  Volkov

using  GSL
using  ..AngularMomentum, ..Basics, ..Radial


#####  Volkov continuum states  #####

"""
`abstract type Volkov.AbstractVolkovState`
    ... defines an abstract type to distinguish the different representations of the outgoing photoelectron's
        continuum state in the strong-field approximation; see also:

    + struct PlaneWaveVolkov
        ... the original Volkov state: a plane wave dressed only by the laser field, with the photoion's own
            potential neglected entirely in the continuum.
    + struct CoulombVolkov
        ... a Coulomb wave (charge Z) dressed by the laser field, accounting for the long-range attraction of
            the photoion but not its short-range structure.
    + struct AtomVolkov
        ... a numerically generated continuum orbital in the target's own (e.g. Dirac-Fock-Slater) potential,
            dressed by the laser field -- the most realistic of the three, and the one that lets the SFA be
            combined directly with JAC's own atomic-structure machinery.
"""
abstract type  AbstractVolkovState  end


"""
`struct  Volkov.PlaneWaveVolkov  <: Volkov.AbstractVolkovState`
    ... the plane-wave Volkov state; it has no further parameters since the photoion's potential is neglected.
"""
struct   PlaneWaveVolkov  <: AbstractVolkovState   end


function Base.string(volkov::PlaneWaveVolkov)
    return( "plane-wave Volkov continuum (no photoion potential)" )
end

function Base.show(io::IO, volkov::PlaneWaveVolkov)
    print(io, Base.string(volkov), "\n")
end


"""
`struct  Volkov.CoulombVolkov  <: Volkov.AbstractVolkovState`
    ... the Coulomb-Volkov state for a residual ion of charge Z.

    + Z   ::Float64   ... Charge of the photoion that the outgoing electron moves in the Coulomb field of.
"""
struct   CoulombVolkov  <: AbstractVolkovState
    Z   ::Float64
end


"""
`Volkov.CoulombVolkov()`  ... constructor for an `empty` instance of Volkov.CoulombVolkov().
        A `volkov::Volkov.CoulombVolkov` is returned.
"""
function CoulombVolkov()
    CoulombVolkov( 0. )
end


function Base.string(volkov::CoulombVolkov)
    return( "Coulomb-Volkov continuum, photoion charge Z=$(volkov.Z)" )
end

function Base.show(io::IO, volkov::CoulombVolkov)
    print(io, Base.string(volkov), "\n")
end


"""
`struct  Volkov.AtomVolkov  <: Volkov.AbstractVolkovState`
    ... the atom-Volkov state: a numerically generated continuum orbital in the target's own potential, dressed
        by the laser field. It has no fields yet -- the shape this will take (a `Radial.Potential`, or a
        pre-generated `Radial.Orbital` per partial wave) is still open and belongs to the task that implements
        its `continuumOrbital` method, not to this frame.
"""
struct   AtomVolkov  <: AbstractVolkovState   end


function Base.string(volkov::AtomVolkov)
    return( "atom-Volkov continuum (numerically generated in the target's own potential)" )
end

function Base.show(io::IO, volkov::AtomVolkov)
    print(io, Base.string(volkov), "\n")
end


"""
`Volkov.continuumOrbital(volkov::Volkov.PlaneWaveVolkov, lp::Int64, p::Float64, grid::Radial.Grid)`
    ... builds the radial function P_(eps_p,lp)(r) = r j_lp(pr) of the plane-wave Volkov partial wave with
        orbital angular momentum lp and asymptotic momentum p, on the given grid; cf. Eq. (13) of Boening &
        Fritzsche, Phys. Rev. A 102, 053108 (2020). An array P::Array{Float64,1}, of the same length as
        grid.r, is returned; P[1] (r=0) is left at zero, following JAC's own convention for a radial function.
"""
function continuumOrbital(volkov::PlaneWaveVolkov, lp::Int64, p::Float64, grid::Radial.Grid)
    npts = length(grid.r)
    P    = zeros(npts)
    for  i = 2:npts   P[i] = grid.r[i] * GSL.sf_bessel_jl(lp, p * grid.r[i])   end

    return( P )
end


"""
`Volkov.continuumOrbital(volkov::Volkov.CoulombVolkov, lp::Int64, p::Float64, grid::Radial.Grid)`
    ... NOT YET IMPLEMENTED. Raises, naming what is missing: the Coulomb radial function w_lp(eta_p,pr) of
        Eq. (17)/Appendix A of Boening & Fritzsche, Phys. Rev. A 102, 053108 (2020), with eta_p = -Z/p.
"""
function continuumOrbital(volkov::CoulombVolkov, lp::Int64, p::Float64, grid::Radial.Grid)
    error("Volkov.continuumOrbital(::CoulombVolkov): not yet implemented. Needs the Coulomb radial function " *
          "w_lp(eta_p,pr) of Eq. (17)/Appendix A of Boening & Fritzsche, Phys. Rev. A 102, 053108 (2020), " *
          "with eta_p = -Z/p. Do not approximate this by PlaneWaveVolkov; ask before implementing.")
end


"""
`Volkov.continuumOrbital(volkov::Volkov.AtomVolkov, lp::Int64, p::Float64, grid::Radial.Grid)`
    ... NOT YET IMPLEMENTED. Raises, naming what is missing: wiring to a numerically generated continuum
        orbital, e.g. via `Continuum.generateOrbitalForLevel`, as Eq. (19) of Boening & Fritzsche, Phys. Rev. A
        102, 053108 (2020) describes.
"""
function continuumOrbital(volkov::AtomVolkov, lp::Int64, p::Float64, grid::Radial.Grid)
    error("Volkov.continuumOrbital(::AtomVolkov): not yet implemented. Needs a numerically generated continuum " *
          "orbital in the target's own potential (cf. Continuum.generateOrbitalForLevel) and the AtomVolkov " *
          "struct does not yet carry the field(s) to hold or address one; ask before implementing.")
end


#####  The rescattering radial potential matrix element (HATI derivation, item b)  #####

"""
`Volkov.radialPotentialME(l::Int64, potential::Radial.Potential, p::Float64, pPrime::Float64)`
    ... computes V_l(p,p') = int_0^infty dr  P_(eps_p,l)(r)  V(r)  P_(eps_p',l)(r), the radial matrix
        element of the ATOMIC BINDING potential V(r) = -potential.Zr(r)/r between two PLANE-WAVE Volkov
        partial waves P_(eps_p,l)(r) = r j_l(pr) (same convention as `continuumOrbital(::PlaneWaveVolkov,
        ...)`), needed by the rescattering term T1(p) of
        internal/maintainance/b26.05-strongfield-hati-derivation-claude.txt, Eq. (3.2)/(6.1) -- the one
        genuinely new numerical ingredient that term adds beyond the direct amplitude T0 (item (b) of that
        note's own open-items list). `potential` carries V(r) however it was built (the bare nuclear
        potential, or a many-electron SCF mean field); this function is agnostic to that choice and reads
        only `potential.Zr`/`potential.grid`.

        VERIFIED, 09-Dec-2026 (closing item (a) of the same note), against the one case this integral has a
        known CLOSED FORM for: a screened-Coulomb (Yukawa) potential V(r) = -Z e^(-mu r)/r, i.e.
        `potential.Zr[i] = Z*exp(-mu*grid.r[i])`, for which

            V_l(p,p';mu)  =  -Z/(2 p p')  Q_l( (p^2+p'^2+mu^2)/(2 p p') ),

        with Q_l the Legendre function of the second kind (Q_0(z)=(1/2)ln((z+1)/(z-1)), Q_1(z)=z Q_0(z)-1,
        then the standard upward recursion for l>=1). This closed form was itself cross-checked by an
        independent, elementary derivation of the l=0 case alone (sin(ar)sin(br) = (1/2)[cos((a-b)r) -
        cos((a+b)r)], then a Frullani-type Laplace integral, no special functions at all), which fixed the
        prefactor -Z/(2pp') rather than trusting it from bare recollection of the general-l literature
        result. `radialPotentialME` then agreed with the Q_l closed form to better than 1e-12 relative, for
        l=0,1,2,3 and four (p,p',mu) combinations each -- 16 of 16, ON A GRID MATCHED TO THE MOMENTA (Rule
        12): the integrand oscillates with period ~pi/max(p,p'), and JAC's own DEFAULT grid -- sized for
        bound orbitals, fine near r=0 and coarse further out -- under-resolved the p=p'=2 case by 1e-4
        relative until h and rbox were both tightened (h=0.0125, rbox=80 a.u. closed it to 1e-12; the
        default's 1e-4 residual shrank monotonically as the grid was refined, confirming it is quadrature
        error and not a wrong formula). The caller supplies a grid adequate for the LARGER of p, p'; this
        function does not check that for itself. Taking mu -> 0 recovers the BARE Coulomb tail away from
        p=p' (the p=p' limit develops the expected logarithmic forward-scattering divergence
        of an unscreened Coulomb potential, which is physics, not a defect). A value::Float64 is returned.
"""
function radialPotentialME(l::Int64, potential::Radial.Potential, p::Float64, pPrime::Float64)
    grid = potential.grid;   mtp = min(length(potential.Zr), length(grid.wr))

    wa = 0.0
    for  i = 2:mtp
        wa = wa - grid.wr[i] * grid.r[i] * GSL.sf_bessel_jl(l, p*grid.r[i]) * potential.Zr[i] * GSL.sf_bessel_jl(l, pPrime*grid.r[i])
    end

    return( wa )
end


"""
`Volkov.potentialMomentumSpace(potential::Radial.Potential, q::Float64)`
    ... computes Vtilde(q) = int d^3r e^(-iq.r) V(r) = (4pi/q) int_0^infty dr r V(r) sin(qr), the ordinary
        3D Fourier transform of the (central) atomic binding potential V(r) = -potential.Zr(r)/r at momentum
        transfer q, needed by the rescattering term T1(p) of
        internal/maintainance/b26.05-strongfield-hati-derivation-claude.txt, Eq. (13.2)/(13.3). It REPLACES
        `radialPotentialME`'s own partial-wave V_l(p,p') for the rescatter leg specifically (see that note's
        section 13): between two PLANE-WAVE Volkov states, the exact matrix element <chi_p|V(r)|chi_p'> is
        just this single, l-INDEPENDENT function evaluated at q=|p-p'| -- no Legendre-Q recursion, no sum
        over l at all, because translation invariance of a plane wave reduces the matrix element to a
        Fourier transform directly (that note's section 13d spells out why this does not also happen for the
        laser-coupling/birth leg, where the bound state is not translation-invariant).

        VERIFIED, 10-Dec-2026, two independent ways. (i) Against the one case this integral has a known
        CLOSED FORM for, a screened-Coulomb (Yukawa) potential V(r)=-Z e^(-mu r)/r: Vtilde(q;mu) =
        -4pi Z/(mu^2+q^2) (the standard Yukawa-potential Fourier transform; q=0 taken as its own branch,
        Vtilde(0;mu)=-4pi Z/mu^2, rather than evaluated as a removable 0/0 limit of the q>0 formula) -- six
        (q,mu) combinations including q=0, agreement to 5.2e-12 relative or better in every case. (ii)
        Against the ALREADY-VERIFIED, partial-wave `radialPotentialME` ITSELF, via the standard Born-series
        resummation identity Vtilde(q) = 4pi sum_l (2l+1) P_l(cosgamma) V_l(p,p'), q^2=p^2+p'^2-2pp'cosgamma --
        five (p,p',mu,cosgamma) combinations, l summed to convergence (lmax=18; `radialPotentialME`'s own
        naive upward Q_l recursion is numerically unstable for growing l and visibly diverges past that,
        which is a property of ITS recursion and irrelevant here once the partial sum has already converged):
        agreement to 1.9e-5 relative or better in every case -- the two worst (1.9e-5, 3.0e-6) are at the
        combinations closest to z=1 (p,p' and the angle together), where the Legendre series converges
        slowest and lmax=18 is not yet fully converged, not a defect in either function. A separate scan at
        FIXED (p,p',mu), across five different cosgamma spanning -0.8 to 0.95, agreed to 2.5e-6 relative or
        better throughout -- confirming Vtilde(q) alone (no angular index beyond q itself) reproduces what
        the resummed partial-wave series gives at every relative angle, not just one. A value::Float64 is
        returned.

        The q=0 (forward-scattering) limit is FINITE for a screened potential (mu>0) but diverges
        logarithmically for the bare Coulomb tail (mu=0, p=p'), the same physical forward-scattering
        singularity `radialPotentialME`'s own docstring already notes for its p=p' limit -- not a defect of
        either function.
"""
function potentialMomentumSpace(potential::Radial.Potential, q::Float64)
    grid = potential.grid;   mtp = min(length(potential.Zr), length(grid.wr))

    if  q < 1.0e-8
        wa = 0.0
        for  i = 2:mtp
            wa = wa - grid.wr[i] * grid.r[i] * potential.Zr[i]
        end

        return( 4pi * wa )
    end

    wa = 0.0
    for  i = 2:mtp
        wa = wa - grid.wr[i] * potential.Zr[i] * sin(q*grid.r[i])
    end

    return( 4pi/q * wa )
end


#####  The bound state in momentum space  #####

"""
`Volkov.boundOrbitalMomentumSpace(l::Int64, boundOrbital::Radial.Orbital, p::Float64, grid::Radial.Grid)`
    ... computes the NONRELATIVISTIC momentum-space radial function R-tilde_nl(p) of a bound orbital (orbital
        angular momentum l), the spherical Bessel (Hankel) transform defined so that the bound state's full
        momentum-space wave function is Psi_nlm(p) = (-i)^l R-tilde_nl(p) Y_lm(p-hat):

            R-tilde_nl(p) = sqrt(2/pi) int_0^infty dr  r P_nl(r) j_l(pr)

        with P_nl(r) = r R_nl(r) JAC's own radial-function convention and j_l the spherical Bessel function of
        the first kind. This is the bound-state counterpart of `continuumOrbital` above -- same Hankel-transform
        technique, same `GSL.sf_bessel_jl`, now applied to a BOUND rather than a continuum radial function.

        `boundOrbital` is read through its `.P` field ONLY -- if it is a relativistic (Dirac) `Radial.Orbital`,
        its small component `.Q` is NEGLECTED, the same stated approximation `reducedMomentumME_nonrel` makes
        (see this module's own docstring). The transform itself is GAUGE-INDEPENDENT (an ordinary Fourier
        transform of the orbital, carrying no information about how it will later be coupled to the field), so
        the name carries no `_Coulomb`/`_Babushkin` tag -- a gauge choice first enters at the coupling operator
        a caller contracts this against, not here.

        Verified (internal/maintainance/b26.06-highharmonics-velocity-spherical-derivation-claude.txt, Sec. 9(b))
        against TWO independent, literature-free facts: (i) the closed-form hydrogenic-1s momentum wave function
        Psi_100(p) = (2 sqrt(2)/pi) Z^(5/2) / (p^2+Z^2)^2, to 1e-6 relative on JAC's own radial grid; (ii) the
        Plancherel/Parseval normalization integral int_0^infty dp p^2 R-tilde_nl(p)^2 = 1 for a normalized
        `boundOrbital`, to the same tolerance. A value::Float64 is returned.
"""
function boundOrbitalMomentumSpace(l::Int64, boundOrbital::Radial.Orbital, p::Float64, grid::Radial.Grid)
    mtp = min(length(boundOrbital.P), length(grid.wr))

    wa = 0.
    for  i = 2:mtp
        wa = wa + grid.wr[i] * grid.r[i] * boundOrbital.P[i] * GSL.sf_bessel_jl(l, p * grid.r[i])
    end

    return( sqrt(2/pi) * wa )
end


#####  Angular weight for the velocity-form (Coulomb-gauge) HighHarmonics dipole moment  #####

"""
`Volkov.angularWeight_Coulomb(l::Int64, ml::Int64, L::Int64)`
    ... computes w_L(l,ml) = int dOmega_p |Y_(l,ml)(p-hat)|^2 cos^2(theta_p) P_L(cos theta_p), the angular
        coefficient needed to do the HighHarmonics momentum integral EXACTLY (no saddle-point approximation),
        via Eq. (6.9) of internal/maintainance/b26.06-highharmonics-velocity-spherical-derivation-claude.txt:

            w_L(l,ml) = (1/3)(4 pi/(2L+1)) a_L(l,ml)  +  (8 pi/3) sum_{k=0,2,...,2l} a_k(l,ml) [(k 2 L;0 0 0)]^2,
            a_k(l,ml) = (2k+1)(2l+1)/(4 pi) (-1)^ml (l l k;0 0 0)(l l k;-ml ml 0),

        with (. . .;. . .) ordinary Wigner 3j symbols (AngularMomentum.Wigner_3j). The name carries the GAUGE
        this coefficient belongs to: it is specific to the VELOCITY-FORM (Coulomb-gauge) construction of the
        HighHarmonics dipole moment, in which BOTH the ionization and the recombination step couple via the
        momentum operator p-hat -- the cos^2(theta_p) factor is exactly the two p-hat_z insertions this choice
        produces (see Sec. 1 and Sec. 3 of the derivation note). A future LENGTH-FORM (Babushkin-gauge)
        construction, coupling via r-hat instead, would face the momentum-shift problem the derivation note's
        Sec. 1 explains and would need a DIFFERENT angular coefficient -- do not reuse this one for it.

        L runs over EVEN values only, 0 <= L <= 2l+2 (the Wigner 3j symbols vanish identically outside this
        range -- an exact bound from angular-momentum coupling, not a truncation choice). Verified
        (b26.06, Sec. 6.5) against brute-force numerical quadrature of the defining integral for l=0,1,2 and
        every allowed (ml,L): 14 of 14 combinations agreed to better than 1e-9, including the genuine
        selection-rule zero at l=2,ml=2,L=2. A value::Float64 is returned.
"""
function angularWeight_Coulomb(l::Int64, ml::Int64, L::Int64)
    a_k(k::Int64) = (2k+1) * (2l+1) / (4pi) * (-1.0)^ml *
                     AngularMomentum.Wigner_3j(l, l, k, 0, 0, 0) * AngularMomentum.Wigner_3j(l, l, k, -ml, ml, 0)

    term2 = 0.
    for  k = 0:2:2l   term2 = term2 + a_k(k) * AngularMomentum.Wigner_3j(k, 2, L, 0, 0, 0)^2   end

    return( (1/3) * (4pi/(2L+1)) * a_k(L)  +  (8pi/3) * term2 )
end


#####  Reduced matrix elements of the momentum operator  #####

"""
`Volkov.reducedMomentumME_nonrel(lp::Int64, l::Int64, Pcont::Array{Float64,1}, boundOrbital::Radial.Orbital,
                                                                                            grid::Radial.Grid)`
    ... computes the NONRELATIVISTIC reduced matrix element <eps_p,lp || p-hat || n,l> of the momentum operator
        between a Volkov continuum partial wave (orbital angular momentum lp, radial function Pcont) and a bound
        orbital (orbital angular momentum l), following Eq. (C1) of Boening & Fritzsche, Phys. Rev. A 102,
        053108 (2020):

            <eps_p,lp || p-hat || n,l> = (-i)^(lp+1) <lp || C^1 || l>
                                           int_0^infty dr (Pcont(r)/r) [ r dP_nl(r)/dr - (lp-l)(lp+l+1)/2 P_nl(r) ]

        with the Gaunt coefficient <lp || C^1 || l> = -sqrt(2lp+1) <lp,0;1,0|l,0>. `Pcont` is ASSUMED REAL (the
        plane-wave and atom-Volkov radial functions are real by construction); a genuinely complex continuum
        radial function (Coulomb-Volkov) needs its complex conjugate taken here first, which this function does
        NOT yet do. `boundOrbital` is read through its `.P`/`.Pprime` fields ONLY -- if it is a relativistic
        (Dirac) `Radial.Orbital`, its small component `.Q` is NEGLECTED, which is a stated approximation (see
        this module's own docstring), not an exact relativistic generalization. A value::ComplexF64 is returned.
"""
function reducedMomentumME_nonrel(lp::Int64, l::Int64, Pcont::Array{Float64,1}, boundOrbital::Radial.Orbital,
                                                                                            grid::Radial.Grid)
    mtp = min(length(Pcont), length(boundOrbital.P), length(grid.wr))

    wa = 0.
    for  i = 2:mtp
        wa = wa + grid.wr[i] * (Pcont[i] / grid.r[i]) *
                  (grid.r[i] * boundOrbital.Pprime[i] - 0.5 * (lp-l) * (lp+l+1) * boundOrbital.P[i])
    end

    gaunt = -sqrt(2lp+1) * AngularMomentum.ClebschGordan(AngularJ64(lp), AngularM64(0), AngularJ64(1), AngularM64(0),
                                                          AngularJ64(l),  AngularM64(0))

    return( (-1.0im)^(lp+1) * gaunt * wa )
end


"""
`Volkov.reducedMomentumME_jj(lp::Int64, jp::AngularJ64, l::Int64, j::AngularJ64, nonrelME::ComplexF64)`
    ... builds the jj-coupled (total-angular-momentum) reduced matrix element <eps_p,lp,jp || p-hat || n,l,j>
        from the nonrelativistic value `reducedMomentumME_nonrel` returns, via the STANDARD Racah-Wigner
        recoupling identity for a rank-1 tensor operator that acts on the orbital part alone, with the s=1/2
        electron spin as a spectator (Edmonds, "Angular Momentum in Quantum Mechanics", Sec. 7.1.7; the same
        family of identity as Varshalovich):

            <(lp,1/2)jp || p-hat || (l,1/2)j> = (-1)^(lp+1/2+j+1) sqrt((2jp+1)(2j+1)) {lp jp 1/2; j l 1}
                                                 <eps_p,lp || p-hat || n,l>

        THIS IS NOT A LITERAL TRANSCRIPTION of the decomposition formula at the bottom of Section II.B of
        Boening & Fritzsche, Phys. Rev. A 107, 023108 (2023) -- that formula (a triple sum over m, m_p and m_s
        of two Clebsch-Gordan coefficients) was transcribed once from a rendered PDF page and then CROSS-CHECKED
        numerically against the 6j-symbol identity above, over nine (lp,jp,l,j) combinations: they DISAGREED,
        and the transcribed sum gave exactly ZERO for cases with no selection-rule reason to vanish (e.g.
        lp=1,jp=1/2,l=0,j=1/2, an entirely ordinary s_1/2->p_1/2 coupling). So the transcription is almost
        certainly wrong in some index or argument order that a single read could not pin down, and it was
        DISCARDED rather than shipped. The 6j-symbol identity used here is independently verified instead: for
        l=0 (s orbital), it reproduces the textbook 2:1 ratio of |<p_3/2||p-hat||s_1/2>|^2 : |<p_1/2||p-hat||s_1/2>|^2
        -- the same ratio behind the sodium D-line 2:1 intensity ratio -- to 1e-9 relative. Re-verify against
        Part II's own formula (at full PDF resolution, not a rendered page image) before trusting this beyond
        that one check; the two are expected to be mathematically equivalent, not merely similar.

        Per Rule 18, the value returned is the FULLY NORMALIZED jj-coupled reduced matrix element -- no caller
        may apply a further sqrt(2j+1)-type factor at its own call site. A value::ComplexF64 is returned.
"""
function reducedMomentumME_jj(lp::Int64, jp::AngularJ64, l::Int64, j::AngularJ64, nonrelME::ComplexF64)
    s = AngularJ64(1//2);   k = AngularJ64(1)
    twiceExponent = 2*lp + 1 + Basics.twice(j) + 2         # 2*(lp + 1/2 + j + 1), always even
    phase  = (-1.0)^div(twiceExponent, 2)
    prefac = phase * sqrt( (Basics.twice(jp)+1) * (Basics.twice(j)+1) ) *
             AngularMomentum.Wigner_6j(AngularJ64(lp), jp, s, j, AngularJ64(l), k)

    return( prefac * nonrelME )
end

end # module
