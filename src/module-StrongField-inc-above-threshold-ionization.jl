
# Functions in this file cover: the direct-amplitude above-threshold ionization (ATI) scheme, built on the
# partial-wave SFA of Boening & Fritzsche (see the Volkov and StrongField module docstrings for the full
# literature list). Eq. numbers below refer to Part I (Phys. Rev. A 102, 053108 (2020)) unless marked [II]
# for Part II (Phys. Rev. A 107, 023108 (2023)).
#
# VERIFICATION STATUS, 08-Dec-2026, stated plainly rather than left implicit:
# + uqComponent, envelopeValue, volkovPhase, pulseShapeIntegral1/2 are each independently checkable (closed
#   forms, known limits) and WERE checked -- see the session record / commit message for the specific numbers.
# + A REAL BUG WAS FOUND AND FIXED HERE, 08-Dec-2026: pulseShapeIntegral1/2's outer exponential must use the
#   BOUND orbital's own energy eps_i (Eq. 24a/b), not the detector energy eps_p -- an earlier version used
#   eps_p, which exactly cancels the +eps_p*tau term already inside volkovPhase (Eq. 11) and erases the only
#   tau-linear phase that survives, taking the entire multiphoton resonance structure with it. Found by
#   re-deriving the exponent from the raw electron-photon matrix element (which carries e^{-i*eps_i*tau} from
#   the bound state's OWN time dependence, Psi_i(t) = e^{-i*eps_i*t} psi_i) rather than trusting the first,
#   careless transcription of Eq. (24a)/(24b). With the fix, a reproduction of Part I's own Fig. 2 case
#   (hydrogen-like krypton, Ip=14 eV, circular sin^2 pulse, np=2) shows a genuine oscillating spectrum, peaks
#   spaced by exactly one photon energy omega across eps_p/omega ~ 3-10, matching the published figure's
#   structural character (absolute peak-POSITION alignment against the figure not yet checked).
# + A FINER ~0.5*omega-SPACED MODULATION remains below eps_p/omega ~ 3, NOT a bug (several checks run) but
#   NOT YET DERIVED either:
#     - Isolating |F1[+omega]| ALONE (no amplitude assembly) shows this same ~0.5*omega periodicity across
#       the WHOLE tested range (eps_p/omega = 0.17 to ~5), not just near threshold -- so it is an intrinsic
#       feature of the pulse-shape integral's own dependence on p, most plausibly from the Bessel-sideband
#       structure of its Jacobi-Anger expansion (the argument a(p) = A0*p*sin(thetap)/(sqrt(2)*omega) is of
#       order a few here, squarely in the regime where several Bessel orders contribute and genuinely
#       oscillate as p is scanned).
#     - Varying the pulse's CEP (0, pi/2, pi, 3pi/2) leaves the modulation's PEAK POSITIONS unchanged; only
#       the overall magnitude scales (and does so with apparent pi- rather than 2pi-periodicity). A CEP-shift
#       of the positions is the signature the published few-cycle-ATI literature gives for genuine intracycle/
#       half-cycle interference (e.g. Wickenhauser, Tong & Lin, PRA 71, 023024 (2005), for the field-dressed-
#       Ip mechanism in a few-cycle pulse) -- the ABSENCE of a position shift here argues AGAINST that specific
#       mechanism, consistent with the modulation instead being intrinsic to F1 as above.
#     - WORKING HYPOTHESIS, not yet proven: the clean 1*omega comb away from threshold emerges from coherent
#       interference between F1[+omega], F1[-omega] and F2 (and the mj/mj'/q sum) that increasingly reinforces
#       every OTHER 0.5*omega feature of F1's own modulation as eps_p grows, while nearer threshold that
#       cancellation is less complete and F1's intrinsic modulation shows through more directly. Re-derive the
#       Jacobi-Anger/Bessel-sideband structure of pulseShapeIntegral1 explicitly before trusting this beyond a
#       hypothesis; it has not been checked against a closed form the way volkovPhase was.
# + computeAmplitude (Eq. (15) [II]) is otherwise a direct, careful transcription, but -- unlike Volkov's
#   reducedMomentumME_jj -- it has NOT been independently re-derived from first principles; that would be a
#   substantial undertaking of its own.
# + 10-Dec-2026: volkovPhase's own I1/I2 (Eq. B1) no longer use QuadGK -- they are now the CLOSED forms
#   envelopeIntegral1/envelopeIntegral2, one method per envelope type, checked against the old quadrature to
#   machine precision (1e-13 to 1e-16) for all three handled envelopes. This removes the inner adaptive
#   quadrature that module-Levin.jl's own derivation note (Section 11) found was paid again at every outer
#   collocation point when volkovPhase was fed to a Levin solver as its Sfun -- the actual motivation for
#   this change, not merely speed for its own sake.
# + 10-Dec-2026, SAME DAY: pulseShapeIntegral1/2's own outer tau-integral is now Levin.integrate rather than
#   QuadGK.quadgk, using the new volkovPhaseDerivative for S'(t). Checked against the pre-existing
#   independent QuadGK reconstruction in testModule_StrongField part (iii) (unchanged tolerance, 1e-9) and
#   the full ATI-comb regression in part (v); see the session record for the timing comparison.


"""
`StrongField.uqComponent(q::Int64, lambda::Int64, epsilon::Float64)`
    ... the q-th spherical component u_q of the (complex, but here real-valued) polarization vector of an
        elliptically polarized pulse of helicity lambda = +-1 and ellipticity 0 <= epsilon <= 1, cf. Eq. (22).
        u_0 = 0 always; a value::Float64 is returned. NOT built from `Basics.determinePolarizationVector`: a
        direct comparison found its LeftElliptical/RightElliptical convention does NOT coincide term-by-term
        with Eq. (22)'s (lambda,epsilon) convention (at epsilon=1 they correspond to OPPOSITE helicities), and
        reconciling the two was out of scope here -- using Eq. (22) directly side-steps the mismatch rather
        than risking a silently mirrored angular distribution.
"""
function uqComponent(q::Int64, lambda::Int64, epsilon::Float64)
    if      q == 1    return( -1.0/sqrt(2*(1+epsilon^2)) * (1 + lambda*epsilon) )
    elseif  q == -1   return(  1.0/sqrt(2*(1+epsilon^2)) * (1 - lambda*epsilon) )
    else              return( 0.0 )
    end
end


"""
`StrongField.envelopeValue(envelope::Pulse.AbstractEnvelope, t::Float64, omega::Float64)`
    ... the (real) pulse-envelope shape f(t), for a RectangularEnvelope, a SinSquaredEnvelope or a
        GaussianEnvelope, following Boening & Fritzsche's own definitions (Sec. III.C). f(t) = 0 outside the
        pulse's support for the first two; the Gaussian is unbounded in principle and evaluated for all t. An
        InfiniteEnvelope is NOT handled here -- it needs the delta-function/Bessel-sideband treatment of a
        continuous beam, not the direct time quadrature this file uses for F1/F2, and RAISES. A value::Float64
        is returned.
"""
function envelopeValue(envelope::Pulse.RectangularEnvelope, t::Float64, omega::Float64)
    Tp = 2pi * envelope.cycles / omega

    return( (0.0 <= t <= Tp) ? 1.0 : 0.0 )
end

function envelopeValue(envelope::Pulse.SinSquaredEnvelope, t::Float64, omega::Float64)
    Tp = 2pi * envelope.cycles / omega
    (0.0 <= t <= Tp)  ||  return( 0.0 )

    return( sin(omega*t / (2*envelope.cycles))^2 )
end

function envelopeValue(envelope::Pulse.GaussianEnvelope, t::Float64, omega::Float64)
    return( exp( -4*log(2) * (t/envelope.fwhm)^2 ) )
end

function envelopeValue(envelope::Pulse.InfiniteEnvelope, t::Float64, omega::Float64)
    error("StrongField.envelopeValue(::InfiniteEnvelope): not yet implemented; a continuous beam needs the " *
          "delta-function/Bessel-sideband pulse-shape integral, not direct time quadrature. Ask before implementing.")
end


"""
`StrongField.pulseSupport(envelope::Pulse.AbstractEnvelope, omega::Float64)`
    ... the time range (t0,t1) over which `envelope` is effectively nonzero, used as the quadrature range for
        the Volkov phase and the pulse-shape integrals. For a Rectangular/SinSquared envelope this is the
        exact support [0,Tp]; for a Gaussian envelope it is truncated at +-5 fwhm, well beyond machine
        precision of the envelope's own value there. A tuple (t0::Float64, t1::Float64) is returned.
"""
function pulseSupport(envelope::Pulse.RectangularEnvelope, omega::Float64)
    return( (0.0, 2pi * envelope.cycles / omega) )
end

function pulseSupport(envelope::Pulse.SinSquaredEnvelope, omega::Float64)
    return( (0.0, 2pi * envelope.cycles / omega) )
end

function pulseSupport(envelope::Pulse.GaussianEnvelope, omega::Float64)
    return( (-5*envelope.fwhm, 5*envelope.fwhm) )
end


"""
`StrongField.closedCosIntegral(k::Float64, c::Float64, a::Float64, b::Float64)`
    ... the closed form int_a^b cos(k*tau+c) dtau = (sin(k*b+c)-sin(k*a+c))/k, with the k->0 limit (b-a)*cos(c)
        taken explicitly rather than left to a division by a near-zero k -- `envelopeIntegral1`'s SinSquared
        method hits k=0 exactly whenever the pulse has a single cycle. A value::Float64 is returned.
"""
function closedCosIntegral(k::Float64, c::Float64, a::Float64, b::Float64)
    return( abs(k) < 1.0e-13 ? (b-a)*cos(c) : (sin(k*b+c) - sin(k*a+c)) / k )
end


"""
`StrongField.envelopeIntegral1(envelope::Pulse.AbstractEnvelope, omega::Float64, xi::Float64, t0::Float64, t1::Float64)`
    ... the closed-form int_{t0}^{t1} f(tau)*cos(omega*tau+xi) dtau that `volkovPhase`'s own I1 (Eq. B1) needs,
        one method per envelope type as for `envelopeValue`, so that no quadrature is paid for it. Rectangular
        and SinSquared first clip [t0,t1] to the pulse's own support [0,Tp], matching `envelopeValue`'s own
        zero outside it, then use `closedCosIntegral` after a sin^2 (resp. elsewhere sin^4) product-to-sum
        reduction; Gaussian is unbounded, exactly as `envelopeValue` evaluates it for all t, and is carried out
        via the complex error function (`SpecialFunctions.erf`) after completing the square in the exponent.
        Checked against the superseded `QuadGK.quadgk` version of `volkovPhase`'s I1 to 1e-13..1e-16 (machine
        precision) for all three. An InfiniteEnvelope RAISES, for the same reason `envelopeValue` does. A
        value::Float64 is returned.
"""
function envelopeIntegral1(envelope::Pulse.RectangularEnvelope, omega::Float64, xi::Float64, t0::Float64, t1::Float64)
    Tp   = 2pi * envelope.cycles / omega
    a, b = clamp(t0, 0.0, Tp), clamp(t1, 0.0, Tp)

    return( a >= b ? 0.0 : closedCosIntegral(omega, xi, a, b) )
end

function envelopeIntegral1(envelope::Pulse.SinSquaredEnvelope, omega::Float64, xi::Float64, t0::Float64, t1::Float64)
    n    = envelope.cycles
    Tp   = 2pi * n / omega
    a, b = clamp(t0, 0.0, Tp), clamp(t1, 0.0, Tp)
    a >= b   &&   return( 0.0 )

    # sin^2(omega*tau/(2n)) = (1 - cos((omega/n)*tau))/2, then cos(A)*cos(B) = [cos(A-B)+cos(A+B)]/2
    return( 0.5 * closedCosIntegral(omega, xi, a, b) -
            0.25 * ( closedCosIntegral(omega*(1/n - 1), -xi, a, b) + closedCosIntegral(omega*(1/n + 1), xi, a, b) ) )
end

function envelopeIntegral1(envelope::Pulse.GaussianEnvelope, omega::Float64, xi::Float64, t0::Float64, t1::Float64)
    g    = 4*log(2) / envelope.fwhm^2
    sg   = sqrt(g);     c = im*omega/(2*g)
    pref = cis(xi) * exp(-omega^2/(4*g)) * sqrt(pi/g)/2

    return( real( pref * ( SpecialFunctions.erf(sg*(t1-c)) - SpecialFunctions.erf(sg*(t0-c)) ) ) )
end

function envelopeIntegral1(envelope::Pulse.InfiniteEnvelope, omega::Float64, xi::Float64, t0::Float64, t1::Float64)
    error("StrongField.envelopeIntegral1(::InfiniteEnvelope): not yet implemented; see envelopeValue's own error.")
end


"""
`StrongField.envelopeIntegral2(envelope::Pulse.AbstractEnvelope, omega::Float64, t0::Float64, t1::Float64)`
    ... the closed-form int_{t0}^{t1} f(tau)^2 dtau that `volkovPhase`'s own I2 (Eq. B1) needs; see
        `envelopeIntegral1` for why this replaces a quadrature and for the per-envelope-type dispatch. A
        value::Float64 is returned.
"""
function envelopeIntegral2(envelope::Pulse.RectangularEnvelope, omega::Float64, t0::Float64, t1::Float64)
    Tp   = 2pi * envelope.cycles / omega
    a, b = clamp(t0, 0.0, Tp), clamp(t1, 0.0, Tp)

    return( max(b-a, 0.0) )
end

function envelopeIntegral2(envelope::Pulse.SinSquaredEnvelope, omega::Float64, t0::Float64, t1::Float64)
    n    = envelope.cycles
    Tp   = 2pi * n / omega
    a, b = clamp(t0, 0.0, Tp), clamp(t1, 0.0, Tp)
    a >= b   &&   return( 0.0 )

    # sin^4(omega*tau/(2n)) = (3 - 4*cos((omega/n)*tau) + cos((2*omega/n)*tau)) / 8
    return( ( 3*(b-a) - 4*closedCosIntegral(omega/n, 0.0, a, b) + closedCosIntegral(2*omega/n, 0.0, a, b) ) / 8 )
end

function envelopeIntegral2(envelope::Pulse.GaussianEnvelope, omega::Float64, t0::Float64, t1::Float64)
    s2g = sqrt(8*log(2)) / envelope.fwhm   # = sqrt(2g), g = 4*log(2)/fwhm^2

    return( sqrt(pi) / (2*s2g) * ( SpecialFunctions.erf(s2g*t1) - SpecialFunctions.erf(s2g*t0) ) )
end

function envelopeIntegral2(envelope::Pulse.InfiniteEnvelope, omega::Float64, t0::Float64, t1::Float64)
    error("StrongField.envelopeIntegral2(::InfiniteEnvelope): not yet implemented; see envelopeValue's own error.")
end


"""
`StrongField.envelopeIntegral3(envelope::Pulse.AbstractEnvelope, omega::Float64, xi::Float64, t0::Float64, t1::Float64)`
    ... the closed-form int_{t0}^{t1} f(tau)^2*cos(2*omega*tau+xi) dtau, the fast-oscillating piece of
        f(tau)^2*cos^2(omega*tau+cep) = f(tau)^2*(1+cos(2*omega*tau+2*cep))/2 that `envelopeIntegral2` alone does
        NOT carry -- `envelopeIntegral2` is only the DC half of that identity, exact for CIRCULAR polarization
        (where this term cancels against the orthogonal field component) but not for LINEAR polarization, where
        it survives. Needed for HighHarmonics' beta(t,tau) = (1/2)int_tau^t A(sigma)^2 dsigma under linear
        polarization; see that module's own derivation note. Built the same way as
        `envelopeIntegral1`/`envelopeIntegral2`, one method per envelope type, via a further product-to-sum
        reduction (SinSquared) or the complex error function after completing the square (Gaussian), at the
        doubled frequency/decay rate the cos^2 reduction introduces. Checked against a direct `QuadGK.quadgk`
        reconstruction to 1e-12..1e-16 (machine precision) for all three handled envelopes. An InfiniteEnvelope
        RAISES, for the same reason `envelopeValue` does. A value::Float64 is returned.
"""
function envelopeIntegral3(envelope::Pulse.RectangularEnvelope, omega::Float64, xi::Float64, t0::Float64, t1::Float64)
    Tp   = 2pi * envelope.cycles / omega
    a, b = clamp(t0, 0.0, Tp), clamp(t1, 0.0, Tp)

    return( a >= b ? 0.0 : closedCosIntegral(2*omega, xi, a, b) )
end

function envelopeIntegral3(envelope::Pulse.SinSquaredEnvelope, omega::Float64, xi::Float64, t0::Float64, t1::Float64)
    n    = envelope.cycles
    Tp   = 2pi * n / omega
    a, b = clamp(t0, 0.0, Tp), clamp(t1, 0.0, Tp)
    a >= b   &&   return( 0.0 )

    # sin^4(omega*tau/(2n)) = (3 - 4*cos((omega/n)*tau) + cos((2*omega/n)*tau)) / 8, times cos(2*omega*tau+xi),
    # each product reduced by cos(A)*cos(B) = [cos(A-B)+cos(A+B)]/2
    return( 0.375  * closedCosIntegral(2*omega, xi, a, b) -
            0.25   * ( closedCosIntegral(omega*(1/n - 2), -xi, a, b) + closedCosIntegral(omega*(1/n + 2), xi, a, b) ) +
            0.0625 * ( closedCosIntegral(2*omega*(1/n - 1), -xi, a, b) + closedCosIntegral(2*omega*(1/n + 1), xi, a, b) ) )
end

function envelopeIntegral3(envelope::Pulse.GaussianEnvelope, omega::Float64, xi::Float64, t0::Float64, t1::Float64)
    g    = 4*log(2) / envelope.fwhm^2
    gg   = 2*g                              # f(tau)^2 = exp(-2g*tau^2) = exp(-gg*tau^2)
    oo   = 2*omega                          # the cos(2*omega*tau+xi) frequency
    sgg  = sqrt(gg);    c = im*oo/(2*gg)
    pref = cis(xi) * exp(-oo^2/(4*gg)) * sqrt(pi/gg)/2

    return( real( pref * ( SpecialFunctions.erf(sgg*(t1-c)) - SpecialFunctions.erf(sgg*(t0-c)) ) ) )
end

function envelopeIntegral3(envelope::Pulse.InfiniteEnvelope, omega::Float64, xi::Float64, t0::Float64, t1::Float64)
    error("StrongField.envelopeIntegral3(::InfiniteEnvelope): not yet implemented; see envelopeValue's own error.")
end


"""
`StrongField.volkovPhase(t::Float64, p::Float64, thetap::Float64, phip::Float64, beam::Pulse.AbstractBeam,
                                        envelope::Pulse.AbstractEnvelope, lambda::Int64, epsilon::Float64)`
    ... the Volkov phase S_V(t) = (1/2) int_0^t dtau (p+A(tau))^2 of a photoelectron with asymptotic momentum p
        (polar angle thetap, azimuthal angle phip) in the given elliptically polarized pulse, evaluated in
        CLOSED FORM via Eq. (B1): S_V(t) = eps_p*t + (A0 p sin(thetap)/sqrt(2)) I1(t) + (A0^2/4) I2(t), with
        I1(t) = int_0^t dtau f(tau)cos(omega*tau+xi), I2(t) = int_0^t dtau f(tau)^2, xi = beam.cep - lambda*phip
        and eps_p = p^2/2. I1/I2 are `envelopeIntegral1`/`envelopeIntegral2`, one closed form per envelope type
        -- UNTIL 10-Dec-2026 these were evaluated by `QuadGK.quadgk` on every call; see this file's own
        VERIFICATION STATUS note for why that quadrature was removed (module-Levin.jl's Section 11 finding) and
        `envelopeIntegral1`'s docstring for how the new forms were checked against it (1e-13..1e-16 agreement).
        CHECKED against the known closed form for a RECTANGULAR pulse, Eq. (B1): the result reproduces
        (eps_p+Up)t + a*[sin(omega*t+xi)-sin(xi)], Up=A0^2/4, a=A0*p*sin(thetap)/(sqrt(2)*omega), to 1e-16
        (machine precision) over several (p,thetap,t) combinations -- NOT the continuous-beam (InfiniteEnvelope)
        closed form, which this file's own `envelopeValue` cannot even evaluate (it raises). A value::Float64
        is returned.

        DELIBERATELY NOT DISPATCHED ON `volkov::Volkov.AbstractVolkovState`, and this is a decision rather than
        an oversight: S_V above IS the free-particle Volkov phase, the one closed form that exists only because
        the photoion's potential is neglected entirely. A `CoulombVolkov`/`AtomVolkov` treatment would not
        generalize this formula -- it would need either a different closed form (a long-range Coulomb-phase
        correction, the literature's "Coulomb-Volkov approximation") or no closed form at all (a numerically
        propagated action for `AtomVolkov`), which are different COMPUTATIONAL STRATEGIES, not different
        parameter values of this one. So `volkovPhase` stays a single, concretely-scoped function; the
        dispatch on `volkov` lives one level up, at `pulseShapeIntegral1`/`pulseShapeIntegral2`, which is the
        natural seam where a genuinely different formula -- not just a different phase -- would be needed.
"""
function volkovPhase(t::Float64, p::Float64, thetap::Float64, phip::Float64, beam::Pulse.AbstractBeam,
                                        envelope::Pulse.AbstractEnvelope, lambda::Int64, epsilon::Float64)
    xi   = beam.cep - lambda*phip
    epsp = p^2 / 2
    t0   = min(0.0, t);   t1 = max(0.0, t);   sign = t >= 0.0 ? 1.0 : -1.0

    I1 = envelopeIntegral1(envelope, beam.omega, xi, t0, t1)
    I2 = envelopeIntegral2(envelope, beam.omega, t0, t1)

    return( epsp*t + sign * (beam.A0*p*sin(thetap)/sqrt(2)) * I1 + sign * (beam.A0^2/4) * I2 )
end


"""
`StrongField.volkovPhaseDerivative(tau::Float64, p::Float64, thetap::Float64, phip::Float64, beam::Pulse.AbstractBeam,
                                        envelope::Pulse.AbstractEnvelope, lambda::Int64, epsilon::Float64)`
    ... the derivative S_V'(tau) = (1/2)(p+A(tau))^2 of `volkovPhase`, in closed form: it is `volkovPhase`'s own
        I1/I2 integrand, evaluated pointwise rather than accumulated, so it costs one `envelopeValue` call and
        no quadrature of its own. This is exactly the S'(t) `Levin.integrate` needs for
        `pulseShapeIntegral1`/`pulseShapeIntegral2`'s own outer tau-integral, now that `volkovPhase` itself is
        cheap enough (this file's VERIFICATION STATUS note, 10-Dec-2026) for S(t) to be evaluated at every
        collocation point without paying a quadrature there too. A value::Float64 is returned.
"""
function volkovPhaseDerivative(tau::Float64, p::Float64, thetap::Float64, phip::Float64, beam::Pulse.AbstractBeam,
                                        envelope::Pulse.AbstractEnvelope, lambda::Int64, epsilon::Float64)
    xi = beam.cep - lambda*phip
    f  = envelopeValue(envelope, tau, beam.omega)

    return( p^2/2 + (beam.A0*p*sin(thetap)/sqrt(2)) * f * cos(beam.omega*tau + xi) + (beam.A0^2/4) * f^2 )
end


"""
`StrongField.pulseShapeIntegral1(sign::Int64, epsi::Float64, p::Float64, thetap::Float64, phip::Float64,
                                        beam::Pulse.AbstractBeam, envelope::Pulse.AbstractEnvelope,
                                        volkov::Volkov.PlaneWaveVolkov, lambda::Int64, epsilon::Float64)`
    ... the pulse-shape integral F_1[sign*omega;f;p] of Eq. (24a), F_1[+-omega;f;p] = A0 e^(-+i*cep) int dtau
        f(tau) e^(-i(eps_i +- omega)tau + i S_V(tau)), over the envelope's support (`pulseSupport`), by
        `Levin.integrate` -- UNTIL 10-Dec-2026 this was `QuadGK.quadgk`; see module-Levin.jl's own derivation
        note (Section 11/12) for why the swap needed `volkovPhase`/`volkovPhaseDerivative` to be closed-form
        FIRST, and why it is the oscillation inside THIS integral, not the (now cheap) one inside `volkovPhase`,
        that Levin's method is actually built to speed up: `-(eps_i+-omega)*tau + S_V(tau)` is exactly an
        int f(tau)*e^{iS(tau)}dtau phase, and S_V'(tau) can vanish inside the support (a genuine stationary
        point of the physical integrand, not an artifact), which is precisely what `Levin`'s truncated-SVD
        regularization exists for. `sign` is +1 for F_1[+omega;...], -1 for F_1[-omega;...]; `epsi` is the BOUND
        orbital's own (negative) energy eps_i, NOT the detector energy eps_p -- a bug found and fixed
        08-Dec-2026: an earlier version of this function used eps_p here, which exactly cancels against the
        +eps_p*tau term already inside S_V(tau) (Eq. 11), erasing the only tau-linear phase term that survives
        in the correct formula and with it the entire ATI comb (eps_p enters S_V correctly already; using it a
        SECOND time here was the error). A value::ComplexF64 is returned.

        `volkov` IS DISPATCHED ON, DELIBERATELY, AND ONLY THIS ONE METHOD EXISTS: S_V(tau) inside is the
        free-particle Volkov phase (see `volkovPhase`'s own docstring for why that function itself is not
        dispatched), so this formula is specific to `PlaneWaveVolkov`. Calling with `CoulombVolkov`/`AtomVolkov`
        therefore raises Julia's own `MethodError` naming this function -- the correct behaviour until a
        Coulomb-Volkov/atom-Volkov version of this INTEGRAL (not merely of the phase) is derived and added as
        a further method.

        `levinAmplitude`, added 10-Dec-2026, is an EXTRA factor folded into `Levin.integrate`'s own smooth
        multiplier `f` (module-Levin.jl's own argument name for the non-oscillatory part of int f*e^{iS}dtau),
        left at `tau -> 1.0+0im` by default so every existing call reproduces today's F_1 exactly. It exists
        for `HighOrderAboveThresholdIonizationScheme`'s rescattering amplitude (see the module docstring and
        `internal/maintainance/b26.05-strongfield-hati-derivation-claude.txt`, Eq. 13.4/13.5), which needs this
        SAME tau-integral but with the birth factor's envelope/CG prefactor additionally multiplied, inside the
        SAME tau integration, by the nested nonlocal-kernel integral H(tau;p,p',...) -- reusing this function
        rather than duplicating its S/Sprime/Levin-call logic a second time.

        `levinRtol`/`levinAtol`, added 10-Dec-2026 (challenges-list item S49, first mitigation candidate), are
        forwarded unchanged into this call's own `Levin.integrate`; they default identically to
        `Levin.integrate`'s own defaults (1.0e-10, 1.0e-13), so every existing call -- and every
        `levinAmplitude`-folded call that does not pass them explicitly -- reproduces today's accuracy exactly.
        They exist so `computeHighOrderAmplitude` can trade accuracy for bisection depth on the folded (p')
        call specifically, without touching the plain T0 call's own tolerance.
"""
function pulseShapeIntegral1(sign::Int64, epsi::Float64, p::Float64, thetap::Float64, phip::Float64,
                                        beam::Pulse.AbstractBeam, envelope::Pulse.AbstractEnvelope,
                                        volkov::Volkov.PlaneWaveVolkov, lambda::Int64, epsilon::Float64;
                                        levinAmplitude::Function = tau -> 1.0+0im,
                                        levinRtol::Float64 = 1.0e-10, levinAtol::Float64 = 1.0e-13)
    (t0, t1) = pulseSupport(envelope, beam.omega)

    f(tau)      = envelopeValue(envelope, tau, beam.omega) * levinAmplitude(tau)
    S(tau)      = -(epsi + sign*beam.omega)*tau + volkovPhase(tau, p, thetap, phip, beam, envelope, lambda, epsilon)
    Sprime(tau) = -(epsi + sign*beam.omega) + volkovPhaseDerivative(tau, p, thetap, phip, beam, envelope, lambda, epsilon)

    I = Levin.integrate(f, S, Sprime, t0, t1; rtol=levinRtol, atol=levinAtol)

    return( beam.A0 * cis(-sign*beam.cep) * I )
end


"""
`StrongField.pulseShapeIntegral2(epsi::Float64, p::Float64, thetap::Float64, phip::Float64, beam::Pulse.AbstractBeam,
                                        envelope::Pulse.AbstractEnvelope, volkov::Volkov.PlaneWaveVolkov,
                                        lambda::Int64, epsilon::Float64)`
    ... the pulse-shape integral F_2[f;p] of Eq. (24b), F_2[f;p] = int dtau A^2(tau) e^(-i eps_i tau + i S_V(tau)),
        with A^2(tau) = A0^2 f(tau)^2 (cos^2(psi) + epsilon^2 sin^2(psi)) / (1+epsilon^2), psi = omega*tau+beam.cep,
        the magnitude-squared of the (real) elliptically polarized vector potential (derived from Eq. (20)-(21)
        and cross-checked: at epsilon=1 it is constant, A0^2 f(tau)^2/2, consistent with the circular-beam
        ponderomotive energy Up=A0^2/4 appearing in Appendix B), by `Levin.integrate` -- see
        `pulseShapeIntegral1`'s docstring for why the swap from `QuadGK.quadgk` needed `volkovPhase` closed-form
        first and why the stationary-point-robust variant matters here. `epsi` is the bound orbital's own
        (negative) energy -- see `pulseShapeIntegral1`'s docstring for the eps_i-vs-eps_p bug this function
        shared and was fixed for, 08-Dec-2026, and for why `volkov` is dispatched here with only a
        `PlaneWaveVolkov` method. A value::ComplexF64 is returned.

        `levinAmplitude`, added 10-Dec-2026 -- see `pulseShapeIntegral1`'s own docstring for what this factor
        is and why it exists; it is folded into the SAME `Levin.integrate` amplitude `f` here, and defaults
        identically to `tau -> 1.0+0im`.

        `levinRtol`/`levinAtol`, added 10-Dec-2026 -- see `pulseShapeIntegral1`'s own docstring; forwarded
        unchanged into this call's own `Levin.integrate` and default identically to its own tight defaults.
"""
function pulseShapeIntegral2(epsi::Float64, p::Float64, thetap::Float64, phip::Float64, beam::Pulse.AbstractBeam,
                                        envelope::Pulse.AbstractEnvelope, volkov::Volkov.PlaneWaveVolkov,
                                        lambda::Int64, epsilon::Float64;
                                        levinAmplitude::Function = tau -> 1.0+0im,
                                        levinRtol::Float64 = 1.0e-10, levinAtol::Float64 = 1.0e-13)
    (t0, t1) = pulseSupport(envelope, beam.omega)

    function f(tau)
        psi = beam.omega*tau + beam.cep
        return( beam.A0^2 * envelopeValue(envelope, tau, beam.omega)^2 * (cos(psi)^2 + epsilon^2*sin(psi)^2) / (1+epsilon^2) *
                levinAmplitude(tau) )
    end
    S(tau)      = -epsi*tau + volkovPhase(tau, p, thetap, phip, beam, envelope, lambda, epsilon)
    Sprime(tau) = -epsi + volkovPhaseDerivative(tau, p, thetap, phip, beam, envelope, lambda, epsilon)

    return( Levin.integrate(f, S, Sprime, t0, t1; rtol=levinRtol, atol=levinAtol) )
end


"""
`StrongField.computeAmplitude(p::Float64, thetap::Float64, phip::Float64, mj::AngularM64, mjPrime::AngularM64,
                                        l::Int64, j::AngularJ64, nonrelME::Function, overlap::Function,
                                        comp::StrongField.Computation)`
    ... the direct SFA transition amplitude T_0(p,mj,mj') of Eq. (15) [II]. The function itself is written
        generically against `comp.settings.volkov`, but today enforces `PlaneWaveVolkov` structurally: it
        calls `pulseShapeIntegral1`/`pulseShapeIntegral2`, which are dispatched on `volkov` with only that one
        method defined, so any other choice raises `MethodError` rather than silently running (the F_2 term
        of Eq. (15) applies only when the bound and continuum states do not share a Hamiltonian, which holds
        for PlaneWaveVolkov/CoulombVolkov but not AtomVolkov -- so even a future CoulombVolkov method of
        `pulseShapeIntegral1`/`2` would keep this same F_2 structure; only AtomVolkov needs a different Eq.
        (15) altogether). `nonrelME(lp,p)` must return the
        nonrelativistic reduced matrix element <eps_p,lp||p-hat||n,l> (a ComplexF64, cf.
        `Volkov.reducedMomentumME_nonrel`); `overlap(p)` must return the plain radial overlap <eps_p,l|n,l>
        needed by the F_2 term. A value::ComplexF64 is returned. See this file's own header comment for this
        function's verification status -- checked structurally (the ATI peak spacing), not re-derived.

        `levinAmplitude`, added 10-Dec-2026 -- see `pulseShapeIntegral1`'s own docstring for what this factor
        is; it is forwarded unchanged into all three internal F1p/F1m/F2 calls and defaults identically to
        `tau -> 1.0+0im`. With that default this function IS `HighOrderAboveThresholdIonizationScheme`'s own
        birth factor (Eq. 13.4/13.5 of the HATI derivation note, Section 13c): calling this SAME function at
        `p'` instead of `p` with `levinAmplitude` set to the rescatter kernel `H(tau;p,p',...)` folds that
        kernel into the SAME tau integral this function already performs, with no separate code needed for
        the birth leg's own (q,lp,jp) sum -- it reuses this function wholesale rather than duplicating it.

        `levinRtol`/`levinAtol`, added 10-Dec-2026 -- see `pulseShapeIntegral1`'s own docstring; forwarded
        unchanged into all three internal calls and default identically to `Levin.integrate`'s own tight
        defaults, so a plain T0 call is unaffected. `computeHighOrderAmplitude` passes
        `comp.settings.levinRtol`/`levinAtol` here for the folded (p') call only (challenges-list item S49).
"""
function computeAmplitude(p::Float64, thetap::Float64, phip::Float64, mj::AngularM64, mjPrime::AngularM64,
                                        l::Int64, j::AngularJ64, nonrelME::Function, overlap::Function,
                                        comp::StrongField.Computation;
                                        levinAmplitude::Function = tau -> 1.0+0im,
                                        levinRtol::Float64 = 1.0e-10, levinAtol::Float64 = 1.0e-13)
    set    = comp.settings;   beam = comp.beam;   env = comp.envelope
    epsi   = comp.initialOrbital.energy
    mj2    = Basics.twice(mj);   mjp2 = Basics.twice(mjPrime)

    # F1[+omega], F1[-omega] and F2 depend only on (p,thetap,phip) and the pulse -- NOT on q, lp, jp, mj or
    # mjPrime -- so each is computed once here rather than once per inner-loop iteration (a real cost: each
    # is its own nested quadrature). Hoisted 08-Dec-2026 alongside the eps_i-vs-eps_p fix.
    F1p = pulseShapeIntegral1( 1, epsi, p, thetap, phip, beam, env, set.volkov, set.lambda, set.epsilon;
                                levinAmplitude=levinAmplitude, levinRtol=levinRtol, levinAtol=levinAtol)
    F1m = pulseShapeIntegral1(-1, epsi, p, thetap, phip, beam, env, set.volkov, set.lambda, set.epsilon;
                                levinAmplitude=levinAmplitude, levinRtol=levinRtol, levinAtol=levinAtol)
    F2  = pulseShapeIntegral2(   epsi, p, thetap, phip, beam, env, set.volkov, set.lambda, set.epsilon;
                                levinAmplitude=levinAmplitude, levinRtol=levinRtol, levinAtol=levinAtol)

    wa = 0.0 * im
    for  q = -1:1
        m_lpMinus2 = mj2 - mjp2 - 2q;   m_lpPlus2 = mj2 - mjp2 + 2q
        for  lp = 0:set.lpMax
            abs(m_lpMinus2) > 2lp  &&  abs(m_lpPlus2) > 2lp  &&  continue
            for  jp2 = abs(2lp-1):2:(2lp+1)
                jp = AngularJ64(jp2//2)

                if  abs(m_lpMinus2) <= 2lp
                    mjpOfJp2 = mj2 - 2q
                    if  abs(mjpOfJp2) <= jp2
                        cg1 = AngularMomentum.ClebschGordan(AngularJ64(lp), AngularM64((m_lpMinus2)//2), AngularJ64(1//2), mjPrime,
                                                             jp, AngularM64(mjpOfJp2//2))
                        cg2 = AngularMomentum.ClebschGordan(j, mj, AngularJ64(1), AngularM64(-q), jp, AngularM64(mjpOfJp2//2))
                        if  cg1 != 0.0  &&  cg2 != 0.0
                            redME1 = nonrelME(lp, p)
                            jjME1  = Volkov.reducedMomentumME_jj(lp, jp, l, j, redME1)
                            Ylp    = AngularMomentum.sphericalYlm(lp, div(m_lpMinus2,2), thetap, phip)
                            wa    += -im/sqrt(2pi) * F1p * (-1.0)^q * uqComponent(q, set.lambda, set.epsilon) * Ylp * cg1 * cg2 * jjME1
                        end
                    end
                end

                if  abs(m_lpPlus2) <= 2lp
                    mjpOfJp2b = mj2 + 2q
                    if  abs(mjpOfJp2b) <= jp2
                        cg1b = AngularMomentum.ClebschGordan(AngularJ64(lp), AngularM64((m_lpPlus2)//2), AngularJ64(1//2), mjPrime,
                                                              jp, AngularM64(mjpOfJp2b//2))
                        cg2b = AngularMomentum.ClebschGordan(j, mj, AngularJ64(1), AngularM64(q), jp, AngularM64(mjpOfJp2b//2))
                        if  cg1b != 0.0  &&  cg2b != 0.0
                            redME2 = nonrelME(lp, p)
                            jjME2  = Volkov.reducedMomentumME_jj(lp, jp, l, j, redME2)
                            Ylp2   = AngularMomentum.sphericalYlm(lp, div(m_lpPlus2,2), thetap, phip)
                            wa    += -im/sqrt(2pi) * F1m * uqComponent(q, set.lambda, set.epsilon) * Ylp2 * cg1b * cg2b * jjME2
                        end
                    end
                end
            end
        end
    end

    m_l2 = mj2 - mjp2
    if  abs(m_l2) <= 2l
        cg3 = AngularMomentum.ClebschGordan(AngularJ64(l), AngularM64(m_l2//2), AngularJ64(1//2), mjPrime, j, mj)
        if  cg3 != 0.0
            Yl  = AngularMomentum.sphericalYlm(l, div(m_l2,2), thetap, phip)
            wa += -im/sqrt(2pi) * F2 * Yl * cg3 * overlap(p)
        end
    end

    return( wa )
end


"""
`StrongField.computeAboveThresholdIonizationSpectrum(comp::StrongField.Computation)`
    ... computes the energy-differential ionization probability P(eps_p) = p/(2j+1) sum_mj sum_mjPrime
        |T_0(p,mj,mjPrime)|^2 (the jj-coupled analogue of Eq. (1)/(25), averaged over the unobserved initial
        mj and summed over the unobserved continuum spin projection mjPrime), at every (theta,phi) detector
        angle and energy in `comp.settings`. A Dict{Tuple{Float64,Float64}, Array{Float64,1}} is returned,
        keyed by (theta,phi) and valued by the spectrum over `comp.settings.energies`, in the same order.
"""
function computeAboveThresholdIonizationSpectrum(comp::StrongField.Computation)
    set   = comp.settings;   orb = comp.initialOrbital;   grid = comp.grid
    l     = Basics.subshell_l(orb.subshell);   j = AngularJ64(Basics.subshell_2j(orb.subshell)//2)

    nonrelME(lp, p) = Volkov.reducedMomentumME_nonrel(lp, l, Volkov.continuumOrbital(set.volkov, lp, p, grid), orb, grid)
    function overlap(p)
        Pc  = Volkov.continuumOrbital(set.volkov, l, p, grid)
        mtp = min(length(Pc), length(orb.P), length(grid.wr))
        wa  = 0.0
        for  i = 2:mtp   wa = wa + grid.wr[i] * Pc[i] * orb.P[i]   end
        return( wa )
    end

    results = Dict{Tuple{Float64,Float64}, Array{Float64,1}}()
    for  thetap in set.thetas,  phip in set.phis
        spectrum = zeros(length(set.energies))
        for  (ie, eps) in enumerate(set.energies)
            p  = sqrt(2*eps);   wa = 0.0
            for  mj2 = -Basics.twice(j):2:Basics.twice(j),  mjp2 in (1, -1)
                mj = AngularM64(mj2//2);   mjp = AngularM64(mjp2//2)
                wa = wa + abs2( computeAmplitude(p, thetap, phip, mj, mjp, l, j, nonrelME, overlap, comp) )
            end
            spectrum[ie] = p * wa / (Basics.twice(j)+1)
        end
        results[(thetap, phip)] = spectrum
    end

    set.printBefore  &&  println(">> StrongField.computeAboveThresholdIonizationSpectrum(): ", length(results), " detector angle(s), ",
                                  length(set.energies), " energy point(s) each.")

    return( results )
end
