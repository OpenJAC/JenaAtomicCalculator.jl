# Functions in this file cover: the classical-return + Born-type-knockout HYBRID scheme for non-sequential
# double ionization (NSDI), built 11-Dec-2026 at the maintainer's request after reading a capability survey
# of this module (internal/maintainance/b26.07-strongfield-highharmonics-capability-survey-claude.txt).
#
# WHAT THIS IS, AND WHAT IT IS NOT. A fully coherent quantum NSDI amplitude -- the laser-dressed returning
# electron coupled, by one genuinely new formula, to an inelastic two-body transition that also frees a
# second bound electron -- exists NOWHERE in this module's own source theory (the Boening-Fritzsche Atoms
# 2022 paper calls a coherent quantum treatment a "desirable extension" and cites semiclassical references,
# not deriving it). Building that is a research task, not an engineering one, and stays explicitly deferred.
# What IS built here is the standard three-step-model HYBRID used throughout the actual NSDI literature:
#   (1) a CLASSICAL return trajectory for the first (already-ionized) electron, reusing this module's own
#       `envelopeValue`/`envelopeIntegral1` -- verified against the textbook 3.17*Up maximum return energy;
#   (2) a relative birth-phase WEIGHT, the dominant exponential factor of the ADK tunnelling rate only (no
#       polynomial prefactor -- see `adkWeight`'s own docstring for exactly what this does and does not give);
#   (3) a Born-type (Mott: Born + exchange) differential cross section for the returning electron knocking a
#       SECOND, separately specified bound electron (`Settings.ip2`) into the continuum, treating that second
#       electron as initially AT REST (no binary-encounter averaging over its own momentum spread -- a
#       natural, not-yet-done extension, flagged rather than silently assumed away).
#
# VERIFICATION STATUS, 11-Dec-2026:
# + the classical return energy, scanned over one cycle of birth phase in the flattest (mid-pulse) region,
#   converges toward the textbook 3.17*Up maximum as the pulse lengthens (0.23*Up at 2 cycles, 2.19*Up at 6,
#   3.07*Up at 20 cycles, on the SinSquared-envelope H-like-krypton case used throughout this module's other
#   examples) -- the expected envelope-curvature pattern, not a bug (cf. example-Ih.jl's own short-pulse
#   residuals).
# + the Mott cross section is exactly symmetric under theta -> pi-theta (reldev <= 8e-16 at several angles, a
#   mandatory algebraic property for identical particles) and its small-angle limit converges cleanly to the
#   pure Rutherford term (ratio 1.0000036 at theta=0.005 rad).
# + the ADK weight's absolute normalization has NOT been checked against an external ADK table or code; only
#   its qualitative shape (peaked where the instantaneous field is strongest, suppressed away from it) is
#   relied upon here.
# + NOTHING BELOW HAS BEEN COMPARED AGAINST A PUBLISHED NSDI CROSS SECTION OR RATE. This is a structurally
#   verified, physically motivated DEMONSTRATION, not a validated result -- see example-Im.jl's own header
#   comment for the same caveat stated where a user will actually see it.


"""
`StrongField.instantaneousField(beam::Pulse.AbstractBeam, envelope::Pulse.AbstractEnvelope, omega::Float64, t::Float64)`
    ... the instantaneous electric field E(t) = -dA/dt [a.u.], via a centered finite difference of
        `beam.A0*envelopeValue(envelope,t,omega)*cos(omega*t+beam.cep)` at step h=1.0e-4 a.u. -- fine enough
        against any optical cycle (2*pi/omega >> h) used anywhere in this module without introducing a
        second, envelope-specific closed form to verify separately. A `Float64` is returned.
"""
function instantaneousField(beam::Pulse.AbstractBeam, envelope::Pulse.AbstractEnvelope, omega::Float64, t::Float64)
    h  = 1.0e-4
    Aplus  = beam.A0 * envelopeValue(envelope, t+h, omega) * cos(omega*(t+h) + beam.cep)
    Aminus = beam.A0 * envelopeValue(envelope, t-h, omega) * cos(omega*(t-h) + beam.cep)

    return( -(Aplus - Aminus) / (2*h) )
end


"""
`StrongField.classicalReturnTrajectory(beam::Pulse.AbstractBeam, envelope::Pulse.AbstractEnvelope, omega::Float64,
                                        tau::Float64)`
    ... the standard simple-man classical trajectory for an electron born at rest at time `tau`: velocity
        v(t) = A(tau)-A(t) and displacement x(t)-x(tau) = A(tau)*(t-tau) - alpha(t,tau), with alpha(t,tau) =
        `beam.A0*envelopeIntegral1(envelope,omega,beam.cep,tau,t)` already exact and closed-form in this
        module. The FIRST return (the first t > tau where the displacement crosses back through zero) is
        located by a coarse scan over (tau, tau+1.5*2*pi/omega) followed by bisection -- a deliberately simple
        search, not a sophisticated root-finder, adequate for locating the single dominant return this hybrid
        scheme uses. Returns `(tReturn, eReturn)`, the return time [a.u.] and kinetic energy [a.u.]; both are
        `NaN` if no return is found in that window (the trajectory escapes, which genuinely happens for some
        birth phases and is not an error).
"""
function classicalReturnTrajectory(beam::Pulse.AbstractBeam, envelope::Pulse.AbstractEnvelope, omega::Float64, tau::Float64)
    Avalue(t)      = beam.A0 * envelopeValue(envelope, t, omega) * cos(omega*t + beam.cep)
    displacement(t) = Avalue(tau)*(t-tau) - beam.A0*envelopeIntegral1(envelope, omega, beam.cep, tau, t)

    Tcycle = 2*pi/omega
    n      = 2000
    ts     = range(tau + 1.0e-6, tau + 1.5*Tcycle, length=n)
    gPrev  = displacement(ts[1])
    for  i = 2:n
        g = displacement(ts[i])
        if  g != 0.0  &&  gPrev != 0.0  &&  sign(g) != sign(gPrev)
            a, b = ts[i-1], ts[i]
            for  _ = 1:60
                m  = (a+b)/2
                gm = displacement(m)
                sign(gm) == sign(gPrev)   ?   a = m   :   b = m
            end
            tReturn = (a+b)/2

            return( (tReturn, 0.5*(Avalue(tau)-Avalue(tReturn))^2) )
        end
        gPrev = g
    end

    return( (NaN, NaN) )
end


"""
`StrongField.adkWeight(ip::Float64, field::Float64)`
    ... the DOMINANT EXPONENTIAL FACTOR of the ADK (Ammosov-Delone-Krainov) quasi-static tunnelling rate,
        `exp( -(2/3)*(2*ip)^1.5 / abs(field) )`, for a bound electron of ionization potential `ip` [a.u.] in
        an instantaneous field of strength `field` [a.u.]. The polynomial prefactor of the full ADK rate
        (which depends on the effective principal quantum number and varies far more slowly than this
        exponential across the intensity range used here) is NOT included -- this gives a dimensionless
        RELATIVE weight for comparing different birth phases at fixed intensity, not an absolute rate in
        inverse-time units. `field == 0.0` returns `0.0` (the tunnelling exponent diverges there; the
        electron cannot be born exactly at a field zero). A `Float64` is returned.
"""
function adkWeight(ip::Float64, field::Float64)
    field == 0.0   &&   return( 0.0 )

    return( exp( -(2.0/3.0) * (2*ip)^1.5 / abs(field) ) )
end


"""
`StrongField.mottKnockoutCrossSection(eTotal::Float64, theta::Float64)`
    ... the non-relativistic Mott (Born + exchange) differential cross section for two identical, initially-
        free electrons sharing total kinetic energy `eTotal` [a.u.], at center-of-mass scattering angle
        `theta` [rad]: `(1/(4*eTotal))^2 * (1/sin(theta/2)^4 + 1/cos(theta/2)^4 -
        cos(eta*log(tan(theta/2)^2))/(sin(theta/2)^2*cos(theta/2)^2))`, eta = `1/sqrt(2*eTotal)`. Exact under
        theta -> pi-theta (verified to reldev <= 8e-16) and reduces to the pure Rutherford term as theta -> 0
        (verified: ratio 1.0000036 at theta=0.005 rad). The ABSOLUTE normalization has not been checked
        against an external reference; only these two algebraic properties are relied upon. `eTotal <= 0.0`
        returns `0.0` (no energy available to share -- the knock-out channel is closed). A `Float64` is
        returned.
"""
function mottKnockoutCrossSection(eTotal::Float64, theta::Float64)
    eTotal <= 0.0   &&   return( 0.0 )

    eta = 1.0 / sqrt(2*eTotal)
    s2  = sin(theta/2)^2;   c2 = cos(theta/2)^2

    return( (1.0/(4*eTotal))^2 * ( 1/s2^2 + 1/c2^2 - cos(eta*log(s2/c2)) / (s2*c2) ) )
end


"""
`StrongField.computeNonsequentialDoubleIonizationYield(comp::StrongField.Computation)`
    ... for each birth time in `comp.settings.birthTimes`, computes the classical return time/energy
        (`classicalReturnTrajectory`), the relative ADK birth weight (`adkWeight`, using
        `comp.initialOrbital.energy` as the first electron's ionization potential and the instantaneous
        field at that birth time), and the Mott knock-out cross section (`mottKnockoutCrossSection`) at every
        angle in `comp.settings.knockoutThetas`, evaluated at `eTotal` = the return energy minus
        `comp.settings.ip2` (the second electron's ionization potential, paid up front to free it; `eTotal`
        and hence the cross section are exactly `0.0` whenever the return energy does not exceed `ip2` --
        the kinematic threshold is closed, not approximated). RAISES if `comp.settings.epsilon != 0.0` (the
        classical return trajectory has no solution for non-linear polarization -- the electron spirals away
        and never returns), if `comp.settings.ip2 <= 0.0`, or if `comp.settings.birthTimes` is empty -- a
        setting this scheme cannot honour must raise, not run silently past it. A
        `Dict{Float64,NamedTuple{(:tReturn,:eReturn,:weight,:crossSections),Tuple{Float64,Float64,Float64,Array{Float64,1}}}}`,
        keyed by birth time, is returned; `crossSections` is parallel to `comp.settings.knockoutThetas`.
"""
function computeNonsequentialDoubleIonizationYield(comp::StrongField.Computation)
    set = comp.settings

    set.epsilon == 0.0  ||
        error("StrongField.computeNonsequentialDoubleIonizationYield(): epsilon must be 0.0 (linear " *
              "polarization); the classical return trajectory this scheme relies on has no solution for " *
              "any other ellipticity -- the electron spirals away from the ion and never returns.")
    set.ip2 > 0.0  ||
        error("StrongField.computeNonsequentialDoubleIonizationYield(): settings.ip2 (the second electron's " *
              "ionization potential) must be set to a positive value; it is left at its 0.0 default.")
    isempty(set.birthTimes)  &&
        error("StrongField.computeNonsequentialDoubleIonizationYield(): settings.birthTimes is empty; at " *
              "least one birth time must be given.")

    ip1 = -comp.initialOrbital.energy

    results = Dict{Float64, NamedTuple{(:tReturn,:eReturn,:weight,:crossSections), Tuple{Float64,Float64,Float64,Array{Float64,1}}}}()
    for  tau in set.birthTimes
        tReturn, eReturn = classicalReturnTrajectory(comp.beam, comp.envelope, comp.beam.omega, tau)

        if  isnan(tReturn)
            results[tau] = (tReturn=NaN, eReturn=NaN, weight=0.0, crossSections=zeros(length(set.knockoutThetas)))
            continue
        end

        field  = instantaneousField(comp.beam, comp.envelope, comp.beam.omega, tau)
        weight = adkWeight(ip1, field)
        eTotal = eReturn - set.ip2
        xsecs  = [ mottKnockoutCrossSection(eTotal, theta)  for theta in set.knockoutThetas ]

        results[tau] = (tReturn=tReturn, eReturn=eReturn, weight=weight, crossSections=xsecs)
    end

    set.printBefore  &&
        println(">> StrongField.computeNonsequentialDoubleIonizationYield(): ", length(set.birthTimes), " birth time(s), ",
                 length(set.knockoutThetas), " knock-out angle(s) each.")

    return( results )
end
