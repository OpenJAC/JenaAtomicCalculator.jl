
# Functions in this file cover: the rescattering (HATI) scheme -- a bound electron is promoted to the
# continuum by the laser (the SAME birth factor as the direct ATI scheme), propagates freely in the laser
# field, scatters ONCE off the ionic potential `comp.settings.potential`, and is detected. Eq. numbers below
# refer to internal/maintainance/b26.05-strongfield-hati-derivation-claude.txt, Sections 13-15 (not to the
# published papers directly, unlike module-StrongField-inc-above-threshold-ionization.jl).
#
# VERIFICATION STATUS, 10-Dec-2026, stated plainly rather than left implicit:
# + NOTHING IN THIS FILE HAS BEEN RUN ON A REAL PHYSICAL CASE YET (no literature number exists to compare
#   against, per Section 14d). Two checks WERE run: potential = Radial.Potential() (zero) gives T1
#   identically 0 and the resulting T0+T1 spectrum reproduces computeAboveThresholdIonizationSpectrum's own
#   T0-only spectrum BYTE-IDENTICALLY (a real, decisive check of the T0+T1 assembly, not merely "it ran"); a
#   toy nonzero potential gives a finite, non-NaN ComplexF64 of a sane order of magnitude. Vtilde(q) itself
#   (Volkov.potentialMomentumSpace) is independently verified elsewhere (closed-form Yukawa transform;
#   Born-series resummation against Volkov.radialPotentialME) -- see that function's own docstring -- but
#   rescatterKernel's and computeHighOrderAmplitude's OWN prefactor (next bullet) has only been checked by
#   the reasoning below, not against an independent nonzero-potential number.
# + THE (2*pi)^{-3} FACTOR BELOW IS A BOOKKEEPING STEP NOT SPELLED OUT IN THE DERIVATION NOTE, AND IS WORTH
#   A SECOND READING. `computeHighOrderAmplitude` reuses `StrongField.computeAmplitude` wholesale for the
#   tau-integral of Eq. (13.4)'s birth factor folded against `rescatterKernel` (Section 13c: this is exact,
#   not approximate, since the birth leg needs no code of its own at p' instead of p). But
#   `computeAmplitude(p)` does not return the BARE bracket `Birth(p,tau)` integrated over tau -- it returns
#   T_0(p) = -i * int dtau Birth(p,tau), i.e. ALREADY carries the leading -i of the standard time-dependent-
#   perturbation-theory expansion (visible in the code as the `-im/sqrt(2pi)` prefactor multiplying F1p/F1m,
#   and the `-im/sqrt(2pi)` multiplying F2). Eq. (13.4) wants `int dtau rescatterKernel(tau)*Birth(p',tau)`,
#   i.e. `computeAmplitude(p';levinAmplitude=rescatterKernel) / (-i)`, so the two factors of `-i` in Eq.
#   (13.4)'s own `(-i)^2` and the ONE factor of `-i` already inside `computeAmplitude`'s return value combine
#   to `(-i)^2 / (-i) = -i`, not `(-i)^2 = -1`. Combined with the `(2*pi)^{-3}` of Eq. (13.2) (present there
#   but not carried into the note's own displayed Eq. (13.4) -- it falls straight out of the two plane-wave
#   Volkov legs' own `(2*pi)^{-3/2}` normalizations, and the note's Eq. (13.4) should be corrected to show it)
#   the overall prefactor used below is `-im/(2*pi)^3`, not `-1.0/(2*pi)^3`. Flagged here rather than fixed
#   silently in the note, per this project's own discipline for a correction found while coding.
# + Settings.pPrimeMax/nPprime/nThetaPrime/nPhiPrime are UNTUNED (see StrongField.Settings' own docstring);
#   the (p',Omega_p') quadrature uses `Radial.GridGL(Radial.GridGaussLegendreFinite(),...)`, the same fixed-
#   order Gauss-Legendre machinery already used elsewhere in JAC, rather than adaptive QuadGK, per the
#   module-Levin.jl derivation note Section 14c (Vtilde(|p-p'|) and the birth factor's own l''/j'' sum are
#   amplitude-like in p', not oscillatory -- Levin's method is not needed for this dimension).
# + THE COST IS NOW MEASURED, AND IT IS A REAL OBSTACLE -- Section 14d's own "seconds to low minutes per
#   point" estimate was too optimistic, and the FIRST measurement (a single isolated (p,p') node) was itself
#   too optimistic once the full pipeline was timed end to end (see Section 16e of the derivation note). A
#   single `computeAmplitude(p';levinAmplitude=rescatterKernel)` call (one (p,p') node of T1's own sum, in
#   isolation) costs ~4.4 s against ~0.01 s for a plain T0 call. But the REAL cost of a full detected point
#   also sums over all (mj,mjPrime) and multiplies by every (p',theta',phi') node together with the plain T0
#   and continuum-orbital overhead those nodes do NOT share with each other -- measured end to end on 2x2x2
#   nodes, this averages to ~30 s per (mj,mjPrime,node) evaluation, not ~4.4 s. At the UNTUNED Settings()
#   defaults (2000 p'/Omega_p' nodes x 4 (mj,mjPrime) pairs for a spin-1/2 initial state) a single detected
#   point costs on the order of 66 HOURS, not the ~10 hours the single-node extrapolation had suggested.
# + MITIGATION (i) OF SECTION 16d -- A LOOSER OUTER `levinRtol`/`levinAtol` FOR THE FOLDED CALL ONLY -- HAS
#   BEEN TRIED, AND IS REAL BUT NOT SUFFICIENT. `Settings.levinRtol`/`levinAtol` (new fields, defaulting to
#   `Levin.integrate`'s own tight 1.0e-10/1.0e-13 so nothing changes unless set explicitly) are forwarded to
#   the folded `computeAmplitude(pPrime,...)` call only. Measured end to end on the SAME 2x2x2-node case at
#   `levinRtol=1.0e-4, levinAtol=1.0e-6`: a 3.3x speedup (955 s -> 289 s), with the resulting spectrum value
#   differing from the tight-tolerance one by a relative 8.5e-7 -- a real, essentially free win, but nowhere
#   near the >=400x this scheme needs: at the untuned defaults it brings 66 hours down to ~20 hours, not to
#   minutes. The reason the win is smaller than the 8x seen in an ISOLATED folded call (see Section 16e) is
#   that the outer tolerance only touches the Levin bisection depth; it does nothing for the continuum-orbital
#   and nonrelME construction cost that dominates once the full (mj,mjPrime) sum and node loop are included.
#   Mitigations (ii) (precompute/interpolate the kernel) and (iii) (question whether Levin's method is needed
#   for the outer integral at all once the kernel is folded in) remain untried and are the more promising
#   candidates -- see Section 16e of the derivation note and challenges-list item S49, still held open.


"""
`StrongField.rescatterKernel(tau::Float64, p::Float64, thetap::Float64, phip::Float64, pPrime::Float64,
                                        thetapPrime::Float64, phipPrime::Float64, beam::Pulse.AbstractBeam,
                                        envelope::Pulse.AbstractEnvelope, lambda::Int64, epsilon::Float64)`
    ... the rescatter-leg kernel H(tau;p,p',Omega_p,Omega_p') of Eq. (13.5), H = int_tau^t1 dtau'
        e^{i[S_V,p(tau') - S_V,p'(tau')]}, by `Levin.integrate` (the amplitude is the constant 1, since no
        further envelope/CG prefactor multiplies this leg -- see Section 13c). `tau` is the birth time, the
        LOWER limit of this integral and thus itself the free variable this function is evaluated at (once
        per outer-Levin collocation node inside `computeAmplitude`'s own tau integral, via `levinAmplitude`),
        not a fixed pulse-support endpoint. `Levin.integrate` returns 0.0+0.0im with no further work when
        `tau == t1` (the pulse's own upper support), the correct physical limit (no propagation time left to
        rescatter before the pulse ends). A value::ComplexF64 is returned.
"""
function rescatterKernel(tau::Float64, p::Float64, thetap::Float64, phip::Float64, pPrime::Float64,
                                        thetapPrime::Float64, phipPrime::Float64, beam::Pulse.AbstractBeam,
                                        envelope::Pulse.AbstractEnvelope, lambda::Int64, epsilon::Float64)
    (t0, t1) = pulseSupport(envelope, beam.omega)

    f(taup)      = 1.0 + 0.0im
    S(taup)      = volkovPhase(taup, p, thetap, phip, beam, envelope, lambda, epsilon) -
                   volkovPhase(taup, pPrime, thetapPrime, phipPrime, beam, envelope, lambda, epsilon)
    Sprime(taup) = volkovPhaseDerivative(taup, p, thetap, phip, beam, envelope, lambda, epsilon) -
                   volkovPhaseDerivative(taup, pPrime, thetapPrime, phipPrime, beam, envelope, lambda, epsilon)

    return( Levin.integrate(f, S, Sprime, tau, t1) )
end


"""
`StrongField.computeHighOrderAmplitude(p::Float64, thetap::Float64, phip::Float64, mj::AngularM64, mjPrime::AngularM64,
                                        l::Int64, j::AngularJ64, nonrelME::Function, overlap::Function,
                                        comp::StrongField.Computation)`
    ... the rescattering transition amplitude T_1(p,mj,mj') of Eq. (13.4), reusing `computeAmplitude` wholesale
        at p' for the birth factor folded against `rescatterKernel` -- see this file's own header comment for
        the exact prefactor (`-im/(2*pi)^3`, not the note's own displayed `(-i)^2`) and for why this reuse is
        exact rather than approximate. The (p',Omega_p') integral is an ORDINARY fixed-order Gauss-Legendre
        quadrature (`comp.settings.pPrimeMax`/`nPprime`/`nThetaPrime`/`nPhiPrime`), per Section 14c of the
        module-Levin.jl derivation note. `nonrelME`/`overlap` are the SAME closures
        `computeAboveThresholdIonizationSpectrum`/`computeHighOrderAboveThresholdIonizationSpectrum` build for
        T_0 -- see `computeAmplitude`'s own docstring for their signature. UNVERIFIED -- see this file's own
        header comment. A value::ComplexF64 is returned.

        `comp.settings.levinRtol`/`levinAtol` (challenges-list item S49's first mitigation candidate) are
        passed to the folded `computeAmplitude(pPrime,...)` call ONLY -- the plain T0 call in
        `computeHighOrderAboveThresholdIonizationSpectrum` keeps `Levin.integrate`'s own tight defaults, since
        it is not this call's bisection depth that is the problem. See this file's own header comment for the
        measured speedup and the accuracy this trades away.
"""
function computeHighOrderAmplitude(p::Float64, thetap::Float64, phip::Float64, mj::AngularM64, mjPrime::AngularM64,
                                        l::Int64, j::AngularJ64, nonrelME::Function, overlap::Function,
                                        comp::StrongField.Computation)
    set  = comp.settings;   beam = comp.beam;   env = comp.envelope

    pPrimeGrid = Radial.GridGL(Radial.GridGaussLegendreFinite(), 0.0, set.pPrimeMax,  set.nPprime)
    thetaPGrid = Radial.GridGL(Radial.GridGaussLegendreFinite(), 0.0, Float64(pi),    set.nThetaPrime)
    phiPGrid   = Radial.GridGL(Radial.GridGaussLegendreFinite(), 0.0, 2*Float64(pi),  set.nPhiPrime)

    wa = 0.0 * im
    for  ip = 1:set.nPprime
        pPrime = pPrimeGrid.t[ip];   wp = pPrimeGrid.wt[ip]
        for  it = 1:set.nThetaPrime
            thetapPrime = thetaPGrid.t[it];   wtheta = thetaPGrid.wt[it]
            for  iphi = 1:set.nPhiPrime
                phipPrime = phiPGrid.t[iphi];   wphi = phiPGrid.wt[iphi]

                cosGamma = cos(thetap)*cos(thetapPrime) + sin(thetap)*sin(thetapPrime)*cos(phip-phipPrime)
                q        = sqrt( max(p^2 + pPrime^2 - 2*p*pPrime*cosGamma, 0.0) )
                Vq       = Volkov.potentialMomentumSpace(set.potential, q)

                if  Vq != 0.0
                    kernel(taup) = rescatterKernel(taup, p, thetap, phip, pPrime, thetapPrime, phipPrime, beam, env,
                                                    set.lambda, set.epsilon)
                    birth = computeAmplitude(pPrime, thetapPrime, phipPrime, mj, mjPrime, l, j, nonrelME, overlap, comp;
                                              levinAmplitude=kernel, levinRtol=set.levinRtol, levinAtol=set.levinAtol)

                    wa += wp * wtheta * wphi * pPrime^2 * sin(thetapPrime) * Vq * birth
                end
            end
        end
    end

    return( -im/(2pi)^3 * wa )
end


"""
`StrongField.computeHighOrderAboveThresholdIonizationSpectrum(comp::StrongField.Computation)`
    ... computes the energy-differential ionization probability P(eps_p) = p/(2j+1) sum_mj sum_mjPrime
        |T_0(p,mj,mjPrime) + T_1(p,mj,mjPrime)|^2, the rescattering-augmented analogue of
        `computeAboveThresholdIonizationSpectrum`, at every (theta,phi) detector angle and energy in
        `comp.settings`. UNVERIFIED and UNMEASURED FOR COST -- see this file's own header comment; a single
        energy/angle point may take seconds to low minutes with a nonzero `comp.settings.potential` (Section
        14d). A Dict{Tuple{Float64,Float64}, Array{Float64,1}} is returned, the SAME shape as
        `computeAboveThresholdIonizationSpectrum`.
"""
function computeHighOrderAboveThresholdIonizationSpectrum(comp::StrongField.Computation)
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
                T0 = computeAmplitude(p, thetap, phip, mj, mjp, l, j, nonrelME, overlap, comp)
                T1 = computeHighOrderAmplitude(p, thetap, phip, mj, mjp, l, j, nonrelME, overlap, comp)
                wa = wa + abs2( T0 + T1 )
            end
            spectrum[ie] = p * wa / (Basics.twice(j)+1)
        end
        results[(thetap, phip)] = spectrum
    end

    set.printBefore  &&  println(">> StrongField.computeHighOrderAboveThresholdIonizationSpectrum(): ", length(results), " detector angle(s), ",
                                  length(set.energies), " energy point(s) each.")

    return( results )
end
