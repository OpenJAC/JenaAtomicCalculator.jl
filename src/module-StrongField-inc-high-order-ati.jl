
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
#   minutes.
# + WHY MITIGATION (i) PLATEAUS -- CORRECTED 10-Dec-2026, SAME DAY, BY COUNTING RATHER THAN ARGUING. The
#   original diagnosis ("the kernel's own unmodelled oscillation forces deeper bisection") is WRONG:
#   `rescatterKernel(tau)` is smooth and reproducible when sampled directly, and a counted comparison shows a
#   plain (envelope-only) and a folded (envelope*rescatterKernel) outer `Levin.integrate` call need the EXACT
#   SAME number of evaluations (912, in the probed case) -- zero extra bisection depth. The entire isolated-call
#   slowdown (Section 16d) is the per-evaluation cost multiplier alone: ~1e-6s for a plain envelope evaluation
#   against ~1.4e-3s for a nested `rescatterKernel` solve. Mitigation (i) could only ever help by cutting
#   bisection depth that does not exist, which is exactly why it plateaus. See the derivation note's Section 16f.
# + MITIGATION (ii) -- PRECOMPUTE/INTERPOLATE THE KERNEL -- IS NOW WIRED IN, AND A REAL BUG WAS CAUGHT AND
#   FIXED BEFORE IT SHIPPED. The first prototype used a FIXED 50-node Chebyshev interpolant, measured accurate
#   (reldev 1.6e-5 to 1.0e-3) at the ONE (p,p') geometry it was tested on -- but a fixed node count is NOT safe
#   across the whole (p',Omega_p') quadrature range: at a different geometry, 50 nodes gave up to 7 % pointwise
#   error, which propagated into a factor 4-8x error in the resulting T_1 (a delicate partial cancellation, not
#   a rounding slip). Caught by comparing the prototype's T_1 against the exact (no-interpolation) value on the
#   SAME node BEFORE trusting the first speed measurement -- see the derivation note's Section 16g. FIX:
#   `buildKernelInterpolant` is now ADAPTIVE, mirroring `Levin.integrate`'s own convergence check exactly --
#   `Settings.nKernelNodes` is a STARTING count that doubles until the coarser interpolant's own prediction at
#   the finer sample agrees to 1e-6 relative / 1e-8 absolute, raising rather than silently returning an
#   unconverged interpolant beyond 800 nodes. Re-verified against the exact per-pair value on the SAME node
#   that broke the fixed-size version: reldev ~1e-9, matching to near machine precision.
# + MEASURED END TO END, CORRECTLY, 10-Dec-2026 SAME DAY: on the SAME 2x2x2-node case as Section 16e
#   (`tight spectrum value: 2.632586e-07` reproduces Section 16e's own pre-mitigation value to the last printed
#   digit -- a second independent confirmation the fix is right), mitigation (ii) alone gives a REAL 47.5x
#   speedup (29.9s/evaluation -> 0.63s/evaluation), bringing the untuned-defaults estimate from ~66 hours down
#   to ~1.4 hours per point. Layering mitigation (i) on top barely helps further (1.06x) -- the remaining cost
#   is now the adaptive interpolant's own build (dominated by whichever (p',Omega_p') nodes need several
#   doublings to converge), which `levinRtol`/`levinAtol` does not touch. This is a real, verified, substantial
#   improvement -- NOT the >=400x this scheme ultimately needs, and NOT the ~450-1000x a naive (and, it turned
#   out, bugged) extrapolation had suggested before this measurement. Mitigation (iii) (question whether
#   Levin's method is needed for the outer integral at all once the kernel is folded in) and further tuning of
#   the (p',Omega_p') NODE COUNTS themselves (untried: Vtilde and the birth factor may both tolerate far fewer
#   than the untuned `nPprime=20,nThetaPrime=10,nPhiPrime=10` defaults) remain the live candidates. See the
#   derivation note's Sections 16e-16g and challenges-list item S49, still held open.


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
`StrongField.barycentricChebyshev(tau::Float64, nodes::Array{Float64,1}, w::Array{Float64,1}, vals::Array{ComplexF64,1})`
    ... the barycentric Lagrange evaluation (Berrut & Trefethen) of a function known only at `nodes`
        (Chebyshev-Gauss-Lobatto, with barycentric weights `w` and sampled values `vals`), numerically stable
        at the node counts `buildKernelInterpolant` uses and exact AT the nodes themselves. A value::ComplexF64
        is returned.
"""
function barycentricChebyshev(tau::Float64, nodes::Array{Float64,1}, w::Array{Float64,1}, vals::Array{ComplexF64,1})
    for  i in eachindex(nodes)
        abs(tau - nodes[i]) < 1.0e-12   &&   return( vals[i] )
    end

    num = 0.0 + 0.0im;   den = 0.0 + 0.0im
    for  i in eachindex(nodes)
        c    = w[i] / (tau - nodes[i])
        num += c * vals[i]
        den += c
    end

    return( num/den )
end


"""
`StrongField.sampleKernelChebyshev(nNodes::Int64, t0::Float64, t1::Float64, p::Float64, thetap::Float64,
                                        phip::Float64, pPrime::Float64, thetapPrime::Float64, phipPrime::Float64,
                                        beam::Pulse.AbstractBeam, envelope::Pulse.AbstractEnvelope, lambda::Int64,
                                        epsilon::Float64)`
    ... samples `rescatterKernel(tau)` at `nNodes` Chebyshev-Gauss-Lobatto nodes over `[t0,t1]` (the SAME node
        family `Levin.chebyshevDifferentiationMatrix` already uses) and returns the `(nodes, w, vals)` triple
        `barycentricChebyshev` needs -- `w` the barycentric weights, `vals` the sampled `rescatterKernel`
        values. Pulled out of `buildKernelInterpolant` so that function can call it twice, at `nBase` and
        `2*nBase`, without duplicating the sampling logic.
"""
function sampleKernelChebyshev(nNodes::Int64, t0::Float64, t1::Float64, p::Float64, thetap::Float64, phip::Float64,
                                        pPrime::Float64, thetapPrime::Float64, phipPrime::Float64,
                                        beam::Pulse.AbstractBeam, envelope::Pulse.AbstractEnvelope, lambda::Int64,
                                        epsilon::Float64)
    nn    = nNodes - 1
    x     = [cos(pi*k/nn)                                     for k = 0:nn]
    nodes = (t1-t0)/2 .* x .+ (t0+t1)/2
    w     = [(k == 0 || k == nn) ? 0.5*(-1.0)^k : (-1.0)^k    for k = 0:nn]
    vals  = ComplexF64[ rescatterKernel(tau, p, thetap, phip, pPrime, thetapPrime, phipPrime, beam, envelope,
                                         lambda, epsilon)   for tau in nodes ]

    return( nodes, w, vals )
end


"""
`StrongField.buildKernelInterpolant(p::Float64, thetap::Float64, phip::Float64, pPrime::Float64,
                                        thetapPrime::Float64, phipPrime::Float64, beam::Pulse.AbstractBeam,
                                        envelope::Pulse.AbstractEnvelope, lambda::Int64, epsilon::Float64,
                                        nBase::Int64; rtol::Float64=1.0e-6, atol::Float64=1.0e-8, maxNodes::Int64=800)`
    ... challenges-list item S49's second mitigation candidate: `rescatterKernel(tau)` is smooth and
        reproducible in tau (measured directly, module-Levin.jl derivation note Section 16f -- no hidden
        oscillation, no solver-visible noise), so it can be replaced by a cheap interpolant rather than
        re-solved fresh at every one of the outer Levin collocation probes that need it.

        A FIXED node count is NOT safe across the whole (p',Omega_p') quadrature range -- measured directly,
        10-Dec-2026: 50 nodes gave an out-of-sample error of 1.4e-8 at one (p,p') geometry and up to 7 % at
        another, and that 7 % pointwise error propagated into a factor 4-8x error in the resulting T_1 (a
        delicate partial cancellation, not a rounding slip -- see Section 16g of the derivation note). So this
        function is ADAPTIVE, exactly mirroring `Levin.integrate`'s own convergence check: it samples at
        `nBase` nodes, then at `2*nBase`, and accepts the finer sample once the coarser interpolant's own
        PREDICTION at the finer sample's nodes agrees with the freshly-sampled values to `atol + rtol*scale`;
        otherwise it doubles again, up to `maxNodes`, RAISING an `ErrorException` naming the (p',Omega_p') node
        rather than silently returning an unconverged interpolant (the same discipline `Levin.integrate`'s own
        `maxDepth` uses). Returns a `tau::Float64 -> ComplexF64` closure suitable as `computeAmplitude`'s own
        `levinAmplitude` keyword.

        Built ONCE per (p,p',Omega_p') node in `computeHighOrderAmplitude` and reused across F1p, F1m, F2 and
        every (mj,mjPrime) pair that shares that node -- `rescatterKernel` depends on neither `sign`/`epsi`
        (F1p/F1m/F2's own distinguishing arguments) nor `mj`/`mjPrime`, so the SAME interpolant is exact for
        all of them, not an approximation specific to one caller.
"""
function buildKernelInterpolant(p::Float64, thetap::Float64, phip::Float64, pPrime::Float64,
                                        thetapPrime::Float64, phipPrime::Float64, beam::Pulse.AbstractBeam,
                                        envelope::Pulse.AbstractEnvelope, lambda::Int64, epsilon::Float64,
                                        nBase::Int64; rtol::Float64=1.0e-6, atol::Float64=1.0e-8, maxNodes::Int64=800)
    (t0, t1) = pulseSupport(envelope, beam.omega)

    nodesA, wA, valsA = sampleKernelChebyshev(nBase, t0, t1, p, thetap, phip, pPrime, thetapPrime, phipPrime,
                                               beam, envelope, lambda, epsilon)
    n = nBase
    while true
        n2 = 2*n
        n2 > maxNodes   &&
            error("StrongField.buildKernelInterpolant(): the kernel interpolant did not converge within " *
                  "maxNodes=$(maxNodes) at (p'=$pPrime, theta_p'=$thetapPrime, phi_p'=$phipPrime) -- raise " *
                  "maxNodes or check this node for a genuine non-smooth feature rather than silently returning " *
                  "an unconverged interpolant.")

        nodesB, wB, valsB = sampleKernelChebyshev(n2, t0, t1, p, thetap, phip, pPrime, thetapPrime, phipPrime,
                                                   beam, envelope, lambda, epsilon)
        scale  = maximum(abs.(valsB))
        maxerr = maximum( abs(barycentricChebyshev(nodesB[i], nodesA, wA, valsA) - valsB[i])   for i in eachindex(nodesB) )

        if  maxerr < atol + rtol*scale
            nodesA, wA, valsA = nodesB, wB, valsB
            break
        end
        nodesA, wA, valsA = nodesB, wB, valsB;   n = n2
    end

    return( tau::Float64 -> barycentricChebyshev(tau, nodesA, wA, valsA) )
end


"""
`StrongField.computeHighOrderAmplitude(p::Float64, thetap::Float64, phip::Float64,
                                        mjPairs::Array{Tuple{AngularM64,AngularM64},1},
                                        l::Int64, j::AngularJ64, nonrelME::Function, overlap::Function,
                                        comp::StrongField.Computation)`
    ... the rescattering transition amplitude T_1(p,mj,mj') of Eq. (13.4) for EVERY (mj,mjPrime) pair in
        `mjPairs` at once, reusing `computeAmplitude` wholesale at p' for the birth factor folded against
        `rescatterKernel` -- see this file's own header comment for the exact prefactor (`-im/(2*pi)^3`, not
        the note's own displayed `(-i)^2`) and for why this reuse is exact rather than approximate. The
        (p',Omega_p') integral is an ORDINARY fixed-order Gauss-Legendre quadrature
        (`comp.settings.pPrimeMax`/`nPprime`/`nThetaPrime`/`nPhiPrime`), per Section 14c of the module-Levin.jl
        derivation note. `nonrelME`/`overlap` are the SAME closures
        `computeAboveThresholdIonizationSpectrum`/`computeHighOrderAboveThresholdIonizationSpectrum` build for
        T_0 -- see `computeAmplitude`'s own docstring for their signature.

        TAKES ALL (mj,mjPrime) PAIRS TOGETHER, RATHER THAN ONE AT A TIME, so that `buildKernelInterpolant` is
        built ONCE per (p',Omega_p') node and reused across every pair (challenges-list item S49's second
        mitigation candidate; see this file's own header comment for the measurement). An
        `Array{ComplexF64,1}` is returned, parallel to `mjPairs`.

        `comp.settings.levinRtol`/`levinAtol` (S49's first mitigation candidate) are passed to the folded
        `computeAmplitude(pPrime,...)` call ONLY -- the plain T0 call in
        `computeHighOrderAboveThresholdIonizationSpectrum` keeps `Levin.integrate`'s own tight defaults.
        `comp.settings.nKernelNodes` sets how many real `rescatterKernel` evaluations build each node's
        interpolant.
"""
function computeHighOrderAmplitude(p::Float64, thetap::Float64, phip::Float64,
                                        mjPairs::Array{Tuple{AngularM64,AngularM64},1},
                                        l::Int64, j::AngularJ64, nonrelME::Function, overlap::Function,
                                        comp::StrongField.Computation)
    set  = comp.settings;   beam = comp.beam;   env = comp.envelope

    pPrimeGrid = Radial.GridGL(Radial.GridGaussLegendreFinite(), 0.0, set.pPrimeMax,  set.nPprime)
    thetaPGrid = Radial.GridGL(Radial.GridGaussLegendreFinite(), 0.0, Float64(pi),    set.nThetaPrime)
    phiPGrid   = Radial.GridGL(Radial.GridGaussLegendreFinite(), 0.0, 2*Float64(pi),  set.nPhiPrime)

    wa = zeros(ComplexF64, length(mjPairs))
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
                    interpolant = buildKernelInterpolant(p, thetap, phip, pPrime, thetapPrime, phipPrime, beam, env,
                                                          set.lambda, set.epsilon, set.nKernelNodes)
                    weight      = wp * wtheta * wphi * pPrime^2 * sin(thetapPrime) * Vq

                    for  (idx, (mj,mjPrime)) in enumerate(mjPairs)
                        birth = computeAmplitude(pPrime, thetapPrime, phipPrime, mj, mjPrime, l, j, nonrelME, overlap, comp;
                                                  levinAmplitude=interpolant, levinRtol=set.levinRtol, levinAtol=set.levinAtol)
                        wa[idx] += weight * birth
                    end
                end
            end
        end
    end

    return( -im/(2pi)^3 .* wa )
end


"""
`StrongField.computeHighOrderAboveThresholdIonizationSpectrum(comp::StrongField.Computation)`
    ... computes the energy-differential ionization probability P(eps_p) = p/(2j+1) sum_mj sum_mjPrime
        |T_0(p,mj,mjPrime) + T_1(p,mj,mjPrime)|^2, the rescattering-augmented analogue of
        `computeAboveThresholdIonizationSpectrum`, at every (theta,phi) detector angle and energy in
        `comp.settings`. UNVERIFIED on a real physical case -- see this file's own header comment. The
        (mj,mjPrime) pairs are built once, outside the energy/angle loops, and passed to
        `computeHighOrderAmplitude` TOGETHER so its own (p',Omega_p') node loop runs once per point rather
        than once per pair. A Dict{Tuple{Float64,Float64}, Array{Float64,1}} is returned, the SAME shape as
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

    mjPairs = Tuple{AngularM64,AngularM64}[ (AngularM64(mj2//2), AngularM64(mjp2//2))
                                             for mj2 = -Basics.twice(j):2:Basics.twice(j)  for mjp2 in (1, -1) ]

    results = Dict{Tuple{Float64,Float64}, Array{Float64,1}}()
    for  thetap in set.thetas,  phip in set.phis
        spectrum = zeros(length(set.energies))
        for  (ie, eps) in enumerate(set.energies)
            p   = sqrt(2*eps)
            T1s = computeHighOrderAmplitude(p, thetap, phip, mjPairs, l, j, nonrelME, overlap, comp)

            wa = 0.0
            for  (idx, (mj,mjp)) in enumerate(mjPairs)
                T0 = computeAmplitude(p, thetap, phip, mj, mjp, l, j, nonrelME, overlap, comp)
                wa = wa + abs2( T0 + T1s[idx] )
            end
            spectrum[ie] = p * wa / (Basics.twice(j)+1)
        end
        results[(thetap, phip)] = spectrum
    end

    set.printBefore  &&  println(">> StrongField.computeHighOrderAboveThresholdIonizationSpectrum(): ", length(results), " detector angle(s), ",
                                  length(set.energies), " energy point(s) each.")

    return( results )
end
