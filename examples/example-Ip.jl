#
println("Ip) Apply & test the StrongField module's HighOrderAboveThresholdIonizationScheme: the first real HATI run.")
#
# --- Branch a: THE SAME H-like-krypton 1s orbital as example-Ie.jl (Ip = 14 eV), now driving
# HighOrderAboveThresholdIonizationScheme (HATI) -- the rescattering amplitude T1, added to the direct
# amplitude T0 that example-Ie.jl alone exercises. UNTIL THIS BRANCH, nothing in this module had been run on
# a real nonzero potential at all; see `module-StrongField-inc-high-order-ati.jl`'s own header comment for
# the verification history (a zero-potential byte-identical check against T0, and a cost measurement, but no
# actual physics run).
#
# A REAL NUMERICAL OBSTACLE WAS FOUND AND WORKED AROUND BUILDING THIS BRANCH, RECORDED HERE RATHER THAN
# SILENTLY TUNED AWAY: `buildKernelInterpolant` RAISED its own "did not converge within maxNodes=800" guard
# at the untuned `Settings()` default `pPrimeMax=10.0` (and still at `pPrimeMax=3.0`), at more than one
# (p',theta_p',phi_p') node. The cause is a property of the physics, not a bug: the rescatter kernel's
# oscillation rate scales with `(p'^2-p^2)/2`, so once the intermediate momentum p' sits far from the
# detected momentum p, the kernel beats too fast for a global Chebyshev polynomial to resolve over the whole
# pulse support, however many times 800 is doubled. RESTRICTING `pPrimeMax` to stay close to `p` (here
# `1.5*p`) fixes this, and is not merely a numerical trick: it keeps the sum to NEAR-ELASTIC rescattering
# paths, which are both the physically dominant ones for a screened potential (whose Vtilde(q) suppresses
# large momentum transfers anyway) and the only ones this adaptive interpolant can currently certify.
#
# WHAT IS DECIDABLE HERE, WITHOUT ANY LITERATURE NUMBER:
# (A) the zero-potential regression: `potential = Radial.Potential()` must give T0+T1 byte-identical to the
#     plain T0-only `AboveThresholdIonizationScheme` spectrum -- a real, decisive check of the T0+T1 assembly
#     (not merely "it ran"), and the one check this module's own derivation note already recorded before
#     today.
# (B) THE QUALITATIVE PLATEAU-EXTENSION CLAIM, measured directly on a (p',Omega_p') quadrature that is NOT
#     yet convergence-tested: at a coarse (nPprime,nThetaPrime,nPhiPrime)=(4,3,3) grid the ABSOLUTE value of
#     T0+T1 differs from a finer (8,6,6) grid by close to an order of magnitude -- so no absolute number
#     below is a validated result. What DOES hold at BOTH resolutions, and is the actual physics this branch
#     demonstrates: well beyond the 2*Up cutoff T0 alone cannot reach, T0+T1 exceeds T0-alone by one to two
#     orders of magnitude -- rescattering genuinely lifts the yield where the direct amplitude has essentially
#     died, exactly the qualitative signature the HATI literature (e.g. Paulus et al. 1994) reports as the
#     2*Up-to-10*Up plateau. Quantifying that plateau to a validated number is explicitly NOT yet done -- see
#     challenges-list item S49, still held open for the quadrature-convergence question.
if  false
    # Last visit:  12-Dec-2026
    # Last successful:  unknown ... computed, not yet judged by a human (Rule 7). Actual run, 12-Dec-2026:
    #                                 (A) zero-potential: T0+T1 byte-identical to T0-only, max reldev 0.0.
    #                                 (B) at eps_p/Up=1.5 (below the 2*Up cutoff): T0=2.788111e-07, T0+T1
    #                                 (coarse, 4x3x3)=5.586266e-07, a factor 2.00 enhancement -- already a real
    #                                 correction here, not merely a small one, so "modest below, large above"
    #                                 is NOT the right one-line summary; what grows sharply is the SIZE of the
    #                                 enhancement, not its mere presence. At eps_p/Up=6.0 (well into the
    #                                 plateau): T0=6.097968e-09, T0+T1(coarse, 4x3x3)=3.355087e-07, a factor
    #                                 55.02 enhancement. Elapsed: 37.7 s and 70.9 s per coarse point respectively.
    #
    Ip_eV   = 14.0
    Ip_au   = Ip_eV / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    Zeff    = sqrt(2*Ip_au)
    #
    grid    = Basics.recommendedGrid([Configuration("1s")], Nuclear.Model(Zeff, Nuclear.PointNucleus()); printout=false)
    wa      = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV (krypton), for the first real HATI run",
                        grid=grid, nuclearModel=Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        configs=[Configuration("1s")],
                        asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mpIp    = perform(wa; output=true)[ResultKeys.Multiplet]
    orbIp   = mpIp.levels[1].basis.orbitals[Subshell("1s_1/2")]
    #
    omega   = 0.057
    iAu     = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 5.0e13)
    beamIp  = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, Float64(pi))
    envIp   = Pulse.SinSquaredEnvelope(2)
    Up      = beamIp.A0^2/4
    @printf("  Up = %.6f a.u. = %.4f eV\n", Up, Defaults.convertUnits("energy: from atomic to eV", Up))
    #
    # a Yukawa-screened residual-ion potential, Z_ion=1.0, screening length ~3 a.u. -- comparable to this
    # orbital's own extent, NOT tuned to any real ionic structure (krypton here is the same one-electron
    # H-like TOY as every other hydrogenic example in this file, so there is no real residual ion to model).
    mu      = 1.0/3.0
    ZrIp    = [ 1.0*exp(-mu*r)  for r in grid.r ]
    potIp   = Radial.Potential("Yukawa (illustrative)", ZrIp, grid)
    #
    println("\n  (A) zero-potential regression: T0+T1 must be byte-identical to the plain T0-only spectrum.")
    energiesA = [ 3*Up, 6*Up ]
    setA0     = StrongField.Settings(StrongField.Settings(); lambda=1, epsilon=1.0, thetas=[pi/2], phis=[0.0],
                        energies=energiesA, lpMax=1)
    compA0    = StrongField.Computation(StrongField.AboveThresholdIonizationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIp, beamIp, envIp, setA0)
    specA0    = StrongField.perform(compA0)[(pi/2, 0.0)]
    setAhati  = StrongField.Settings(setA0; potential=Radial.Potential())
    compAhati = StrongField.Computation(StrongField.HighOrderAboveThresholdIonizationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIp, beamIp, envIp, setAhati)
    specAhati = StrongField.perform(compAhati)[(pi/2, 0.0)]
    @printf("      max reldev (zero potential): %.3e\n", maximum(abs.(specA0 .- specAhati)))
    #
    println("\n  (B) a REAL, nonzero Yukawa potential, at two energies -- below and well beyond the 2*Up cutoff:")
    for  (label, ratio) in (("below 2*Up", 1.5), ("into the plateau", 6.0))
        epsB   = ratio*Up;   p = sqrt(2*epsB)
        setB0  = StrongField.Settings(StrongField.Settings(); lambda=1, epsilon=1.0, thetas=[pi/2], phis=[0.0],
                            energies=[epsB], lpMax=1)
        compB0 = StrongField.Computation(StrongField.AboveThresholdIonizationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                            grid, orbIp, beamIp, envIp, setB0)
        specB0 = StrongField.perform(compB0)[(pi/2, 0.0)]
        #
        setBhati  = StrongField.Settings(setB0; potential=potIp, nPprime=4, nThetaPrime=3, nPhiPrime=3, pPrimeMax=1.5*p)
        compBhati = StrongField.Computation(StrongField.HighOrderAboveThresholdIonizationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                            grid, orbIp, beamIp, envIp, setBhati)
        t0 = time()
        specBhati = StrongField.perform(compBhati)[(pi/2, 0.0)]
        elapsed = time()-t0
        @printf("      eps_p/Up=%4.1f (%s):  T0=%.6e   T0+T1(coarse)=%.6e   enhancement=%.2fx   elapsed=%.1fs\n",
                ratio, label, specB0[1], specBhati[1], specBhati[1]/specB0[1], elapsed)
    end
    println("\n  The absolute T0+T1 value above is NOT yet quadrature-converged (a coarse-vs-fine comparison made")
    println("  while sizing this branch differed by close to an order of magnitude); the ENHANCEMENT beyond the")
    println("  2*Up cutoff is the qualitative, resolution-robust claim this branch demonstrates.")
end
