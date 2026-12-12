#
println("Io) Apply & test the StrongField module's QuantumFluctuationAtiScheme: a classical-fluctuation-ensemble ATI sanity check.")
#
# --- Branch a: THE SAME H-like-krypton 1s orbital as example-Ie.jl (Ip = 14 eV), now driving the
# QuantumFluctuationAtiScheme built 12-Dec-2026 -- a classical-fluctuation-ensemble APPROXIMATION to ATI
# driven by non-classical (squeezed) light, built after a sizing discussion on the full quantum-optical SFA
# (Rivera-Dean, Stammer, Figueira de Morisson Faria & Lewenstein, Phys. Rev. A (2025), arXiv:2508.01621),
# which stays explicitly out of scope -- see this module's own `-inc-quantum-fluctuation-ati.jl` header
# comment for why.
#
# WHAT IS BUILT, AND WHAT IT IS NOT: this scheme draws the beam's own `A0`/`cep` from the WIGNER quasi-
# probability distribution of a Gaussian (coherent or squeezed) state of light, and Monte-Carlo-averages the
# EXISTING, completely unmodified `AboveThresholdIonizationScheme` amplitude over the ensemble -- it is NOT
# the full quantum-optical SFA (no Fock-state sum, no field back-action, no detection-time-dependent saddle
# points), and it structurally CANNOT produce field purity, Wigner negativity or field-electron entanglement,
# since every sample here is an ordinary classical trajectory.
#
# WHAT IS DECIDABLE HERE, WITHOUT ANY LITERATURE NUMBER:
# (A) at squeezingR=0.0, vacuumNoiseLevel=0.0 (the degenerate, zero-noise point), the ensemble mean must
#     reduce EXACTLY to the plain deterministic ATI spectrum already trusted from example-Ie.jl -- a
#     regression check against code this scheme reuses unmodified;
# (B) raising vacuumNoiseLevel must raise the ensemble SPREAD -- but NOT necessarily linearly: the ATI
#     spectrum is itself a comb/oscillatory function of the field amplitude (example-Ie.jl's own subject), so
#     a few-percent amplitude jitter couples into it nonlinearly. This branch reports that honestly rather
#     than forcing a clean linear-scaling narrative;
# (C) the SAMPLER's own anisotropy, independent of the (nonlinear) ATI physics above: an unsqueezed state's
#     noise disk is isotropic in the two field quadratures, while a squeezed one (r=1 here) is not, by the
#     exact factor exp(4*r) this module's own suite check (viii) verifies at large N.
if  false
    # Last visit:  12-Dec-2026
    # Last successful:  unknown ... computed, not yet judged by a human (Rule 7). Actual run, 12-Dec-2026:
    #                                 (A) max reldev to deterministic = 4.489e-16 (zero-noise regression exact);
    #                                 (B) std(noise=0.05)/std(noise=0.01) per energy = 17.42, 4.13, 8.86, 4.72,
    #                                 5.74 -- every ratio > 1 (higher noise -> larger spread) but NOT the naive
    #                                 linear 5x, confirming the nonlinear-coupling point above; (C) sampler
    #                                 anisotropy var(A0)/var(cep) = 0.9968 at r=0 (expect ~1, isotropic) and
    #                                 54.4210 at r=1 (expect exp(4)=54.5982).
    #
    using Random
    #
    Ip_eV   = 14.0
    Ip_au   = Ip_eV / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    Zeff    = sqrt(2*Ip_au)
    #
    grid    = Basics.recommendedGrid([Configuration("1s")], Nuclear.Model(Zeff, Nuclear.PointNucleus()); printout=false)
    wa      = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV (krypton), for the quantum-fluctuation ATI sanity check",
                        grid=grid, nuclearModel=Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        configs=[Configuration("1s")],
                        asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mpIo    = perform(wa; output=true)[ResultKeys.Multiplet]
    orbIo   = mpIo.levels[1].basis.orbitals[Subshell("1s_1/2")]
    #
    omega   = 0.057
    iAu     = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 5.0e13)
    beamIo  = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, Float64(pi))
    envIo   = Pulse.SinSquaredEnvelope(2)
    #
    energiesIo = [ k*0.17*omega  for k = 18:22 ]     # 5 points, eps_p/omega ~ 3.06 .. 3.74, deliberately cheap
    setDetIo   = StrongField.Settings(StrongField.Settings(); lambda=1, epsilon=1.0, thetas=[pi/2], phis=[0.0],
                        energies=energiesIo, lpMax=1)
    compDetIo  = StrongField.Computation(StrongField.AboveThresholdIonizationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIo, beamIo, envIo, setDetIo)
    specDetIo  = StrongField.perform(compDetIo)[(pi/2, 0.0)]
    println("\n  deterministic reference spectrum: ", specDetIo)
    #
    println("\n  (A) zero-noise regression: the ensemble mean must reduce EXACTLY to the deterministic spectrum.")
    setZeroIo  = StrongField.Settings(setDetIo; squeezingR=0.0, vacuumNoiseLevel=0.0, nSamples=20, seed=1)
    compZeroIo = StrongField.Computation(StrongField.QuantumFluctuationAtiScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIo, beamIo, envIo, setZeroIo)
    resZeroIo  = StrongField.perform(compZeroIo)
    meanZeroIo = resZeroIo.spectra[(pi/2, 0.0)].mean
    @printf("      max reldev to deterministic: %.3e\n", maximum(abs.(meanZeroIo .- specDetIo) ./ specDetIo))
    #
    println("\n  (B) a non-classical noise ensemble reshapes the spectrum -- spread grows with the noise level, not necessarily linearly:")
    setLowIo  = StrongField.Settings(setDetIo; squeezingR=0.0, vacuumNoiseLevel=0.01, nSamples=60, seed=7)
    compLowIo = StrongField.Computation(StrongField.QuantumFluctuationAtiScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIo, beamIo, envIo, setLowIo)
    resLowIo  = StrongField.perform(compLowIo)
    #
    setHighIo  = StrongField.Settings(setDetIo; squeezingR=0.0, vacuumNoiseLevel=0.05, nSamples=60, seed=7)
    compHighIo = StrongField.Computation(StrongField.QuantumFluctuationAtiScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIo, beamIo, envIo, setHighIo)
    resHighIo  = StrongField.perform(compHighIo)
    #
    stdLowIo  = resLowIo.spectra[(pi/2, 0.0)].std
    stdHighIo = resHighIo.spectra[(pi/2, 0.0)].std
    for  (ie, eps) in enumerate(energiesIo)
        @printf("      eps_p/omega=%.3f   std(noise=0.01)=%.3e   std(noise=0.05)=%.3e   ratio=%.2f\n",
                eps/omega, stdLowIo[ie], stdHighIo[ie], stdHighIo[ie]/stdLowIo[ie])
    end
    println("      every ratio above should exceed 1 (higher noise -> larger spread); it need NOT be the naive")
    println("      linear 5x, since the ATI spectrum is itself a comb/oscillatory function of A0 (example-Ie.jl).")
    #
    println("\n  (C) the SAMPLER's own anisotropy, independent of the (nonlinear) physics above -- 200,000 draws:")
    rngIo = Random.MersenneTwister(99)
    nIo = 200_000
    samplesIsoIo = [ StrongField.squeezedQuadratureSample(rngIo, 0.0, 0.0, 0.03)  for _ = 1:nIo ]
    varA0iso  = sum(s[1]^2  for s in samplesIsoIo) / nIo
    varCepiso = sum(s[2]^2  for s in samplesIsoIo) / nIo
    @printf("      squeezingR=0.0 (unsqueezed): var(A0)/var(cep) = %.4f  (expect ~1.0, isotropic)\n", varA0iso/varCepiso)
    #
    rngIo2 = Random.MersenneTwister(99)
    samplesSqIo = [ StrongField.squeezedQuadratureSample(rngIo2, 1.0, 0.0, 0.03)  for _ = 1:nIo ]
    varA0sq  = sum(s[1]^2  for s in samplesSqIo) / nIo
    varCepsq = sum(s[2]^2  for s in samplesSqIo) / nIo
    @printf("      squeezingR=1.0, angle=0.0:    var(A0)/var(cep) = %.4f  (expect exp(4)=%.4f)\n", varA0sq/varCepsq, exp(4.0))
end
