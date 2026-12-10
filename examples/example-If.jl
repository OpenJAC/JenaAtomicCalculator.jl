#
println("If) Apply & test the StrongField module's AboveThresholdIonizationScheme: the OPEN near-threshold question.")
#
# --- Branch a: THE ~0.5*omega NEAR-THRESHOLD MODULATION, an OPEN QUESTION recorded as a lab record rather than
# left implicit. Same hydrogen-like-krypton, circular sin^2 pulse case as example-Ie.jl branch (a) -- see that
# branch for the physical setup and for the CLEAN 1*omega comb this modulation gives way to above eps_p/omega ~ 3.
#
# WHAT IS ESTABLISHED, per module-StrongField-inc-above-threshold-ionization.jl's own header comment (re-read it
# before extending this branch):
#   + NOT an lpMax truncation artifact (lpMax=3/6/9 give bitwise-identical spectra for this l=0 initial state).
#   + NOT a quadrature-accuracy artifact (volkovPhase matches the Appendix-B closed form to 1e-16; the default
#     QuadGK call on the F1 integrand matches a tight/piecewise cross-check to 1e-15).
#   + Isolating |F1[+omega]| ALONE (no amplitude assembly) shows the SAME ~0.5*omega periodicity across the
#     WHOLE tested range, not just near threshold -- so it is intrinsic to the pulse-shape integral's own
#     p-dependence, plausibly the Bessel-sideband structure of its Jacobi-Anger expansion.
#   + Varying the pulse CEP (0, pi/2, pi, 3pi/2 -- not re-run in this branch, to keep it fast; see the commit
#     record / module docstring for the numbers) leaves the modulation's PEAK POSITIONS unchanged; only the
#     overall magnitude scales. A position SHIFT with CEP is the published few-cycle-ATI literature's signature
#     for genuine intracycle/half-cycle interference (e.g. Wickenhauser, Tong & Lin, PRA 71, 023024 (2005)) --
#     its ABSENCE here argues AGAINST that specific mechanism.
#
# WHAT IS NOT YET ESTABLISHED: WHY the modulation period comes out at ~0.5*omega specifically. The working
# hypothesis is that the clean comb away from threshold emerges from coherent interference between F1[+omega],
# F1[-omega] and F2 that increasingly reinforces every OTHER 0.5*omega feature as eps_p grows, while nearer
# threshold that cancellation is less complete -- NOT proven, re-derive the Jacobi-Anger/Bessel-sideband
# structure of StrongField.pulseShapeIntegral1 explicitly before trusting this beyond a hypothesis.
if  false
    # Last visit:  08-Dec-2026
    # Last successful:  10-Dec-2026   ## the modulation's size/spacing is real, not a bug (see header comment
    #                                 above for the still-open WHY). Representative run, 08-Dec-2026: local
    #                                 maxima at eps_p/omega = 0.51, 1.02, 1.53, 2.04, spacing 0.51 +- 0.01
    #                                 throughout, magnitude 1e-7 to 1e-8 (seven to eight orders below the
    #                                 (buggy, pre-fix) smooth-hump result this same
    #                                 calculation gave before 08-Dec-2026 -- expected, not alarming: the corrected
    #                                 integrand oscillates at a large, fixed frequency (eps_p - eps_i -+ omega,
    #                                 eps_i ~ -9*omega here) and strongly self-cancels except near true
    #                                 resonances, where the (buggy) earlier version had no such suppression).
    #
    Ip_eV  = 14.0
    Ip_au  = Ip_eV / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    Zeff   = sqrt(2*Ip_au)
    #
    grid   = Basics.recommendedGrid([Configuration("1s")], Nuclear.Model(Zeff, Nuclear.PointNucleus()); printout=false)
    wa     = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV (krypton), for the near-threshold SFA question",
                        grid=grid, nuclearModel=Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        configs=[Configuration("1s")],
                        asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mpIf   = perform(wa; output=true)[ResultKeys.Multiplet]
    orbIf  = mpIf.levels[1].basis.orbitals[Subshell("1s_1/2")]
    #
    omega  = 0.057
    iAu    = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 5.0e13)
    beamIf = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, Float64(pi))
    envIf  = Pulse.SinSquaredEnvelope(2)
    #
    energiesIf = [ k*0.17*omega  for k = 1:13 ]     # eps_p/omega ~ 0.17 .. 2.21, the near-threshold window
    setIf  = StrongField.Settings(StrongField.Settings(); lambda=1, epsilon=1.0,
                        thetas=[pi/2], phis=[0.0], energies=energiesIf, lpMax=1)
    compIf = StrongField.Computation(StrongField.AboveThresholdIonizationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIf, beamIf, envIf, setIf)
    #
    println("\n  energy-differential ionization probability, the near-threshold window eps_p/omega ~ 0.2 .. 2.2:")
    specIf = StrongField.perform(compIf)
    valsIf = specIf[(pi/2, 0.0)]
    for  (ie, eps) in enumerate(energiesIf)
        @printf("      eps_p/omega = %6.3f    P = %.6e\n", eps/omega, valsIf[ie])
    end
    #
    println("\n  local maxima and their spacing (expect ~0.5, NOT ~1.0 -- the open question itself):")
    peaksIf = Float64[]
    for  ie = 2:length(valsIf)-1
        if  valsIf[ie] > valsIf[ie-1]  &&  valsIf[ie] > valsIf[ie+1]
            push!(peaksIf, energiesIf[ie]/omega)
            @printf("      peak at eps_p/omega = %.3f\n", energiesIf[ie]/omega)
        end
    end
    if  length(peaksIf) >= 2
        spacingsIf = [ peaksIf[i+1] - peaksIf[i]  for i = 1:length(peaksIf)-1 ]
        @printf("\n      spacings: %s\n", join([@sprintf("%.3f", s) for s in spacingsIf], ", "))
    end
end
