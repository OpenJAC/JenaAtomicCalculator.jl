#
println("Ii) Apply & test the HighHarmonics module's HighHarmonicGenerationScheme: a second intensity.")
#
# --- Branch a: THE SAME hydrogen-like-krypton test case as example-Ih.jl, at a HIGHER intensity (I = 3e13
# W/cm^2 against 1e13) -- otherwise identical pulse (omega = 0.057 a.u., 4-cycle sin^2) and the same
# half-cycle-antisymmetry sanity check. Read example-Ih.jl's own header comment first; this branch exists to
# show the SAME check at a different Up, not to attempt a second, independent spectral comparison.
#
# WHAT WAS FOUND, HONESTLY: the half-cycle residuals come out NEARLY IDENTICAL to example-Ih.jl's (0.043,
# 0.028, 0.100, 0.166 here against 0.043, 0.029, 0.101, 0.168 there) even though Up has tripled. That is the
# expected behaviour, not a coincidence to chase: the residual measures how much the PULSE ENVELOPE changes
# across one cycle (Sec. "VERIFICATION STATUS" of the module docstring), which depends on the number of
# cycles and the envelope SHAPE, not on the field amplitude -- the intensity cancels out of the ratio
# |v(t+T/2)+v(t)|/|v(t)| to leading order. A dependence on intensity here would have been the surprising
# result, not its absence.
if  false
    # Last visit:  25-Dec-2026
    # Last reproduced:  25-Dec-2026 (6 of 6 numbers of this branch on the claim line, to the digits quoted)
    # Last successful:  10-Dec-2026   ## A0 = 0.512940 a.u., Up = 0.065777 a.u.; half-cycle residuals 0.043,
    #                                 0.028, 0.100, 0.166 at t = 185.2, 198.4, 211.6, 224.9 a.u. -- matching
    #                                 example-Ih.jl's residuals at Up = 0.021926 a.u. to within 2%, as the
    #                                 header comment above explains.
    #
    Ip_eV  = 14.0
    Ip_au  = Ip_eV / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    Zeff   = sqrt(2*Ip_au)
    #
    grid   = Basics.recommendedGrid([Configuration("1s")], Nuclear.Model(Zeff, Nuclear.PointNucleus()); printout=false)
    wa     = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV (krypton), for HighHarmonics",
                        grid=grid, nuclearModel=Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        configs=[Configuration("1s")],
                        asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mpIi   = perform(wa; output=true)[ResultKeys.Multiplet]
    orbIi  = mpIi.levels[1].basis.orbitals[Subshell("1s_1/2")]
    #
    omega  = 0.057
    iAu    = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 3.0e13)
    beamIi = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, 0.0)
    envIi  = Pulse.SinSquaredEnvelope(4)
    Up     = beamIi.A0^2/4
    @printf("\n  A0 = %.6f a.u.,  Up = %.6f a.u.,  Ip+3.17Up = %.6f a.u. = %.3f omega  (context only -- NOT verified, see example-Ih.jl)\n",
            beamIi.A0, Up, -orbIi.energy+3.17*Up, (-orbIi.energy+3.17*Up)/omega)
    #
    Tcycle = 2*pi/omega
    Tp     = 2*pi*4/omega
    fracsIi= [0.42, 0.45, 0.48, 0.51]
    ts1Ii  = [f*Tp  for f in fracsIi]
    tsIi   = vcat(ts1Ii, ts1Ii .+ Tcycle/2)
    #
    setIi  = HighHarmonics.Settings(HighHarmonics.Settings(); times=tsIi, pMax=12.0, radialTolerance=1.0e-4, tauTolerance=1.0e-3)
    compIi = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIi, beamIi, envIi, setIi)
    #
    println("\n  dipole velocity v(t) at 4 base times and their half-cycle partners t+T/2:")
    vIi    = HighHarmonics.perform(compIi)
    for  (k,t) in enumerate(tsIi)
        @printf("      t = %8.3f a.u.   v = % .6e\n", t, vIi[k])
    end
    #
    println("\n  half-cycle antisymmetry residual |v(t+T/2)+v(t)| / |v(t)|  (expect ~example-Ih.jl's own numbers):")
    for  k = 1:4
        v1, v2 = vIi[k], vIi[k+4]
        @printf("      t=%8.3f:  residual = %.3f\n", ts1Ii[k], abs(v1+v2)/abs(v1))
    end
end
