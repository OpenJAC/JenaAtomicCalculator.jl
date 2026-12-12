#
println("Iq) Apply & test the HighHarmonics module's HighHarmonicGenerationScheme: the tauLookback cost mitigation.")
#
# --- Branch a: THE SAME H-like-krypton 1s orbital, pulse and parameters as example-Ih.jl (Ip = 14 eV, 4-cycle
# sin^2, omega = 0.057 a.u., I = 1e13 W/cm^2), now exercising `Settings.tauLookback` -- the lookback-window
# mitigation for challenges-list item S48's cost pathology, added 12-Dec-2026 after a sizing discussion that
# found the per-point cost of `computeHighHarmonicGenerationDipoleVelocity` grows sharply as the output time
# t approaches the pulse's own end.
#
# WHAT IS DECIDABLE HERE, WITHOUT ANY LITERATURE NUMBER, AND HONESTLY IN BOTH DIRECTIONS:
# (A) AWAY FROM THE PULSE'S OWN END (t = 400, about 91% through this 4-cycle pulse): restricting the outer
#     tau-integral to a 2-optical-cycle lookback window reproduces the FULL, unrestricted-domain value to
#     better than 1%, at a real wall-clock speedup -- the dipole-velocity integrand's own magnitude grows by
#     close to six orders of magnitude as the birth time approaches the detection time (recently-born
#     trajectories dominate; the standard short-trajectory picture of HHG), so most of the outer domain was
#     always contributing almost nothing.
# (B) RIGHT AT THE PULSE'S OWN END (t = 437, about 99% through the same pulse) THIS MITIGATION DOES NOT WORK,
#     AND THIS BRANCH SAYS SO RATHER THAN HIDING IT: a 1-cycle and a 2-cycle lookback window DISAGREE with
#     EACH OTHER by close to a factor of 2 here (neither has converged to anything), so whatever drives the
#     dipole velocity in the pulse's final sliver is not simply "recently-born trajectories" the way it is
#     everywhere else measured in this module. `tauLookback` gives genuinely no help in this region -- exactly
#     the region `computeHarmonicSpectrum`'s own truncated-grid demonstration (example-Ik.jl) already avoids,
#     for a different but related reason (spectral leakage from an un-windowed truncation).
#
# WHAT THIS BRANCH DOES NOT DO: it does not attempt a full harmonic spectrum (that needs the literature-
# spectrum comparison item S48 was originally opened for, and the pulse-end region above remains genuinely
# unresolved for it); see example-Ik.jl and the module's own challenges-list entry for that larger question.
if  false
    # Last visit:  12-Dec-2026
    # Last successful:  unknown ... computed, not yet judged by a human (Rule 7). Actual run, 12-Dec-2026:
    #                                 (A) at t=400: full domain v=8.424626e-03 (elapsed 24.9s), tauLookback=2
    #                                 cycles v=8.410863e-03 (elapsed 5.4s), reldev 1.634e-03 -- a 4.6x
    #                                 speedup at <0.2% cost. (B) at t=437: tauLookback=1 cycle v=-1.328594e-04
    #                                 (elapsed 7.5s), tauLookback=2 cycles v=-7.937795e-05 (elapsed 64.2s),
    #                                 reldev 6.74e-01 -- neither has converged; see header.
    #
    Ip_eV  = 14.0
    Ip_au  = Ip_eV / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    Zeff   = sqrt(2*Ip_au)
    #
    grid   = Basics.recommendedGrid([Configuration("1s")], Nuclear.Model(Zeff, Nuclear.PointNucleus()); printout=false)
    wa     = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV (krypton), for the tauLookback mitigation",
                        grid=grid, nuclearModel=Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        configs=[Configuration("1s")],
                        asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mpIq   = perform(wa; output=true)[ResultKeys.Multiplet]
    orbIq  = mpIq.levels[1].basis.orbitals[Subshell("1s_1/2")]
    #
    omega  = 0.057
    iAu    = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 1.0e13)
    beamIq = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, 0.0)
    envIq  = Pulse.SinSquaredEnvelope(4)
    Tcycle = 2*pi/omega;   Tp = 2*pi*4/omega
    @printf("  Tp = %.3f a.u.,  Tcycle = %.3f a.u.\n", Tp, Tcycle)
    #
    println("\n  (A) AWAY from the pulse's own end, t=400 (~91% of Tp):")
    for  (label, lookback) in (("full domain",        Inf), ("tauLookback=2 cycles", 2*Tcycle))
        setA  = HighHarmonics.Settings(HighHarmonics.Settings(); times=[400.0], pMax=12.0,
                            radialTolerance=1.0e-4, tauTolerance=1.0e-3, tauLookback=lookback)
        compA = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                            grid, orbIq, beamIq, envIq, setA)
        t0 = time()
        vA  = HighHarmonics.perform(compA)
        @printf("      %-22s v(400)=% .6e   elapsed=%.1fs\n", label, vA[1], time()-t0)
    end
    #
    println("\n  (B) RIGHT AT the pulse's own end, t=437 (~99% of Tp) -- tauLookback does NOT converge here:")
    for  (label, lookback) in (("tauLookback=1 cycle", 1*Tcycle), ("tauLookback=2 cycles", 2*Tcycle))
        setB  = HighHarmonics.Settings(HighHarmonics.Settings(); times=[437.0], pMax=12.0,
                            radialTolerance=1.0e-4, tauTolerance=1.0e-3, tauLookback=lookback)
        compB = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                            grid, orbIq, beamIq, envIq, setB)
        t0 = time()
        vB  = HighHarmonics.perform(compB)
        @printf("      %-22s v(437)=% .6e   elapsed=%.1fs\n", label, vB[1], time()-t0)
    end
    println("\n  The two (B) values above do NOT agree -- this region is not fixed by tauLookback; see header.")
end
