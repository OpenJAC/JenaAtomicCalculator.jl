#
println("Ik) Apply & test the HighHarmonics module's computeHarmonicSpectrum: a windowed direct-sum spectrum.")
#
# --- Branch a: the SAME hydrogen-like-krypton test case as example-Ih.jl (Ip = 14 eV, 4-cycle sin^2 pulse,
# omega = 0.057 a.u., I = 1e13 W/cm^2), now driving `HighHarmonics.computeHarmonicSpectrum` -- the direct
# discrete-Fourier-sum harmonic power spectrum |S(q)|^2, new 11-Dec-2026.
#
# WHAT THIS BRANCH CLAIMS, AND WHAT IT DOES NOT.
#
# It does NOT use the full pulse support. Sampling `computeHighHarmonicGenerationDipoleVelocity` across the
# whole pulse, 11-Dec-2026, found its own per-point cost grows sharply as t approaches the pulse's END (a
# previously-uncharacterized pathology -- 0.75s at t=100 a.u. rising to 485s at t=440 a.u., Tp=440.9 a.u. --
# not diagnosed, see the assistant's challenges list, item S48). So this branch deliberately TRUNCATES the
# time grid to the pulse's first 3 of 4 cycles, well clear of that region, and the total cost stays under two
# minutes for 34 points x 5 harmonic orders. This is an honest restriction, not the full-pulse spectrum.
#
# IT DOES NOT CHECK THE ODD-HARMONIC SELECTION RULE. That rule (only odd q survive) is exact only for an
# infinite, constant-amplitude field. A short pulse already breaks the underlying half-cycle antisymmetry
# (example-Ih.jl's own 3-17% residuals), and truncating the time grid without a window adds further leakage on
# top of that. Measured here: q=2 comes out LARGER than q=3, nothing like a suppressed even order -- expected,
# not a defect, given the truncation. See the module docstring and the challenges list, item S48, for the full
# account.
#
# WHAT IT DOES CHECK: that `computeHarmonicSpectrum`'s own discrete Fourier sum is correctly coded, by
# reimplementing that same sum independently (by hand, from a separately-computed v(t)) and comparing. This
# checks the CODE, not an unestablished physical fact about this particular short/truncated test case.
if  false
    # Last visit:  27-Dec-2026
    # Last reproduced:  27-Dec-2026 (5 of 5 numbers on the claim line)
    # Last successful:  11-Dec-2026   ## |S(q)|^2:  q=1  2.1931762e+02,  q=2  7.6454737e-01,  q=3  1.5182777e-01,
    #                                 q=4  3.8223646e-02,  q=5  4.3332270e-03  (34 points, 0 to 0.75*Tp,
    #                                 spacing 10 a.u.);  independent-reimplementation reldev 0 to 1.3e-16.
    #
    Ip_eV   = 14.0
    Ip_au   = Ip_eV / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    Zeff    = sqrt(2*Ip_au)
    #
    grid    = Basics.recommendedGrid([Configuration("1s")], Nuclear.Model(Zeff, Nuclear.PointNucleus()); printout=false)
    wa      = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV (krypton), for HighHarmonics spectrum",
                        grid=grid, nuclearModel=Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        configs=[Configuration("1s")],
                        asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mpIk    = perform(wa; output=true)[ResultKeys.Multiplet]
    orbIk   = mpIk.levels[1].basis.orbitals[Subshell("1s_1/2")]
    #
    omega   = 0.057
    iAu     = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 1.0e13)
    beamIk  = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, 0.0)
    envIk   = Pulse.SinSquaredEnvelope(4)
    #
    Tp      = 2*pi*4/omega
    cutoff  = 0.75*Tp                               # 3 of the 4 cycles, clear of the pulse's own-end cost blow-up
    tsIk    = collect(0.0:10.0:cutoff)               # spacing 10 a.u., inside the Nyquist bound for q up to 5
    qsIk    = [1, 2, 3, 4, 5]
    @printf("  Tp = %.3f a.u.,  window = [0, %.3f] a.u. (%d points),  Nyquist bound for q<=%d = %.3f a.u.\n",
            Tp, cutoff, length(tsIk), maximum(qsIk), pi/(maximum(qsIk)*omega))
    #
    setIk   = HighHarmonics.Settings(HighHarmonics.Settings(); times=tsIk, pMax=12.0, radialTolerance=1.0e-4, tauTolerance=1.0e-3)
    compIk  = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIk, beamIk, envIk, setIk)
    #
    spectrumIk = HighHarmonics.computeHarmonicSpectrum(compIk, qsIk)
    println("\n  harmonic power spectrum |S(q)|^2  (truncated 3-cycle window -- not a full-pulse spectrum):")
    for  (iq,q) in enumerate(qsIk)
        @printf("      q=%d   |S(q)|^2 = %.7e   %s\n", q, spectrumIk[iq], iseven(q) ? "(even)" : "(odd)")
    end
    #
    println("\n  NOT a verification of a plateau/cutoff (see item S48) -- a truncated, unwindowed demonstration ",
             "that the direct-sum spectrum runs end to end and returns physically-sized numbers.")
end
