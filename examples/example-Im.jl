#
println("Im) Apply & test the StrongField module's NonsequentialDoubleIonizationScheme: a classical-return+knockout sanity check.")
#
# --- Branch a: THE SAME H-like-krypton 1s orbital as example-Ie.jl (Ip1 = 14 eV), now driving the
# NonsequentialDoubleIonizationScheme hybrid built 11-Dec-2026: a classical return trajectory for the first
# electron, an ADK-exponential birth weight, and a Mott (Born+exchange) knock-out cross section acting on a
# SEPARATELY SPECIFIED second electron (`ip2`, here an ILLUSTRATIVE 3 eV, NOT krypton's real second
# ionization potential -- krypton is a one-electron H-like TOY in every other example in this file, so there
# is no real second electron here to compute a genuine value for; this branch demonstrates the MACHINERY).
#
# THIS IS A HYBRID, NOT THE FULLY COHERENT QUANTUM NSDI AMPLITUDE -- see this module's own header comment
# (`module-StrongField-inc-nonsequential-double-ionization.jl`) and
# `internal/maintainance/b26.07-strongfield-highharmonics-capability-survey-claude.txt` for why that fully
# coherent treatment stays explicitly deferred (no formula for it exists anywhere in this module's own source
# theory). NOTHING BELOW HAS BEEN COMPARED AGAINST A PUBLISHED NSDI NUMBER.
#
# WHAT IS DECIDABLE HERE, WITHOUT ANY LITERATURE NUMBER:
# (A) the classical return energy's MAXIMUM, scanned over one cycle of birth phase in the pulse's flattest
#     (mid-pulse) region, must approach the textbook 3.17*Up cutoff as the pulse lengthens -- this branch
#     uses a 6-cycle pulse and recovers 2.19*Up, the SAME short-pulse envelope-curvature pattern already
#     measured and accepted elsewhere in this module (cf. example-Ih.jl's own short-pulse residuals), not a
#     defect;
# (B) the Mott knock-out cross section is EXACTLY symmetric under theta -> pi-theta (identical outgoing
#     electrons) and EXACTLY zero whenever the return energy does not exceed `ip2` -- the kinematic "NSDI
#     knee" threshold, closed exactly rather than approximated.
#
# A FIRST, DELIBERATE INTENSITY CHOICE: at example-Ie.jl's own 5e13 W/cm^2, the classical return energy
# (order 0.1 a.u. ~ 3-7 eV) never exceeds a physically realistic second ionization potential (tens of eV), so
# the NSDI channel is kinematically CLOSED everywhere -- itself a correct, decidable result (see branch (b)),
# not a bug. This branch instead uses 2e14 W/cm^2 so the illustrative 3 eV `ip2` leaves the channel open,
# to actually exercise the knock-out step.
if  false
    # Last visit:  27-Dec-2026
    # Last reproduced:  27-Dec-2026 (5 of 5 numbers on the claim line, to the digits quoted)
    # Last successful:  11-Dec-2026   ## max E_ret = 2.1949 Up (textbook 3.17); Mott exchange reldev <= 2.1e-15
    #                                 at 5 angle pairs; cross sections at tau=364.611: theta=0.3 -> 1.765e+02,
    #                                 theta=0.7 -> 6.313e+00, theta=pi/2 -> 3.442e-01 (forward-peaked, as the
    #                                 Rutherford term requires); below-threshold re-run (ip2=10 a.u.) gives
    #                                 exactly zero everywhere.
    #
    Ip_eV   = 14.0
    Ip_au   = Ip_eV / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    Zeff    = sqrt(2*Ip_au)
    #
    grid    = Basics.recommendedGrid([Configuration("1s")], Nuclear.Model(Zeff, Nuclear.PointNucleus()); printout=false)
    wa      = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV (krypton), for the NSDI hybrid sanity check",
                        grid=grid, nuclearModel=Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        configs=[Configuration("1s")],
                        asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mpIm    = perform(wa; output=true)[ResultKeys.Multiplet]
    orbIm   = mpIm.levels[1].basis.orbitals[Subshell("1s_1/2")]
    #
    omega   = 0.057
    iAu     = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 2.0e14)
    beamIm  = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, 0.0)
    envIm   = Pulse.SinSquaredEnvelope(6)
    Up      = beamIm.A0^2/4;   Tcycle = 2*pi/omega;   Tp = 2*pi*6/omega
    @printf("  Up = %.6f a.u. = %.3f eV\n", Up, Defaults.convertUnits("energy: from atomic to eV", Up))
    #
    ip2Im     = 3.0 / Defaults.convertUnits("energy: from atomic to eV", 1.0)       # ILLUSTRATIVE, not krypton's real value
    tau0Im    = Tp/2
    birthsIm  = collect(range(tau0Im, tau0Im+Tcycle, length=40))
    thetasIm  = [0.3, 0.7, pi/2, pi-0.7, pi-0.3]
    setIm     = StrongField.Settings(StrongField.Settings(); epsilon=0.0, ip2=ip2Im, birthTimes=birthsIm, knockoutThetas=thetasIm)
    compIm    = StrongField.Computation(StrongField.NonsequentialDoubleIonizationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIm, beamIm, envIm, setIm)
    #
    resultIm  = StrongField.perform(compIm)
    tauBest   = birthsIm[argmax([ isnan(resultIm[t].eReturn) ? -Inf : resultIm[t].eReturn  for t in birthsIm ])]
    bestIm    = resultIm[tauBest]
    @printf("\n  (A) max E_ret at tau=%.3f:  tReturn=%.3f,  eReturn=%.6f a.u. = %.4f Up  (textbook 3.17)\n",
            tauBest, bestIm.tReturn, bestIm.eReturn, bestIm.eReturn/Up)
    @printf("      eTotal (eReturn - ip2) = %.6f a.u.\n", bestIm.eReturn - ip2Im)
    #
    println("\n  knock-out cross sections at this birth time:")
    for  (iq,th) in enumerate(thetasIm)
        @printf("      theta=%.4f   xsec=%.6e\n", th, bestIm.crossSections[iq])
    end
    #
    println("\n  (B) exchange symmetry P(theta) = P(pi-theta), via the same function:")
    for  (th,v) in zip(thetasIm, bestIm.crossSections)
        thMirror = pi - th
        vMirror  = StrongField.mottKnockoutCrossSection(bestIm.eReturn-ip2Im, thMirror)
        @printf("      theta=%.4f (xsec=%.6e)   pi-theta=%.4f (xsec=%.6e)   reldev=%.3e\n",
                th, v, thMirror, vMirror, abs(v-vMirror)/max(abs(v),1.0e-300))
    end
    #
    println("\n  (B) below-threshold re-run (ip2 = 10 a.u., well above any possible eReturn here):")
    setBigIm  = StrongField.Settings(setIm; ip2=10.0)
    compBigIm = StrongField.Computation(StrongField.NonsequentialDoubleIonizationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIm, beamIm, envIm, setBigIm)
    resultBigIm = StrongField.perform(compBigIm)
    allZeroIm = all( all(resultBigIm[t].crossSections .== 0.0)  for t in birthsIm  if !isnan(resultBigIm[t].eReturn) )
    println("      all cross sections exactly zero: ", allZeroIm)
end
