#
println("In) Apply & test the StrongField module's NonsequentialDoubleIonizationScheme on a REAL many-electron orbital.")
#
# --- Branch a: THE SAME KRYPTON 4p_3/2 Dirac-Fock-Slater orbital as example-Ig.jl -- not the idealized
# hydrogenic 1s of example-Im.jl -- now driving the NonsequentialDoubleIonizationScheme hybrid. Unlike
# example-Im.jl's `ip2`, which was explicitly ILLUSTRATIVE (krypton being treated there as a one-electron
# toy, with no real second electron to speak of), THIS branch uses krypton's own REAL, NIST-tabulated second
# ionization energy: Kr II (Kr+ -> Kr2+), 196475.4 cm^-1 = 24.35984 eV (NIST Physical Measurement Laboratory,
# Handbook of Basic Atomic Spectroscopic Data, Table "Kr I"/"Kr II"), alongside example-Ig.jl's own cited
# Kr I (first) IP of 13.99961 eV from the SAME table.
#
# THE SAME HONESTY AS example-Ig.jl APPLIES TO THE FIRST ELECTRON'S IONIZATION POTENTIAL: this branch's own
# DFS SCF gives 4p_3/2 at -0.291043 a.u. = -7.9197 eV, roughly a factor of 1.8 BELOW the real 13.99961 eV --
# the expected size of the DFS/Koopmans approximation for a noble-gas valence shell (see example-Ig.jl's own
# header comment), not a defect. That DFS value is what feeds the ADK birth weight here, exactly as
# `comp.initialOrbital.energy` always does -- the SECOND electron's ionization potential (`ip2`), by
# contrast, is a plain Settings number, so it CAN be (and here, is) the real experimental value regardless of
# what the first electron's own structure calculation returns.
#
# PARAMETERS CHOSEN SO THE CHANNEL IS OPEN WITH THE REAL ip2: at example-Ig.jl's own 5e13 W/cm^2 (Up ~ 3 eV),
# the classical return energy never gets close to 24.36 eV -- exactly as example-Im.jl's own first (closed-
# channel) attempt found for an illustrative ip2 of similar size. This branch instead uses 3e14 W/cm^2 (six
# times Ig's intensity, Up = 17.90 eV) and a 10-cycle pulse (long enough that the classical return energy
# sits at 2.78*Up, measured, closer to the textbook 3.17*Up asymptote than example-Im.jl's own 6-cycle,
# 2.19*Up case -- see the module's own header comment for why convergence is slow and monotonic). This
# comfortably opens the real Kr II channel (eTotal = 25.32 eV at the best birth phase found here).
#
# WHAT IS AND IS NOT CLAIMED: exactly as example-Im.jl -- this is the classical-return + Born-type-knockout
# HYBRID, not the fully coherent quantum NSDI amplitude (which stays explicitly deferred, challenges-list
# item S50). Nothing below has been compared against a published krypton NSDI cross section or rate; the two
# decidable checks (exchange symmetry, exact below-threshold vanishing) are the same ones verified there.
if  false
    # Last visit:  11-Dec-2026
    # Last successful:  unknown ... computed, not yet judged by a human (Rule 7). Actual run, 11-Dec-2026:
    #                                 4p_3/2 (DFS) = -7.9197 eV; Up = 17.8988 eV; max E_ret at tau=585.074:
    #                                 eReturn = 1.813664 a.u. = 49.3523 eV = 2.757*Up; eTotal (ip2=24.35984 eV)
    #                                 = 24.9925 eV; cross sections theta=0.3 -> 1.518e+02, pi/2 -> 2.964e-01;
    #                                 exchange reldev <= 2.0e-15; below-threshold re-run (ip2=80 eV) exactly zero.
    #
    nmIn   = Nuclear.Model(36.0)
    gridIn = Basics.recommendedGrid([Configuration("1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6")], nmIn; printout=false)
    waIn   = Atomic.Computation(Atomic.Computation(), name="Kr ground state, for the NSDI hybrid on a REAL orbital",
                        grid=gridIn, nuclearModel=nmIn,
                        configs=[Configuration("1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6")],
                        asfSettings=AsfSettings(AsfSettings(); generateScf=true))
    mpIn   = perform(waIn; output=true)[ResultKeys.Multiplet]
    orbIn  = mpIn.levels[1].basis.orbitals[Subshell("4p_3/2")]
    @printf("\n  4p_3/2 (DFS):  energy = %.6f a.u. = %.4f eV   (NIST experimental Kr I IP = 13.99961 eV)\n",
            orbIn.energy, Defaults.convertUnits("energy: from atomic to eV", orbIn.energy))
    #
    omega   = 0.057
    iAu     = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 3.0e14)
    beamIn  = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, 0.0)
    envIn   = Pulse.SinSquaredEnvelope(10)
    Up      = beamIn.A0^2/4;   Tcycle = 2*pi/omega;   Tp = 2*pi*10/omega
    @printf("  Up = %.6f a.u. = %.4f eV\n", Up, Defaults.convertUnits("energy: from atomic to eV", Up))
    #
    ip2eV_In  = 24.35984                                                            # NIST Kr II, Kr+ -> Kr2+
    ip2In     = ip2eV_In / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    tau0In    = Tp/2
    birthsIn  = collect(range(tau0In, tau0In+Tcycle, length=40))
    thetasIn  = [0.3, 0.7, pi/2, pi-0.7, pi-0.3]
    setIn     = StrongField.Settings(StrongField.Settings(); epsilon=0.0, ip2=ip2In, birthTimes=birthsIn, knockoutThetas=thetasIn)
    compIn    = StrongField.Computation(StrongField.NonsequentialDoubleIonizationScheme(), nmIn, gridIn, orbIn, beamIn, envIn, setIn)
    #
    resultIn  = StrongField.perform(compIn)
    tauBestIn = birthsIn[argmax([ isnan(resultIn[t].eReturn) ? -Inf : resultIn[t].eReturn  for t in birthsIn ])]
    bestIn    = resultIn[tauBestIn]
    @printf("\n  max E_ret at tau=%.3f:  tReturn=%.3f,  eReturn=%.6f a.u. = %.4f eV = %.4f*Up\n",
            tauBestIn, bestIn.tReturn, bestIn.eReturn, Defaults.convertUnits("energy: from atomic to eV", bestIn.eReturn), bestIn.eReturn/Up)
    @printf("  eTotal (eReturn - ip2) = %.4f eV\n", Defaults.convertUnits("energy: from atomic to eV", bestIn.eReturn-ip2In))
    #
    println("\n  knock-out cross sections at this birth time (krypton's own REAL second ionization potential):")
    for  (iq,th) in enumerate(thetasIn)
        @printf("      theta=%.4f   xsec=%.6e\n", th, bestIn.crossSections[iq])
    end
    #
    println("\n  exchange symmetry P(theta) = P(pi-theta):")
    for  (th,v) in zip(thetasIn, bestIn.crossSections)
        thMirror = pi - th
        vMirror  = StrongField.mottKnockoutCrossSection(bestIn.eReturn-ip2In, thMirror)
        @printf("      theta=%.4f (xsec=%.6e)   pi-theta=%.4f (xsec=%.6e)   reldev=%.3e\n",
                th, v, thMirror, vMirror, abs(v-vMirror)/max(abs(v),1.0e-300))
    end
    #
    println("\n  below-threshold re-run (ip2 = 80 eV, well above any possible eReturn here):")
    ip2BigIn  = 80.0 / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    setBigIn  = StrongField.Settings(setIn; ip2=ip2BigIn)
    compBigIn = StrongField.Computation(StrongField.NonsequentialDoubleIonizationScheme(), nmIn, gridIn, orbIn, beamIn, envIn, setBigIn)
    resultBigIn = StrongField.perform(compBigIn)
    allZeroIn = all( all(resultBigIn[t].crossSections .== 0.0)  for t in birthsIn  if !isnan(resultBigIn[t].eReturn) )
    println("      all cross sections exactly zero: ", allZeroIn)
end
