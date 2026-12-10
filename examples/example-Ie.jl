#
println("Ie) Apply & test the StrongField module's AboveThresholdIonizationScheme: the ATI comb away from threshold.")
#
# --- Branch a: THE DOMINANT ATI COMB, reproducing the structural character of Fig. 2 of Boening & Fritzsche,
# Phys. Rev. A 102, 053108 (2020) -- hydrogen-like krypton (Ip = 14 eV), a circularly polarized sin^2 pulse of
# np = 2 cycles, omega = 0.057 a.u., Imax = 5e13 W/cm^2, the SAME parameters the paper's own figure uses.
#
# WHAT THIS BRANCH CLAIMS, AND WHY IT IS DECIDABLE WITHOUT A LITERATURE NUMBER: above-threshold-ionization peaks
# are spaced by exactly one photon energy omega -- a consequence of energy conservation (N photons absorbed,
# N+1 differs by one omega) that holds for ANY correctly-implemented SFA amplitude, independent of normalization,
# gauge or angular detail. This branch computes the energy-differential ionization probability at several points
# spanning eps_p/omega ~ 3 to 8.
#
# READ THE SPACING LIST HONESTLY, NOT AS "ALL ~1.0". The naive local-maximum test below finds EVERY point that is
# larger than both its neighbours, and the near-threshold ~0.5*omega modulation (example-If.jl) does not vanish
# out here -- it SHRINKS relative to a now-dominant 1*omega envelope, so a run typically reports a MIX: the
# dominant peaks (order 1e-7, near eps_p/omega = 3.06, 3.91-4.08, 4.93-5.10, 5.95-6.12, 6.97, 7.99 in a
# representative run) spaced by ~1.0, interleaved with smaller secondary bumps (order 1e-8, roughly halfway
# between) that are the residual 0.5*omega structure still showing through. Picking out only the dominant peaks
# by MAGNITUDE (not by the bare "greater than both neighbours" test) is what actually shows the 1*omega spacing
# cleanly -- do not read a report with a 0.51 entry in it as a failure of this branch; it is the sub-structure.
#
# A REAL BUG LIVED HERE UNTIL 08-Dec-2026: the pulse-shape integrals F1/F2 used the detector energy eps_p where
# the bound orbital's own energy eps_i belongs (see module-StrongField-inc-above-threshold-ionization.jl's own
# header comment for the full story). Before the fix, THIS SAME CALCULATION gave one smooth hump with no comb
# of any kind -- so the dominant peaks appearing at all here is a meaningful, not a decorative, check.
#
# WHAT IS NOT YET ESTABLISHED: the ABSOLUTE peak positions have not been checked against the published figure,
# only the spacing; and WHY the 0.5*omega sub-structure has the period it does is not derived -- see branch (a)
# in example-If.jl, which is the lab record for that open question. lpMax = 1 is exact here, not a truncation:
# for an l=0 (1s) initial state the rank-1 momentum operator's own triangle rule forbids every lp except 1.
if  true
    # Last visit:  10-Dec-2026
    # Last successful:  10-Dec-2026   ## dominant peaks (order 1e-7) at eps_p/omega = 3.06, 3.91-4.08, 4.93-5.10,
    #                                 5.95-6.12, 6.97, 7.99 -- spaced by ~1.0 photon energy, limited by the
    #                                 0.17*omega grid; same positions and magnitudes as the 08-Dec-2026 run,
    #                                 reproduced after the same-day volkovPhase closed-form and Levin-swap commits.
    #                                 The bare "greater than both neighbours" test ALSO reports smaller (order
    #                                 1e-8) secondary peaks near 3.57, 4.76, 5.78, 6.46, 7.48 -- the residual
    #                                 0.5*omega sub-structure of example-If.jl, NOT a defect of this branch; see
    #                                 this file's own header comment for why both scales are expected here.
    #
    Ip_eV  = 14.0
    Ip_au  = Ip_eV / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    Zeff   = sqrt(2*Ip_au)
    #
    grid   = Basics.recommendedGrid([Configuration("1s")], Nuclear.Model(Zeff, Nuclear.PointNucleus()); printout=false)
    # a POINT nucleus: JAC's default (Fermi) nuclear model cannot represent Z ~ 1.01 (Rule: its fixed skin
    # thickness gives a minimum representable rms radius above hydrogen's own physical charge radius), and a
    # point charge is in any case what the paper's own hydrogenic approximation means.
    wa     = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV (krypton), for the SFA ATI comb",
                        grid=grid, nuclearModel=Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        configs=[Configuration("1s")],
                        asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mpIe   = perform(wa; output=true)[ResultKeys.Multiplet]
    orbIe  = mpIe.levels[1].basis.orbitals[Subshell("1s_1/2")]
    @printf("\n  Zeff = %.6f,  computed 1s energy = %.8f a.u.  (target -Ip = %.8f a.u.)\n", Zeff, orbIe.energy, -Ip_au)
    #
    omega  = 0.057
    iAu    = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 5.0e13)
    beamIe = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, Float64(pi))
    envIe  = Pulse.SinSquaredEnvelope(2)
    @printf("  A0 = %.6f a.u.,  Up = %.6f a.u. = %.4f eV\n", beamIe.A0, beamIe.A0^2/4,
            Defaults.convertUnits("energy: from atomic to eV", beamIe.A0^2/4))
    #
    energiesIe = [ k*0.17*omega  for k = 18:47 ]     # eps_p/omega ~ 3.0 .. 8.0
    setIe  = StrongField.Settings(StrongField.Settings(); lambda=1, epsilon=1.0,
                        thetas=[pi/2], phis=[0.0], energies=energiesIe, lpMax=1)
    compIe = StrongField.Computation(StrongField.AboveThresholdIonizationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIe, beamIe, envIe, setIe)
    #
    println("\n  energy-differential ionization probability, eps_p/omega ~ 3 .. 8:")
    specIe = StrongField.perform(compIe)
    valsIe = specIe[(pi/2, 0.0)]
    for  (ie, eps) in enumerate(energiesIe)
        @printf("      eps_p/omega = %6.3f    P = %.6e\n", eps/omega, valsIe[ie])
    end
    #
    println("\n  local maxima (a peak = larger than BOTH neighbours) and their spacing:")
    peaksIe = Float64[]
    for  ie = 2:length(valsIe)-1
        if  valsIe[ie] > valsIe[ie-1]  &&  valsIe[ie] > valsIe[ie+1]
            push!(peaksIe, energiesIe[ie]/omega)
            @printf("      peak at eps_p/omega = %.3f\n", energiesIe[ie]/omega)
        end
    end
    if  length(peaksIe) >= 2
        spacingsIe = [ peaksIe[i+1] - peaksIe[i]  for i = 1:length(peaksIe)-1 ]
        @printf("\n      spacings (should be ~1.0, the photon energy in these units): %s\n",
                join([@sprintf("%.3f", s) for s in spacingsIe], ", "))
    else
        println("      fewer than two peaks resolved at this grid spacing -- refine the energy grid.")
    end
end
