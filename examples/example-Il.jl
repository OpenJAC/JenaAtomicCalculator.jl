#
println("Il) Apply & test the StrongField module's AboveThresholdIonizationScheme: an angle-resolved ATI distribution.")
#
# --- Branch a: THE SAME H-like-krypton, circularly-polarized 2-cycle pulse as example-Ie.jl (Ip = 14 eV,
# omega = 0.057 a.u., Imax = 5e13 W/cm^2, cep = pi, lambda = +1, epsilon = 1.0), now resolved over DETECTOR
# ANGLE (theta, phi) at the single dominant ATI-comb energy eps_p/omega = 4.08 (k = 24 of example-Ie.jl's own
# grid, inside its dated "3.91-4.08" dominant-peak window) rather than over energy at one fixed angle. The
# underlying `StrongField.computeAboveThresholdIonizationSpectrum` already returns a `Dict` keyed by every
# (theta,phi) pair requested -- nobody had simply driven it with more than one angle before.
#
# THREE THINGS ARE DECIDABLE HERE WITHOUT ANY LITERATURE NUMBER, because they follow from the SYMMETRY of the
# dipole-approximation Hamiltonian itself, not from the detailed SFA dynamics:
#
# (A) REFLECTION ABOUT THE EQUATORIAL PLANE, P(theta) = P(pi-theta), EXACT. The vector potential A(t) has NO
#     z-component (z = the propagation axis, by the dipole approximation itself), so the full Hamiltonian --
#     field, spherically symmetric ionic potential, and the l=0 (1s) initial orbital alike -- is invariant
#     under the spatial reflection z -> -z, which sends theta -> pi-theta and leaves phi unchanged. The
#     emission probability must therefore be exactly symmetric under that reflection, to all orders.
#
# (B) SUPPRESSION ON-AXIS (theta = 0, pi), NOT EXACTLY ZERO. A plane wave travelling exactly along z reduces
#     to pure m=0 partial waves, but the circular-polarization dipole operator (epsilon=1) carries only
#     q=+-1 spherical components, no q=0 -- so a NAIVE single-m picture forbids on-axis emission outright.
#     What is measured is a strong (~200x) but NOT exact suppression relative to the equatorial value; the
#     residual is not isolated here (spin-sum leakage, a higher multipole, or plain quadrature noise are all
#     candidates) and this branch reports the suppression honestly rather than claiming an exact zero it does
#     not observe.
#
# (C) MIRROR SYMMETRY IN PHI ABOUT THE CEP-DEFINED REFERENCE AXIS, P(phi) = P(-phi), OBSERVED. Confirmed here
#     to 6 significant figures, this is a useful CODE-consistency check (phi and 2pi-phi are computed by
#     entirely independent quadratures, so an asymmetric bug would very likely break it) but its first-
#     principles origin was NOT re-derived for this branch -- do not quote it as an established selection rule
#     elsewhere without doing so.
#
# WHAT IS NOT CLEAN: the full theta and phi dependence is NEITHER a simple sin^2(theta) law (a naive single
# active m=+-1 picture) NOR isotropic in phi. Both are genuine, physically expected richness, not a defect:
# the pulse-shape integrals F1/F2 that this module's amplitude is built from carry their own Bessel/ponderomotive-
# sideband dependence on theta through a(p) = A0*p*sin(thetap)/(sqrt(2)*omega) -- already flagged as the
# module's own open "~0.5*omega near-threshold modulation" question (see
# src/module-StrongField-inc-above-threshold-ionization.jl's header comment) -- and the strong phi dependence
# at fixed energy is the same mechanism behind circular-polarization "attoclock" angular streaking: a given
# final photoelectron direction, at fixed energy, is correlated with WHEN within the optical cycle ionization
# occurred. Angle-resolved structure of exactly this kind is what makes ATI angular distributions interesting
# to an experiment -- this branch is a first demonstration that JAC's StrongField module can produce it, not a
# claim that the shape has been checked against anything published.
if  false
    # Last visit:  27-Dec-2026
    # Last reproduced:  27-Dec-2026 (1 of 1 numbers on the claim line)
    # Last successful:  11-Dec-2026   ## (A) reflection exact to reldev <= 3.9e-9 at all 9 theta; (B) on-axis
    #                                 suppression P(0)/P(pi/2) = P(pi)/P(pi/2) = 4.956e-03; (C) phi-mirror
    #                                 symmetry exact to 6 sig. figs. at all 4 pairs; 72 angle combos in 5.3 s.
    #
    Ip_eV  = 14.0
    Ip_au  = Ip_eV / Defaults.convertUnits("energy: from atomic to eV", 1.0)
    Zeff   = sqrt(2*Ip_au)
    #
    grid   = Basics.recommendedGrid([Configuration("1s")], Nuclear.Model(Zeff, Nuclear.PointNucleus()); printout=false)
    wa     = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV (krypton), for the angle-resolved ATI distribution",
                        grid=grid, nuclearModel=Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        configs=[Configuration("1s")],
                        asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mpIl   = perform(wa; output=true)[ResultKeys.Multiplet]
    orbIl  = mpIl.levels[1].basis.orbitals[Subshell("1s_1/2")]
    #
    omega  = 0.057
    iAu    = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 5.0e13)
    beamIl = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, Float64(pi))
    envIl  = Pulse.SinSquaredEnvelope(2)
    #
    epsPeak  = 24*0.17*omega                                   # eps_p/omega = 4.08, a DOMINANT peak per example-Ie.jl
    thetasIl = [0.0, pi/8, pi/4, 3pi/8, pi/2, 5pi/8, 3pi/4, 7pi/8, pi]
    phisIl   = [0.0, pi/4, pi/2, 3pi/4, pi, 5pi/4, 3pi/2, 7pi/4]
    setIl    = StrongField.Settings(StrongField.Settings(); lambda=1, epsilon=1.0, thetas=thetasIl, phis=phisIl,
                        energies=[epsPeak], lpMax=1)
    compIl   = StrongField.Computation(StrongField.AboveThresholdIonizationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIl, beamIl, envIl, setIl)
    #
    specIl = StrongField.perform(compIl)
    #
    println("\n  (A) reflection symmetry P(theta) = P(pi-theta), at phi=0:")
    for thetap in thetasIl
        v1 = specIl[(thetap, 0.0)][1];   v2 = specIl[(thetasIl[end]-thetap, 0.0)][1]
        @printf("      theta=%.4f  P=%.6e      pi-theta=%.4f  P=%.6e      reldev=%.3e\n",
                thetap, v1, thetasIl[end]-thetap, v2, abs(v1-v2)/max(abs(v1),1e-300))
    end
    #
    veqIl = specIl[(pi/2, 0.0)][1]
    @printf("\n  (B) on-axis suppression relative to the equatorial value (NOT exactly zero -- see header):\n")
    @printf("      P(theta=0)/P(pi/2)  = %.3e\n", specIl[(0.0, 0.0)][1] / veqIl)
    @printf("      P(theta=pi)/P(pi/2) = %.3e\n", specIl[(thetasIl[end], 0.0)][1] / veqIl)
    #
    println("\n  (C) mirror symmetry P(phi) = P(-phi) at theta=pi/2 (observed, not re-derived -- see header):")
    for  k = 2:4
        phip = phisIl[k];   phim = phisIl[end-k+2]
        v1 = specIl[(pi/2, phip)][1];   v2 = specIl[(pi/2, phim)][1]
        @printf("      phi=%.4f  P=%.6e      2pi-phi=%.4f  P=%.6e      reldev=%.3e\n",
                phip, v1, phim, v2, abs(v1-v2)/max(abs(v1),1e-300))
    end
    #
    println("\n  full angular structure (NEITHER a clean sin^2(theta) NOR isotropic in phi -- see header comment):")
    println("    theta scan (phi=0):")
    for thetap in thetasIl
        @printf("      theta=%.4f   P=%.6e\n", thetap, specIl[(thetap, 0.0)][1])
    end
    println("    phi scan (theta=pi/2):")
    for phip in phisIl
        @printf("      phi=%.4f   P=%.6e\n", phip, specIl[(pi/2, phip)][1])
    end
end
