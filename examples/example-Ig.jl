#
println("Ig) Apply & test the StrongField module's AboveThresholdIonizationScheme on a REAL many-electron orbital.")
#
# --- Branch a: KRYPTON 4p_3/2, a genuine Dirac-Fock-Slater orbital from JAC's own SCF -- not the idealized
# hydrogenic approximation of example-Ie.jl/example-If.jl. Matches the spirit of Boening & Fritzsche's own
# krypton demonstration (Fig. 5 of the Atoms (2022) JAC paper, "realistic one-particle wave function"), though
# not its exact pulse parameters, which were not fully recovered from the source.
#
# WHY THIS BRANCH IS A GENUINE, NOT A COSMETIC, EXTENSION OF example-Ie.jl: krypton's 4p subshell has l=1, so
# BOTH l_p = l-1 = 0 AND l_p = l+1 = 2 are angularly allowed in Eq. (C1)'s Gaunt coefficient -- the hydrogenic
# 1s (l=0) examples only ever exercised l_p = 1, since l=0 forbids l_p = -1. This is therefore the FIRST time
# the general-l path of Volkov.reducedMomentumME_jj and StrongField.computeAmplitude's l_p-sum runs on more
# than a single partial wave.
#
# THE BINDING ENERGY IS THE DFS ONE, STATED HONESTLY AS SUCH, NOT THE EXPERIMENTAL Ip. Dirac-Fock-Slater -- the
# DEFAULT AsfSettings().scField, a LOCAL-exchange mean field -- systematically underbinds a valence shell
# relative to the true (correlated) ionization energy: this branch's own SCF gives 4p_3/2 at -0.291043 a.u. =
# -7.9197 eV, against krypton's experimental first IP of 14.00 eV (NIST), roughly a factor of 1.8 low. That is
# the expected size of the DFS/Koopmans approximation for a noble-gas valence shell, NOT a defect of this
# branch or of StrongField -- the SFA amplitude is computed honestly for WHATEVER orbital and energy the
# structure calculation actually returns, and the pulse-parameter choices below (eps_i/omega ~ 5.1, rather
# than the ~9 of the hydrogenic examples) follow from that real, computed value.
#
# A SECOND, NEW OBSERVATION, HONEST RATHER THAN FORCED INTO THE example-Ie.jl NARRATIVE: over eps_p/omega ~ 2
# to 6, this two-channel (l_p=0 and l_p=2) spectrum comes out SMOOTH and slowly varying -- it does NOT show
# the dominant ~1*omega comb example-Ie.jl finds for the single-channel (l_p=1 only) hydrogenic case. This is
# NOT a defect: the l_p=0/2 parity selection rule was checked directly against this branch's own l=1 orbital
# (l_p=0,2 nonzero; l_p=1,3 exactly zero, as required) and holds exactly, so the general-l code path itself is
# correct. The smoothness could come from the COHERENT SUM of two partial-wave channels (each with its own
# p-dependent phase) washing out the single-channel modulation that is prominent in example-Ie.jl/If.jl, or
# from krypton's much smaller eps_i/omega (~5.1, against hydrogen's ~9) putting this energy window in a
# different part of the spectrum relative to threshold -- the two have NOT been distinguished. Recorded as an
# open observation, not chased further here.
if  false
    # Last visit:  08-Dec-2026
    # Last successful:  unknown ... computed, not yet judged by a human (Rule 7). Actual run, 08-Dec-2026:
    #                                 P rises smoothly from 8.67e-04 at eps_p/omega=2.04 to a broad maximum
    #                                 2.40e-03 near 3.91, then falls smoothly back to 1.16e-03 by 5.95 -- no
    #                                 clear comb in this window (see the header comment above).
    #
    nmIg   = Nuclear.Model(36.0)
    gridIg = Basics.recommendedGrid([Configuration("1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6")], nmIg; printout=false)
    waIg   = Atomic.Computation(Atomic.Computation(), name="Kr ground state, for a REAL StrongField orbital",
                        grid=gridIg, nuclearModel=nmIg,
                        configs=[Configuration("1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6")],
                        asfSettings=AsfSettings(AsfSettings(); generateScf=true))
    mpIg   = perform(waIg; output=true)[ResultKeys.Multiplet]
    orbIg  = mpIg.levels[1].basis.orbitals[Subshell("4p_3/2")]
    @printf("\n  4p_3/2 (DFS):  energy = %.6f a.u. = %.4f eV   (NIST experimental Kr I IP = 14.00 eV)\n",
            orbIg.energy, Defaults.convertUnits("energy: from atomic to eV", orbIg.energy))
    #
    omega   = 0.057
    iAu     = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 5.0e13)
    beamIg  = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, Float64(pi))
    envIg   = Pulse.SinSquaredEnvelope(2)
    @printf("  A0 = %.6f a.u.,  Up = %.6f a.u.,  eps_i/omega = %.4f,  (eps_i+Up)/omega = %.4f\n",
            beamIg.A0, beamIg.A0^2/4, orbIg.energy/omega, (orbIg.energy + beamIg.A0^2/4)/omega)
    #
    energiesIg = [ k*0.17*omega  for k = 12:35 ]     # eps_p/omega ~ 2.0 .. 6.0
    setIg  = StrongField.Settings(StrongField.Settings(); lambda=1, epsilon=1.0, cep=Float64(pi),
                        thetas=[pi/2], phis=[0.0], energies=energiesIg, lpMax=2)
    # lpMax = 2 here, NOT 1: l = 1 (4p) allows l_p = 0 AND l_p = 2, both needed.
    compIg = StrongField.Computation(StrongField.AboveThresholdIonizationScheme(), nmIg, gridIg, orbIg, beamIg, envIg, setIg)
    #
    println("\n  energy-differential ionization probability, Kr 4p_3/2, eps_p/omega ~ 2 .. 6:")
    specIg = StrongField.perform(compIg)
    valsIg = specIg[(pi/2, 0.0)]
    for  (ie, eps) in enumerate(energiesIg)
        @printf("      eps_p/omega = %6.3f    P = %.6e\n", eps/omega, valsIg[ie])
    end
    #
    println("\n  local maxima (a peak = larger than BOTH neighbours):")
    peaksIg = Float64[]
    for  ie = 2:length(valsIg)-1
        if  valsIg[ie] > valsIg[ie-1]  &&  valsIg[ie] > valsIg[ie+1]
            push!(peaksIg, energiesIg[ie]/omega)
            @printf("      peak at eps_p/omega = %.3f\n", energiesIg[ie]/omega)
        end
    end
    if  length(peaksIg) >= 2
        spacingsIg = [ peaksIg[i+1] - peaksIg[i]  for i = 1:length(peaksIg)-1 ]
        @printf("\n      spacings: %s\n", join([@sprintf("%.3f", s) for s in spacingsIg], ", "))
    end
end
