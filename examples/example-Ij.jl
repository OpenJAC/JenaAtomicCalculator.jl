#
println("Ij) Apply & test the HighHarmonics module's HighHarmonicGenerationScheme on a REAL many-electron orbital.")
#
# --- Branch a: KRYPTON 4p_3/2, a genuine Dirac-Fock-Slater orbital from JAC's own SCF -- not the idealized
# hydrogenic approximation of example-Ih.jl/example-Ii.jl. Matches the spirit of example-Ig.jl's own extension
# of the StrongField ATI examples to a real orbital. Same pulse as example-Ih.jl (omega = 0.057 a.u., 4-cycle
# sin^2, I = 1e13 W/cm^2) and the same half-cycle-antisymmetry sanity check; read example-Ih.jl's own header
# comment first for what this check does and does not establish.
#
# WHY THIS BRANCH IS A GENUINE, NOT A COSMETIC, EXTENSION: krypton's 4p subshell has l=1, j=3/2, and mj is set
# here to 1/2 (NOT the stretched mj=3/2), so BOTH LS branches of Eq. (6.1)-(6.2) (m_l = mj-1/2 = 0 and m_l =
# mj+1/2 = 1) contribute with nonzero Clebsch-Gordan weight -- the first time this module's two-branch
# incoherent sum runs on more than a single term. example-Ih.jl/Ii.jl's 1s (l=0) orbital only ever exercises
# the single m_l=0 branch, since l=0 forbids the other.
#
# THE BINDING ENERGY IS THE DFS ONE, STATED HONESTLY AS SUCH -- see example-Ig.jl's own header comment for why
# this systematically underbinds relative to krypton's experimental 14.00 eV IP; the printed Ip+3.17Up context
# number uses this DFS value and is, as throughout this file's siblings, NOT a verified cutoff.
#
# WHAT WAS FOUND: the half-cycle residuals (0.042, 0.028, 0.104, 0.175) again closely match example-Ih.jl's
# single-branch results (0.043, 0.029, 0.101, 0.168), confirming that engaging BOTH LS branches does not break
# the odd-harmonic-equivalent symmetry the formula is built to respect -- the two branches' CG weights enter
# the sum incoherently (as probabilities, Eq. 6.1-6.2) and each branch individually respects v(t+T/2)=-v(t),
# so their sum does too.
if  false
    # Last visit:  09-Dec-2026
    # Last successful:  unknown ... computed, not yet judged by a human (Rule 7). Actual run, 09-Dec-2026:
    #                                 4p_3/2 (DFS) = -0.291043 a.u. = -7.9197 eV (NIST Kr I IP = 14.00 eV);
    #                                 A0 = 0.296146 a.u., Up = 0.021926 a.u.; half-cycle residuals 0.042,
    #                                 0.028, 0.104, 0.175 at t = 185.2, 198.4, 211.6, 224.9 a.u.
    #
    nmIj   = Nuclear.Model(36.0)
    gridIj = Basics.recommendedGrid([Configuration("1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6")], nmIj; printout=false)
    waIj   = Atomic.Computation(Atomic.Computation(), name="Kr ground state, for a REAL HighHarmonics orbital",
                        grid=gridIj, nuclearModel=nmIj,
                        configs=[Configuration("1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6")],
                        asfSettings=AsfSettings(AsfSettings(); generateScf=true))
    mpIj   = perform(waIj; output=true)[ResultKeys.Multiplet]
    orbIj  = mpIj.levels[1].basis.orbitals[Subshell("4p_3/2")]
    @printf("\n  4p_3/2 (DFS):  energy = %.6f a.u. = %.4f eV   (NIST experimental Kr I IP = 14.00 eV)\n",
            orbIj.energy, Defaults.convertUnits("energy: from atomic to eV", orbIj.energy))
    #
    omega  = 0.057
    iAu    = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 1.0e13)
    beamIj = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, 0.0)
    envIj  = Pulse.SinSquaredEnvelope(4)
    Up     = beamIj.A0^2/4
    @printf("  A0 = %.6f a.u.,  Up = %.6f a.u.,  Ip+3.17Up = %.6f a.u. = %.3f omega  (context only -- NOT verified, see example-Ih.jl)\n",
            beamIj.A0, Up, -orbIj.energy+3.17*Up, (-orbIj.energy+3.17*Up)/omega)
    #
    Tcycle = 2*pi/omega
    Tp     = 2*pi*4/omega
    fracsIj= [0.42, 0.45, 0.48, 0.51]
    ts1Ij  = [f*Tp  for f in fracsIj]
    tsIj   = vcat(ts1Ij, ts1Ij .+ Tcycle/2)
    #
    setIj  = HighHarmonics.Settings(HighHarmonics.Settings(); mj=AngularM64(1//2), times=tsIj, pMax=12.0,
                        radialTolerance=1.0e-4, tauTolerance=1.0e-3)
    # mj = 1/2 here, NOT the stretched 3/2: l=1 allows BOTH m_l = 0 AND m_l = 1 branches, both needed.
    compIj = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), nmIj, gridIj, orbIj, beamIj, envIj, setIj)
    #
    println("\n  dipole velocity v(t), Kr 4p_3/2 (mj=1/2), at 4 base times and their half-cycle partners t+T/2:")
    vIj    = HighHarmonics.perform(compIj)
    for  (k,t) in enumerate(tsIj)
        @printf("      t = %8.3f a.u.   v = % .6e\n", t, vIj[k])
    end
    #
    println("\n  half-cycle antisymmetry residual |v(t+T/2)+v(t)| / |v(t)|  (expect ~example-Ih.jl's own numbers):")
    for  k = 1:4
        v1, v2 = vIj[k], vIj[k+4]
        @printf("      t=%8.3f:  residual = %.3f\n", ts1Ij[k], abs(v1+v2)/abs(v1))
    end
end
