#
println("Ih) Apply & test the HighHarmonics module's HighHarmonicGenerationScheme: a hydrogen-like sanity check.")
#
# --- Branch a: HYDROGEN-LIKE KRYPTON (Ip = 14 eV), the SAME test case as example-Ie.jl, now driving the
# HighHarmonics dipole-velocity formula (Eq. 6.10 of
# internal/maintainance/b26.06-highharmonics-velocity-spherical-derivation-claude.txt) instead of StrongField's
# ATI amplitude -- a 4-cycle sin^2 pulse, omega = 0.057 a.u., I = 1e13 W/cm^2.
#
# WHAT THIS BRANCH CLAIMS, AND WHAT IT DOES NOT. It checks the decidable, literature-free fact already used to
# verify computeHighHarmonicGenerationDipoleVelocity itself (see the module docstring): for linear polarization and a parity-
# eigenstate bound orbital, v(t+T/2) = -v(t) (T = one optical cycle = 2*pi/omega), the time-domain statement
# equivalent to "only odd harmonics are generated". Four pairs (t, t+T/2) are evaluated in the pulse's middle
# cycle and the residual |v(t+T/2)+v(t)|/|v(t)| is printed; a residual of order 3-17% on a SHORT (4-cycle)
# pulse is the expected size of a genuine envelope-curvature effect (see the module docstring's own 3-cycle-
# vs-10-cycle comparison), not evidence of an error.
#
# IT DOES NOT ATTEMPT A HARMONIC SPECTRUM OR A CUTOFF-LAW COMPARISON. That was tried, 09-Dec-2026, using this
# same test case at two intensities (1e13 and 3e13 W/cm^2) and a dense 160-point time grid, and ran into a
# NUMERICAL wall rather than a physics one: the generic adaptive quadrature's own residual error, measured via
# a loose-vs-tight tolerance convergence probe, sits at essentially the same level as where a real HHG plateau
# would need to be resolved (a real plateau is 6-10 orders of magnitude below the fundamental). Closing that
# gap by brute-force tolerance tightening alone would cost tens to 100+ hours per spectrum -- not attempted
# here. See the module docstring and the assistant's challenges list, item S48 (a smarter, oscillatory-
# quadrature strategy matched to the integrand's own known phase structure), for the full account. This
# branch and example-Ii.jl/Ij.jl are therefore SANITY checks only: the module runs and returns physically-
# sized, correctly-antisymmetric numbers, not a validated spectrum.
if  false
    # Last visit:  09-Dec-2026
    # Last successful:  unknown ... computed, not yet judged by a human (Rule 7). Actual run, 09-Dec-2026:
    #                                 1s energy = -0.51449756 a.u. (target -Ip = -0.51449051 a.u.); A0 =
    #                                 0.296146 a.u., Up = 0.021926 a.u.; half-cycle residuals 0.043, 0.029,
    #                                 0.101, 0.168 at t = 185.2, 198.4, 211.6, 224.9 a.u. -- the same
    #                                 3-17% range the module docstring records for a short pulse.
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
    mpIh   = perform(wa; output=true)[ResultKeys.Multiplet]
    orbIh  = mpIh.levels[1].basis.orbitals[Subshell("1s_1/2")]
    @printf("\n  Zeff = %.6f,  computed 1s energy = %.8f a.u.  (target -Ip = %.8f a.u.)\n", Zeff, orbIh.energy, -Ip_au)
    #
    omega  = 0.057
    iAu    = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 1.0e13)
    beamIh = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, 0.0)
    envIh  = Pulse.SinSquaredEnvelope(4)
    Up     = beamIh.A0^2/4
    @printf("  A0 = %.6f a.u.,  Up = %.6f a.u.,  Ip+3.17Up = %.6f a.u. = %.3f omega  (context only -- NOT verified, see header)\n",
            beamIh.A0, Up, -orbIh.energy+3.17*Up, (-orbIh.energy+3.17*Up)/omega)
    #
    Tcycle = 2*pi/omega
    Tp     = 2*pi*4/omega
    fracsIh= [0.42, 0.45, 0.48, 0.51]            # four sample times within the pulse's middle cycle
    ts1Ih  = [f*Tp  for f in fracsIh]
    tsIh   = vcat(ts1Ih, ts1Ih .+ Tcycle/2)       # paired with t+T/2
    #
    setIh  = HighHarmonics.Settings(HighHarmonics.Settings(); times=tsIh, pMax=12.0, radialTolerance=1.0e-4, tauTolerance=1.0e-3)
    compIh = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), Nuclear.Model(Zeff, Nuclear.PointNucleus()),
                        grid, orbIh, beamIh, envIh, setIh)
    #
    println("\n  dipole velocity v(t) at 4 base times and their half-cycle partners t+T/2:")
    vIh    = HighHarmonics.perform(compIh)
    for  (k,t) in enumerate(tsIh)
        @printf("      t = %8.3f a.u.   v = % .6e\n", t, vIh[k])
    end
    #
    println("\n  half-cycle antisymmetry residual |v(t+T/2)+v(t)| / |v(t)|  (3-17% expected on this 4-cycle pulse):")
    for  k = 1:4
        v1, v2 = vIh[k], vIh[k+4]
        @printf("      t=%8.3f:  residual = %.3f\n", ts1Ih[k], abs(v1+v2)/abs(v1))
    end
end
