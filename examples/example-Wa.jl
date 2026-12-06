
println("Wa) Apply & test the PhotonPair module: the joint polarization state of a two-photon emitted pair.")

setDefaults("print summary: open", "zzz-PhotonPair.sum")
setDefaults("unit: energy", "eV")
setDefaults("unit: rate", "1/s")

# NEW 06-Dec-2026, with module-PhotonPair.jl. This file is the user-facing entrance to the joint polarization
# state of the two photons emitted in a 2E1 decay -- the density matrix rho(gamma1, gamma2) and the
# quantum-optical observables read off it: the Wootters concurrence, the CHSH parameter S maximized over the
# measurement settings, the purity, the fidelity to the nearest maximally entangled state, the helicity
# correlation, and each photon's own Stokes vector.
#
# WHAT IS NEW HERE IS NOT A NUMBER BUT A MISSING TRACE. An angle-integrated, polarization-summed two-photon
# rate -- which is what example-Dh.jl computes and what every atomic code reports -- is an INCOHERENT sum over
# the coupling rank K and over the multipole pairs. The joint density matrix is exactly what remains when that
# trace is NOT taken, so there the ranks and the multipole pairs add COHERENTLY and their relative phases
# survive. The cross terms cancel again on angle integration, by the orthogonality of the rotation matrices,
# which is what recovers the published rate; a pair observable is therefore a strictly FINER measurement of
# the same amplitudes, not a different calculation of them.
#
# ONE ASSEMBLY, TWO CONSUMERS. Both branches take their coupled amplitudes from the one function
# MultiPhotonTransition.computeCoupledAmplitudes_2pEmission, which the rate also uses. The rate sums |U^K|^2
# incoherently; PhotonPair.computeDensityMatrix adds the same list coherently. That the refactor left every
# rate bit-identical was measured, not argued (commit of 04-Dec-2026, 4 of 4 sharings on pure E1E1 and 4 of 4
# on mixed [E1, M2], worst relative deviation exactly 0).
#
# WHY THE DISCLAIMERS OF example-Dh.jl DO NOT ALL TRANSFER. That file's emission branches are blocked on an
# ABSOLUTE rate: basis incompleteness, correlation, and a prefactor that was wrong by 16 until 13-Oct-2026.
# None of those reaches a pair observable, because every one of them is a SCALE on the amplitude and the
# density matrix is normalized by its own trace. What a pair observable IS sensitive to is the RELATIVE weight
# and phase of the coupling ranks -- so that is what these two branches measure, one at a Z where the answer
# is fixed by angular algebra and one where it is not.
#
# THE PHYSICS THAT CAME OUT OF WRITING THIS FILE, because it was not what was expected. For s -> s the
# two-photon operator is NON-RELATIVISTICALLY A SCALAR, so K = 1 is forbidden and the pair state of the
# 2s -> 1s decay is fixed by angular algebra alone, with no radial input whatever. Relativity admits K = 1,
# and MEASURED here it enters as |U^1/U^0| = 0.090 (Z alpha)^2 -- so the joint polarization state of this
# pair is a RELATIVISTIC observable, equal to its angular-algebra value at Z = 1 to eight decimal places and
# departing from it QUADRATICALLY in that admixture. Branch a dates the first half; branch b measures the
# second and is deliberately NOT dated, for a route reason named there.
#
#   a)  H 2s -> 1s at Z = 1: FIVE independent invariances, each reference-free      -- Last successful
#   b)  H-like Z-scan, Z = 1 ... 92: the relativistic K = 1 admixture and its law   -- Last visit, not dated
#
# WHAT NEITHER BRANCH SETTLES. The flat weight of the K-sum in the RATE carries an open clause (challenges
# list S22): the recoupling factor was measured as A^K = (-1)^(J_i+J_f+K) sqrt(2K+1) U^K, and whether the rate
# owes a further (2K+1) has not been judged. Such a re-weighting would NOT move branch a -- at Z = 1 there is
# effectively one rank -- and WOULD move branch b, which is one more reason branch b keeps no date.
#
# THE OBVIOUS THIRD BRANCH, named here rather than written, so the next reader does not have to find it. A
# He-like 1s2s 1S_0 -> 1s^2 1S_0 decay has J_i = J_f = 0, so K = 0 is the ONLY rank by angular momentum
# conservation at EVERY Z. That separates the two explanations of branch b's high-Z gauge trouble: if such a
# branch gives the exact angular values in both gauges at Z = 18, the route's gauge divergence does not reach
# a single-rank pair observable; if it does not, the route is contaminating pair observables too. The setup is
# example-Dh.jl branch e's, which keeps no date of its own for the radial reasons recorded there.

if  true
    # Last successful:  06-Dec-2026   # C(180) = 1.000000, C(90) = 0.000000, C(45) = 0.94280904 = 2sqrt(2)/3;
    #                                 # S = 2.828427 = 2sqrt(2), 2.000000, 2.748737 = 2sqrt(17)/3;  all three
    #                                 # obey the pure-state relation S = 2 sqrt(1 + C^2) and purity = 1.000000.
    #                                 # Identical in BOTH gauges, at n_max = 6 AND 12, at every energy sharing,
    #                                 # and under a common azimuthal rotation of both detectors.
    #
    # --- Branch a: H 2s -> 1s, the joint pair state at four detection geometries, at TWO intermediate basis
    #     sizes, in BOTH gauges. The anchor of this file.
    #
    # WHAT IS CLAIMED IS FIVE INVARIANCES AND THREE CLOSED FORMS, and not a single magnitude. That is what
    # makes the date defensible on a route whose absolute rate needs n <= 100 intermediates (example-Dh.jl
    # branch b) and is not computed here at all:
    #
    #   (1) GAUGE.    Coulomb and Babushkin agree to 6.1e-09 in the concurrence. The two amplitudes themselves
    #                 differ by a large factor at this basis size, so this is a statement about the RATIO
    #                 inside the density matrix, which is where a pair observable lives.
    #   (2) BASIS.    n_max = 6 and n_max = 12 give BIT-IDENTICAL observables to six digits, although the rate
    #                 itself moves between them: the Coulomb total goes 1.17631 -> 1.38699 /s (+18 %) and the
    #                 gauge ratio Cou/Bab 0.1131 -> 0.1370 (+21 %). So the invariance is not vacuous -- the
    #                 amplitudes genuinely move and the pair observables do not follow them.
    #   (3) SHARING.  Every energy sharing gives the same observables. This one is the sharpest, because the
    #                 sharings carry DIFFERENT energy denominators: if K = 1 contributed at all, the K = 0 to
    #                 K = 1 ratio would move with the sharing and the observables with it. They do not, to
    #                 six digits, which is how the non-relativistic rank selection rule shows itself here.
    #   (4) ROTATION. Geometry 4 is geometry 3 turned bodily about the quantization axis and must give the
    #                 IDENTICAL density matrix: a common azimuthal rotation multiplies every amplitude of one
    #                 (M_i, M_f) term by the same phase, which cancels in the Gram matrix. An EXACT invariance
    #                 and a free internal control -- if rows 3 and 4 ever disagree the recombination is wrong,
    #                 and no reference is needed to know it. Also check 4 of TestFrames.testModule_PhotonPair.
    #   (5) INTERNAL. All three geometries satisfy the pure-state Horodecki relation S = 2 sqrt(1 + C^2),
    #                 which ties the CHSH path and the Wootters path together; and the single-photon Stokes
    #                 length r satisfies C = sqrt(1 - r^2), with r = 0, 1 and 1/3 at 180, 90 and 45 degrees.
    #
    # THE THREE CLOSED FORMS come from the angular algebra alone, which is why they can be quoted exactly:
    # back-to-back the pair is maximally entangled (C = 1, S = 2 sqrt(2), both single-photon states fully
    # unpolarized); at 90 degrees it is SEPARABLE (C = 0, S = 2 exactly ON the classical bound, each photon
    # pure and linearly polarized with P1 = -1); at 45 degrees C = 2 sqrt(2)/3 with P1 = -1/3.
    #
    # THE INTERMEDIATE STATES come from the SAME one-body Hamiltonian as the initial and final ones --
    # Basics.NuclearField(), which has no self-consistency and is therefore identical for all three sets by
    # construction. Second-order gauge invariance requires exactly that; see example-Dh.jl branch b for the
    # measurements behind it, which put the length form 35 % high on a separately-converged DFS potential and
    # 5.5 % high on a consistent one.
    #
    # THE BOX IS NOT TUNED FOR AN ABSOLUTE RATE, and that is a choice rather than a shortcut: this branch
    # needs two HONEST basis sizes far enough apart to move the rate, which n_max = 6 against 12 provides.
    ni          = Nuclear.Model(1.0, PointNucleus())
    geometries  = [ PhotonPair.Geometry(),                      # back-to-back, the coincidence arrangement
                    PhotonPair.Geometry(0.5pi),                 # 90 degrees, where the pair is separable
                    PhotonPair.Geometry(0.25pi),                # 45 degrees, an intermediate opening angle
                    PhotonPair.Geometry(0., 0.7, 0.25pi, 0.7) ] # the same 45 degrees, turned about z
    ppSettings  = PhotonPair.Settings(PhotonPair.Settings(); geometries = geometries,
                        calcConcurrence = true, calcBellCHSH = true, calcStokes = true, printMatrix = false)
    #
    for  nMax in [6, 12]
        println("\n", "="^120)
        println("  Wa-a:  H 2s -> 1s two-photon decay, pair observables with np intermediates up to n = $nMax")
        println("="^120)
        grid        = Basics.recommendedGrid(Dict(Shell("1s") => 1, Shell("2s") => 1, Shell("$(nMax)p") => 1),
                                             1.0; printout=false)
        interConfs  = [Configuration("$(n)p")  for n = 2:nMax]
        # gridStopper = false: the highest np members are box-confined and the grid guard is right to refuse
        # them as Rydbergs and wrong to exclude them from an intermediate SUM, which is what must converge.
        asfA        = AsfSettings(AsfSettings(); scField = Basics.NuclearField(), gridStopper = false)
        interComp   = Atomic.Computation(Atomic.Computation(), name="intermediate np levels", grid=grid,
                                         nuclearModel=ni, configs=interConfs, asfSettings=asfA)
        interMp     = perform(interComp; output=true)[ResultKeys.Multiplet]
        #
        mpSettings  = MultiPhotonTransition.Settings(MultiPhotonTransition.Settings();
                            scheme = MultiPhotonTransition.TwoPhotonEmissionScheme(
                                         MultiPhotonTransition.AbstractMultiPhotonProperty[
                                             MultiPhotonTransition.EnergyDiffCs()], 4 ),
                            multipoles = [E1], gauges = [UseCoulomb, UseBabushkin],
                            intermediateStates = interMp, calcOverview = false,
                            lineSelection = LineSelection(), printBefore = true,
                            photonPair = ppSettings )
        wa = Atomic.Computation(Atomic.Computation(), name="Wa-a: 2s -> 1s pair state of H, n_max = $nMax",
                                grid=grid, nuclearModel = ni,
                                initialConfigs = [Configuration("2s")],
                                finalConfigs   = [Configuration("1s")],
                                initialAsfSettings = asfA, finalAsfSettings = asfA,
                                processSettings= mpSettings )
        perform(wa)
    end
    #
elseif  false
    # Last visit:  06-Dec-2026 (RAN AND MEASURED, DELIBERATELY NOT DATED -- the route is the reason, see below)
    #
    # --- Branch b: H-like 2s -> 1s over Z = 1 ... 92. The relativistic K = 1 admixture, and the law by which
    #     it moves the joint pair state.
    #
    # THE QUESTION. Branch a finds the pair observables invariant under everything it varies, and that is a
    # rank selection rule rather than a coincidence: s -> s is non-relativistically a SCALAR two-photon
    # transition, so K = 1 is forbidden and the pair state is pure angular algebra. Relativistically it is
    # allowed. So the joint polarization state of a 2E1 pair ought to be a relativistic observable, and the
    # question is how it enters -- which is what this branch measures directly, on the coupled amplitudes.
    #
    # MEASURED 06-Dec-2026, n_max = 6, Babushkin, 45-degree geometry;  C_nr = 2 sqrt(2)/3 = 0.9428090416:
    #
    #    Z    (Z alpha)^2    |U1/U0|      ratio/(Z alpha)^2    C(45)         C_nr - C      deficit/|U1/U0|^2
    #    1    5.32514e-05   4.79615e-06        0.090066      0.94280904    6.46452e-09        281.029242  (*)
    #   10    5.32514e-03   4.79871e-04        0.090114      0.94280871    3.34624e-07          1.453144
    #   20    2.13005e-02   1.92221e-03        0.090243      0.94280368    5.36625e-06          1.452337
    #   30    4.79262e-02   4.33528e-03        0.090457      0.94278175    2.72958e-05          1.452318
    #   40    8.52022e-02   7.73299e-03        0.090760      0.94272220    8.68444e-05          1.452269
    #   54    1.55281e-01   1.41835e-02        0.091341      0.94251692    2.92123e-04          1.452097
    #   70    2.60932e-01   2.40727e-02        0.092257      0.94196782    8.41219e-04          1.451640
    #   92    4.50719e-01   4.24384e-02        0.094157      0.94019727    2.61178e-03          1.450164
    #
    # TWO LAWS, AND THE SECOND IS THE CLEANER OF THE TWO.
    #   * the admixture is |U^1/U^0| = 0.090 (Z alpha)^2 -- the fourth column is constant to 4.5 % over the
    #     whole range, and the log-log slope against (Z alpha)^2 is 1.009 for Z >= 10;
    #   * the concurrence DEFICIT is QUADRATIC in that admixture: the last column is constant to 0.2 % over
    #     Z = 10 ... 92, and the log-log slope is 1.99965. Quadratic is what the structure predicts, since a
    #     rank-1 amplitude cannot interfere with rank 0 in the trace-normalized diagonal at first order.
    #     Combining the two, the departure from the angular-algebra value goes as about 1.2e-02 (Z alpha)^4.
    #
    # (*) THE Z = 1 ROW IS BELOW THE NUMERICAL FLOOR AND MUST NOT BE FITTED. Its deficit is 6.5e-09 against an
    # expected |U1/U0|^2 of 2.3e-11, so the ratio there is 281 rather than 1.45 -- round-off, not physics.
    # Including it drags the log-log slope from 1.99965 to 1.444, which is how a genuine quadratic law can be
    # made to look like something else by one point carrying no signal. It is kept in the table because the
    # VALUE at Z = 1 is the result branch a dates; it is excluded from both fits.
    #
    # WHY THIS IS NOT DATED, AND THE MODULE SAYS SO ITSELF. computeLines PRINTS A WARNING during this run:
    # this sum-over-states route is measured sound at Z = 1 and measured to FAIL at Z = 18, with the gauge
    # ratio diverging as intermediate states are added. The pair observables show exactly that failure, in the
    # one column the table above does not carry: C(Coulomb) - C(Babushkin) is 6.1e-09 at Z = 1, -1.1e-04 at
    # Z = 20, -4.0e-02 at Z = 70 and -0.357 at Z = 92. A law measured in ONE gauge while the other gauge walks
    # away from it is not a result, however good the fit. So what stands here is the SHAPE -- a (Z alpha)^2
    # admixture entering the pair state quadratically -- and not the coefficients.
    #
    # WHAT WOULD DATE IT. The module's own warning names the route: DalgarnoLewis.twoPhotonAmplitude, which is
    # gauge-invariant and box-independent at Z = 18 where this one is not. Re-measuring these two laws there
    # would settle both coefficients, and it is the natural next piece of work on this file. Note the basis is
    # NOT the problem: at Z = 92, n_max = 6, 10 and 14 give |U1/U0| = 4.2438e-02, 4.2993e-02, 4.3155e-02 and
    # C = 0.94019727, 0.94012862, 0.94010852 -- the admixture is stable to 1.7 % and the observable to 1e-04,
    # while the two gauges are a factor apart. It is the gauge, not the truncation.
    geo         = PhotonPair.Geometry(0.25pi)
    alpha       = Defaults.getDefaults("alpha")
    cNR         = 2*sqrt(2.)/3.
    nMax        = 6
    @printf("\n %4s %14s %14s %16s %14s %14s %14s %14s\n", "Z", "(Z alpha)^2", "|U1/U0|",
            "ratio/(Za)^2", "C_Bab(45)", "C_nr - C", "defic/ratio^2", "C_Cou - C_Bab")
    for  Z in [1.0, 10.0, 20.0, 30.0, 40.0, 54.0, 70.0, 92.0]
        ni          = Nuclear.Model(Z, Z < 2.5 ? PointNucleus() : FermiNucleus())
        grid        = Basics.recommendedGrid(Dict(Shell("1s") => 1, Shell("2s") => 1, Shell("$(nMax)p") => 1),
                                             Z; printout=false)
        interConfs  = [Configuration("$(n)p")  for n = 2:nMax]
        asfA        = AsfSettings(AsfSettings(); scField = Basics.NuclearField(), gridStopper = false)
        interComp   = Atomic.Computation(Atomic.Computation(), name="intermediate np levels", grid=grid,
                                         nuclearModel=ni, configs=interConfs, asfSettings=asfA)
        interMp     = redirect_stdout(devnull) do
            perform(interComp; output=true)[ResultKeys.Multiplet]
        end
        # No pair observable is requested through the settings here: this branch reads the COUPLED AMPLITUDES
        # directly, so that the K = 0 and K = 1 weights can be separated, which the printed table cannot show.
        mpSettings  = MultiPhotonTransition.Settings(MultiPhotonTransition.Settings();
                            scheme = MultiPhotonTransition.TwoPhotonEmissionScheme(
                                         MultiPhotonTransition.AbstractMultiPhotonProperty[
                                             MultiPhotonTransition.EnergyDiffCs()], 2 ),
                            multipoles = [E1], gauges = [UseCoulomb, UseBabushkin],
                            intermediateStates = interMp, calcOverview = false,
                            lineSelection = LineSelection(), printBefore = false )
        wb = Atomic.Computation(Atomic.Computation(), name="Wa-b: H-like Z = $Z pair state", grid=grid,
                                nuclearModel   = ni,
                                initialConfigs = [Configuration("2s")],
                                finalConfigs   = [Configuration("1s")],
                                initialAsfSettings = asfA, finalAsfSettings = asfA,
                                processSettings= mpSettings )
        out         = redirect_stdout(devnull) do
            perform(wb; output=true)
        end
        line        = out[MultiPhotonTransition.Settings][1];    sharing = line.sharings[1]
        channels    = PhotonPair.Channel[]
        for  ug in mpSettings.gauges
            append!(channels, MultiPhotonTransition.computeCoupledAmplitudes_2pEmission(sharing, line,
                                    Basics.EmGauge(string(ug)), mpSettings))
        end
        # the rank weights of ONE gauge, summed incoherently within each K exactly as the rate does
        wa = Dict{Int64,Float64}()
        for  ch in channels
            ch.gauge == Basics.Babushkin   ||   continue
            k = Int64( Basics.twice(ch.K)/2 );      wa[k] = get(wa, k, 0.) + abs(ch.amplitude)^2
        end
        ratio       = sqrt( get(wa,1,0.) ) / sqrt( get(wa,0,0.) )
        rho         = PhotonPair.computeDensityMatrix(channels, line.initialLevel.J, line.finalLevel.J, geo)
        obs         = PhotonPair.computeObservables(rho)
        deficit     = cNR - obs.concurrence.Babushkin
        @printf(" %4.0f %14.5e %14.5e %16.6f %14.8f %14.5e %14.6f %14.3e\n", Z, (Z*alpha)^2, ratio,
                ratio/(Z*alpha)^2, obs.concurrence.Babushkin, deficit, deficit/ratio^2,
                obs.concurrence.Coulomb - obs.concurrence.Babushkin)
    end
    println("\n  The fourth column tests |U1/U0| = 0.090 (Z alpha)^2;  the seventh tests a QUADRATIC deficit.")
    println("  The last column is why this branch keeps no date:  the two gauges diverge above Z ~ 20.")
    #
else
    println("Unknown branch of example-Wa.jl; set exactly one guard to `true`.")
end
