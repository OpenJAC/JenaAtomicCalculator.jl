
println("Ep) Apply & test the PhotonPair module: the joint polarization state of a two-photon emitted pair.")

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
#   c)  He-like 1s2s 1S_0 -> 1s^2 1S_0 at Z = 2 and 18: ONE rank, by angular momentum  -- Last successful
#
# WHAT NEITHER BRANCH SETTLES. The flat weight of the K-sum in the RATE carries an open clause (challenges
# list S22): the recoupling factor was measured as A^K = (-1)^(J_i+J_f+K) sqrt(2K+1) U^K, and whether the rate
# owes a further (2K+1) has not been judged. Such a re-weighting would NOT move branch a -- at Z = 1 there is
# effectively one rank -- and WOULD move branch b, which is one more reason branch b keeps no date.
#
# BRANCH c WAS WRITTEN TO SEPARATE THE TWO EXPLANATIONS OF BRANCH b's HIGH-Z GAUGE TROUBLE, AND IT DOES.
# A He-like 1s2s 1S_0 -> 1s^2 1S_0 decay has J_i = J_f = 0, so K = 0 is the ONLY rank by angular momentum
# conservation at EVERY Z -- not suppressed as in branch a, FORBIDDEN. Measured there: the Babushkin and
# Coulomb AMPLITUDES differ by a factor 2.359 at Z = 2 and 3.220 at Z = 18, and the concurrences they give
# still agree to 3.5e-10 and 5.9e-10. So the route's gauge divergence does NOT reach a single-rank pair
# observable, and branch b's divergence is therefore a property of the RANK-1 amplitude specifically rather
# than a general corruption of the density matrix or of the recombination. That is a real narrowing of
# branch b's open question, and it cost one cheap two-electron run.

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
        println("  Ep-a:  H 2s -> 1s two-photon decay, pair observables with np intermediates up to n = $nMax")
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
        wa = Atomic.Computation(Atomic.Computation(), name="Ep-a: 2s -> 1s pair state of H, n_max = $nMax",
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
        wb = Atomic.Computation(Atomic.Computation(), name="Ep-b: H-like Z = $Z pair state", grid=grid,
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
elseif  false
    # Last successful:  06-Dec-2026   # K = [0] is the ONLY rank present at both Z, read off the channel list.
    #                                 # At 180 / 90 / 45 degrees:  C = 1.000000 / 0.000000 / 0.942809 = 2sqrt(2)/3,
    #                                 # S = 2.828427 = 2sqrt(2) / 2.000000 / 2.748737 = 2sqrt(17)/3, purity 1.000000.
    #                                 # GAUGE-INDEPENDENT to 0.0e+00 / 1.5e-12 / 3.5e-10 at Z = 2 and to
    #                                 # 0.0e+00 / 2.2e-16 / 5.9e-10 at Z = 18, although the Babushkin amplitude
    #                                 # is 2.359x (Z=2) and 3.220x (Z=18) the Coulomb one.
    #                                 # Z-INDEPENDENT to 0.0e+00 / 1.5e-12 / 3.3e-09 between Z = 2 and Z = 18.
    #
    # --- Branch c: HELIUM-LIKE 1s2s 1S_0 -> 1s^2 1S_0 at Z = 2 and Z = 18. ONE coupling rank, and therefore
    #     a pair state that angular algebra fixes completely.
    #
    # WHY THIS BRANCH CAN BE DATED WHERE example-Dh.jl's OWN He-LIKE BRANCH CANNOT. J_i = J_f = 0 gives
    # Klist = oplus(0,0) = {0}: a single rank, so the one coupled amplitude U^0 multiplies the whole state and
    # divides straight out of the trace-normalized density matrix. Every radial question that blocks
    # example-Dh.jl branch e -- correlation at this level of CI, the intermediate basis, and the unexplained
    # Cou/Bab ratio of 0.0052 that branch surfaced and could not account for -- is a question about that one
    # overall factor. A pair observable never sees it.
    #
    # SO THE PREDICTIONS HERE ARE REFERENCE-FREE, and the branch states them as equalities the run either
    # meets or does not:
    #
    #   (i)   ONE RANK. The channel list must contain K = 0 and nothing else. Printed, not assumed -- the
    #         branch reads the ranks off `computeCoupledAmplitudes_2pEmission` directly, so a future change
    #         that admitted K = 1 here would show up as a changed rank list rather than as a moved number.
    #   (ii)  GAUGE INDEPENDENCE, and this is the discriminating one. The Coulomb and Babushkin AMPLITUDES
    #         differ by a factor 2.4 at Z = 2 and 3.2 at Z = 18 -- the same kind of disagreement that keeps
    #         branch b undated. The OBSERVABLES must nevertheless agree to round-off, because the gauge is a
    #         property of that overall factor. If they do, the route's gauge trouble cannot reach a
    #         single-rank pair observable. Both the factor and the difference are printed below.
    #   (iii) Z INDEPENDENCE. Z = 2 and Z = 18 must give the same observables although the rates differ by
    #         some seven orders of magnitude and the nucleus changes from point to Fermi.
    #   (iv)  THE CLOSED FORMS of branch a must reappear exactly: maximally entangled back-to-back,
    #         SEPARABLE at 90 degrees, and C = 2 sqrt(2)/3 with S = 2 sqrt(17)/3 at 45 degrees.
    #
    # EACH IS A STATEMENT ABOUT A RATIO INSIDE ONE RANK, which is why none of them needs a published number,
    # and why this branch earns a date on a route whose absolute rate is not trustworthy at Z = 18 at all.
    #
    # WHAT A READER SHOULD NOT CONCLUDE. This branch says nothing about the He-like two-photon RATE, which
    # example-Dh.jl branch e holds undated for good reasons. It also does not show that branch b's laws are
    # right -- only that whatever is wrong there lives in the rank-1 amplitude and not in the recombination.
    # And the 90-degree Coulomb concurrence comes out 1.2e-08 rather than exactly zero: that is the Wootters
    # conditioning noise documented at `PhotonPair.concurrence`, a square root of an eigenvalue of a product
    # of two nearly singular matrices, and not a physical departure from separability.
    #
    # SELECTION IS BY SYMMETRY, 0+ -> 0+, not by level index: 1s2s produces both 3S_1 and 1S_0, and only the
    # singlet decays by 2E1. The triplet 2 3S_1 -> 1 1S_0 is a different, M1-dominated process and must not be
    # picked up here however the levels happen to be ordered. The intermediates are the 1snp 1P_1 levels.
    #
    # THE BOX IS SIZED PER Z from the widest shell rather than hand-picked, which is priority item 51's lesson
    # on this very transition: the Rydberg np electron is screened by the SAME single 1s spectator at every Z,
    # so its Z_eff stays near 1 and the box does NOT scale as 1/Z the way a one-electron orbital's would.
    geometries  = [ PhotonPair.Geometry(), PhotonPair.Geometry(0.5pi), PhotonPair.Geometry(0.25pi) ]
    ppSettings  = PhotonPair.Settings(PhotonPair.Settings(); geometries = geometries,
                        calcConcurrence = true, calcBellCHSH = true, calcStokes = true, printMatrix = false)
    #
    # The two reference-free equalities are MEASURED and PRINTED by the branch rather than left to a reader
    # comparing six-digit table columns by eye:  gauge independence at each Z, and Z independence between
    # them.  Collected for the FIRST line and FIRST energy sharing of each Z, which is enough -- the display
    # table above shows every sharing, and they agree.
    cStore      = Dict{Tuple{Float64,Float64},Tuple{Float64,Float64}}()
    #
    for  (Z, nmax) in [(2.0, 6), (18.0, 6)]
        println("\n", "="^120)
        println("  Ep-c:  He-like Z = $Z, 1s2s 1S_0 -> 1s^2 1S_0, ONE coupling rank K = 0")
        println("="^120)
        ni          = Nuclear.Model(Z, Z < 2.5 ? PointNucleus() : FermiNucleus())
        gridH0      = Basics.recommendedGrid(Dict(Shell(1,0) => 1, Shell(nmax,1) => 1), Z; printout=false)
        gridH       = Basics.recommendedGrid(Dict(Shell(1,0) => 1, Shell(nmax,1) => 1), Z;
                                             rbox=gridH0.tL[end], hp=gridH0.tL[end]/3000, printout=false)
        interConfs  = [Configuration("1s $(n)p")  for n = 2:nmax]
        interRep    = Representation("1snp intermediate levels", ni, gridH, interConfs,
                                     MeanFieldMultiplet(MeanFieldSettings()))
        interMp     = generate(interRep, output=true)[ResultKeys.MeanFieldMultiplet]
        #
        mpSettings  = MultiPhotonTransition.Settings(MultiPhotonTransition.Settings();
                            scheme = MultiPhotonTransition.TwoPhotonEmissionScheme(
                                         MultiPhotonTransition.AbstractMultiPhotonProperty[
                                             MultiPhotonTransition.EnergyDiffCs()], 4 ),
                            multipoles = [E1], gauges = [UseCoulomb, UseBabushkin],
                            intermediateStates = interMp, calcOverview = false,
                            # 0+ -> 0+ only: the 1S_0 singlet, NOT the 3S_1 triplet, a different M1 process
                            lineSelection = LineSelection(true,
                                symmetryPairs = [(LevelSymmetry(0, Basics.plus), LevelSymmetry(0, Basics.plus))]),
                            printBefore = true, photonPair = ppSettings )
        wc          = Atomic.Computation(Atomic.Computation(), name="Ep-c: He-like Z = $Z pair state",
                                grid=gridH, nuclearModel = ni,
                                initialConfigs = [Configuration("1s 2s")],
                                finalConfigs   = [Configuration("1s^2")],
                                processSettings= mpSettings )
        out         = perform(wc; output=true)
        # PREDICTION (i) read off the channel list rather than assumed:  with J_i = J_f = 0 the only rank
        # that can be coupled is K = 0, so anything else appearing here is a defect in the coupling and not
        # a small numerical effect.  Printed per line so a later reader sees the rank list, not a claim.
        for  line in out[MultiPhotonTransition.Settings]
            sharing  = line.sharings[1];     channels = PhotonPair.Channel[]
            for  ug in mpSettings.gauges
                append!(channels, MultiPhotonTransition.computeCoupledAmplitudes_2pEmission(sharing, line,
                                        Basics.EmGauge(string(ug)), mpSettings))
            end
            ranks    = sort(unique( Int64(Basics.twice(ch.K)/2)  for ch in channels ))
            weight   = Dict{String,Float64}()
            for  ch in channels
                weight[string(ch.gauge)] = get(weight, string(ch.gauge), 0.) + abs(ch.amplitude)^2
            end
            wCou = get(weight, "Coulomb", 0.);    wBab = get(weight, "Babushkin", 0.)
            @printf("\n  ranks K present = %s   (K = 0 alone is required by J_i = J_f = 0)\n", string(ranks))
            @printf("  |U|^2:  Coulomb %.6e   Babushkin %.6e   Bab/Cou amplitude factor %.3f\n",
                    wCou, wBab, wCou == 0. ? NaN : sqrt(wBab/wCou))
            println("  -> the observables must be gauge-independent DESPITE that factor;  that is the whole")
            println("     content of this branch, and what branch b cannot establish for itself:")
            for  geo in geometries
                rho = PhotonPair.computeDensityMatrix(channels, line.initialLevel.J, line.finalLevel.J, geo)
                obs = PhotonPair.computeObservables(rho)
                haskey(cStore, (Z, geo.theta2))  ||
                    (cStore[(Z, geo.theta2)] = (obs.concurrence.Coulomb, obs.concurrence.Babushkin))
                @printf("       theta2 = %6.1f deg:  C(Cou) = %.9f   C(Bab) = %.9f   difference %9.2e\n",
                        geo.theta2*180/pi, obs.concurrence.Coulomb, obs.concurrence.Babushkin,
                        obs.concurrence.Coulomb - obs.concurrence.Babushkin)
            end
            break      # the first line only;  the table above carries every line and every sharing
        end
    end
    # PREDICTION (iii):  the SAME observables at two nuclear charges whose rates differ by some seven orders
    # of magnitude and whose nuclei differ in model (point against Fermi).
    println("\n  Z INDEPENDENCE, Z = 2 against Z = 18, Babushkin:")
    for  geo in geometries
        k2 = (2.0, geo.theta2);    k18 = (18.0, geo.theta2)
        if  haskey(cStore, k2)  &&  haskey(cStore, k18)
            @printf("       theta2 = %6.1f deg:  %.9f  against  %.9f   difference %9.2e\n",
                    geo.theta2*180/pi, cStore[k2][2], cStore[k18][2], cStore[k2][2] - cStore[k18][2])
        end
    end
    println("\n  All four predictions are statements about a RATIO inside ONE rank, so none of them needs a")
    println("  published number -- which is why this branch carries a date and example-Dh.jl branch e cannot.")
    #
else
    println("Unknown branch of example-Ep.jl; set exactly one of the three guards to `true`.")
end
