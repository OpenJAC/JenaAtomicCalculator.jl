
println("Dk) Test of the RadiativeAuger module with ASF from an internally generated initial- and final-state multiplet.")
#
# In the radiative Auger effect an inner-shell vacancy is filled while ONE photon and ONE electron share the transition
# energy continuously:  omega + epsilon = E_i - E_f.  The photon band therefore ends at the energy of the corresponding
# normal AUGER electron and lies below the diagram X-ray line, with a typical intensity of 1e-3 .. 1e-2 of it.  JAC forms
# the amplitude in second order and sums BOTH time orderings, and each ordering needs its OWN Green expansion:  the
# photon-first term sums over intermediate levels of the INITIAL ion, the electron-first term over those of the FINAL
# ion, which has the vacancy already filled.  Branch (a) builds both -- `raGreen` and `raGreenFinal` -- which is why it
# must be run before any other branch of this file.

setDefaults("print summary: open", "zzz-RadiativeAuger.sum")
setDefaults("method: continuum, Galerkin")           # setDefaults("method: continuum, asymptotic Coulomb")
setDefaults("method: normalization, Coulomb functions")    # setDefaults("method: normalization, pure sine")
# THE CONVENTION IS NOT INCIDENTAL HERE and was changed from `pure sine` on 15-Dec-2026.  This process puts almost all
# of its strength where the ELECTRON is slow, and an asymptotic-sine normalization fixes the orbital's scale by fitting
# an oscillation that a slow electron does not complete inside the box:  measured on the band below, the two
# conventions agree to 0.4 % while the box holds four or more oscillations, diverge to 14 % at 2.2 and to A FACTOR 2.3 at
# 0.60, with `Continuum.normalizeOrbitalPureSine` warning at the last point.  The Coulomb-function convention matches
# exact Coulomb functions instead, is exempt from both box guards, and was measured insensitive to the box.
setDefaults("unit: rate", "a.u.")   

grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 10.0)

# THE WIDTH OF THE ELECTRON-FIRST INTERMEDIATE LEVELS, in atomic units, used by branches (b) to (d).  It is needed
# because that ordering's denominator is `omega - (E_n' - E_f)` EXACTLY -- the sharing condition fixes epsilon -- so it
# VANISHES wherever the photon energy equals an excitation energy of the final ion.  There the intermediate is not
# virtual but a REAL cascade step, Auger emission into n' followed by radiative decay n' -> f, and a real level carries
# a lifetime.  0.1 eV is the physical upper end for the levels that can do this on the Ne K-LL band:  they are
# 1s^2 2s^2 2p^3 3l states some 93 eV above the final ground state, above the Ne^3+ threshold, so they autoionize.
# AND ON THIS BAND IT IS MEASURED NOT TO MATTER:  the graded mesh's nearest approach to any pole is about 10 eV, no
# intermediate ever enters the Lorentzian core, and raising the width 25-fold to 2.5 eV moves the band-integrated rate
# by 0.048 % (Coulomb) and 0.019 % (Babushkin).  A branch that samples the band more finely may not be so lucky, which
# is why the module warns whenever a term does lie inside the core.
raGamma = 0.1 / 27.211386

if  true
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ...
    # TWO Green expansions for radiative Auger decay of 1s photoionized neon;  branches (b) to (d) need BOTH.  The second
    # one arrived on 18-Dec-2026 with the electron-first time ordering, and the two cannot be merged into one:
    #   `raGreen`      -- over the INITIAL ion, for   i --O^gamma--> n  --V^ee--> (f, eps kappa)
    #   `raGreenFinal` -- over the FINAL ion,   for   i --V^ee--> (n', eps kappa) --O^gamma--> (f, eps kappa)
    # An intermediate of the initial ion still carries the inner-shell vacancy while one of the final ion has it filled,
    # so no single level set can serve both orderings;  that is why the module takes two.
    name             = "radiative Auger decay of 1s photoionized neon"
    refConfigs       = [Configuration("1s 2s^2 2p^6")]
    # J = 1/2 AND 3/2, BOTH PARITIES, widened 18-Dec-2026, and the widening changes numbers rather than merely tidying.
    # The photon-first term is gated on the TOTAL symmetry of the scattering state -- final ion plus continuum electron --
    # so a symmetry absent from this list contributes EXACTLY ZERO and the module says so, once per channel per gauge per
    # sharing, in a message beginning `>>> RadiativeAuger.amplitude():`.  With the J = 1/2 list this file carried until
    # that date, four of the six E1 channels of every line were identically zero, and the whole file's recorded numbers
    # were taken on that incomplete sum.  Only the minus-parity entries can contribute from a 1s 2s^2 2p^6 initial level,
    # which is even;  the plus-parity ones cost a little time and are kept so that the list is read as what it is.
    levelSymmetries  = [LevelSymmetry(1//2, Basics.minus), LevelSymmetry(1//2, Basics.plus),
                        LevelSymmetry(3//2, Basics.minus), LevelSymmetry(3//2, Basics.plus)]
    greenSettings    = GreenSettings(3, [0, 1], 0.01, true, LevelSelection())
    greenRep         = Representation(name, Nuclear.Model(10.), Radial.Grid(true), refConfigs,
                                      GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(),
                                                      levelSymmetries, 3, greenSettings) )
    greenOut         = generate(greenRep, output=true)
    raGreen          = greenOut[ResultKeys.GreenChannels]
    #
    # the FINAL-ion expansion:  J = 0, 1 and 2 of both parities, which is what an E1 photon reaches from a scattering
    # state built on this J = 1/2 initial level.  `nMax = 3, l = [0,1]` is deliberate and measured: a 3.2x wider
    # expansion (nMax = 4, l = [0,1,2], 445 levels against these 138) moves the band-integrated rate by 0.94 % and the
    # gauge ratio by 0.3 %.  PER CHANNEL it is less settled -- 60 of 72 channel/sharing pairs agree to 5 %, the failures
    # being one truncation-limited sharing and three points near a cancellation zero -- so a per-channel claim from this
    # expansion needs the wider one beside it, while a band total does not.
    fSymmetries      = [LevelSymmetry(0//1, Basics.plus),  LevelSymmetry(1//1, Basics.plus),
                        LevelSymmetry(2//1, Basics.plus),  LevelSymmetry(0//1, Basics.minus),
                        LevelSymmetry(1//1, Basics.minus), LevelSymmetry(2//1, Basics.minus)]
    greenFinalRep    = Representation("final-ion Green expansion for radiative Auger", Nuclear.Model(10.),
                                      Radial.Grid(true), [Configuration("1s^2 2s^2 2p^4")],
                                      GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(),
                                                      fSymmetries, 3, greenSettings) )
    raGreenFinal     = generate(greenFinalRep, output=true)[ResultKeys.GreenChannels]
    #
elseif true
    # Last visit:  27-Dec-2026 (run after the earlier branch it needs)
    # Last successful:  unknown ...   THE RATES ARE NOT YET VALIDATED; see the note at the end of this branch.
    # K-LL radiative Auger decay of 1s photoionized neon:  Ne+ 1s 2s^2 2p^6  ->  Ne^2+ 1s^2 2s^2 2p^4 + photon + electron
    # `raGreen` is produced by branch (a) of this file.
    if  !@isdefined(raGreen) || !@isdefined(raGreenFinal)
        error("Run branch (a) of this file first; it defines `raGreen` and `raGreenFinal`.")
    end
    raSettings = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], raGreen, raGreenFinal, raGamma,
                                         2, 2.0, true, CoulombInteraction(),
                                         LineSelection(true, indexPairs=[(1,1)]))

    wa = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger", grid=grid, nuclearModel=Nuclear.Model(10.), 
                            initialConfigs=[Configuration("1s 2s^2 2p^6")],
                            finalConfigs  =[Configuration("1s^2 2s^2 2p^4")], 
                            processSettings = raSettings )

    wb = perform(wa)
    # Re-measured 18-Dec-2026 with BOTH TIME ORDERINGS and the widened initial-ion expansion, NOT a validated claim:
    # E_i - E_f = 8.10695e+02 eV, which is the K-LL Auger electron energy and the upper edge of the photon band,
    # correctly below the Ne K-alpha line at 848.6 eV -- and that edge is untouched by either repair, as it must be,
    # since it is a difference of two bound level energies.  Total rate for the one selected line, 8.75158e-06
    # (Coulomb) against 5.17253e-06 (Babushkin) a.u., at omega = 3.0644e+02 and 7.7449e+02 eV.
    # TWO SPARE SAMPLING POINTS ARE NOT AN INTEGRAL, and this branch is the demonstration rather than the measurement:
    # it asks for `NoEnergySharings = 2` and selects ONE final level of five, so its total is a crude estimate of a
    # part.  The converged, all-levels figure is in branch (d);  do not compare this number with anything.  Earlier
    # values -- 1.95664e-05 / 9.92566e-07 on 15-Dec, and 4.21729e-06 / 1.41451e-07 before that -- are superseded, the
    # first by the two repairs of 17/18-Dec and the second by the normalization convention described in the header.
    # What IS readable here is the GAUGE RATIO, and watching it over the four recorded states is the cheapest way to
    # follow this module's history.  As a ratio of RATES, which is what the two printed totals give directly, it is
    # 1.69 on the two orderings now against 19.7 with one ordering.  A ratio of 1.69 on two sampling points is not
    # evidence of gauge agreement -- branch (d) gives 5.18 on the converged band, over all five final levels -- but
    # the direction is the whole point of the 17/18-Dec work.
    #
elseif true
    # Last visit:  27-Dec-2026 (run after the earlier branch it needs)
    # Last successful:  unknown ...
    # The energy-sharing BAND itself:  the same decay resolved over four sharings and into two final levels, which is
    # what makes the continuous photon spectrum visible rather than a single rate.
    # `raGreen` is produced by branch (a) of this file.
    if  !@isdefined(raGreen) || !@isdefined(raGreenFinal)
        error("Run branch (a) of this file first; it defines `raGreen` and `raGreenFinal`.")
    end
    # `gradingPower = 1.0` HERE AND ONLY HERE:  this branch exists to SHOW the band, and the plain Gauss-Legendre rule
    # spreads its four nodes across the whole of it, where the graded rule of the other branches would put all four near
    # the photon-rich end -- better for the integral, and a worse picture of the spectrum.
    raSettings = RadiativeAuger.Settings([E1], [JAC.UseBabushkin], raGreen, raGreenFinal, raGamma,
                                         4, 1.0, false, CoulombInteraction(),
                                         LineSelection(true, indexPairs=[(1,1), (1,2)]))

    wa = Atomic.Computation(Atomic.Computation(), name="Ne radiative Auger band", grid=grid, nuclearModel=Nuclear.Model(10.), 
                            initialConfigs=[Configuration("1s 2s^2 2p^6")],
                            finalConfigs  =[Configuration("1s^2 2s^2 2p^4"), Configuration("1s^2 2s 2p^5")], 
                            processSettings = raSettings )

    wb = perform(wa)
    # A LABEL IN THIS BRANCH WAS WRONG UNTIL 18-Dec-2026 and is corrected here:  `indexPairs=[(1,1), (1,2)]` selects
    # the first two FINAL LEVELS, which are the J = 2 and J = 1 members of 1s^2 2s^2 2p^4, and NOT "the two K-LL/K-LM
    # final configurations" as this comment used to say.  Both print as EVEN parity, and 1s^2 2s 2p^5 is odd, which
    # settles it without a level table.  The second configuration is still listed in `finalConfigs` and still enlarges
    # the final multiplet;  reaching one of its levels would need its own index, which is above 5.
    # Re-measured 18-Dec-2026 with both time orderings, NOT a validated claim:  the Babushkin differential rate of the
    # J = 2 line runs 4.91221e-09 at omega = 5.6287e+01 eV, 1.18350e-11, 1.25306e-09 and 4.42132e-07 at
    # omega = 7.5439e+02 eV, and the J = 1 line 1.30212e-09, 7.00115e-12, 7.54457e-10, 2.64917e-07 over the same four.
    # THE BAND IS NO LONGER MONOTONE, and that is the most visible single consequence of the second ordering anywhere
    # in this file:  with one ordering it rose smoothly over five orders, and it now dips by more than two orders
    # between the first and second nodes before climbing to the edge.  That dip is a CANCELLATION ZERO of the length
    # amplitude, the two orderings cancelling, and it sits in the middle of the range -- which is where a graded rule
    # withdraws its nodes, so branch (d) re-measures the quadrature rather than inheriting the 15-Dec table.
    # A DIP IS NOT A PEAK, which is why this turns out to be benign:  a minimum contributes little to the integral, so
    # missing it costs little, where a missed resonance peak would cost everything.
    # The Coulomb column is zero throughout because only UseBabushkin was requested;  that is Basics.channelGauges
    # doing its work, not a missing amplitude.  THE FOUR OMEGA VALUES ARE UNCHANGED THROUGH EVERY REPAIR, and that is
    # the point of the `gradingPower = 1.0` above -- this branch keeps the plain quadrature deliberately, so a change
    # in the numbers is never a change in where they were sampled.
    #
elseif true
    # Last visit:  27-Dec-2026 (run after the earlier branch it needs)
    # Last successful:  unknown ...
    # THE ONE COMPARABLE NUMBER THIS FILE OFFERS:  the radiative-Auger YIELD relative to its parent diagram line.  That
    # ratio, and not an absolute rate, is what experiment reports -- an RAE satellite is always measured against the
    # K-alpha or K-beta line it sits below -- and both halves of it are formed here from the same orbitals on the same
    # grid, so the comparison does not depend on a separate normalization:
    #   (i)  the Ne K-alpha diagram rate,   Ne+ 1s 2s^2 2p^6  ->  Ne+ 1s^2 2s^2 2p^5,  summed over both final levels
    #   (ii) the K-LL radiative Auger rate, Ne+ 1s 2s^2 2p^6  ->  Ne^2+ 1s^2 2s^2 2p^4 + photon + electron,
    #        summed over all 2p^4 final levels and integrated over the sharing band
    # Three published numbers bracket what (ii)/(i) should be.  Measured:  the K-MM yield of krypton is 0.77 % of its
    # K-alpha_1,3 line, and radiative-Auger yields of 1e-3 .. 1e-2 are the rule for light elements.  Calculated:  Kostroun
    # and Baptista (1976) obtain 2.68e-04 hbar eV for the K-MM band of free argon, 4 % of that element's K-beta_1,3 rate
    # of 6.7e-03 hbar eV -- the one second-order calculation of this process to compare a second-order code against.
    # READ THAT 4 % ON ITS OWN DENOMINATOR:  it is a fraction of K-BETA, where the other two numbers and the ratio this
    # branch prints are fractions of K-ALPHA.  With Ar K-beta/K-alpha = 0.13 it becomes 0.52 % of K-alpha, which AGREES
    # with the 1e-3 .. 1e-2 band to a factor 1.5 instead of widening it to several per cent.
    # Ten energy sharings are used rather than the two of branch (b), since the band spans four orders of magnitude and a
    # two-point Gauss-Legendre rule cannot integrate that.
    if  !@isdefined(raGreen) || !@isdefined(raGreenFinal)
        error("Run branch (a) of this file first; it defines `raGreen` and `raGreenFinal`.")
    end
    #
    # (i) the diagram line
    kaSettings = PhotoEmission.Settings(PhotoEmission.Settings(), multipoles=[E1], gauges=[JAC.UseCoulomb, JAC.UseBabushkin],
                                        printBefore=false)
    waKa = Atomic.Computation(Atomic.Computation(), name="Ne K-alpha diagram line", grid=grid, nuclearModel=Nuclear.Model(10.),
                              initialConfigs=[Configuration("1s 2s^2 2p^6")],
                              finalConfigs  =[Configuration("1s^2 2s^2 2p^5")],
                              processSettings = kaSettings )
    kaLines = perform(waKa, output=true)[PhotoEmission.Settings]
    kaC     = sum( line.photonRate.Coulomb    for line in kaLines )
    kaB     = sum( line.photonRate.Babushkin  for line in kaLines )
    #
    # (ii) the radiative-Auger band
    raSettings = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], raGreen, raGreenFinal, raGamma,
                                         10, 2.0, false, CoulombInteraction(),
                                         LineSelection())
    waRa = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger band", grid=grid, nuclearModel=Nuclear.Model(10.),
                              initialConfigs=[Configuration("1s 2s^2 2p^6")],
                              finalConfigs  =[Configuration("1s^2 2s^2 2p^4")],
                              processSettings = raSettings )
    raLines = perform(waRa, output=true)[RadiativeAuger.Settings]
    raC     = sum( line.totalRate.Coulomb    for line in raLines )
    raB     = sum( line.totalRate.Babushkin  for line in raLines )
    #
    println("\n\n  Radiative-Auger yield of 1s-photoionized neon, relative to its parent diagram line ")
    println(  "  ------------------------------------------------------------------------------------ ")
    @printf("  K-alpha diagram rate, summed over %d line(s):   Coulomb %.5e,  Babushkin %.5e  [a.u.] \n",
            length(kaLines), kaC, kaB)
    @printf("  K-LL radiative Auger rate, summed over %d line(s): Coulomb %.5e,  Babushkin %.5e  [a.u.] \n",
            length(raLines), raC, raB)
    @printf("  radiative Auger / K-alpha:                       Coulomb %.3e,  Babushkin %.3e \n", raC/kaC, raB/kaB)
    @printf("  the same band in hbar eV:                        Coulomb %.3e,  Babushkin %.3e \n",
            Defaults.convertUnits("energy: from atomic", raC), Defaults.convertUnits("energy: from atomic", raB))
    println(  "  against 1e-3 .. 1e-2 from experiment for light elements, and Kostroun and Baptista's 2.68e-04 hbar eV for argon K-MM ")
    # Re-measured 18-Dec-2026 with BOTH TIME ORDERINGS, the widened initial-ion expansion of branch (a) and
    # `gradingPower = 2.0`;  still NOT a validated claim, and still the most informative run this file contains:
    #   K-alpha diagram rate      Coulomb 1.66708e-04,  Babushkin 1.72880e-04  a.u.
    #   K-LL radiative Auger      Coulomb 4.11910e-05,  Babushkin 7.95824e-06  a.u.
    #   ratio                     Coulomb 2.471e-01,    Babushkin 4.603e-02
    #   the band in hbar eV       Coulomb 1.121e-03,    Babushkin 2.166e-04
    # THE DIAGRAM HALF IS RIGHT, which is what makes the rest readable:  1.72880e-04 a.u. is a radiative width of
    # 4.7e-03 eV, against a K fluorescence yield of 0.018 times a Ne K width of some 0.25 eV, i.e. 4.5e-03 eV -- about
    # 5 % apart -- and the two gauges agree with each other to 3.7 %.  So the one-photon operator and the gauge
    # machinery are sound here, and whatever is wrong is wrong in the SECOND-ORDER SUM.  AND THAT HALF IS A CONTROL AS
    # MUCH AS A DENOMINATOR:  it is unchanged to every printed digit through the mesh change, the normalization change,
    # the widening and the second ordering, as a bound-bound one-photon rate must be.
    #
    # WHAT THE TWO REPAIRS OF 17/18-Dec-2026 DID TO THIS NUMBER, one variable at a time, Babushkin band over five lines:
    #
    #     narrow initial expansion, photon-first only     4.54982e-06 a.u.    yield 2.63 %     gauge rate ratio 20.1
    #     WIDE initial expansion,   photon-first only     1.361093e-05        yield 7.87 %                      9.79
    #     WIDE initial expansion,   BOTH orderings        7.958241e-06        yield 4.60 %                      5.18
    #
    # THE WIDENING ALONE MULTIPLIES THE BAND BY 2.99, which is the uncomfortable half of this and must be said first:
    # the 2.6 % that was recorded here as "the right order" was taken with four of the six E1 channels of every line
    # identically zero, so it was right by accident.  The honest one-ordering yield is 7.9 %, ABOVE the experimental
    # window rather than inside it.
    # THE SECOND ORDERING THEN REDUCES THE BAND BY 0.585 and the Coulomb yield by a factor 3.2, from 0.799 to 0.247.
    # Every number moves the right way and the gauge rate ratio has come down from 20.1 to 5.18, but NEITHER COLUMN HAS
    # REACHED THE PHYSICS:  a satellite still cannot carry 25 % of its parent line, so the Coulomb column remains
    # unusable, and 4.6 % Babushkin sits above the 1e-3 .. 1e-2 rule for light elements -- level with Kostroun and
    # Baptista's CALCULATED 4 % for argon K-MM, well above krypton's MEASURED 0.77 %.  All three gauge rate ratios in
    # that table are converged in the mesh;  see the quadrature discussion below, and in particular why a FINER mesh
    # makes the Coulomb one look worse rather than better.
    #
    # TWO THINGS THIS RUN DOES SETTLE, and they are what the missing-ordering question was for.
    # (1) THE ONE-ORDERING OFF-SHELL LAW HOLDS, AND THE TWO-ORDERING AMPLITUDE BREAKS IT.  With one ordering the gauge
    #     ratio goes as 1/omega: `sqrt(rate_Cou/rate_Bab)` divided by `(E_i - E_f)/omega` sits at 2.486 to four digits
    #     across the upper two-thirds of the band (2.49, 2.49, 2.49, 2.49, 2.50, 2.52 at omega = 810.6 down to 543.2 eV),
    #     departing only at the two lowest nodes.  With both orderings there is no plateau at all -- the same quantity
    #     runs 2.13, 1.81, 1.31, 1.22, 1.60, 4.71 over those same nodes.  A term proportional to the first could not do that,
    #     so the second ordering is structurally new and not the first one rescaled.
    # (2) THE THREE J MEMBERS OF THE 2p^4 TRIPLET ARE REDUCED BY THE SAME FACTOR, 0.5961, 0.5942 and 0.5934 for
    #     J = 2, 1, 0 -- agreeing to 0.45 % -- while the two singlet terms take visibly different factors, 0.5192 and
    #     0.8577.  The three triplet levels share one radial amplitude and differ only in angular factors, so a
    #     MIS-RECOUPLED electron-first term would have no reason to weight them alike.  That is the check a per-channel
    #     gauge ratio is blind to, since it cannot see relative phases between channels, and it passes.
    #
    # AND THE WIDTH DOES NOT SET THIS ANSWER, which had to be shown rather than assumed:  raising `raGamma` 25-fold from
    # 0.1 to 2.5 eV moves the band by 0.048 % (Coulomb) and 0.019 % (Babushkin), and the module's resonance guard never
    # fires, because this graded mesh's nearest approach to a pole is about 10 eV at its 105.7 eV node.  The one place
    # the two widths differ appreciably is the gauge ratio at omega = 239.1 eV -- 249.3 against 247.0 -- and that is a
    # near-cancellation zero of the length amplitude, where a 0.02 % change in the amplitude shows as 0.9 % in a ratio.
    #
    # THE SHARING QUADRATURE WAS SHOWN CONVERGED ON 15-Dec-2026, AND THAT TABLE IS NOT INHERITED HERE.  It was taken
    # on the ONE-ORDERING amplitude, Babushkin band, all five lines:
    #
    #     plain rule   (gradingPower = 1.0)      6 sharings  3.872437e-06    -14.89 %
    #                                           10 sharings  4.483107e-06     -1.47 %
    #                                           24 sharings  4.550138e-06      reference
    #     graded rule  (gradingPower = 2.0)      6 sharings  4.496795e-06     -1.17 %
    #                                           10 sharings  4.549816e-06     -0.007 %
    #                                           16 sharings  4.550136e-06     -0.00004 %
    #
    # The plain rule at 24 and the graded rule at 16 land on the SAME NUMBER to seven digits, from differently placed
    # nodes and differently weighted sums, so THAT integral was settled and the graded rule's Jacobian is right -- an
    # error there could not reproduce the other rule's answer.  The earlier "6 to 10 sharings moved the band by 25 %,
    # so this is a LOWER BOUND" is WITHDRAWN:  of that 25 %, the quadrature was about 15 % (the plain rule's 6-sharing
    # deficit above) and the rest was the asymptotic-sine normalization inflating the slowest-electron node.
    #
    # AND IT CANNOT SIMPLY BE CARRIED OVER TO THE TWO-ORDERING AMPLITUDE, because a convergence claim is a claim about
    # the RULE AND THE INTEGRAND, and the second ordering changes the integrand's SHAPE.  The one-ordering band rose
    # smoothly and monotonically over eleven orders, most of it the omega^3 phase-space factor that Gauss-Legendre
    # integrates exactly;  the two-ordering band DIPS BY MORE THAN TWO ORDERS IN THE MIDDLE of the range -- see branch
    # (c), where it is plainest -- and a graded rule withdraws its nodes from exactly there.
    # SO IT WAS RE-MEASURED ON THE TWO-ORDERING INTEGRAND, 18-Dec-2026, and the two gauges part company.  Same three
    # rules, same `raGamma = 0.1 eV`, all five lines, the independent PLAIN rule at 24 nodes as the reference:
    #
    #                                                   Coulomb                   Babushkin          pole hits
    #     graded (p = 2.0)   10 sharings      4.119101e-05   -5.874 %    7.958241e-06   +0.057 %          0
    #                        16 sharings      4.292380e-05   -1.914 %    7.954855e-06   +0.015 %          8
    #     plain  (p = 1.0)   24 sharings      4.376135e-05    reference  7.953670e-06    reference       10
    #
    # THE BABUSHKIN BAND IS CONVERGED AND THE CLAIM NOW RESTS ON MEASUREMENT RATHER THAN ON THE ARGUMENT ABOVE:  the
    # graded rule at 16 and the plain rule at 24 agree to 0.015 % from differently placed nodes and differently
    # weighted sums, and the TEN graded sharings this branch uses reach that to 0.057 %.  So the yield is 4.60 %
    # whichever rule forms it, and the dip in the middle of the band is indeed benign.  It is also stable across meshes
    # that DO and DO NOT sample the poles, which disposes of the obvious worry: the resonance is negligible here.
    #
    # THE COULOMB COLUMN APPEARS TO CLIMB -- 4.119, 4.292, 4.376e-05, 5.9 % across the three -- AND THE RISING SERIES
    # IS THE ARTIFACT, NOT THE COARSE MESH.  That was settled the same day by repeating the series with the width
    # raised 25-fold to 2.5 eV, which damps the poles:  the drift with node count falls from +6.240 % to +0.246 %,
    # while Babushkin moves by -0.057 % at BOTH widths.  Read the `pole hits` column beside it -- 0, 8, 10 -- and the
    # mechanism is plain.
    #
    #                                     Coulomb, Gamma = 0.1     Coulomb, Gamma = 2.5    ratio
    #     graded (p = 2.0)   10               4.119101e-05             4.121075e-05       1.00048
    #                        16               4.292380e-05             4.151943e-05       0.96728
    #     plain  (p = 1.0)   24               4.376135e-05             4.131195e-05       0.94403
    #
    # A 0.1 eV LORENTZIAN CANNOT BE RESOLVED BY ANY MESH THIS PROCESS WILL EVER USE, and that is the whole of it:  the
    # feature is 1.2e-4 of an 810 eV band, while 24 nodes leave some 34 eV between neighbours.  A node that lands in
    # the core is therefore handed 34 eV of weight for a feature whose true integral is about 0.16 eV times its peak --
    # an OVERCOUNT by two orders of magnitude.  So a finer mesh does not resolve the resonance, it merely has more
    # chances to trip over it, and the band total rises for a reason that has nothing to do with accuracy.
    # BOTH BANDS ARE THEREFORE CONVERGED:  Coulomb at about 4.12e-05 and Babushkin at 7.955e-06.  The ten graded
    # sharings this branch uses give 4.119101e-05, which agrees with the pole-damped converged 4.131195e-05 to 0.3 %
    # -- not by luck, but because both correctly leave out a feature too narrow to matter to the integral.
    # THE GAUGE RATE RATIO IS THEN 5.18 AND IS CONVERGED;  the 5.40 that sixteen graded sharings give is the same
    # over-weighted node seen from the other side.
    # AND THE GENERAL LESSON IS WORTH MORE THAN THIS BAND:  a FINER sharing mesh can give a WORSE total whenever the
    # integrand carries a pole narrower than the node spacing, and the module's own resonance guard is the detector for
    # it -- a run whose guard fires has put a node where no quadrature rule can be trusted.
    # BUT CONVERGED IS NOT CORRECT, and the two must not be confused:  the sum is formed properly, both time orderings
    # are present, the recoupling survives the one test that can see it -- and the absolute scale is still wrong by
    # something like a factor of five.  NO `Last successful` DATE IS EARNED HERE.
    #
    # EVERY ABSOLUTE RATE ABOVE THIS LINE PREDATES 19-Dec-2026 AND IS SUPERSEDED, while every RATIO and every per-cent
    # DRIFT above it still stands.  On that date the differential rate was found to be formed with the `2 pi` of
    # `DoubleAutoIonization` instead of the photon's own `8 pi alpha omega/(2J_i+1)`, so the module had been returning a
    # time per unit energy rather than a rate;  the correction multiplies each sharing by `4 alpha omega/(2J_i+1)` and is
    # therefore omega-dependent, which is why the band totals move while the gauge ratio of a single sharing does not.
    # Re-run the same day, this branch gives  K-alpha Coulomb 1.66708e-04, Babushkin 1.72880e-04;  K-LL radiative Auger
    # Coulomb 1.63554e-05, Babushkin 3.30289e-06 a.u.;  ratio Coulomb 9.811e-02, Babushkin 1.911e-02;  band width
    # Babushkin 8.99e-05 hbar eV;  gauge rate ratio 4.95.  So the yield is 1.9 times the top of the 1e-3 .. 1e-2 band
    # where it was 4.6 times it, and the item is PARKED at that point -- see the closing STATUS block of
    # `src/module-RadiativeAuger.jl`, which says what was ruled out and what must not be adjusted.
    #
end
#
setDefaults("print summary: close", "")
