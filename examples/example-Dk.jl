
println("Dk) Test of the RadiativeAuger module with ASF from an internally generated initial- and final-state multiplet.")
#
# In the radiative Auger effect an inner-shell vacancy is filled while ONE photon and ONE electron share the transition
# energy continuously:  omega + epsilon = E_i - E_f.  The photon band therefore ends at the energy of the corresponding
# normal AUGER electron and lies below the diagram X-ray line, with a typical intensity of 1e-3 .. 1e-2 of it.  JAC forms
# the amplitude in second order over a Green expansion, summing both time orderings -- photon emitted first, electron
# emitted first -- so the Green function must carry BOTH the symmetry of the scattering state and that of the initial
# level.  That is why branch (a) below asks for J = 1/2 of both parities, and it is also why branch (a) must be run first.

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

if  true
    # Last visit:  15-Dec-2026
    # Last successful:  unknown ...
    # Green function for radiative Auger decay of 1s photoionized neon; needed by branches (b) and (c)
    name             = "radiative Auger decay of 1s photoionized neon"
    refConfigs       = [Configuration("1s 2s^2 2p^6")]
    levelSymmetries  = [LevelSymmetry(1//2, Basics.minus), LevelSymmetry(1//2, Basics.plus)]
    greenSettings    = GreenSettings(3, [0, 1], 0.01, true, LevelSelection())
    greenRep         = Representation(name, Nuclear.Model(10.), Radial.Grid(true), refConfigs, 
                                      GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(), levelSymmetries, 3, greenSettings) ) 
    greenOut         = generate(greenRep, output=true)
    raGreen          = greenOut[ResultKeys.GreenChannels]
    #
elseif true
    # Last visit:  15-Dec-2026
    # Last successful:  unknown ...   THE RATES ARE NOT YET VALIDATED; see the note at the end of this branch.
    # K-LL radiative Auger decay of 1s photoionized neon:  Ne+ 1s 2s^2 2p^6  ->  Ne^2+ 1s^2 2s^2 2p^4 + photon + electron
    # `raGreen` is produced by branch (a) of this file.
    if  !@isdefined(raGreen)   error("Run branch (a) of this file first; it defines `raGreen`.")   end
    raSettings = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], raGreen, 2, 2.0, 1, true, CoulombInteraction(), 
                                         LineSelection(true, indexPairs=[(1,1)]))

    wa = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger", grid=grid, nuclearModel=Nuclear.Model(10.), 
                            initialConfigs=[Configuration("1s 2s^2 2p^6")],
                            finalConfigs  =[Configuration("1s^2 2s^2 2p^4")], 
                            processSettings = raSettings )

    wb = perform(wa)
    # Re-measured 15-Dec-2026 under the Coulomb-function normalization and `gradingPower = 2.0`, NOT a validated claim:
    # E_i - E_f = 8.10695e+02 eV, which is the K-LL Auger electron energy and the upper edge of the photon band,
    # correctly below the Ne K-alpha line at 848.6 eV.  Total rate for the one selected line, 1.95664e-05 (Coulomb)
    # against 9.92566e-07 (Babushkin) a.u.
    # TWO SPARE SAMPLING POINTS ARE NOT AN INTEGRAL, and this branch is the demonstration rather than the measurement:
    # it asks for `NoEnergySharings = 2` and selects ONE final level of five, so its total is a crude estimate of a
    # part.  The converged, all-levels figure is in branch (d);  do not compare this number with anything.  Its earlier
    # values of 4.21729e-06 and 1.41451e-07 were taken under the asymptotic-sine normalization and with the plain
    # quadrature, and both were superseded on the same day -- see the header of this file for why the convention moved.
    # What IS readable here is the gauge ratio of about 20, unchanged by any of this:  the second-order sum is not
    # converged at three damped-CI layers and maxKappa = 1, and that factor, not the absolute scale, is the first thing
    # to understand about this module.
    #
elseif true
    # Last visit:  15-Dec-2026
    # Last successful:  unknown ...
    # The energy-sharing BAND itself:  the same decay resolved over four sharings and into the two K-LL/K-LM final
    # configurations, which is what makes the continuous photon spectrum visible rather than a single rate.
    # `raGreen` is produced by branch (a) of this file.
    if  !@isdefined(raGreen)   error("Run branch (a) of this file first; it defines `raGreen`.")   end
    # `gradingPower = 1.0` HERE AND ONLY HERE:  this branch exists to SHOW the band, and the plain Gauss-Legendre rule
    # spreads its four nodes across the whole of it, where the graded rule of the other branches would put all four near
    # the photon-rich end -- better for the integral, and a worse picture of the spectrum.
    raSettings = RadiativeAuger.Settings([E1], [JAC.UseBabushkin], raGreen, 4, 1.0, 1, false, CoulombInteraction(), 
                                         LineSelection(true, indexPairs=[(1,1), (1,2)]))

    wa = Atomic.Computation(Atomic.Computation(), name="Ne radiative Auger band", grid=grid, nuclearModel=Nuclear.Model(10.), 
                            initialConfigs=[Configuration("1s 2s^2 2p^6")],
                            finalConfigs  =[Configuration("1s^2 2s^2 2p^4"), Configuration("1s^2 2s 2p^5")], 
                            processSettings = raSettings )

    wb = perform(wa)
    # Re-measured 15-Dec-2026 under the Coulomb-function normalization, NOT a validated claim:  the Babushkin
    # differential rate over the four sharings of the 2p^4 final configuration rises from 8.75827e-13 at
    # omega = 5.6287e+01 eV through 1.12043e-10 and 2.71548e-09 to 8.30570e-08 at omega = 7.5439e+02 eV, and that of
    # the 2s 2p^5 configuration from 1.69406e-12 to 1.56512e-07 over the same four -- five orders of magnitude, piling
    # up at the high-energy edge of the band, which is the shape a radiative-Auger satellite must have.  The Coulomb
    # column is zero throughout because only UseBabushkin was requested;  that is Basics.channelGauges doing its work,
    # not a missing amplitude.  THE FOUR OMEGA VALUES ARE THE SAME AS BEFORE and that is the point of the
    # `gradingPower = 1.0` above -- this branch kept the plain quadrature deliberately, so only the normalization
    # moved, and the top point fell by 6.2 % while the lower three moved by well under 1 %.  That split is itself the
    # evidence for the convention change: an asymptotic-sine fit goes wrong only where the electron is slow.
    #
elseif true
    # Last visit:  15-Dec-2026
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
    # Ten energy sharings are used rather than the two of branch (b), since the band spans four orders of magnitude and a
    # two-point Gauss-Legendre rule cannot integrate that.
    if  !@isdefined(raGreen)   error("Run branch (a) of this file first; it defines `raGreen`.")   end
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
    raSettings = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], raGreen, 10, 2.0, 1, false, CoulombInteraction(),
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
    # Re-measured 15-Dec-2026 under the Coulomb-function normalization and `gradingPower = 2.0`, NOT a validated claim,
    # and the most informative run this file contains:
    #   K-alpha diagram rate      Coulomb 1.66708e-04,  Babushkin 1.72880e-04  a.u.
    #   K-LL radiative Auger      Coulomb 9.14674e-05,  Babushkin 4.54982e-06  a.u.
    #   ratio                     Coulomb 5.487e-01,    Babushkin 2.632e-02
    #   the band in hbar eV       Coulomb 2.489e-03,    Babushkin 1.238e-04
    # THE DIAGRAM HALF IS RIGHT, which is what makes the rest readable:  1.72880e-04 a.u. is a radiative width of
    # 4.7e-03 eV, against a K fluorescence yield of 0.018 times a Ne K width of some 0.25 eV, i.e. 4.5e-03 eV -- about
    # 5 % apart -- and the two gauges agree with each other to 3.7 %.  So the one-photon operator and the gauge
    # machinery are sound here, and whatever is wrong is wrong in the SECOND-ORDER SUM.  The K-alpha figures are
    # unchanged to every digit from the earlier run, as they must be:  neither the sharing mesh nor the continuum
    # normalization enters a bound-bound one-photon rate.
    # THE BABUSHKIN YIELD OF 2.6 % is the right order:  measured light-element yields are 1e-3 .. 1e-2, krypton's K-MM
    # is 0.77 % of its K-alpha_1,3, and Kostroun and Baptista's argon K-MM is 4 % of K-beta_1,3.
    # THE COULOMB COLUMN IS UNPHYSICAL and must not be used:  a satellite cannot carry 55 % of its parent line.  That is
    # a stronger statement than "the gauges disagree", and it is the concrete form of the module's STATUS warning.
    #
    # THE SHARING QUADRATURE IS NOW CONVERGED, which it was not when this branch was written, and the evidence is two
    # INDEPENDENT quadrature rules agreeing rather than one rule repeating itself.  Babushkin band, all five lines:
    #
    #     plain rule   (gradingPower = 1.0)      6 sharings  3.872437e-06    -14.89 %
    #                                           10 sharings  4.483107e-06     -1.47 %
    #                                           24 sharings  4.550138e-06      reference
    #     graded rule  (gradingPower = 2.0)      6 sharings  4.496795e-06     -1.17 %
    #                                           10 sharings  4.549816e-06     -0.007 %
    #                                           16 sharings  4.550136e-06     -0.00004 %
    #
    # The plain rule at 24 and the graded rule at 16 land on the SAME NUMBER to seven digits, from differently placed
    # nodes and differently weighted sums, so the integral itself is settled and the graded rule's Jacobian is right --
    # an error there could not reproduce the other rule's answer.  Ten graded sharings, which is what this branch uses,
    # reach that value to 7e-5.  The earlier "6 to 10 sharings moved the band by 25 %, so this is a LOWER BOUND" is
    # therefore WITHDRAWN:  of that 25 %, the quadrature was about 15 % (the plain rule's 6-sharing deficit above) and
    # the rest was the asymptotic-sine normalization inflating the slowest-electron node, which is why the convention
    # had to move with the mesh and not after it.
    # BUT CONVERGED IS NOT CORRECT, and the two must not be confused:  the sum is now being formed properly, the
    # gauge ratio of 20 is untouched by any of it, and the absolute scale remains unvalidated.
    #
end
#
setDefaults("print summary: close", "")
