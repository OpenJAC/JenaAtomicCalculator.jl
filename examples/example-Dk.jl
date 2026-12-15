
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
setDefaults("method: normalization, pure sine")      # setDefaults("method: normalization, Ong-Russek")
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
    raSettings = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], raGreen, 2, 1, true, CoulombInteraction(), 
                                         LineSelection(true, indexPairs=[(1,1)]))

    wa = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger", grid=grid, nuclearModel=Nuclear.Model(10.), 
                            initialConfigs=[Configuration("1s 2s^2 2p^6")],
                            finalConfigs  =[Configuration("1s^2 2s^2 2p^4")], 
                            processSettings = raSettings )

    wb = perform(wa)
    # Computed 15-Dec-2026, NOT a validated claim:  E_i - E_f = 8.1069e+02 eV, which is the K-LL Auger electron energy
    # and the upper edge of the photon band, correctly below the Ne K-alpha line at 848.6 eV.  Total rate
    # 4.21729e-06 (Coulomb) against 1.41451e-07 (Babushkin) a.u.  The Babushkin figure is the plausible one -- roughly
    # 2 % of the Ne K-alpha radiative rate, which is the order the literature gives for this process -- while the two
    # gauges disagree by a factor of about 30, so the second-order sum is not converged at three damped-CI layers and
    # maxKappa = 1.  That factor, not the absolute scale, is the first thing to understand about this module.
    #
elseif true
    # Last visit:  15-Dec-2026
    # Last successful:  unknown ...
    # The energy-sharing BAND itself:  the same decay resolved over four sharings and into the two K-LL/K-LM final
    # configurations, which is what makes the continuous photon spectrum visible rather than a single rate.
    # `raGreen` is produced by branch (a) of this file.
    if  !@isdefined(raGreen)   error("Run branch (a) of this file first; it defines `raGreen`.")   end
    raSettings = RadiativeAuger.Settings([E1], [JAC.UseBabushkin], raGreen, 4, 1, false, CoulombInteraction(), 
                                         LineSelection(true, indexPairs=[(1,1), (1,2)]))

    wa = Atomic.Computation(Atomic.Computation(), name="Ne radiative Auger band", grid=grid, nuclearModel=Nuclear.Model(10.), 
                            initialConfigs=[Configuration("1s 2s^2 2p^6")],
                            finalConfigs  =[Configuration("1s^2 2s^2 2p^4"), Configuration("1s^2 2s 2p^5")], 
                            processSettings = raSettings )

    wb = perform(wa)
    # Computed 15-Dec-2026, NOT a validated claim:  the Babushkin differential rate over the four sharings of the
    # 2p^4 final configuration rises from 8.79545e-13 at omega = 5.6287e+01 eV through 1.12742e-10 and 2.74944e-09
    # to 8.85162e-08 at omega = 7.5439e+02 eV -- four orders of magnitude, piling up at the high-energy edge of the
    # band, which is the shape a radiative-Auger satellite must have.  The Coulomb column is zero throughout because
    # only UseBabushkin was requested;  that is Basics.channelGauges doing its work, not a missing amplitude.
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
    raSettings = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], raGreen, 10, 1, false, CoulombInteraction(),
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
    # Computed 15-Dec-2026, NOT a validated claim, and the most informative run this file contains:
    #   K-alpha diagram rate      Coulomb 1.66708e-04,  Babushkin 1.72880e-04  a.u.
    #   K-LL radiative Auger      Coulomb 1.06323e-04,  Babushkin 5.35269e-06  a.u.
    #   ratio                     Coulomb 6.378e-01,    Babushkin 3.096e-02
    # THE DIAGRAM HALF IS RIGHT, which is what makes the rest readable:  1.72880e-04 a.u. is a radiative width of
    # 4.7e-03 eV, against a K fluorescence yield of 0.018 times a Ne K width of some 0.25 eV, i.e. 4.5e-03 eV -- about
    # 5 % apart -- and the two gauges agree with each other to 3.7 %.  So the one-photon operator and the gauge
    # machinery are sound here, and whatever is wrong is wrong in the SECOND-ORDER SUM.
    # THE BABUSHKIN YIELD OF 3.1 % is the right order:  measured light-element yields are 1e-3 .. 1e-2, krypton's K-MM
    # is 0.77 % of its K-alpha_1,3, and Kostroun and Baptista's argon K-MM is 4 % of K-beta_1,3.
    # THE COULOMB COLUMN IS UNPHYSICAL and must not be used:  a satellite cannot carry 64 % of its parent line.  That is
    # a stronger statement than "the gauges disagree", and it is the concrete form of the module's STATUS warning.
    # AND THE SHARING QUADRATURE IS NOT CONVERGED EITHER, so the yield above is a LOWER BOUND:  going from 6 to 10
    # sharings raised the Babushkin band from 4.27372e-06 to 5.35269e-06 a.u., a rise of 25 %, while the K-alpha half
    # stayed identical to every digit.  A Gauss-Legendre rule on a linear omega mesh under-resolves an integrand that
    # climbs four orders of magnitude toward its edge;  a mesh that clusters near the edge is what this needs.
    #
end
#
setDefaults("print summary: close", "")
