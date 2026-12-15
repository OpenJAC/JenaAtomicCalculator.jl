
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
end
#
setDefaults("print summary: close", "")
