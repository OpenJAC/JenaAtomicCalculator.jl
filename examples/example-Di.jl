
println("Di) Test of the DoubleAutoIonization module: simultaneous emission of two electrons in the decay of an inner-shell vacancy.")

setDefaults("print summary: open", "zzz-DoubleAutoIonization.sum")
setDefaults("unit: rate", "1/s")
setDefaults("unit: energy", "eV")


# All electrons move in one local potential that has to be given; it is taken here from an ion that remains after the decay. The rates
# depend on this choice, and other potentials should be tried in order to estimate the uncertainty.
function potentialOfIon(config::String, nm::Nuclear.Model, grid::Radial.Grid)
    level = SelfConsistent.performSCF([Configuration(config)], nm, grid, AsfSettings()).levels[1]
    return( Basics.add(Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, level)) )
end


if  true
    # Last visit:  30-Dec-2026
    # Last successful:  unknown ...
    # Double Auger decay of the 1s 2s^2 2p^2  ^2D_5/2 and ^2P_1/2 levels of C^+ into 1s^2 2l (a few minutes)
    # Results:        ^2D  4.73e12 1/s,  ^2P  2.78e12 1/s    with the potential of 1s^2 2s
    #                      5.66e12           3.46e12         with the potential of 1s^2
    # Measurement:         3.85(40)e12       2.44(26)e12     (arXiv:1809.08452)
    nm           = Nuclear.Model(6.)
    grid         = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 12.0)
    potential    = potentialOfIon("1s^2 2s", nm, grid)
    daSettings   = DoubleAutoIonization.Settings(DoubleAutoIonization.Settings(); potential=potential, NoEnergySharings=4, maxKappa=5,
                                                 lineSelection=LineSelection(true, indexPairs=[(5,0), (6,0)]))
    # 1s 2p^4 mixes strongly with 1s 2s^2 2p^2
    wa = Atomic.Computation(Atomic.Computation(), name="Double Auger decay of C^+ 1s 2s^2 2p^2", grid=grid, nuclearModel=nm,
                            initialConfigs  = [Configuration("1s 2s^2 2p^2"), Configuration("1s 2p^4")],
                            finalConfigs    = [Configuration("1s^2 2s"), Configuration("1s^2 2p")],
                            processSettings = daSettings )
    wb = perform(wa)
    #
elseif true
    # Last visit:  30-Dec-2026
    # Last successful:  unknown ...
    # Double Auger decay of 1s photoionized neon into all levels of 1s^2 (2s 2p)^5 (about 20 minutes)
    # Results:        1.53e13 1/s = 5.4 % of all decays    with the potential of 1s^2 2s^2 2p^5
    #                 1.72e13 1/s = 4.9 % of all decays    with the potential of 1s^2 2s^2 2p^4 and maxKappa = 4
    # Measurement:    5.7(5) % of all decays, including the decay in two steps (cited in arXiv:2407.07426)
    nm           = Nuclear.Model(10.)
    grid         = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.5e-2, rbox = 10.0)
    # The level 2s^0 2p^6 of Ne^2+ is bound against the emission of a further electron by 3.7 eV. This is so also with the potential of
    # 1s^2 2s^2 2p^5; with that of 1s^2 2s^2 2p^3 it is not, and the computation is refused because of the decay in two steps.
    potential    = potentialOfIon("1s^2 2s^2 2p^5", nm, grid)
    daSettings   = DoubleAutoIonization.Settings(DoubleAutoIonization.Settings(); potential=potential, NoEnergySharings=4, maxKappa=5)
    wa = Atomic.Computation(Atomic.Computation(), name="Double Auger decay of 1s photoionized neon", grid=grid, nuclearModel=nm,
                            initialConfigs  = [Configuration("1s 2s^2 2p^6")],
                            finalConfigs    = [Configuration("1s^2 2s^2 2p^3"), Configuration("1s^2 2s 2p^4"), Configuration("1s^2 2p^5")],
                            processSettings = daSettings )
    wb = perform(wa)
    #
end
#
setDefaults("print summary: close", "")


