
println("Dd) Apply & test the PhotoRecombination module with ASF from an internally generated initial- and final-state multiplet.")

setDefaults("print summary: open", "zzz-PhotoRecombination.sum")
setDefaults("method: continuum, Galerkin")           ## setDefaults("method: continuum, Galerkin")  "method: continuum, asymptotic Coulomb"
setDefaults("method: normalization, Coulomb functions")   # the pure-sine normalization raises an error for several branches below
setDefaults("unit: energy", "eV")
setDefaults("unit: cross section", "barn")
setDefaults("unit: rate", "1/s")

## Each branch below defines its own grid, sized to its own electron-energy range: the continuum-orbital step size
## hp must satisfy 15*hp < (de Broglie wavelength at the highest electron energy used in that branch), or the
## Galerkin continuum orbitals become inaccurate (JAC raises an explicit "Improper grid" error if hp is too large;
## too small an hp, conversely, blows up the number of grid points and can exhaust memory -- pick just enough).

## BIORTHOGONAL TRANSFORMATION: deliberately NOT added to PhotoRecombination (2-Aug-2026), unlike PhotoEmission/
## PhotoExcitation/PhotoIonization. Per explicit physics judgement: radiative capture always proceeds into a
## VALENCE shell (the outermost open subshell of the recombined ion), which does not readily induce any relaxation
## of the deeper, already-closed core -- the core-relaxation non-orthogonality the bi-orthogonal method targets
## essentially does not arise here the way it does for a K-hole (PhotoEmission/PhotoIonization) or an excited
## valence-to-Rydberg jump (PhotoExcitation). No calcBiorthogonal field added to PhotoRecombination.Settings.

# WHICH NUMBERS IN THIS FILE ARE CURRENT: All six branches were re-run on 26-Dec-2026, and every number below is from these runs.
# They differ from all older ones for three reasons:
#   + The cross section is now averaged over the initial ion, 1/(2J_i+1); it had been divided by (2J_f+1) before. All values change by
#     (2J_f+1)/(2J_i+1), i.e. by 1/2 for the capture of 1s -> 1s^2, by 2 or 4 for the capture of 1s^2 into j = 1/2 or 3/2, and by 1/4 for
#     2p^5 -> 2p^6. The new values agree with PhotoIonization by detailed balance.
#   + All branches use Coulomb functions to normalize the continuum orbitals.
#   + The branches for Z = 54, 82 and 92 now use a finer mesh in a smaller box, and higher multipoles.

if  true
    # Last visit:  26-Dec-2026
    # Last successful:
    # Z=12, F-like 2p^5 -> Ne-like 2p^6 capture (electron into the 2p vacancy) at 10/30/50 eV, E1 + M1.
    #
    #   RESULT, 26-Dec-2026, with continuum orbitals normalized to Coulomb functions:
    #      E [eV]     Coulomb [barn]     Babushkin [barn]     Empirical.UsingJAC     Empirical.ScaledHydrogenic
    #       10           898.467             744.831                678.6                   195.4
    #       30           307.938             249.872                283.6                    50.9
    #       50           184.216             148.345                186.1                    25.0
    #   The Coulomb values agree with the mean-field estimate UsingJAC within 32, 9 and 1 %. The two gauges differ by 17-19 %.
    #
    #   The older values were too large by 4.3-5.5 for two reasons: The cross section was divided by (2J_f+1) = 1 instead of
    #   (2J_i+1) = 4 until 26-Dec-2026, and the pure-sine normalization cannot be used for these slow electrons.
    #   beta_1 is of order 1e-4 to 1e-3, as expected for an E1-M1 interference at Z=12; beta_3 and beta_4 vanish exactly, since two
    #   L=1 multipoles cannot couple to nu = 3 or 4.
    gridDd1 = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.6e-2, rbox = 10.0)
    pSettings = PhotoRecombination.Settings(PhotoRecombination.Settings(), multipoles = [E1, M1], gauges = [UseCoulomb, UseBabushkin],
                                            electronEnergies = [10., 30., 50.], calcTotalCs = true, calcAnisotropy = true, printBefore = true,
                                            maxKappa = 3, lineSelection = LineSelection(true, indexPairs=[(1,1)]) )

    wa = Atomic.Computation(Atomic.Computation(), name="Z12-FtoNe", grid=gridDd1, nuclearModel=Nuclear.Model(12.),
                            initialConfigs  = [Configuration("1s^2 2s^2 2p^5"), Configuration("1s^2 2s 2p^6") ],
                            finalConfigs    = [Configuration("1s^2 2s^2 2p^6")],
                            processSettings = pSettings)

    wb = perform(wa)
    #
elseif  false
    # Last visit:  26-Dec-2026
    # Last successful:  26-Dec-2026 -- 6-7 % below half of the Stobbe value, as expected from screening; the gauges agree within 3-5 %
    # Z=18 (Ar), H-like 1s -> He-like 1s^2: K-shell radiative recombination at 1/10/100/1000/10000 eV.
    #
    #   RESULT, 26-Dec-2026:
    #      E [eV]     Coulomb [barn]     Babushkin [barn]     half of Stobbe(1s), Z=18
    #          1         3.48941e5          3.37974e5               3.699e5
    #         10         3.48435e4          3.37452e4               3.694e4
    #        100         3.43463e3          3.32317e3               3.645e3
    #       1000         3.00616e2          2.88771e2               3.210e2
    #      10000         1.30509e1          1.24444e1               1.405e1
    #   One of the two 1s states is already occupied, and hence half of the cross section of the bare ion is expected. The values lie
    #   6-7 % below this non-relativistic estimate at all energies, as expected for the screening by the other 1s electron. The two
    #   gauges differ by 3-5 %.
    # Comparison: Ichihara & Eichler, Atomic Data and Nuclear Data Tables 74 (2000) 1; not yet made.
    gridDd2 = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.8e-2, rbox = 10.0)
    pSettings = PhotoRecombination.Settings(PhotoRecombination.Settings(), multipoles = [E1, M1, E2, M2], gauges = [UseCoulomb, UseBabushkin],
                                            electronEnergies = [1., 10., 100., 1000., 10000.], calcTotalCs = true, printBefore = true, maxKappa = 4 )

    wa = Atomic.Computation(Atomic.Computation(), name="Z18-Kshell", grid=gridDd2, nuclearModel=Nuclear.Model(18.),
                            initialConfigs   = [Configuration("1s")],
                            finalConfigs     = [Configuration("1s^2")],
                            processSettings  = pSettings )

    wb = perform(wa)
    #
elseif  false
    # Last visit:  26-Dec-2026
    # Last successful:  26-Dec-2026 -- the gauges agree within 1-4 %; the cross sections decrease as 1/E near threshold
    # Z=18 (Ar), He-like 1s^2 -> Li-like: L/M-shell radiative recombination, i.e. capture into 2s, 2p, 3s, 3p or 3d.
    #
    #   RESULT, 26-Dec-2026, sum over all final levels:
    #      E [eV]     Coulomb [barn]     Babushkin [barn]
    #          1         5.57523e5          5.37844e5
    #         10         5.50833e4          5.31223e4
    #        100         4.93714e3          4.74923e3
    #       1000         2.62473e2          2.50949e2
    #      10000         5.26948e0          5.20789e0
    #   The two gauges differ by 1-4 %. Near threshold, the cross sections decrease as 1/E.
    # Comparison: Ichihara & Eichler, Atomic Data and Nuclear Data Tables 74 (2000) 1; not yet made.
    gridDd3 = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.8e-2, rbox = 10.0)
    pSettings = PhotoRecombination.Settings(PhotoRecombination.Settings(), multipoles = [E1, M1, E2, M2], gauges = [UseCoulomb, UseBabushkin],
                                            electronEnergies = [1., 10., 100., 1000., 10000.], calcTotalCs = true, printBefore = true, maxKappa = 4 )

    wa = Atomic.Computation(Atomic.Computation(), name="Z18-LMshell", grid=gridDd3, nuclearModel=Nuclear.Model(18.),
                            initialConfigs   = [Configuration("1s^2")],
                            finalConfigs     = [Configuration("1s^2 2s"), Configuration("1s^2 2p"),
                                                Configuration("1s^2 3s"), Configuration("1s^2 3p"), Configuration("1s^2 3d")],
                            processSettings  = pSettings )

    wb = perform(wa)
    #
elseif  false
    # Last visit:  26-Dec-2026
    # Last successful:  26-Dec-2026 -- converged in mesh, box, multipoles and partial waves; the gauges agree within 0.6 %
    # Z=92 (U), He-like 1s^2 -> Li-like 1s^2 2s: capture into 2s at given ion energies.
    #
    #   RESULT, 26-Dec-2026, for the electron energies 1.196/11.96/119.6 keV; the two gauges agree within 0.6 %:
    #      Coulomb       2239.29     218.715     13.9928  barn
    #      Babushkin     2245.42     218.839     13.9157  barn
    #   Converged to 1e-4 or better with regard to mesh, box, multipoles (up to E6, M6) and partial waves.
    #
    #   A bare ion is written with an empty shell, e.g. Configuration("2s^0"); this must be the shell into which the electron is captured,
    #   since the subshells of the initial levels must agree with the first ones of the final levels.
    # Comparison: Fritzsche, Phys. Rev. A 72, 012704 (2005); Ichihara & Eichler, Atomic Data and Nuclear Data Tables 74 (2000) 1.
    gridDd4 = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.12e-2, rbox = 5.0)
    pSettings = PhotoRecombination.Settings(PhotoRecombination.Settings(), multipoles = [E1, M1, E2, M2, E3, M3, E4, M4], gauges = [UseCoulomb, UseBabushkin],
                                            ionEnergies = [2.18, 21.8, 218.0], useIonEnergies = true, calcTotalCs = true, printBefore = true, maxKappa = 5 )

    wa = Atomic.Computation(Atomic.Computation(), name="Z92-2s", grid=gridDd4, nuclearModel=Nuclear.Model(92.),
                            initialConfigs  = [Configuration("1s^2")],
                            finalConfigs    = [Configuration("1s^2 2s")],
                            processSettings = pSettings )

    wb = perform(wa)
    #
elseif  false
    # Last visit:  26-Dec-2026
    # Last successful:  26-Dec-2026 -- the gauges agree within 1.5 %; converged at 10 and 100 keV, about 1 % is missing at 500 keV
    # Z=54 (Xe), H-like 1s -> He-like 1s^2: K-shell radiative recombination at 10/100/500 keV.
    #
    #   RESULT, 26-Dec-2026, with all multipoles up to E7, M7; the two gauges agree within 1.5 %:
    #      Coulomb       272.825     11.1668     0.614035  barn
    #      Babushkin     269.444     11.0046     0.610126  barn
    #   The higher multipoles are essential at 500 keV, where the Coulomb cross section increases with the largest rank L as
    #      L = 2: 0.3590,  3: 0.4812,  4: 0.5528,  5: 0.5893,  6: 0.6064,  7: 0.6140  barn.
    #   About 1 % is still missing for L = 7 at 500 keV, but less than 1e-4 at 100 keV. E1, M1, E2, M2 alone, as used before, give only
    #   58 % of the converged value at 500 keV. The old mesh (hp = 0.15e-2) was too coarse as well for this energy.
    # Comparison: Ichihara & Eichler, Atomic Data and Nuclear Data Tables 74 (2000) 1; not yet made.
    gridDd5 = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.05e-2, rbox = 3.0)
    multipoles = [EmMultipole(L, electric)  for  L in 1:7  for  electric in (true, false)]
    pSettings = PhotoRecombination.Settings(PhotoRecombination.Settings(), multipoles = multipoles, gauges = [UseCoulomb, UseBabushkin],
                                            electronEnergies = [10000., 100000., 500000.], calcTotalCs = true, printBefore = true, maxKappa = 8 )

    wa = Atomic.Computation(Atomic.Computation(), name="Z54-Kshell", grid=gridDd5, nuclearModel=Nuclear.Model(54.),
                            initialConfigs   = [Configuration("1s")],
                            finalConfigs     = [Configuration("1s^2")],
                            processSettings  = pSettings )

    wb = perform(wa)
    #
elseif  false
    # Last visit:  26-Dec-2026
    # Last successful:  26-Dec-2026 -- the gauges agree within 0.9 %; converged at 10 and 100 keV, about 1 % is missing at 500 keV
    # Z=82 (Pb), H-like 1s -> He-like 1s^2: K-shell radiative recombination at 10/100/500 keV.
    #
    #   RESULT, 26-Dec-2026, with all multipoles up to E7, M7; the two gauges agree within 0.9 %:
    #      Coulomb       662.586     41.9559     3.56559  barn
    #      Babushkin     658.255     41.5864     3.54504  barn
    #   The higher multipoles are essential at 500 keV, where the Coulomb cross section increases with the largest rank L as
    #      L = 2: 2.168,  3: 2.855,  4: 3.245,  5: 3.439,  6: 3.527,  7: 3.566  barn.
    #   About 1 % is still missing for L = 7 at 500 keV, but less than 1e-4 at 100 keV. E1, M1, E2, M2 alone, as used before, give only
    #   60 % of the converged value at 500 keV. The old mesh (hp = 0.15e-2) was too coarse as well for this energy.
    # Comparison: Ichihara & Eichler, Atomic Data and Nuclear Data Tables 74 (2000) 1; not yet made.
    gridDd6 = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.05e-2, rbox = 3.0)
    multipoles = [EmMultipole(L, electric)  for  L in 1:7  for  electric in (true, false)]
    pSettings = PhotoRecombination.Settings(PhotoRecombination.Settings(), multipoles = multipoles, gauges = [UseCoulomb, UseBabushkin],
                                            electronEnergies = [10000., 100000., 500000.], calcTotalCs = true, printBefore = true, maxKappa = 8 )

    wa = Atomic.Computation(Atomic.Computation(), name="Z82-Kshell", grid=gridDd6, nuclearModel=Nuclear.Model(82.),
                            initialConfigs   = [Configuration("1s")],
                            finalConfigs     = [Configuration("1s^2")],
                            processSettings  = pSettings )

    wb = perform(wa)
    #
end
#
setDefaults("print summary: close", "")
