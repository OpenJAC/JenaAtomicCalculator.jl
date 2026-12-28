
println("Fg) Cascade.RadiativeRecombinationScheme: radiative recombination of helium-like carbon.")

using JLD2, Printf
#
setDefaults("method: continuum, Galerkin")              ## NOT "asymptotic Coulomb" -- see the note below
setDefaults("method: normalization, Coulomb functions") # NOT "pure sine" -- see the note below
setDefaults("unit: energy", "eV")

## The grid is that of example-Dd.jl branch b, which is the validated radiative-recombination case: hp must be
## small enough that 15*hp stays below the de Broglie wavelength at the highest electron energy used.
grid = Radial.Grid(Radial.Grid(false); rnt = 4.0e-6, h = 5.0e-2, hp = 0.6e-2, rbox = 10.0)


# REWRITTEN 06-Aug-2026, second file of Stage 2. The previous content of this file was an expansion-opacity
# script, which belongs to Fk and was copied there first (see the header of example-Ff.jl for the one-place
# shift of the whole F-series). The radiative-recombination material that used to sit in Ff -- a
# RrRateCoefficients run for Li-like iron with capture into n = 2..8 -- was the right SCHEME in the wrong
# file; it is superseded here by a case small enough to iterate on.
#
# RADIATIVE RECOMBINATION is the simplest of the recombination processes: a free electron is captured and a
# photon is emitted in one step, with no intermediate resonance. It is therefore non-resonant and varies
# smoothly with the electron energy -- the exact opposite of the dielectronic recombination of example-Ff.jl,
# and the two together make up the total recombination rate of an ion.
#
# TWO REAL BUGS, both fixed 06-Aug-2026 while writing this file, and the RR rate coefficients could not be
# computed at all before them:
#   (1) Cascade.simulateRrRateCoefficients read the line list as
#           simulation.computationData[1]["results"]["photo-recombination line data:"].linesR
#       but Cascade.Data carries its lines in the field `lines`.  `.linesR` has not existed since that struct
#       was generalised, so EVERY call raised a FieldError.  The path was simply dead.
#   (2) With that repaired the simulation ran and returned exactly zero at every temperature.  The summation
#       filtered the lines with a HARD-WIRED initial symmetry,
#           if  LevelSymmetry(line.initialLevel.J, line.initialLevel.parity) != LevelSymmetry(AngularJ64(1), Basics.plus)
#               continue    end
#       i.e. it kept only J^P = 1+ initial levels -- a leftover from one particular test case.  Every ion with
#       a closed-shell (0+) ground state, which includes the He-like ion here, had all of its lines discarded
#       and produced a rate coefficient of exactly 0.0000e+00 without any warning.  The filter now uses the
#       symmetry taken from the data, which is also the one the table header announces.
# Both live in module-Cascade-inc-simulations.jl.  Note that this scheme does NOT share the hard-wired-
# multipole defect of the photo-excitation and dielectronic-recombination schemes: it passes
# scheme.multipoles to PhotoRecombination.Settings correctly.  Its scheme.minPhotonEnergy, however, is read
# nowhere, and seven "@show" statements remain in module-Cascade-inc-photorecombination.jl.
#
# THE NUMERICAL POINT OF THIS FILE, which turned out to matter more than any of the above. The free-electron
# energies are placed on a Gauss-Legendre grid over [0, maxFreeElectronEnergy] with NoFreeElectronEnergies
# points, and the SAME grid is then used for every temperature. A rate coefficient is an integral of
# sigma(E) E exp(-E/kT) over that grid, so the grid has to resolve the Maxwellian peak at ~kT AND extend
# well beyond it. Branch c shows what happens when it does not: four points are too few at 1e5 K by a factor 7,
# and a grid that stops at 500 eV loses 27 % at 1e7 K. Treat maxFreeElectronEnergy and NoFreeElectronEnergies as
# physical parameters to be chosen per temperature range, not as technical defaults.
#
# ASYMPTOTIC COULOMB versus GALERKIN -- the lesson of this file, and it applies to the whole F-series.
# This file was first written with setDefaults("method: continuum, asymptotic Coulomb"), copied from the
# headers of the older example files. With that setting alpha^RR came out almost INDEPENDENT of temperature
# (2.60e-15, 2.61e-15, 2.14e-15 at 1e6, 3e6, 1e7 K), which radiative recombination must never be. That sent a
# long hunt through the energy-grid units, the quadrature range and finally a suspected missing 1/E factor in
# PhotoRecombination.computeCrossSectionForMultipoles -- all of them wrong turns. The cause was the continuum
# method alone. Measured on one and the same carbon case, sigma [barn] at E = 20, 100, 500, 2000 eV:
#       asymptotic Coulomb, coarse grid :  1.73    0.52    1.45    0.47      erratic, essentially flat
#       asymptotic Coulomb, fine grid   :  1.46    0.56    1.52    0.48      still erratic
#       Galerkin, fine grid             : 176.6   27.9     3.57    0.364     clean, ~ E^-1.33
# Only the Galerkin form reproduces the E^-1.3 fall-off that example-Dd.jl validated against Stobbe and
# against Ichihara & Eichler, ADNDT (2000). Asymptotic Coulomb matches the orbital to an analytic Coulomb
# form outside a matching radius, which is defensible when the residual potential really is Coulombic where
# the matrix element has weight -- a bare-nucleus K-shell case. For capture into a VALENCE shell of a
# low-charge ion the matrix element draws its weight from the core region, where that assumption fails.
# USE GALERKIN for any cascade scheme with a continuum electron, together with a grid whose hp satisfies
# 15*hp < the de Broglie wavelength at the highest electron energy of the run.
#
# THREE CORRECTIONS OF 27-Dec-2026. All rate coefficients which this file quoted before were wrong:
#   (1) PURE-SINE NORMALIZATION assumes that the electron is already free at the end of the box. A slow electron in the field of C^4+ is
#       not: the cross sections were too large by a factor 2-3 at 2.65 eV, by about 20 % at 33 eV and by less than 2 % at 500 eV. Coulomb
#       functions are exact at any radius, and the orbitals agree to 7 digits in boxes of 10 and 25 a.u.
#   (2) lValues = [0,1] omits the d_5/2 partial wave, and the capture into 2p_3/2 was then too small by a factor 9 at 1e5 K. For capture
#       into a shell l, the partial waves up to l+1 are needed, i.e. [0,1,2] for 2s and 2p.
#   (3) In the approach AverageSCA, the 2p orbital was taken as hydrogenic for the bare nucleus (bound by 4.50 instead of 2.07 a.u.). It
#       is now solved in the field of the initial ion, see Cascade.generateOrbitalsForIon.
# A non-relativistic hydrogenic calculation for Z = 4 without JAC gives 4.11e-13 and 7.98e-14 cm^3/s at 1e5 and 1e6 K for the capture into
# 2s + 2p; branches b and c give 4.69e-13 and 9.74e-14 in Coulomb gauge. The 1s^2 core is not a point charge, so that some excess is
# expected.
# The factor 22-37 against the empirical estimate, found earlier in branch d, was NOT a problem of the cascade: the empirical value was
# computed with the binding energy of the neutral atom, and only for the capture into 2s.


if  true
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ... to be judged again after these corrections. Two steps and 12 Rec lines; the photon energies minus the
    #                  electron energies are 64.40 eV (2s) and 56.36 eV (2p) against 64.49 and 56.49 eV from experiment.
    #                  Cross sections [barn] at 34.7, 165.0, 335.0 and 465.3 eV, Coulomb gauge:
    #                      capture into 2p_1/2    98.28    6.979   1.605   0.772      Babushkin lower by 12, 23, 26, 25 %
    #                      capture into 2p_3/2   196.30   13.929   3.201   1.540      twice the values of 2p_1/2, as it should be
    #
    # Branch a: REFERENCE AND SMOKE CASE -- radiative recombination of He-like C (1s^2) into the n = 2 shells,
    #   giving Li-like C. Two steps and 12 Rec lines; the cheapest branch of the whole series and an obvious
    #   smoke-test candidate.
    setDefaults("print summary: open", "zzz-Cascade-Fg-reference.sum")

    name   = "Radiative recombination of He-like C into n = 2"
    scheme = Cascade.RadiativeRecombinationScheme([E1], [0,1,2], 4, 500.0, 0., 0., [Shell("2s"), Shell("2p")])
    wa     = Cascade.Computation(Cascade.Computation(); name=name, nuclearModel=Nuclear.Model(6.), grid=grid,
                                 approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s^2")] )
    println(wa)
    wb = perform(wa; output=true, outputToFile=false)
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ... to be judged again. alpha^RR = 9.7432e-14, 3.8026e-14, 1.1798e-14 cm^3/s (Coulomb) at 1e6, 3e6, 1e7 K,
    #                  and 9.1501e-14, 3.5179e-14, 1.0867e-14 cm^3/s (Babushkin), i.e. the gauges agree within 6 - 8 %.
    #
    # Branch b: RR PLASMA RATE COEFFICIENTS -- the observable, and the path that both bugs above had blocked.
    #   The grid is chosen deliberately here rather than left at the branch-a default: 32 points up to
    #   5000 eV, which is ~6 kT at the highest temperature requested. See branch c for why.
    setDefaults("print summary: open", "zzz-Cascade-Fg-rates.sum")

    scheme = Cascade.RadiativeRecombinationScheme([E1], [0,1,2], 32, 5000.0, 0., 0., [Shell("2s"), Shell("2p")])
    wa     = Cascade.Computation(Cascade.Computation(); name="RR of He-like C", nuclearModel=Nuclear.Model(6.),
                                 grid=grid, approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s^2")] )
    wb     = perform(wa; output=true, outputToFile=false)
    #
    temps  = [1.0e6, 3.0e6, 1.0e7]
    prop   = Cascade.RrRateCoefficients(1, temps, [E1], LevelSelection(), Configuration[])
    simu   = Cascade.Simulation(Cascade.Simulation(); name="RR rate coefficients for He-like C",
                                computationData=Dict{String,Any}[ Dict{String,Any}("results" => wb) ],
                                property=prop, settings=Cascade.SimulationSettings(false, false, 0.) )
    println(simu)
    wd = perform(simu; output=true)
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ... to be judged again. alpha^RR [cm^3/s], Coulomb gauge, kT = 8.6, 86 and 862 eV:
    #                      points  E_max     T = 1e5       T = 1e6       T = 1e7
    #                         4     500     6.4778e-14    9.5148e-14    8.6323e-15
    #                        16     500     4.6946e-13    9.7348e-14    8.6666e-15
    #                        24    2000     4.6884e-13    9.7433e-14    1.1557e-14
    #                        32    5000     4.6312e-13    9.7432e-14    1.1798e-14
    #                        48    5000     4.6946e-13    9.7432e-14    1.1798e-14
    #                  Four points are too few at 1e5 K (a factor 7), and 500 eV are too short at 1e7 K (27 % too low). The last grid is
    #                  converged at all three temperatures. The scatter at 1e5 K, which this branch showed before, came from the
    #                  pure-sine normalization and not from the grid.
    #
    # Branch c: THE FREE-ELECTRON ENERGY GRID -- the branch that decides whether any number above is worth
    #   quoting. The same rate coefficients are recomputed on a sequence of Gauss-Legendre grids of growing
    #   size and reach. Two separate effects are visible and they pull in opposite directions: too few points
    #   fails to resolve the Maxwellian peak near kT, while too small a maxFreeElectronEnergy truncates the
    #   exponential tail. A single grid has to satisfy both at every temperature requested, which is exactly
    #   what it cannot do over a wide range.
    setDefaults("print summary: open", "zzz-Cascade-Fg-grid.sum")

    temps = [1.0e5, 1.0e6, 1.0e7]
    function rrAlphas(nE, eMax)
        scheme = Cascade.RadiativeRecombinationScheme([E1], [0,1,2], nE, eMax, 0., 0., [Shell("2s"), Shell("2p")])
        wa = Cascade.Computation(Cascade.Computation(); name="RR", nuclearModel=Nuclear.Model(6.), grid=grid,
                                 approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s^2")] )
        wb = redirect_stdout(devnull) do;  perform(wa; output=true, outputToFile=false)  end
        prop = Cascade.RrRateCoefficients(1, temps, [E1], LevelSelection(), Configuration[])
        simu = Cascade.Simulation(Cascade.Simulation(); name="RR", property=prop,
                                  computationData=Dict{String,Any}[ Dict{String,Any}("results" => wb) ],
                                  settings=Cascade.SimulationSettings(false, false, 0.) )
        wd = redirect_stdout(devnull) do;  perform(simu; output=true)  end
        return( [x.Coulomb for x in wd[ResultKeys.SimulationData]] )
    end
    println("\n  RR rate coefficients [cm^3/s] against the free-electron energy grid")
    println("  ---------------------------------------------------------------------------")
    println("    points   E_max [eV]      T = 1e5         T = 1e6         T = 1e7")
    for  (nE, eMax)  in  [(4, 500.0), (16, 500.0), (24, 2000.0), (32, 5000.0), (48, 5000.0)]
        a = rrAlphas(nE, eMax)
        println("   ", @sprintf("%5d   %9.1f    %12.4e    %12.4e    %12.4e", nE, eMax, a[1], a[2], a[3]))
    end
    println("  ---------------------------------------------------------------------------")
    println("    kT is 8.6 eV, 86 eV and 862 eV at these three temperatures.")
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  28-Dec-2026
    # Last successful:  28-Dec-2026 ... two independent methods agree within 2 to 19 % for the same capture channels, and both decrease
    #                  with the temperature in the same way:
    #
    #     T [K]       cascade       empirical     ratio       (28-Dec-2026, capture into 2s + 2p, cm^3/s, Coulomb gauge)
    #    1.0e+06     9.7432e-14     9.8990e-14     0.984
    #    3.0e+06     3.8026e-14     3.6133e-14     1.052
    #    1.0e+07     1.1798e-14     9.9536e-15     1.185
    #
    # Branch d: COMPARISON WITH AN EMPIRICAL RATE COEFFICIENT -- the counterpart of branch e of example-Ff.jl.
    #   Empirical.photorecombinationPlasmaAlpha with a ScaledHydrogenic() approximation gives the RR rate
    #   coefficient for capture into a given shell, so it can be compared shell by shell with the cascade.
    #   Both columns contain the capture into 2s and 2p only, and hence lie below the total RR coefficient.
    setDefaults("print summary: open", "zzz-Cascade-Fg-empirical.sum")
    setDefaults("nuclear: charge", 6.)

    temps  = [1.0e6, 3.0e6, 1.0e7]
    scheme = Cascade.RadiativeRecombinationScheme([E1], [0,1,2], 32, 5000.0, 0., 0., [Shell("2s"), Shell("2p")])
    wa     = Cascade.Computation(Cascade.Computation(); name="RR of He-like C", nuclearModel=Nuclear.Model(6.),
                                 grid=grid, approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s^2")] )
    wb     = redirect_stdout(devnull) do;  perform(wa; output=true, outputToFile=false)  end
    prop   = Cascade.RrRateCoefficients(1, temps, [E1], LevelSelection(), Configuration[])
    simu   = Cascade.Simulation(Cascade.Simulation(); name="RR", property=prop,
                                computationData=Dict{String,Any}[ Dict{String,Any}("results" => wb) ],
                                settings=Cascade.SimulationSettings(false, false, 0.) )
    wd     = redirect_stdout(devnull) do;  perform(simu; output=true)  end
    #
    fac = Defaults.convertUnits("length: from atomic to cm", 1.0)^3 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    println("\n  Radiative recombination of He-like C into n = 2 [cm^3/s]")
    println("  ------------------------------------------------------------------")
    println("      T [K]         cascade         empirical        ratio")
    for  (i, T)  in  enumerate(temps)
        Tau  = Defaults.convertUnits("temperature: from Kelvin to (Hartree) units", T)
        aEmp = fac * sum( Empirical.photorecombinationPlasmaAlpha(Distribution.ElectronMaxwell(Tau), Distribution.PhotonVacuumField(0.),
                                                                  Configuration("1s^2"), Configuration("1s^2 " * sh))  for sh in ("2s", "2p") )
        aCas = wd[ResultKeys.SimulationData][i].Coulomb
        println("   ", @sprintf("%9.1e     %12.4e     %12.4e     %7.3f", T, aCas, aEmp, aCas/aEmp))
    end
    println("  ------------------------------------------------------------------")
    setDefaults("print summary: close", "")
    #
end
