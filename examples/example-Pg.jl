println("Pg) Rayleigh scattering of X-rays on neon and xenon, in second order and in comparison with tabulated scattering factors.")

setDefaults("print summary: open", "zzz-PhotonScattering.sum")
setDefaults("unit: energy", "eV")

if  true
    # Last visit:  29-Dec-2026
    # Last successful:  29-Dec-2026 ... |f| = 10.440, 10.258 and 10.075 at 2, 4 and 8 keV
    #                   The date rests on the physics: the agreement with the tabulated scattering factors and that of both gauges.
    #
    # Branch a (NEON): Rayleigh scattering of photons with 100 eV to 8 keV, below and above the 1s threshold, with E1, M1, ... E6, M6.
    #
    #   WHAT TO EXPECT. All electrons move in one local potential, here that of the nucleus and the Dirac-Fock-Slater (DFS) field of the
    #   ground level. The amplitude is then the sum of the one-electron amplitudes of all occupied subshells, with the complete spectrum of
    #   this potential as intermediate levels. In forward direction, d sigma/d Omega = r_e^2 |f|^2 with r_e^2 = alpha^4 = 2.8357e-09 a.u.
    #   and f = f1 + i f2, for which tables exist (Henke et al., At. Data Nucl. Data Tables 54 (1993) 181). Far above all thresholds, the
    #   electrons scatter as free ones and |f| tends to 10. The form factor (example-Pd.jl) assumes this at all energies.
    #
    #   REPORT, 29-Dec-2026 (sigma in units of sigma_Thomson = 2.3755e-08 a.u.):
    #
    #       omega       |f|, forward               sigma
    #       [eV]       JAC      Henke        JAC      form factor
    #        100      8.556     8.614       73.17        99.95
    #        300      8.763     8.958       76.40        99.57
    #        600      7.997     8.178       62.58        98.30
    #       1000      9.507     9.240       86.32        95.43
    #       2000     10.440    10.458       92.34        84.03
    #       4000     10.258    10.270       61.36        57.47
    #       8000     10.075    10.106       27.79        26.86
    #
    #   From 2 keV on, |f| agrees with the tables to 0.3 %. The deviation of 2.9 % at 1000 eV comes from the position of the 1s threshold,
    #   which lies at 824 eV in the DFS potential but at 870 eV in experiment: at the same distance from the threshold, i.e. at 954 eV, JAC
    #   gives 9.216 instead of the tabulated 9.240. Below the threshold, JAC is up to 2.2 % too small. The form factor overestimates sigma
    #   by 57 % at 600 eV, where the 1s electrons scatter with opposite sign, and is 9 % too small at 2 keV.
    #
    #   Both gauges agree to 2e-5. A coarser mesh, a larger box (14 a.u.) and L = 7 change |f| by less than 1e-4, except for 8 keV, where
    #   L = 7 gives 10.091. Only the forward direction needs so many multipoles; sigma changes by less than 1e-4.
    #
    #   WHAT IS MISSING. The electrons do not respond to the field of each other. This matters for the outer shells of light atoms at low
    #   energies: the static polarizability of neon is 3.76 a.u. in the DFS potential, but 2.66 a.u. in experiment.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-7, h = 5.0e-2, hp = 1.5e-2, rbox = 8.0)
    nm         = Nuclear.Model(10.)
    configs    = [Configuration("1s^2 2s^2 2p^6")]
    level      = SelfConsistent.performSCF(configs, nm, grid, AsfSettings()).levels[1]
    potential  = Basics.add( Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, level) )
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(potential, AngularJ64(15//2), grid)
    multipoles = [EmMultipole(L, electric)  for L in 1:6  for electric in (true, false)]
    function rayleigh(approximation)
        scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                        process         = PhotonScattering.RayleighScattering(),   approximation  = approximation,
                        photonEnergies  = [100., 300., 600., 1000., 2000., 4000., 8000.],
                        multipoles      = multipoles,                              gauges         = [UseCoulomb, UseBabushkin],
                        polarThetas     = [0., 30., 60., 90., 120., 150., 180.] * pi/180,
                        gMultiplet      = gMultiplet )
        atom       = Atomic.Computation(Atomic.Computation(), name="Rayleigh scattering on neon", grid=grid, nuclearModel=nm,
                                        initialConfigs = configs, finalConfigs = configs, processSettings = scattering )
        return( perform(atom; output=true)[PhotonScattering.Settings] )
    end
    secondOrder = rayleigh(PhotonScattering.SecondOrderGreen())
    formFactor  = rayleigh(PhotonScattering.FormFactorApproximation())

    # Compare the forward scattering factor with the tabulated values of Henke et al. (1993), and the cross section with the form factor.
    alpha     = Defaults.getDefaults("alpha");    thomson = 8pi/3 * alpha^4
    tabulated = [8.614, 8.958, 8.178, 9.240, 10.458, 10.270, 10.106]
    println("\n  omega [eV]     |f|, forward:  JAC     Henke       sigma / sigma_Thomson:  JAC     form factor")
    for  (i, line) in enumerate(secondOrder)
        omega  = Defaults.convertUnits("energy: from atomic to eV", line.inPhotonEnergy)
        f      = sqrt(line.observables[1].dcs.Babushkin) / alpha^2
        values = [omega, f, tabulated[i], line.crossSection.Babushkin / thomson, formFactor[i].crossSection.Babushkin / thomson]
        println( join( lpad.(round.(values, digits=3), [12, 24, 10, 34, 16]) ) )
    end
    #
elseif  false
    # Last visit:  29-Dec-2026
    # Last successful:  29-Dec-2026 ... |f| = 50.639, 46.903, 51.854 and 53.894 at 2, 4, 6 and 8 keV
    #                   The date rests on the physics, as in branch a. It does not cover 500 eV, where JAC is 10 % too small.
    #
    # Branch b (XENON): the same for photons with 500 eV to 8 keV and with E1, M1, ... E8, M8. The run takes about 2 minutes.
    #
    #   WHAT TO EXPECT. The thresholds of the 3d (0.65 keV) and 2p, 2s electrons (4.7 to 5.3 keV, both in the DFS potential) lie in this
    #   range, and |f| falls in front of each of them. The tables contain a relativistic correction, i.e. they tend to 53.6 instead of 54.
    #
    #   REPORT, 29-Dec-2026 (sigma in units of sigma_Thomson = 2.3755e-08 a.u.):
    #
    #       omega       |f|, forward               sigma
    #       [eV]       JAC      Henke        JAC      form factor
    #        500     18.098    20.097       315.3       2877.0
    #       2000     50.639    50.428      2140.1       2451.0
    #       4000     46.903    47.142      1294.7       1847.6
    #       6000     51.854    51.634      1316.5       1430.7
    #       8000     53.894    54.178      1153.2       1134.8
    #
    #   From 2 keV on, |f| agrees with the tables to 0.5 %. At 500 eV, JAC is 10 % too small. About half of this comes from the 3d
    #   threshold, 646 eV in the DFS potential but 676 eV in experiment: at 470 eV, JAC gives 19.01. The rest is not explained; a response of the
    #   electrons to each other is missing in JAC. The form factor fails completely at 500 eV, where it is 9 times too large, and it is
    #   still 43 % too large at 4 keV, in front of the 2p threshold.
    #
    #   Angular distribution d sigma/d Omega in units of r_e^2:
    #
    #       theta [degrees]            0       30       60       90      120      150      180
    #       4 keV,  JAC             2199.9   1699.4    935.3    586.0    612.2    768.1    845.9
    #               form factor     2916.0   2290.6   1309.4    852.5    918.5   1176.5   1305.3
    #       8 keV,  JAC             2904.6   1810.2    826.5    472.0    461.9    557.9    606.7
    #               form factor     2916.0   1800.9    815.8    461.7    447.2    537.5    584.2
    #
    #   Both gauges agree to 4e-5. A larger box (14 a.u.) and a coarser mesh change |f| by less than 2e-4 up to 4 keV. L = 10 gives 51.871
    #   at 6 keV and 54.004 at 8 keV, but leaves sigma unchanged.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 7.0e-8, h = 5.0e-2, hp = 1.5e-2, rbox = 8.0)
    nm         = Nuclear.Model(54.)
    configs    = [Configuration("[Kr] 4d^10 5s^2 5p^6")]
    level      = SelfConsistent.performSCF(configs, nm, grid, AsfSettings()).levels[1]
    potential  = Basics.add( Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, level) )
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(potential, AngularJ64(21//2), grid)
    multipoles = [EmMultipole(L, electric)  for L in 1:8  for electric in (true, false)]
    function rayleigh(approximation)
        scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                        process         = PhotonScattering.RayleighScattering(),   approximation  = approximation,
                        photonEnergies  = [500., 2000., 4000., 6000., 8000.],
                        multipoles      = multipoles,                              gauges         = [UseCoulomb, UseBabushkin],
                        polarThetas     = [0., 30., 60., 90., 120., 150., 180.] * pi/180,
                        gMultiplet      = gMultiplet )
        atom       = Atomic.Computation(Atomic.Computation(), name="Rayleigh scattering on xenon", grid=grid, nuclearModel=nm,
                                        initialConfigs = configs, finalConfigs = configs, processSettings = scattering )
        return( perform(atom; output=true)[PhotonScattering.Settings] )
    end
    secondOrder = rayleigh(PhotonScattering.SecondOrderGreen())
    formFactor  = rayleigh(PhotonScattering.FormFactorApproximation())

    # Compare the forward scattering factor with the tabulated values of Henke et al. (1993), and the cross section with the form factor.
    alpha     = Defaults.getDefaults("alpha");    thomson = 8pi/3 * alpha^4
    tabulated = [20.097, 50.428, 47.142, 51.634, 54.178]
    println("\n  omega [eV]     |f|, forward:  JAC     Henke       sigma / sigma_Thomson:  JAC     form factor")
    for  (i, line) in enumerate(secondOrder)
        omega  = Defaults.convertUnits("energy: from atomic to eV", line.inPhotonEnergy)
        f      = sqrt(line.observables[1].dcs.Babushkin) / alpha^2
        values = [omega, f, tabulated[i], line.crossSection.Babushkin / thomson, formFactor[i].crossSection.Babushkin / thomson]
        println( join( lpad.(round.(values, digits=3), [12, 24, 10, 34, 16]) ) )
    end
    #
end
#
setDefaults("print summary: close", "")
