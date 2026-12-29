using Printf
println("Ph) Rayleigh and Raman scattering of photons on an open-shell atom, carbon 1s^2 2s^2 2p^2 ^3P, in second order.")

setDefaults("print summary: open", "zzz-PhotonScattering.sum")
setDefaults("unit: energy", "eV")

if  true
    # Last visit:  29-Dec-2026
    # Last successful:  29-Dec-2026 ... |f| = 6.357, 6.163 and 6.055 at 1, 2 and 4 keV
    #                   The date rests on the physics: the agreement with the tabulated scattering factors, with the scattering on free
    #                   electrons for ^3P_2, and that of both gauges. It covers only 1 to 4 keV.
    #
    # Branch a (LINES FROM ^3P_0): elastic scattering and the Raman lines to ^3P_1 and ^3P_2 for photons with 100 eV to 4 keV and with
    #   E1, M1, ... E6, M6. The run takes about 3 minutes.
    #
    #   WHAT TO EXPECT. All electrons move in one local potential, here that of the nucleus and the Dirac-Fock-Slater (DFS) field of the
    #   ground level. The amplitudes then follow from those of a single electron and from the spin-angular coefficients of the two levels;
    #   see KramersHeisenberg.independentElectronAmplitudes(). They have rank K = 0 for the elastic line, K = 1 for ^3P_1 and K = 2 for
    #   ^3P_2. For the elastic line, |f| can be compared with the tables of Henke et al., At. Data Nucl. Data Tables 54 (1993) 181.
    #
    #   Far above the 1s threshold, the electrons scatter as free ones. The line to ^3P_2 then shows the quadrupole part of the 2p^2
    #   density,
    #
    #       d sigma/d Omega  =  r_e^2 (1 + cos^2 theta) <j_2(q r)>^2 ,          q = 2 alpha omega sin(theta/2) ,
    #
    #   with the mean value for a 2p electron. This follows in LS coupling and is computed independently below. The line to ^3P_1 needs a
    #   change of the electron currents or spins and becomes very weak.
    #
    #   REPORT, 29-Dec-2026 (sigma in units of sigma_Thomson = 2.3755e-08 a.u.):
    #
    #       omega       |f|, forward              sigma for the final level
    #       [eV]       JAC      Henke         ^3P_0       ^3P_1       ^3P_2
    #        100      4.032     4.309        16.228     5.35e-02    1.84e-02
    #        600      6.480     6.417        40.381     6.19e-05    7.51e-04
    #       1000      6.357     6.364        36.295     7.71e-06    3.48e-03
    #       2000      6.163     6.171        26.179     7.59e-06    2.44e-02
    #       4000      6.055     6.063        14.009     5.95e-06    4.96e-02
    #
    #   From 1 keV on, |f| agrees with the tables to 0.2 %. For ^3P_2, d sigma/d Omega in units of r_e^2 compares with free electrons as:
    #
    #       theta [degrees]            0         30         60         90        120        150        180
    #       2 keV,  JAC             1.6e-06   8.33e-04   5.89e-03   1.25e-02   2.44e-02   4.15e-02   5.00e-02
    #               free electrons  0         8.24e-04   5.90e-03   1.26e-02   2.46e-02   4.17e-02   5.02e-02
    #       4 keV,  JAC             2.0e-05   8.78e-03   3.18e-02   3.32e-02   3.93e-02   4.94e-02   5.36e-02
    #               free electrons  0         9.19e-03   3.14e-02   3.34e-02   3.93e-02   4.94e-02   5.40e-02
    #
    #   Both gauges agree to 1.2e-4 or better. A larger box (18 a.u.) and a coarser mesh change sigma by less than 5e-4. The Raman line to
    #   ^3P_2 needs several multipoles: with L = 2, it is 15 % too weak at 1 keV and 22 % at 4 keV. L = 8 changes sigma at 4 keV by less
    #   than 1e-4. It gives |f| = 6.059, and it removes the largest deviation from the free electrons, 9.17e-03 at 4 keV and 30 degrees.
    #
    #   WHAT IS MISSING. The electrons do not respond to each other or to a 1s hole. The 1s electrons are bound by 269 eV in the DFS
    #   potential but by about 284 eV in experiment, so that the results are only qualitative between about 200 and 400 eV. At 100 eV, |f|
    #   is 6 % too small.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 6.0e-7, h = 5.0e-2, hp = 1.5e-2, rbox = 12.0)
    nm         = Nuclear.Model(6.)
    configs    = [Configuration("1s^2 2s^2 2p^2")]
    level      = SelfConsistent.performSCF(configs, nm, grid, AsfSettings()).levels[1]
    potential  = Basics.add( Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, level) )
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(potential, AngularJ64(15//2), grid)
    thetas     = [0., 30., 60., 90., 120., 150., 180.] * pi/180
    scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                    process         = PhotonScattering.RamanScattering(),      approximation  = PhotonScattering.SecondOrderGreen(),
                    photonEnergies  = [100., 600., 1000., 2000., 4000.],       polarThetas    = thetas,
                    multipoles      = [EmMultipole(L, electric)  for L in 1:6  for electric in (true, false)],
                    gauges          = [UseCoulomb, UseBabushkin],              gMultiplet     = gMultiplet,
                    lineSelection   = LineSelection(true, indexPairs=[(1,1), (1,2), (1,3)]) )
    atom       = Atomic.Computation(Atomic.Computation(), name="Rayleigh and Raman scattering on carbon", grid=grid, nuclearModel=nm,
                                    initialConfigs = configs, finalConfigs = configs, processSettings = scattering )
    lines      = perform(atom; output=true)[PhotonScattering.Settings]

    # Compare the elastic line with the values of Henke et al. (1993), and the line to ^3P_2 with the scattering on free electrons.
    alpha     = Defaults.getDefaults("alpha");    thomson = 8pi/3 * alpha^4
    tabulated = [4.309, 6.417, 6.364, 6.171, 6.063]
    subshell  = Subshell("2p_3/2")
    orbital   = gMultiplet.levels[ findfirst(lev -> lev.basis.subshells[1] == subshell, gMultiplet.levels) ].basis.orbitals[subshell]
    j2(x)     = x < 0.1  ?  x^2/15 * (1 - x^2/14)  :  (3/x^3 - 1/x) * sin(x) - 3/x^2 * cos(x)
    mean(q)   = sum( (orbital.P[i]^2 + orbital.Q[i]^2) * j2(q * grid.r[i]) * grid.wr[i]  for i = 1:length(orbital.P) )
    free(omega, theta) = alpha^4 * (1 + cos(theta)^2) * mean(2 * alpha * omega * sin(theta/2))^2
    println("\n  omega [eV]    |f|, forward:  JAC   Henke     sigma / sigma_Thomson:  ^3P_0       ^3P_1       ^3P_2")
    for  i = 1:5
        elastic, one, two = [lines[i + 5n]  for n = 0:2]
        omega = Defaults.convertUnits("energy: from atomic to eV", elastic.inPhotonEnergy)
        @printf("  %8.1f  %20.4f  %7.3f  %28.4f  %.4e  %.4e\n", omega, sqrt(elastic.observables[1].dcs.Babushkin) / alpha^2, tabulated[i],
                elastic.crossSection.Babushkin / thomson, one.crossSection.Babushkin / thomson, two.crossSection.Babushkin / thomson)
    end
    println("\n  ^3P_0 -> ^3P_2, d sigma/d Omega in units of r_e^2:\n\n  omega [eV]  theta [deg]       JAC       free electrons")
    for  line in lines[11:15],  obs in line.observables
        @printf("  %8.1f  %10.1f     %.4e     %.4e\n", Defaults.convertUnits("energy: from atomic to eV", line.inPhotonEnergy),
                obs.theta * 180/pi, obs.dcs.Babushkin / alpha^4, free(line.inPhotonEnergy, obs.theta) / alpha^4)
    end
    #
elseif  false
    # Last visit:  29-Dec-2026
    # Last successful:  29-Dec-2026 ... sums over the final levels 16.2999, 16.2992 and 16.2978 at 100 eV
    #                   The date rests on the sum rule and on detailed balance, and not on the absolute values at 200 eV.
    #
    # Branch b (ALL LINES WITHIN ^3P): the nine lines between ^3P_0, ^3P_1 and ^3P_2 for photons with 100 and 200 eV, with E1, M1, E2, M2.
    #   The run takes about 2 minutes.
    #
    #   WHAT TO EXPECT. (1) The fine structure of 1 to 8 meV is usually not resolved. Without spin-orbit interaction, the sum over the three
    #   final levels cannot depend on the initial one. (2) Detailed balance: the cross sections for i -> f and f -> i have the ratio
    #   (2 J_f + 1) / (2 J_i + 1), i.e. 3, 5 and 5/3, if the energy difference is neglected.
    #
    #   REPORT, 29-Dec-2026 (sigma in units of sigma_Thomson = 2.3755e-08 a.u.):
    #
    #                              final level:    ^3P_0       ^3P_1       ^3P_2         sum
    #       100 eV,  from ^3P_0                  16.2280      0.0535      0.0184     16.2999
    #                from ^3P_1                   0.0178     16.2452      0.0361     16.2992
    #                from ^3P_2                   0.0037      0.0217     16.2724     16.2978
    #       200 eV,  from ^3P_0                  10.6883      0.0522      0.0531     10.7935
    #                from ^3P_1                   0.0174     10.7139      0.0616     10.7929
    #                from ^3P_2                   0.0106      0.0370     10.7440     10.7916
    #
    #   The sums agree to 2e-4. The ratios are 2.99995, 4.9992 and 1.6666 at 100 eV. The Raman lines contribute up to 1 % of the scattered
    #   photons at 200 eV. For the limits of the model, see branch a; 200 eV lies already close to the 1s -> 2p resonance at 265 eV.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 6.0e-7, h = 5.0e-2, hp = 1.5e-2, rbox = 12.0)
    nm         = Nuclear.Model(6.)
    configs    = [Configuration("1s^2 2s^2 2p^2")]
    level      = SelfConsistent.performSCF(configs, nm, grid, AsfSettings()).levels[1]
    potential  = Basics.add( Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, level) )
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(potential, AngularJ64(7//2), grid)
    scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                    process         = PhotonScattering.RamanScattering(),      approximation  = PhotonScattering.SecondOrderGreen(),
                    photonEnergies  = [100., 200.],                            polarThetas    = [0., pi/2],
                    multipoles      = [E1, M1, E2, M2],                        gauges         = [UseCoulomb, UseBabushkin],
                    gMultiplet      = gMultiplet,
                    lineSelection   = LineSelection(true, indexPairs=[(i,f)  for i in 1:3  for f in 1:3]) )
    atom       = Atomic.Computation(Atomic.Computation(), name="Raman scattering within ^3P", grid=grid, nuclearModel=nm,
                                    initialConfigs = configs, finalConfigs = configs, processSettings = scattering )
    lines      = perform(atom; output=true)[PhotonScattering.Settings]

    # Collect the cross sections in a matrix for each energy, and compare the sums over the final levels and detailed balance.
    thomson = 8pi/3 * Defaults.getDefaults("alpha")^4
    for  omega in unique( [line.inPhotonEnergy  for line in lines] )
        println("\n  omega = $(round(Defaults.convertUnits("energy: from atomic to eV", omega), digits=1)) eV,  sigma / sigma_Thomson" *
                "        ^3P_0        ^3P_1        ^3P_2          sum")
        sigma = Dict( (line.initialLevel.index, line.finalLevel.index) => line.crossSection.Babushkin / thomson
                      for line in lines  if line.inPhotonEnergy == omega )
        for  i = 1:3
            values = [sigma[(i,f)]  for f = 1:3]
            println( "    from ^3P_$(i-1)" * " "^28 * join( [@sprintf("%13.6f", value)  for value in [values; sum(values)]] ) )
        end
        println("    ratios of excitation and deexcitation, 0-1, 0-2, 1-2:  ",
                join( [@sprintf("%.5f", sigma[(i,f)] / sigma[(f,i)])  for (i,f) in [(1,2), (1,3), (2,3)]], ",  " ))
    end
    #
elseif  false
    # Last visit:  29-Dec-2026
    # Last successful:  29-Dec-2026 ... P1 = -1.0000, 0.3337 and -0.0788 at 90 degrees and 100 eV
    #                   The date rests on the physics: the formulas for E1 radiation at 100 eV and the scattering on free electrons at 4 keV.
    #                   It does not cover the line to ^3P_1 at 1 and 4 keV, for which no independent comparison is available.
    #
    # Branch c (POLARIZATION OF THE SCATTERED PHOTON): the lines from ^3P_0 to ^3P_0, ^3P_1 and ^3P_2 for unpolarized photons with 100 eV,
    #   1 keV and 4 keV, and for photons with 100 eV that are linearly polarized. The run takes about 4 minutes.
    #
    #   WHAT TO EXPECT. P1 = (I_parallel - I_perpendicular) / I describes the linear polarization with respect to the scattering plane. For
    #   E1 radiation and unpolarized incident light, it depends only on the rank K = 0, 1, 2 of the amplitude, i.e. here on J of the final
    #   level, and not on the electronic structure:
    #
    #       ^3P_0:  - sin^2 / (2 - sin^2) ,       ^3P_1:  sin^2 / (2 + sin^2) ,       ^3P_2:  - sin^2 / (14 - sin^2) ,
    #
    #   with sin = sin(theta), or -1, 1/3 and -1/13 at 90 degrees. At all energies, free electrons polarize light as in the first formula.
    #   P2 and P3 vanish for unpolarized light. If the incident light is polarized in the scattering plane (phi = 0) or perpendicular to it
    #   (phi = 90 degrees), the two cross sections at theta = 90 degrees have the ratios 0, 2 and 6/7 for E1 radiation.
    #
    #   REPORT, 29-Dec-2026 (P1 for unpolarized incident light):
    #
    #       theta [degrees]             30        60        90       120       150
    #       ^3P_0,  E1 radiation   -0.1429   -0.6000   -1.0000   -0.6000   -0.1429
    #               100 eV         -0.1429   -0.6000   -1.0000   -0.6000   -0.1428
    #               1 keV          -0.1429   -0.6002   -1.0000   -0.5998   -0.1428
    #               4 keV          -0.1427   -0.6005   -1.0000   -0.5999   -0.1418
    #       ^3P_1,  E1 radiation    0.1111    0.2727    0.3333    0.2727    0.1111
    #               100 eV          0.1114    0.2731    0.3337    0.2730    0.1113
    #               1 keV          -0.2401   -0.4017   -0.1424    0.0386    0.0349
    #               4 keV          -0.1551   -0.6659   -0.4864    0.2247    0.4294
    #       ^3P_2,  E1 radiation   -0.0182   -0.0566   -0.0769   -0.0566   -0.0182
    #               100 eV         -0.0189   -0.0585   -0.0788   -0.0574   -0.0183
    #               1 keV           0.3602   -0.3825   -0.9832   -0.6222   -0.1475
    #               4 keV          -0.1472   -0.5924   -0.9999   -0.6069   -0.1334
    #
    #   At 100 eV, all three lines follow the formulas for E1 radiation to 0.002, and P1 distinguishes the final levels. The elastic line is
    #   polarized as by free electrons at all energies. The line to ^3P_2 changes from the third formula at 100 eV to that of free electrons
    #   at 4 keV, since the photons are then scattered by the quadrupole part of the 2p^2 density; see branch a. At 1 keV, this holds only
    #   for large angles. The line to ^3P_1 follows neither formula at 1 and 4 keV, where it is very weak.
    #
    #   For light with 100 eV that is polarized in the scattering plane, the elastic line vanishes at 90 degrees but the Raman lines remain.
    #   The ratios of the cross sections in the plane and perpendicular to it are 0.0000, 2.0009 and 0.8593, and 0, 2 and 0.8571 for E1:
    #
    #       d sigma/d Omega [r_e^2]         ^3P_0         ^3P_1         ^3P_2
    #       in the plane                  1.28e-08      5.35e-02      1.10e-02
    #       perpendicular                16.228         2.68e-02      1.29e-02
    #
    #   Both gauges agree to 1e-5 in P1. A larger box (18 a.u.) with a coarser mesh changes P1 by 2e-4 or less. With L = 8 at 4 keV, P1
    #   changes by up to 1e-3 for the elastic line, 2.4e-3 for ^3P_1 and 9e-3 for ^3P_2. It then deviates from the formula for free
    #   electrons by 6e-4 or less for the elastic line, and by 4e-3 or less for ^3P_2. For the limits of the model, see branch a.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 6.0e-7, h = 5.0e-2, hp = 1.5e-2, rbox = 12.0)
    nm         = Nuclear.Model(6.)
    configs    = [Configuration("1s^2 2s^2 2p^2")]
    level      = SelfConsistent.performSCF(configs, nm, grid, AsfSettings()).levels[1]
    potential  = Basics.add( Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, level) )
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(potential, AngularJ64(15//2), grid)
    scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                    process         = PhotonScattering.RamanScattering(),      approximation  = PhotonScattering.SecondOrderGreen(),
                    photonEnergies  = [100., 1000., 4000.],                    polarThetas    = [30., 60., 90., 120., 150.] * pi/180,
                    multipoles      = [EmMultipole(L, electric)  for L in 1:6  for electric in (true, false)],
                    gauges          = [UseCoulomb, UseBabushkin],              gMultiplet     = gMultiplet,
                    lineSelection   = LineSelection(true, indexPairs=[(1,1), (1,2), (1,3)]) )
    atom       = Atomic.Computation(Atomic.Computation(), name="Polarization of the photons scattered on carbon", grid=grid,
                                    nuclearModel=nm, initialConfigs=configs, finalConfigs=configs, processSettings=scattering )
    lines      = perform(atom; output=true)[PhotonScattering.Settings]

    # The same lines at 100 eV, but for light that is polarized along the x axis, from which the angle phi is counted.
    polarized  = PhotonScattering.Settings(scattering; photonEnergies=[100.], multipoles=[E1, M1, E2, M2], polarThetas=[pi/2],
                                           polarPhis=[0., pi/2], incidentStokes=ExpStokes(1., 0., 0.) )
    atom       = Atomic.Computation(atom; name="Scattering of linearly polarized photons on carbon", processSettings=polarized)
    linesX     = perform(atom; output=true)[PhotonScattering.Settings]

    # Compare with the formulas for E1 radiation.
    dipole = [s2 -> -s2/(2 - s2),  s2 -> s2/(2 + s2),  s2 -> -s2/(14 - s2)]
    println("\n  P1 for unpolarized incident light, at theta =          30        60        90       120       150 degrees")
    for  f = 1:3
        println( "    ^3P_0 -> ^3P_$(f-1),   E1 radiation" * " "^20 *
                 join( [@sprintf("%10.4f", dipole[f](sin(theta)^2))  for theta in scattering.polarThetas] ) )
        for  line in lines
            if  line.finalLevel.index != f    continue    end
            println( @sprintf("%30.1f eV", Defaults.convertUnits("energy: from atomic to eV", line.inPhotonEnergy)) * " "^20 *
                     join( [@sprintf("%10.4f", obs.P1.Babushkin)  for obs in line.observables] ) )
        end
    end
    println("\n  Linearly polarized light with 100 eV, theta = 90 degrees, d sigma/d Omega in units of r_e^2:\n\n" *
            "                         in the plane    perpendicular        ratio     E1 radiation")
    for  (line, ratio) in zip(linesX, [0., 2., 6/7])
        inPlane, perpendicular = [obs.dcs.Babushkin / Defaults.getDefaults("alpha")^4  for obs in line.observables]
        @printf("    ^3P_0 -> ^3P_%d        %.4e       %.4e     %8.4f         %8.4f\n", line.finalLevel.index - 1, inPlane, perpendicular,
                inPlane / perpendicular, ratio)
    end
    #
end
#
setDefaults("print summary: close", "")
