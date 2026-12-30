using Printf
println("Pf) Compton scattering with an ejected electron, in second order, for hydrogen-like ions and neon.")

setDefaults("print summary: open", "zzz-PhotonScattering.sum")
setDefaults("unit: energy", "eV")

if  true
    # Last visit:  27-Dec-2026
    # Last reproduced:  27-Dec-2026 (3 of 3 numbers on the claim line)
    # Last successful:  25-Dec-2026 ... sigma = 5.7036e-09, 6.2585e-09 and 3.2416e-09 a.u. (Babushkin) at 20.4, 27.2 and 54.4 eV
    #                   The date rests on the physics: the energy and angular distributions agree with exact non-relativistic values.
    #
    # Branch a (HYDROGEN): Compton scattering 1s + gamma --> gamma' + e^- of photons with 20.4, 27.2 and 54.4 eV in dipole approximation.
    #
    #   WHAT TO EXPECT. The energy omega_out of the scattered photon is a free variable: the electron takes the rest, omega_in - 13.6 eV -
    #   omega_out. For soft photons, d sigma/d omega_out grows like 1/omega_out, and the integrated cross section therefore needs a lower
    #   limit, here 1.36 eV. In dipole approximation, only s and d electrons are ejected. Their angular distributions of the scattered
    #   photon are 1 + cos^2 theta and 13 + cos^2 theta, so that both amplitudes can be tested separately. The exact non-relativistic
    #   references were computed independently from the inhomogeneous radial Schroedinger equation at complex radii.
    #
    #   REPORT, 25-Dec-2026 (d sigma/d omega_out in units of sigma_Thomson = 2.3755e-08 a.u. per a.u. of energy; Babushkin gauge):
    #
    #       omega_in    omega_out     d sigma/d omega_out       4 pi d sigma/d Omega / sigma  at
    #        [a.u.]      [a.u.]         JAC       exact         0 degrees, JAC, exact     90 degrees, JAC, exact
    #         0.75       0.0568       2.4772      2.4896          1.2632    1.2630           0.8684    0.8685
    #                    0.1261       1.1867      1.1866          1.3309    1.3308           0.8346    0.8346
    #                    0.2432       0.6714      0.6714          1.4255    1.4255           0.7872    0.7872
    #         1.00       0.0652       1.7587      1.7652          1.2381    1.2385           0.8810    0.8807
    #                    0.2213       0.5138      0.5138          1.3266    1.3265           0.8367    0.8367
    #                    0.4848       0.2423      0.2423          1.4527    1.4527           0.7737    0.7737
    #         2.00       0.0990       0.4439      0.4456          1.2195    1.2193           0.8902    0.8903
    #                    0.6020       0.0639      0.0639          1.3138    1.3138           0.8431    0.8431
    #                    1.4510       0.0234      0.0234          1.4749    1.4746           0.7626    0.7627
    #
    #   The largest deviation, 0.5 %, belongs to the softest photon: the difference of the electron momenta before and after its emission is
    #   small, and the radial integrals converge only at large distances. The Coulomb gauge agrees there to 0.1 %.
    #
    #   The cross sections for all photons above 1.36 eV are 5.7036e-09, 6.2585e-09 and 3.2416e-09 a.u., or 0.2401, 0.2634 and 0.1365
    #   sigma_Thomson, against the exact 0.2404, 0.2639 and 0.1388. The deviation of 1.7 % at 54.4 eV comes from the integration with only
    #   6 energies, since the exact values at the same energies give 0.1367.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, hp = 6.0e-2, rbox = 100.0)
    nm         = Nuclear.Model(1., Nuclear.PointNucleus())
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(nm, AngularJ64(3//2), grid)
    atomic(omega) = Defaults.convertUnits("energy: from atomic to eV", omega)
    scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                    process          = PhotonScattering.ComptonScattering(),   approximation   = PhotonScattering.SecondOrderGreen(),
                    photonEnergies   = atomic.([0.75, 1.0, 2.0]),              multipoles      = [E1],
                    NoEnergySharings = 6,                                      minPhotonEnergy = atomic(0.05),
                    polarThetas      = [0., pi/2, pi],                         gMultiplet      = gMultiplet )

    atom = Atomic.Computation(Atomic.Computation(), name="Compton scattering on hydrogen", grid=grid, nuclearModel=nm,
                              initialConfigs = [Configuration("1s")], finalConfigs = [Configuration("1s")],
                              processSettings = scattering )
    perform(atom; output=true)
    #
elseif  false
    # Last visit:  25-Dec-2026
    # Last reproduced:  25-Dec-2026 (1 of 1 numbers on the claim line)
    # Last successful:  25-Dec-2026 ... sigma = 8.0473e-09 a.u. at 27.2 keV
    #                   The date rests on the physics: the position of the Compton peak, the agreement with the A^2 term in the peak and
    #                   that of both gauges. It does not cover angles below about 60 degrees, for which more multipoles are needed.
    #
    # Branch b (COMPTON PEAK): scattering of 27.2 keV photons at hydrogen-like neon with the multipoles E1, M1, ... E4, M4.
    #
    #   WHAT TO EXPECT. The photon energy is 20 times the 1s binding energy of 1.36 keV, and the electron scatters almost as a free one.
    #   The spectrum of the scattered photons then has a peak near the Compton energy omega_in / (1 + omega_in (1 - cos theta)/c^2) if this
    #   lies below the threshold omega_in - 1.36 keV = 25.84 keV, i.e. for large angles. The peak is broadened by the momentum distribution
    #   of the 1s electron. In forward direction, the momentum transfer is too small to eject the electron, and the cross section vanishes.
    #   For comparison, the A^2 term of the non-relativistic theory alone gives r_e^2 (omega_out/omega_in) (1 + cos^2 theta)/2 times the
    #   generalized oscillator strength density of the 1s electron, which is known in closed form.
    #
    #   REPORT, 25-Dec-2026. Integrated over all photons above 13.6 keV (Babushkin gauge, in units of r_e^2 = 2.8357e-09 a.u.):
    #
    #       theta       free electron     d sigma/d Omega
    #      [degrees]   omega_out [keV]     JAC     A^2 term    free electron (Klein-Nishina)
    #          30           27.01         0.0404    0.0381        0.8627
    #          60           26.49         0.1216    0.1224        0.5933
    #          90           25.83         0.1931    0.1908        0.4520
    #         120           25.19         0.3170    0.3140        0.5385
    #         180           24.58         0.5697    0.5715        0.8210
    #
    #   At 180 degrees, d^2 sigma/(d Omega d omega_out) in units of r_e^2/keV:
    #
    #       omega_out [keV]    13.76     17.07     20.63     22.37     23.88     25.01     25.68
    #       JAC              1.707e-4  8.205e-4  1.218e-2  5.722e-2  1.585e-1  1.847e-1  1.592e-1
    #       A^2 term         1.136e-4  8.100e-4  1.267e-2  5.825e-2  1.566e-1  1.867e-1  1.586e-1
    #
    #   The cross section integrated over all angles is 8.0473e-09 a.u. = 0.3387 sigma_Thomson in both gauges, against 0.3365 for the A^2
    #   term. The gauges agree to 2.0e-5 or better at each energy, and the largest contribution of L = 4 at any energy is 2.8 %.
    #   In the peak, the A^2 term is accurate to 3 % for 90 degrees and above. For soft photons, JAC gives larger values than the A^2 term,
    #   since the p.A terms with their 1/omega_out behaviour are missing there.
    #
    #   WHAT IS MISSING. Multipoles beyond L = 4, mainly for small angles, where the cross section is only a small part of that of a free
    #   electron: for all photons above 1.36 keV, L = 4 changes it by -9 % at 30, 4 % at 60 and 1 to 3 % at 90 to 180 degrees.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-7, h = 5.0e-2, hp = 2.5e-3, rbox = 2.5)
    nm         = Nuclear.Model(10., Nuclear.PointNucleus())
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(nm, AngularJ64(9//2), grid)
    scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                    process          = PhotonScattering.ComptonScattering(),   approximation   = PhotonScattering.SecondOrderGreen(),
                    photonEnergies   = [2.72e4],                               multipoles      = [E1, M1, E2, M2, E3, M3, E4, M4],
                    NoEnergySharings = 10,                                     minPhotonEnergy = 1.36e4,
                    polarThetas      = [30., 60., 90., 120., 180.] * pi/180,   maxKappa        = 9,   gMultiplet = gMultiplet )

    ion = Atomic.Computation(Atomic.Computation(), name="Compton scattering on hydrogen-like neon", grid=grid, nuclearModel=nm,
                             initialConfigs = [Configuration("1s")], finalConfigs = [Configuration("1s")],
                             processSettings = scattering )
    perform(ion; output=true)
    #
elseif  false
    # Last visit:  30-Dec-2026
    # Last reproduced:  30-Dec-2026 (1 of 1 numbers on the claim line)
    # Last successful:  30-Dec-2026 ... sigma = 8.3113e-08 a.u. at 5 keV for all photons above 4 keV
    #                   The date rests on the physics: the agreement with the A^2 term for the same orbitals and with the tabulated
    #                   incoherent scattering functions, and that of both gauges. It does not cover the last 20 eV before each edge.
    #
    # Branch c (NEON, SEVERAL ELECTRONS): the spectrum of the photons that neutral neon scatters at 5 keV, with E1, M1, ... E5, M5. The
    #   run takes about 4 minutes.
    #
    #   WHAT TO EXPECT. All electrons, including the ejected one, move independently in one local potential, here that of the nucleus and
    #   the Dirac-Fock-Slater (DFS) field of the ground level. This potential has to be given twice: to oneElectronSpectrum() for the
    #   intermediate levels, and as settings.potential for the ejected electron. The cross section is summed over all levels of the
    #   remaining ion; it is the sum over the subshells, each with its occupation. The excitation into bound levels is not included.
    #
    #   The spectrum shows the Compton peak of the 2s and 2p electrons near the energy omega_in / (1 + omega_in (1 - cos theta)/c^2) of a
    #   free electron, broadened by their momentum distribution. The 1s electrons can only scatter photons into energies below 5000 - 824 =
    #   4176 eV, where the spectrum has an edge. minPhotonEnergy must lie above the K alpha energy, 812 eV in this potential, at which the
    #   amplitude has a pole.
    #
    #   For comparison, the A^2 term alone gives r_e^2 (omega_out/omega_in) (1 + cos^2 theta)/2 SUM_f |<f| exp(iqr) |a>|^2 for each
    #   electron. It was computed independently with the same orbitals but without a multipole expansion of the photon fields.
    #
    #   REPORT, 30-Dec-2026. d sigma/d Omega for all photons above 4 keV, in units of r_e^2 (1 + cos^2 theta)/2:
    #
    #       theta            30        60        90       120       180 degrees
    #       1s             0.006     0.012     0.021     0.029     0.035
    #       2s             0.065     0.312     0.663     0.949     1.164
    #       2p             0.840     2.275     3.270     3.824     4.171
    #       JAC            0.911     2.600     3.955     4.802     5.369
    #       A^2 term       0.918     2.599     3.946     4.793     5.364
    #       tables         0.877     2.552     3.954     4.849     5.465
    #
    #   The last line is the incoherent scattering function S(q) of the xraylib tables times the Klein-Nishina factor. It contains also the
    #   photons below 4 keV and the excitation into bound levels.
    #
    #   The spectrum d^2 sigma/(d Omega d omega_out) in units of r_e^2/keV, JAC and A^2 term:
    #
    #       omega_out [eV]       30 degrees              90 degrees             180 degrees
    #           4100         0.0313    0.0138        0.0682    0.0505        0.2279    0.1940
    #           4300         0.0037    0.0024        0.0141    0.0125        0.0705    0.0678
    #           4500         0.0098    0.0084        0.0523    0.0499        0.3015    0.2974
    #           4700         0.0564    0.0545        0.3820    0.3769        2.618     2.615
    #           4850         0.580     0.572         4.560     4.535        25.22     25.26
    #           4900         1.960     1.940        12.70     12.73         33.98     33.97
    #           4930         4.864     4.782        18.17     18.31         28.85     28.73
    #           4960        12.43     12.25         16.21     16.07         19.71     19.74
    #
    #   In the peak, both agree to 2 %. For soft photons and near the 1s edge, JAC gives larger values, since the p.A terms are missing in
    #   the A^2 term. The edge changes the spectrum at 180 degrees by a factor of 7. The peaks lie at 4972, 4960, 4938, 4918 and 4896 eV for
    #   the five angles, i.e. 8 to 22 eV below the energies for a free electron at rest. At 180 degrees, the height of the peak agrees to
    #   2 % with the impulse approximation and the tabulated Compton profile, J(0) = 2.73; at small angles, this approximation fails.
    #
    #   ACCURACY. The gauges agree to 2.0e-5 for the integrated values. A finer mesh or a larger box changes these by less than 2.0e-4, and
    #   27 instead of 20 energies by up to 0.4 %. L = 6 changes them by up to 2 % at 30 degrees, 1.5 % at 60 and 0.5 % from 90 degrees on.
    #
    #   LIMITS, if this topic is taken up again. (i) The DFS potential binds the electrons too weakly, 824, 35 and 12 eV for 1s, 2s and 2p
    #   against the measured 870, 48 and 22 eV, and has no Coulomb tail for the ejected electron. The edges are shifted accordingly, and the
    #   last 20 eV before each edge are not reliable, also because of the interpolation. (ii) Single levels of the remaining ion are not
    #   distinguished. (iii) The potential is less suited for light atoms with open shells: for carbon at 30 degrees, the cross section is
    #   14 % below the tables. (iv) At 10 keV, L = 7 and hp = 1.5e-2 are needed, and the results agree with the tables to 1 to 2 %.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-7, h = 5.0e-2, hp = 2.0e-2, rbox = 10.0)
    nm         = Nuclear.Model(10.)
    neon       = [Configuration("1s^2 2s^2 2p^6")]
    level      = SelfConsistent.performSCF(neon, nm, grid, AsfSettings()).levels[1]
    potential  = Basics.add(Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, level))
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(potential, AngularJ64(13//2), grid)
    scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                    process          = PhotonScattering.ComptonScattering(),   approximation   = PhotonScattering.SecondOrderGreen(),
                    photonEnergies   = [5.0e3],
                    multipoles       = [EmMultipole(L, electric)  for L = 1:5  for electric in (true, false)],
                    NoEnergySharings = 20,                                     minPhotonEnergy = 4.0e3,
                    polarThetas      = [30., 60., 90., 120., 180.] * pi/180,   maxKappa        = 12,
                    gMultiplet       = gMultiplet,                             potential       = potential )

    atom = Atomic.Computation(Atomic.Computation(), name="Compton scattering on neon", grid=grid, nuclearModel=nm,
                              initialConfigs = neon, finalConfigs = neon, processSettings = scattering )
    line = perform(atom; output=true)[PhotonScattering.Settings][1]

    # The spectrum of the scattered photons at any energy, in units of r_e^2/keV; the energies in steps of 25 eV and near the peaks
    unit = Defaults.getDefaults("alpha")^4 * Defaults.convertUnits("energy: from atomic to eV", 1.0) / 1000
    println("\n  omega_out [eV]   d^2 sigma/(d Omega d omega_out) [r_e^2/keV] at 30, 60, 90, 120 and 180 degrees")
    for  omega in vcat(4025.:25.:4850., 4860.:10.:4980.)
        sharing = PhotonScattering.comptonSharing(line, Defaults.convertUnits("energy: from eV to atomic", omega))
        println("  ", @sprintf("%8.1f     ", omega), join([@sprintf("%12.4e", obs.dcs.Babushkin / unit)  for obs in sharing.observables]))
    end
    #
end
#
setDefaults("print summary: close", "")
