println("Pf) Compton scattering with an ejected electron, in second order, for hydrogen-like ions.")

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
end
#
setDefaults("print summary: close", "")
