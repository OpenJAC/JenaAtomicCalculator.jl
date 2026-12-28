#
println("Va) Apply & test the MieScattering module: classical Mie-scattering coefficients and efficiency factors.")
#
if  true
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ...
    # Wiscombe's own published MIEV0 Test Case 12 (absorbing, small size parameter): m=1.5-1.0i, x=0.055.
    # Reference: Qext=0.101491, Qsca=0.000011, Qabs=0.101480, g=0.000491 -- this is also the exact case
    # that caught a real sign-convention bug when mieCoefficients was built (see its own docstring).
    particle = MieScattering.MieParticle(0.055, 1.5 - 1.0im)
    println(particle)
    eff = MieScattering.efficiencyFactors(particle)
    println(eff)
    #
elseif false
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ...
    # A real-index, non-absorbing sphere: Qabs must come out exactly zero (energy conservation), and the
    # forward scattering amplitudes S1(0), S2(0) must be exactly equal (a geometric identity, independent
    # of any literature table).
    particle = MieScattering.MieParticle(5.0, 1.5 + 0.0im)
    eff = MieScattering.efficiencyFactors(particle)
    println(eff)
    println("Qabs (must be 0) = ", eff.Qabs)
    S1, S2 = MieScattering.scatteringAmplitudes(particle, 0.0)
    println("S1(0)=$S1, S2(0)=$S2, |S1-S2|=", abs(S1-S2), " (must be 0)")
    #
elseif false
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ...
    # The convenience constructor directly from physical quantities (radius, wavelength, two refractive
    # indices) rather than the bare dimensionless (size parameter, relative index) pair -- a 55 nm radius
    # particle at a wavelength chosen so that x = 0.055 again, for comparison with the first branch.
    radius = 55.0;   wavelength = radius * 2*pi / 0.055
    particle = MieScattering.MieParticle(radius, wavelength, 1.0, 1.5 - 1.0im)
    println(particle)
    println(MieScattering.efficiencyFactors(particle))
    #
elseif false
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ...
    # The internal-field coefficients c_n, d_n (the near-field counterpart of a_n, b_n), again at Wiscombe
    # Test Case 12 (m=1.5-1.0i, x=0.055) so the printed numbers can be compared directly against the first
    # branch's a_n, b_n. See internalFieldCoefficients' own docstring for how c_n, d_n were independently
    # cross-checked against a direct Bessel-function re-derivation.
    particle = MieScattering.MieParticle(0.055, 1.5 - 1.0im)
    a, b = MieScattering.mieCoefficients(particle, 2)
    c, d = MieScattering.internalFieldCoefficients(particle, 2)
    for  n = 1:2
        println("n=$n:  a_n=$(a[n])  b_n=$(b[n])  c_n=$(c[n])  d_n=$(d[n])")
    end
    #
elseif false
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ...
    # The reconstructed electric field itself (electricField), close to the sphere: the TANGENTIAL
    # components must be continuous across the surface (rOverA = 1), which is exactly the boundary
    # condition internalFieldCoefficients' c_n, d_n were built to satisfy -- a strong, literature-free check
    # of the whole chain (coefficients + field construction) at once. See electricField's own docstring.
    particle = MieScattering.MieParticle(0.3, 1.5 - 1.0im)
    theta = 1.0;   phi = 0.5
    Er_ext, Et_ext, Ep_ext = MieScattering.electricField(particle, 1.0,          theta, phi, 8)
    Er_int, Et_int, Ep_int = MieScattering.electricField(particle, 1.0 - 1.0e-9, theta, phi, 8)
    println("just outside: Er=$Er_ext  Etheta=$Et_ext  Ephi=$Ep_ext")
    println("just inside:  Er=$Er_int  Etheta=$Et_int  Ephi=$Ep_int")
    println("|Etheta diff|=", abs(Et_ext-Et_int), "  |Ephi diff|=", abs(Ep_ext-Ep_int), "  (both must be ~0)")
    #
elseif false
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ...
    # An INDEX-MATCHED sphere (relativeIndex = 1, physically no particle at all): a_n, b_n must vanish (no
    # scattering) and c_n, d_n must equal 1 (the internal field is simply the unobstructed incident wave) --
    # both provable identities, no literature needed.
    particleNoIndex = MieScattering.MieParticle(2.5, 1.0 + 0.0im)
    a, b = MieScattering.mieCoefficients(particleNoIndex, 3)
    c, d = MieScattering.internalFieldCoefficients(particleNoIndex, 3)
    println("a_n (must be ~0) = ", a)
    println("b_n (must be ~0) = ", b)
    println("c_n (must be ~1) = ", c)
    println("d_n (must be ~1) = ", d)
    #
end
