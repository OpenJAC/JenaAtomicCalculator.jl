#
println("Va) Apply & test the MieScattering module: classical Mie-scattering coefficients and efficiency factors.")
#
if  true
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
end
