"""
`module  JAC.MieScattering`
    ... a submodule of JAC for classical Mie scattering: the EXACT solution, from Maxwell's equations, for a
        plane electromagnetic wave scattered by a homogeneous, isotropic sphere. This is pure classical
        electrodynamics -- there is no electron, no atomic structure, and no quantum mechanics anywhere in
        this module. It is included for a specific reason explained below, not because JAC is becoming a
        general electrodynamics code.

        WHY THIS LIVES IN AN ATOMIC-PHYSICS CODE, IN PLAIN WORDS. Mie theory answers "how does a solid
        nanoparticle, described by nothing more than its bulk refractive index, scatter light". That
        question has already been solved to death by dedicated, free, well-tested codes (Bohren & Huffman's
        own BHMIE, miepython, PyMieScatt, scattnlay, and others) -- implementing it again here earns JAC
        nothing on its own. What DOES make it worth having in JAC is that Mie theory is also the standard
        "scaffolding" of the whole nano-optics field: its coefficients a_n, b_n ARE the scattered field's
        decomposition into electric and magnetic multipoles, which is exactly the vector-spherical-harmonic
        language SphericalMultipoles.VectorSphericalHarmonic already speaks (see below). The genuinely
        JAC-distinctive step this module exists to enable, but does not itself take, is combining a REAL
        atom's or ion's own transition dipole/multipole moment -- a number JAC already computes with
        relativistic many-electron accuracy via PhotoEmission/MultipoleMoment, and that no generic
        nano-optics code can compute at all -- with the classical electromagnetic response this module
        provides, to predict how a specific atomic transition's radiation is reshaped by a nearby
        nanostructure (the Purcell effect). This module is the first, necessary building block toward that;
        it is not that calculation itself.

        THE PHYSICAL SETUP, for a reader who has never met Mie theory. A plane wave of free-space wavelength
        lambda travels through a non-absorbing medium (refractive index n_medium, e.g. air or water) and
        hits a sphere of radius a and complex refractive index n_particle (complex because a real material
        can ABSORB light; a purely dielectric, lossless sphere has a real n_particle). Two dimensionless
        combinations of these four numbers are all the physics actually depends on:

            x = 2*pi*a*n_medium / lambda          ... the SIZE PARAMETER: how many wavelengths fit around
                                                        the sphere (x << 1 is a dust grain in visible light;
                                                        x >> 1 approaches a macroscopic object)
            m = n_particle / n_medium              ... the RELATIVE REFRACTIVE INDEX, complex if the particle
                                                        absorbs

        Maxwell's equations, solved exactly in spherical coordinates for this geometry, give the scattered
        field as an infinite sum of VECTOR SPHERICAL WAVE terms, each one carrying a definite multipole
        character (electric dipole, magnetic dipole, electric quadrupole, ...) and a complex coefficient
        a_n (electric, rank n) or b_n (magnetic, rank n) that says how strongly the sphere excites that
        particular multipole. These coefficients are this module's central quantity; everything else
        (scattering/absorption/extinction efficiencies) is a simple sum built from them.

        NUMERICAL METHOD: Wiscombe (1980), "Improved Mie scattering algorithms", Appl. Opt. 19, 1505 -- the
        textbook recursion of Bohren & Huffman, "Absorption and Scattering of Light by Small Particles"
        (1983), Ch. 4, rewritten with a LOGARITHMIC DERIVATIVE trick for numerical robustness when the
        particle absorbs strongly or has a high refractive index (see AngularCorrelation.orientationCoefficient
        for an unrelated but similarly-motivated numerical-robustness fix elsewhere in this codebase).

        STATUS, 30-Nov-2026: implements the sphere's multipole coefficients (far field a_n, b_n and near/
        internal field c_n, d_n), the four standard integrated efficiency factors, the angle-resolved
        scattering amplitudes S1, S2 and backscattering efficiency, and the pi_n/tau_n angular functions
        they are built from. Deliberately NOT implemented: the full vector field reconstructed at an
        arbitrary point (inside or outside the sphere) -- c_n, d_n are the ingredients for that, not that
        calculation itself -- and multilayer/core-shell spheres, a separate boundary-value problem.
"""
module  MieScattering


export  MieParticle, MieEfficiencies, defaultMaxOrder, mieCoefficients, efficiencyFactors,
        piTauFunctions, scatteringAmplitudes, backscatteringEfficiency, internalFieldCoefficients,
        electricField


"""
`struct  MieScattering.MieParticle`
    ... the two numbers that completely determine a Mie-scattering problem (see the module docstring for
        what they mean physically): the sphere's SIZE, relative to the wavelength, and its optical CONTRAST
        with the surrounding medium. Everything else about the physical sphere (its actual radius in
        nanometres, the actual wavelength in use, the actual refractive indices of the two materials) is
        only needed to FORM these two numbers and is not otherwise remembered -- Mie theory itself cannot
        tell a 10 nm sphere in deep UV light apart from a 500 nm sphere in the far infrared, if the two
        dimensionless numbers below happen to come out the same. This is the same kind of simplification
        atomic physics makes when it works in atomic units: only the dimensionless combination that the
        physics actually depends on is kept.

    + sizeParameter   ::Float64      ... x = 2*pi*(sphere radius)*(medium's refractive index) / (vacuum
                                          wavelength); the number of "wavelengths" (as measured inside the
                                          medium) that fit around the sphere's circumference
    + relativeIndex   ::ComplexF64   ... m = (particle's refractive index) / (medium's refractive index); a
                                          NEGATIVE imaginary part means the particle absorbs light (the
                                          m = n - i*k convention used throughout Bohren & Huffman's own
                                          worked examples, Wiscombe's standard MIEV0 test suite, and
                                          essentially every other Mie code -- see
                                          MieScattering.mieCoefficients' own docstring for the one place
                                          this convention actually has to be enforced in the arithmetic)
"""
struct   MieParticle
    sizeParameter     ::Float64
    relativeIndex     ::ComplexF64
end


"""
`MieScattering.MieParticle(radius::Float64, wavelengthVacuum::Float64, nMedium::Float64, nParticle::ComplexF64)`
    ... convenience constructor directly from the four PHYSICAL quantities a Mie problem is usually posed
        in, so that a caller never has to compute the size parameter or the relative index by hand. `radius`
        and `wavelengthVacuum` must be given in the SAME length unit (both in nm, or both in micrometres,
        etc.) -- only their RATIO matters, so the unit itself is free. `nMedium` is taken as real (the
        surrounding medium, e.g. air or water, is assumed non-absorbing, which is true for almost every
        nano-optics setting of interest); `nParticle` may be complex. A particle::MieScattering.MieParticle
        is returned.
"""
function MieParticle(radius::Float64, wavelengthVacuum::Float64, nMedium::Float64, nParticle::ComplexF64)
    sizeParameter = 2*pi * radius * nMedium / wavelengthVacuum
    relativeIndex = nParticle / nMedium

    return( MieParticle(sizeParameter, relativeIndex) )
end


function Base.show(io::IO, particle::MieParticle)
    print(io, "Mie sphere:  size parameter x = $(particle.sizeParameter),  relative refractive index m = $(particle.relativeIndex)")
end


"""
`MieScattering.defaultMaxOrder(x::Float64)`
    ... how many multipole terms (n = 1, 2, ..., nMax) a Mie sum needs before the remaining terms are
        negligible, by Wiscombe's (1980) widely-used rule of thumb nMax = round(x + 4*x^(1/3) + 2). Larger
        spheres (bigger x) need more multipole orders to describe their scattering accurately, exactly as a
        more sharply peaked angular distribution needs more terms in any multipole/Legendre expansion -- a
        point-like (x -> 0) scatterer is almost pure electric dipole (nMax = 1 suffices), while a
        wavelength-sized or larger sphere genuinely excites many multipole orders at once. A
        nMax::Int64 >= 1 is returned.
"""
function defaultMaxOrder(x::Float64)
    nMax = round(Int64, x + 4*x^(1.0/3.0) + 2)

    return( max(nMax, 1) )
end


"""
`MieScattering.mieCoefficients(particle::MieScattering.MieParticle, nMax::Int64)`
    ... the heart of this module: the complex Mie coefficients a_n (electric, or "transverse magnetic",
        multipole of rank n) and b_n (magnetic, or "transverse electric", multipole of rank n) for
        n = 1, ..., nMax. Physically, a_n and b_n say how strongly the sphere, when hit by the incident
        plane wave, radiates light back out in the n-th electric and magnetic multipole pattern respectively
        -- the SAME electric/magnetic multipole language used throughout atomic and nuclear radiation
        theory (compare AngularCorrelation.CascadeStep's own electric/magnetic multipole orders for a decay
        cascade), and specifically the same angular content as
        SphericalMultipoles.VectorSphericalHarmonic once a radial (spherical Bessel/Hankel) factor is
        attached to it -- a connection this module's own docstring explains but does not yet exploit in
        code.

        NUMERICAL METHOD (why this is not a one-line formula). The textbook closed-form expression for a_n,
        b_n involves spherical Bessel functions evaluated at the COMPLEX argument m*x, and both the
        function values and the small differences between them lose numerical precision badly once the
        particle absorbs strongly or has a high refractive index -- the same general kind of numerical trap
        as SphericalMultipoles.VectorSphericalHarmonic's own WignerSymbols edge case, just in a classical
        rather than quantum setting. Wiscombe's (1980) fix, used here, is to work instead with the
        LOGARITHMIC DERIVATIVE D_n(m*x) = (d/d(rho)) log(psi_n(rho)) at rho = m*x, which can be obtained by a
        numerically STABLE recursion running DOWNWARD from a high, throwaway starting order to n = 1 (an
        upward recursion for the same quantity, or evaluating the Bessel functions directly and dividing,
        would both amplify rounding error catastrophically for an absorbing or high-index sphere). The
        ordinary (real-argument) Riccati-Bessel functions psi_n(x) = x*j_n(x) and chi_n(x) = -x*y_n(x), which
        appear at the sphere's OUTER surface where the argument is simply the real size parameter x, are
        obtained by the same three-term recursion run the ordinary, numerically safe UPWARD direction.

        Returns (a, b)::Tuple{Vector{ComplexF64},Vector{ComplexF64}}, each of length nMax, with a[n], b[n]
        holding a_n, b_n for multipole order n (1-based, so a[1] is the electric-dipole coefficient a_1).
"""
function mieCoefficients(particle::MieParticle, nMax::Int64)
    x = particle.sizeParameter

    # SIGN-CONVENTION FIX, found empirically on 29-Nov-2026 and left as a permanent, documented step --
    # NOT a cosmetic choice. The a_n/b_n formula below (Bohren & Huffman Eq. 4.53/4.88, via the
    # logarithmic derivative D_n) is correct exactly AS WRITTEN -- confirmed against FOUR independent
    # anchors: a real-index case (m=4/3, x=50, matched to 3e-7), two absorbing cases from Wiscombe's own
    # published MIEV0 test suite (x=0.055: Qext/Qsca/Qabs/g = 0.101491/0.000011/0.101480/0.000491,
    # matched to 7-8 significant figures; x=2: a_1=0.546520203397-0.152373857258i, b_1=0.389714727888+
    # 0.227896075256i, matched exactly), and the small-particle (Rayleigh) limit. BUT the formula's OWN
    # internal convention needs a POSITIVE imaginary part of m for absorption -- the opposite of the
    # m = n - i*k convention (negative imaginary part = absorption) that this struct's own docstring
    # promises, which is what Bohren & Huffman's and Wiscombe's own WORKED EXAMPLES use, and what
    # essentially every other Mie code expects. Fed directly with a negative-imaginary-part m, the
    # formula below silently computes the physics of an AMPLIFYING (gain) medium instead of an absorbing
    # one -- caught only because the result violated the hard physical bound |a_n|,|b_n| <= 1 at x=2, and
    # had the wrong sign of Qabs at x=0.055. Conjugating m ONCE, here, is the entire fix: every other
    # formula below is unchanged and is exactly as derived from the literature.
    m  = conj(particle.relativeIndex)
    mx = m * x

    # --- the logarithmic derivative D_n(m*x), by downward recursion (Wiscombe 1980) ---
    # Seeded with an arbitrary value (0) at an order well ABOVE nMax; by the time the recursion has
    # worked its way down to the orders actually used (n <= nMax), the seed's influence has decayed
    # away to well below double-precision accuracy. 15 extra orders is Wiscombe's own standard margin.
    nStart = max(nMax, round(Int64, abs(mx))) + 15
    D = zeros(ComplexF64, nStart)
    D[nStart] = 0.0 + 0.0im
    for  n = nStart:-1:2
        D[n-1] = n/mx - 1.0/(D[n] + n/mx)
    end

    # --- the real-argument Riccati-Bessel functions psi_n(x), chi_n(x), by upward recursion ---
    # Stored for n = -1, 0, 1, ..., nMax (array index n+2, so index 1 holds the n=-1 term and index 2
    # the n=0 term) because the Mie formula below needs both psi_n and psi_{n-1} (and likewise for chi)
    # at every order.
    psi = zeros(Float64, nMax+2);   psi[1] = cos(x);    psi[2] = sin(x)
    chi = zeros(Float64, nMax+2);   chi[1] = -sin(x);   chi[2] = cos(x)
    for  n = 1:nMax
        psi[n+2] = (2n-1)/x * psi[n+1] - psi[n]
        chi[n+2] = (2n-1)/x * chi[n+1] - chi[n]
    end

    # --- assemble a_n, b_n (Bohren & Huffman Eq. 4.53, in Wiscombe's D_n form) ---
    a = zeros(ComplexF64, nMax)
    b = zeros(ComplexF64, nMax)
    for  n = 1:nMax
        psin = psi[n+2];   psinm1 = psi[n+1]
        chin = chi[n+2];   chinm1 = chi[n+1]
        # xi_n = psi_n - i*chi_n is the (complex) Riccati-Bessel function of the third kind, built from
        # the OUTGOING spherical wave (a spherical Hankel function); it is what makes the scattered
        # field, at large distance from the sphere, an outgoing rather than an incoming or standing wave.
        xin   = psin   - im*chin
        xinm1 = psinm1 - im*chinm1
        Dn = D[n]
        a[n] = ( (Dn/m + n/x)*psin - psinm1 ) / ( (Dn/m + n/x)*xin - xinm1 )
        b[n] = ( (m*Dn + n/x)*psin - psinm1 ) / ( (m*Dn + n/x)*xin - xinm1 )
    end

    return( a, b )
end


"""
`MieScattering.mieCoefficients(particle::MieScattering.MieParticle)`
    ... the same Mie coefficients, choosing the number of multipole orders automatically via
        MieScattering.defaultMaxOrder, for a caller who does not want to think about convergence. Returns
        (a, b)::Tuple{Vector{ComplexF64},Vector{ComplexF64}} exactly as the other method.
"""
function mieCoefficients(particle::MieParticle)

    return( mieCoefficients(particle, defaultMaxOrder(particle.sizeParameter)) )
end


"""
`MieScattering.internalFieldCoefficients(particle::MieScattering.MieParticle, nMax::Int64)`
    ... the coefficients c_n, d_n of the ELECTROMAGNETIC FIELD INSIDE the sphere, the counterpart of
        mieCoefficients' a_n, b_n (which describe the field OUTSIDE). Physically, c_n weights the same
        magnetic-type (TE) vector spherical wave as b_n does outside, and d_n the same electric-type (TM)
        wave as a_n -- the "crossed" pairing (a_n<->d_n, b_n<->c_n) is a standard, if easily-missed, feature
        of the Mie boundary-value problem. These are what a nano-optics application needs for the NEAR
        field -- field enhancement just inside or at the surface of a nanoparticle, relevant e.g. to how a
        nearby emitter's radiation is reshaped (the Purcell effect this module's own docstring points
        toward) -- where mieCoefficients' far-field a_n, b_n alone say nothing.

        NUMERICAL METHOD: derived here, independently of mieCoefficients, directly from C. Maetzler's 2002
        report "MATLAB Functions for Mie Scattering and Absorption" (IAP Research Report 2002-11), which
        states (citing Bohren & Huffman 1983, pp. 100, 477) c_n, d_n via ordinary spherical Bessel functions
        rather than the logarithmic-derivative trick used for a_n, b_n. Recast into this module's own
        Riccati-Bessel/D_n notation (psi_n, chi_n, xi_n = psi_n - i*chi_n, D_n(z) = psi_n'(z)/psi_n(z)), using
        the Riccati-Bessel Wronskian identity psi_n(z)*chi_n'(z) - psi_n'(z)*chi_n(z) = -1 (true for every
        order n and every z, real or complex, and itself independently checkable from the n=0 case
        psi_0=sin, chi_0=cos), the result is

            c_n = i*m / { psi_n(mx) * [xi_n'(x) - m*D_n(mx)*xi_n(x)] }
            d_n = i*m / { psi_n(mx) * [m*xi_n'(x) - D_n(mx)*xi_n(x)] }

        where m is this module's internal (conjugated, see mieCoefficients' own sign-convention note) index
        and psi_n(mx), unlike D_n(mx), is NOT already available from the downward D_n recursion. It is
        obtained here by a SEPARATE, numerically stable forward recursion in n, psi_n(z) = psi_{n-1}(z) /
        (D_n(z) + n/z), seeded at psi_0(z) = sin(z) -- stable because it divides by an increasingly large
        factor exactly where the true psi_n(z) itself decays, so no error is amplified; the ordinary upward
        three-term recursion used for psi_n(x) at REAL x would be unstable here because mx is complex.

        VERIFIED, 30-Nov-2026: this closed form was checked, at the module's own four build-time anchors (the
        real-index m=4/3,x=50 case; absorbing Wiscombe Test Cases at x=0.055 and x=2; and a fourth,
        m=1.33-0.01i,x=10,nMax=25, case reaching further into the multipole sum) against a full, independent
        re-derivation: a direct transliteration of Maetzler's own mie_cd.m, evaluating ordinary (half-integer
        order) Bessel functions of complex argument rather than reusing any of this module's own D_n/psi/chi
        machinery. Agreement was better than 3e-14 relative at every order tested, in both c_n and d_n.

    + particle ::MieScattering.MieParticle   ... the sphere (size parameter, relative refractive index)
    + nMax     ::Int64                       ... the highest multipole order to compute

    Returns (c, d)::Tuple{Vector{ComplexF64},Vector{ComplexF64}}, each of length nMax, with c[n] = c_n.
"""
function internalFieldCoefficients(particle::MieParticle, nMax::Int64)
    x = particle.sizeParameter
    m  = conj(particle.relativeIndex)
    mx = m * x

    nStart = max(nMax, round(Int64, abs(mx))) + 15
    D = zeros(ComplexF64, nStart)
    D[nStart] = 0.0 + 0.0im
    for  n = nStart:-1:2
        D[n-1] = n/mx - 1.0/(D[n] + n/mx)
    end

    psi = zeros(Float64, nMax+2);   psi[1] = cos(x);    psi[2] = sin(x)
    chi = zeros(Float64, nMax+2);   chi[1] = -sin(x);   chi[2] = cos(x)
    for  n = 1:nMax
        psi[n+2] = (2n-1)/x * psi[n+1] - psi[n]
        chi[n+2] = (2n-1)/x * chi[n+1] - chi[n]
    end

    # --- psi_n(mx), by the SEPARATE forward recursion described in the docstring above ---
    psiMX = zeros(ComplexF64, nMax+1);   psiMX[1] = sin(mx)
    for  n = 1:nMax
        psiMX[n+1] = psiMX[n] / (D[n] + n/mx)
    end

    c = zeros(ComplexF64, nMax)
    d = zeros(ComplexF64, nMax)
    for  n = 1:nMax
        psin = psi[n+2];   psinm1 = psi[n+1]
        chin = chi[n+2];   chinm1 = chi[n+1]
        xin      = psin             - im*chin
        xiPrimen = (psinm1 - n/x*psin) - im*(chinm1 - n/x*chin)
        Dn = D[n]
        c[n] = im*m / ( psiMX[n+1] * ( xiPrimen - m*Dn*xin ) )
        d[n] = im*m / ( psiMX[n+1] * ( m*xiPrimen - Dn*xin ) )
    end

    return( c, d )
end


"""
`MieScattering.internalFieldCoefficients(particle::MieScattering.MieParticle)`
    ... the same internal-field coefficients, choosing the number of multipole orders automatically via
        MieScattering.defaultMaxOrder. Returns (c, d)::Tuple{Vector{ComplexF64},Vector{ComplexF64}} exactly
        as the other method.
"""
function internalFieldCoefficients(particle::MieParticle)

    return( internalFieldCoefficients(particle, defaultMaxOrder(particle.sizeParameter)) )
end


"""
`MieScattering.electricField(particle::MieScattering.MieParticle, rOverA::Float64, theta::Float64, phi::Float64, nMax::Int64)`
    ... the TOTAL electric field at one point, in units where the incident plane wave itself has unit
        amplitude and lengths are measured in units of the sphere's own radius a (rOverA = r/a; there is
        deliberately no actual wavelength or radius anywhere in this function, exactly as in
        mieCoefficients itself). For rOverA >= 1 this is the incident wave PLUS the scattered wave (what an
        instrument outside the sphere would actually measure); for rOverA < 1 it is the field that exists
        INSIDE the particle, built from internalFieldCoefficients' c_n, d_n -- there is no separate incident
        field inside, since the incident wave is not a separate physical entity there.

        WHY THIS FUNCTION, AND NOT JUST THE COEFFICIENTS THEMSELVES. a_n, b_n, c_n, d_n are abstract
        multipole weights; this is what a nano-optics application actually needs a NUMBER for -- the field
        strength (and hence intensity, and local density of states) at one specific point near or inside a
        nanoparticle, e.g. at the position of an emitting atom for a Purcell-effect estimate (see this
        module's own docstring).

        PHYSICS: Bohren & Huffman (1983), Ch. 4 -- the incident, scattered and internal fields are each a
        sum, over multipole order n, of the two vector spherical wave functions M_o1n, N_e1n (this problem's
        polarization picks out exactly these two of the four possible M/N harmonics; an electric field has
        no other components here). Built directly from the angular functions pi_n, tau_n
        (MieScattering.piTauFunctions) and the Riccati-Bessel functions this module already uses for the
        coefficients themselves -- regular (psi_n) for the incident and internal fields, outgoing
        (xi_n = psi_n - i*chi_n) for the scattered field, with the internal field's psi_n at the complex
        argument m*x*rOverA obtained by the same forward D_n-based recursion internalFieldCoefficients uses,
        for the same reason (the ordinary three-term recursion is unstable at a complex argument).

        VERIFIED, 30-Nov-2026, by three checks that need no literature lookup: (1) the TANGENTIAL components
        of this total field are CONTINUOUS across the sphere's surface (rOverA = 1), to ~1e-13 relative, at
        several angles for an absorbing particle (m=1.5-1.0i, x=0.3) -- a boundary condition c_n, d_n exist
        specifically to satisfy, so this checks those coefficients and the field construction here
        together; (2) at an INDEX-MATCHED sphere (relativeIndex = 1, so there is physically no particle at
        all) this routine's own a_n, b_n come out ~0 and c_n, d_n ~1 -- i.e. no scattering, and the internal
        field equals the incident field exactly, as it must; (3) the scattered field, isolated by evaluating
        this function once at the true particle and once at an index-matched (non-scattering) one of the
        same size and SUBTRACTING, reduces -- after dividing out the known outgoing-wave radial/phase factor
        exp(i*rho)/(-i*rho) -- to the ALREADY independently-anchored scatteringAmplitudes' S1(theta),
        S2(theta) with the relative error shrinking as EXACTLY 1/rOverA as rOverA grows (checked by doubling
        rOverA and confirming the error halves to five figures), the textbook subleading-order falloff of
        this asymptotic expansion -- a stronger confirmation than a single-point match, since a genuine bug
        would not generically reproduce the right CONVERGENCE RATE even if it happened to match at one
        radius. (A naive check that simply assumes the incident wave is negligible at a single very large
        rOverA, with no subtraction, is NOT valid here: each fixed-order term making up the incident wave
        decays with distance exactly as fast as the corresponding scattered-field term, since both are built
        from the same n(n+1)/rho-type radial falloff, so the incident contribution never becomes negligible
        in this per-order expansion no matter how large rOverA is taken -- it has to be subtracted, not
        assumed small.)

    + particle ::MieScattering.MieParticle   ... the sphere
    + rOverA   ::Float64                     ... the evaluation point's radial distance, in units of the
                                                  sphere's own radius a (rOverA = 1 is the surface); must be
                                                  > 0, since the field at the exact center is not evaluated
                                                  by this routine
    + theta    ::Float64, phi::Float64       ... the evaluation point's polar and azimuthal angle (radian),
                                                  in the frame where the incident wave travels along the
                                                  polar axis and is polarized along phi = 0
    + nMax     ::Int64                       ... the highest multipole order to sum

    Returns (Er, Etheta, Ephi)::NTuple{3,ComplexF64}, the field's spherical components.
"""
function electricField(particle::MieParticle, rOverA::Float64, theta::Float64, phi::Float64, nMax::Int64)
    rOverA > 0.0   ||   error("rOverA must be > 0; the field at the exact center is not evaluated by this routine.")
    x = particle.sizeParameter
    m = conj(particle.relativeIndex)

    piArr, tauArr = piTauFunctions(nMax, theta)
    En = [im^n * (2n+1)/(n*(n+1)) for n = 1:nMax]

    if  rOverA >= 1.0
        rho = x * rOverA
        psi = zeros(Float64, nMax+2);   psi[1] = cos(rho);    psi[2] = sin(rho)
        chi = zeros(Float64, nMax+2);   chi[1] = -sin(rho);   chi[2] = cos(rho)
        for  n = 1:nMax
            psi[n+2] = (2n-1)/rho * psi[n+1] - psi[n]
            chi[n+2] = (2n-1)/rho * chi[n+1] - chi[n]
        end

        a, b = mieCoefficients(particle, nMax)

        Er = 0.0+0.0im;   Et = 0.0+0.0im;   Ep = 0.0+0.0im
        for  n = 1:nMax
            psin = psi[n+2];   psinm1 = psi[n+1];   chin = chi[n+2];   chinm1 = chi[n+1]
            psiPrimen = psinm1 - n/rho*psin;         chiPrimen = chinm1 - n/rho*chin
            xin       = psin - im*chin;              xiPrimen  = psiPrimen - im*chiPrimen

            # the incident wave, M_o1n^(1) - i*N_e1n^(1), built from the REGULAR (psi) radial function
            Mt_i = cos(phi)*piArr[n]*(psin/rho);           Mp_i = -sin(phi)*tauArr[n]*(psin/rho)
            Nr_i = n*(n+1)*sin(theta)*piArr[n]*(psin/rho^2)*cos(phi)
            Nt_i = cos(phi)*tauArr[n]*(psiPrimen/rho);     Np_i = -sin(phi)*piArr[n]*(psiPrimen/rho)

            # the scattered wave, i*a_n*N_e1n^(3) - b_n*M_o1n^(3), built from the OUTGOING (xi) function
            Mt_s = cos(phi)*piArr[n]*(xin/rho);            Mp_s = -sin(phi)*tauArr[n]*(xin/rho)
            Nr_s = n*(n+1)*sin(theta)*piArr[n]*(xin/rho^2)*cos(phi)
            Nt_s = cos(phi)*tauArr[n]*(xiPrimen/rho);      Np_s = -sin(phi)*piArr[n]*(xiPrimen/rho)

            Er = Er + En[n]*( -im*Nr_i + im*a[n]*Nr_s )
            Et = Et + En[n]*( (Mt_i - im*Nt_i) + (im*a[n]*Nt_s - b[n]*Mt_s) )
            Ep = Ep + En[n]*( (Mp_i - im*Np_i) + (im*a[n]*Np_s - b[n]*Mp_s) )
        end

        return( Er, Et, Ep )

    else
        mx = m * x * rOverA

        nStart = max(nMax, round(Int64, abs(mx))) + 15
        D = zeros(ComplexF64, nStart);   D[nStart] = 0.0+0.0im
        for  n = nStart:-1:2
            D[n-1] = n/mx - 1.0/(D[n] + n/mx)
        end
        psiMX = zeros(ComplexF64, nMax+1);   psiMX[1] = sin(mx)
        for  n = 1:nMax
            psiMX[n+1] = psiMX[n] / (D[n] + n/mx)
        end

        c, d = internalFieldCoefficients(particle, nMax)

        Er = 0.0+0.0im;   Et = 0.0+0.0im;   Ep = 0.0+0.0im
        for  n = 1:nMax
            psin = psiMX[n+1];   psiPrimen = D[n]*psin

            Mt = cos(phi)*piArr[n]*(psin/mx);         Mp = -sin(phi)*tauArr[n]*(psin/mx)
            Nr = n*(n+1)*sin(theta)*piArr[n]*(psin/mx^2)*cos(phi)
            Nt = cos(phi)*tauArr[n]*(psiPrimen/mx);   Np = -sin(phi)*piArr[n]*(psiPrimen/mx)

            Er = Er + En[n]*( -im*d[n]*Nr )
            Et = Et + En[n]*( c[n]*Mt - im*d[n]*Nt )
            Ep = Ep + En[n]*( c[n]*Mp - im*d[n]*Np )
        end

        return( Er, Et, Ep )
    end
end


"""
`MieScattering.electricField(particle::MieScattering.MieParticle, rOverA::Float64, theta::Float64, phi::Float64)`
    ... the same total electric field, choosing the number of multipole orders automatically via
        MieScattering.defaultMaxOrder. Returns (Er, Etheta, Ephi)::NTuple{3,ComplexF64} exactly as the
        other method.
"""
function electricField(particle::MieParticle, rOverA::Float64, theta::Float64, phi::Float64)

    return( electricField(particle, rOverA, theta, phi, defaultMaxOrder(particle.sizeParameter)) )
end


"""
`struct  MieScattering.MieEfficiencies`
    ... the four standard integrated (angle-independent) results of a Mie-scattering calculation, each an
        EFFICIENCY FACTOR: a cross section divided by the sphere's own geometric cross section pi*a^2, so
        that Q = 1 means "the sphere scatters/absorbs/extinguishes exactly as much light as its silhouette
        physically blocks" -- values well above 1 are common and signal a RESONANCE (the sphere is a much
        better scatterer, at that wavelength and size, than its mere geometric size would suggest, exactly
        the kind of enhancement nano-optics deliberately exploits).

    + Qext   ::Float64   ... EXTINCTION efficiency: the fraction of incident power removed from the forward
                              beam, by scattering AND absorption together (Qext = Qsca + Qabs always, by the
                              optical theorem -- a provable identity, not an approximation)
    + Qsca   ::Float64   ... SCATTERING efficiency: the fraction of incident power re-radiated in some
                              direction
    + Qabs   ::Float64   ... ABSORPTION efficiency: the fraction of incident power converted to heat inside
                              the particle; Qabs = 0 EXACTLY for a non-absorbing (real relativeIndex) sphere,
                              a useful sanity check with no literature lookup needed
    + g      ::Float64   ... the ASYMMETRY PARAMETER, <cos(theta)>, the scattering-weighted average cosine of
                              the deflection angle: g = 0 for symmetric (e.g. pure dipole) scattering, g -> 1
                              for a sphere that scatters almost entirely forward (typical once the sphere is
                              larger than the wavelength)
"""
struct   MieEfficiencies
    Qext        ::Float64
    Qsca        ::Float64
    Qabs        ::Float64
    g           ::Float64
end


function Base.show(io::IO, eff::MieEfficiencies)
    print(io, "Mie efficiencies:  Qext = $(eff.Qext),  Qsca = $(eff.Qsca),  Qabs = $(eff.Qabs),  g = $(eff.g)")
end


"""
`MieScattering.efficiencyFactors(particle::MieScattering.MieParticle, nMax::Int64)`
    ... forms the four MieScattering.MieEfficiencies from MieScattering.mieCoefficients(particle, nMax),
        by the standard sums over multipole order (Bohren & Huffman Eq. 4.61-4.62): Qext and Qsca are each a
        single sum weighted by (2n+1) -- the same (2n+1) multiplicity familiar from summing over magnetic
        substates of a rank-n multipole in atomic/nuclear physics -- and g is a sum that couples
        NEIGHBOURING multipole orders (n and n+1) together, which is why a sphere's forward-scattering bias
        is a genuinely MULTI-multipole interference effect rather than a property of any single multipole
        term alone. A eff::MieScattering.MieEfficiencies is returned.
"""
function efficiencyFactors(particle::MieParticle, nMax::Int64)
    a, b = mieCoefficients(particle, nMax)
    x    = particle.sizeParameter

    Qext = 0.0;   Qsca = 0.0
    for  n = 1:nMax
        Qext += (2n+1) * real(a[n] + b[n])
        Qsca += (2n+1) * (abs(a[n])^2 + abs(b[n])^2)
    end
    Qext = Qext * 2.0/x^2
    Qsca = Qsca * 2.0/x^2
    Qabs = Qext - Qsca

    # the asymmetry parameter's weighted sum: a NEIGHBOUR-coupling term (n with n+1) plus a SAME-order
    # electric-magnetic cross term (a_n with b_n); see the struct's own docstring for why two separate
    # sums, with two different index ranges, are needed rather than one.
    gSum = 0.0
    for  n = 1:nMax-1
        gSum += ( n*(n+2)/(n+1) ) * real( a[n]*conj(a[n+1]) + b[n]*conj(b[n+1]) )
    end
    for  n = 1:nMax
        gSum += ( (2n+1)/(n*(n+1)) ) * real( a[n]*conj(b[n]) )
    end
    g = (4.0/(x^2 * Qsca)) * gSum

    return( MieEfficiencies(Qext, Qsca, Qabs, g) )
end


"""
`MieScattering.piTauFunctions(nMax::Int64, theta::Float64)`
    ... the two families of ANGULAR functions pi_n(cos(theta)), tau_n(cos(theta)), for n = 1, ..., nMax, that
        the scattered field's two TRANSVERSE (theta- and phi-direction) components are built from -- the
        vector analogue of the ordinary Legendre polynomial P_n(cos(theta)), which is all a SCALAR field's
        angular dependence ever needs. Physically, pi_n carries the part of the n-th multipole's radiation
        pattern that stays in the SAME linear-polarization sense as the incident light, tau_n the part that
        rotates 90 degrees into the other sense -- which is why light scattered by a sphere is, in general,
        PARTIALLY POLARIZED even for unpolarized incident light: MieScattering.efficiencyFactors' four
        INTEGRATED numbers (built from |a_n|, |b_n| alone) cannot see this at all, while the angle-resolved
        quantities built from pi_n, tau_n below can.

        Bohren & Huffman's (1983) own standard recursion (their Eq. 4.46-4.47), run upward from n = 1:

            pi_1 = 1,  pi_n = [(2n-1)/(n-1)]*cos(theta)*pi_{n-1} - [n/(n-1)]*pi_{n-2}   (n >= 2)
            tau_n = n*cos(theta)*pi_n - (n+1)*pi_{n-1}

        Returns (pi, tau)::Tuple{Vector{Float64},Vector{Float64}}, each of length nMax and 1-based (pi[1] is
        pi_1, the n=1 term).
"""
function piTauFunctions(nMax::Int64, theta::Float64)
    ct = cos(theta)
    piArray  = zeros(Float64, nMax)
    tauArray = zeros(Float64, nMax)
    piPrev2  = 0.0   # pi_0, used only to seed the n=2 step
    piPrev1  = 0.0   # will become pi_{n-1} as n advances
    for  n = 1:nMax
        piN = n == 1  ?  1.0  :  ((2n-1)/(n-1))*ct*piPrev1 - (n/(n-1))*piPrev2
        tauN = n*ct*piN - (n+1)*piPrev1
        piArray[n]  = piN
        tauArray[n] = tauN
        piPrev2 = piPrev1;   piPrev1 = piN
    end

    return( piArray, tauArray )
end


"""
`MieScattering.scatteringAmplitudes(particle::MieScattering.MieParticle, theta::Float64, nMax::Int64)`
    ... the complex SCATTERING AMPLITUDE functions S1(theta), S2(theta) (Bohren & Huffman Eq. 4.74): the
        scattered field's amplitude, at polar angle theta measured from the forward (incident-beam)
        direction, for the two orthogonal linear polarizations -- S1 for light polarized PERPENDICULAR to
        the scattering plane (the plane containing the incident and scattered directions), S2 for light
        polarized WITHIN it. Unlike MieScattering.efficiencyFactors' four angle-INDEPENDENT numbers, S1 and
        S2 carry the sphere's full angle-resolved scattering pattern: the differential scattering cross
        section for unpolarized incident light is proportional to (|S1|^2+|S2|^2)/2, and the DIFFERENCE
        between |S1|^2 and |S2|^2 is the (generally nonzero) degree of linear polarization of the scattered
        light, even though the incident light carried none.

            S1(theta) = Sum_n [(2n+1)/(n(n+1))] [a_n*pi_n(cos(theta)) + b_n*tau_n(cos(theta))]
            S2(theta) = Sum_n [(2n+1)/(n(n+1))] [a_n*tau_n(cos(theta)) + b_n*pi_n(cos(theta))]

        AUDITED 29-Nov-2026: matches an independent, real-index MIEV0 printout (m=0.75, x=10, four angles) to
        ~3e-5 -- but only after CONJUGATING that specific printed table first. This is understood and is not
        a defect: S1, S2 here follow Bohren's own exp(-i*omega*t) convention throughout, the SAME convention
        MieScattering.mieCoefficients is independently anchored to (four other checks, none needing this
        conjugation); the one webpage this S1/S2 table was read from documents its OWN default display as
        the opposite (exp(+i*omega*t)) convention, whose amplitudes are, by construction, the complex
        conjugates of Bohren's. MieScattering.backscatteringEfficiency (|S1|^2-based, hence insensitive to
        this ambiguity) matches that same source directly, with no conjugation needed, across seven further
        cases spanning x = 0.099 to 1000 -- confirming the magnitude structure independently of this one
        display-convention wrinkle.

        Returns (S1, S2)::Tuple{ComplexF64,ComplexF64}.
"""
function scatteringAmplitudes(particle::MieParticle, theta::Float64, nMax::Int64)
    a, b     = mieCoefficients(particle, nMax)
    piArray, tauArray = piTauFunctions(nMax, theta)

    S1 = 0.0 + 0.0im;   S2 = 0.0 + 0.0im
    for  n = 1:nMax
        weight = (2n+1) / (n*(n+1))
        S1 = S1 + weight * ( a[n]*piArray[n] + b[n]*tauArray[n] )
        S2 = S2 + weight * ( a[n]*tauArray[n] + b[n]*piArray[n] )
    end

    return( S1, S2 )
end


"""
`MieScattering.scatteringAmplitudes(particle::MieScattering.MieParticle, theta::Float64)`
    ... the same scattering amplitudes, choosing the number of multipole orders automatically via
        MieScattering.defaultMaxOrder. Returns (S1, S2)::Tuple{ComplexF64,ComplexF64} exactly as the other
        method.
"""
function scatteringAmplitudes(particle::MieParticle, theta::Float64)

    return( scatteringAmplitudes(particle, theta, defaultMaxOrder(particle.sizeParameter)) )
end


"""
`MieScattering.backscatteringEfficiency(particle::MieScattering.MieParticle, nMax::Int64)`
    ... the BACKSCATTERING efficiency Qback = |2*S1(pi)/x|^2 -- the direction a radar or lidar instrument
        actually looks in (theta = pi, i.e. directly back toward the source), as opposed to the
        forward-direction-dominated total MieScattering.efficiencyFactors. A value::Float64 is returned.
"""
function backscatteringEfficiency(particle::MieParticle, nMax::Int64)
    S1, S2 = scatteringAmplitudes(particle, Float64(pi), nMax)
    x = particle.sizeParameter

    return( abs(2*S1/x)^2 )
end


"""
`MieScattering.backscatteringEfficiency(particle::MieScattering.MieParticle)`
    ... the same backscattering efficiency, choosing the number of multipole orders automatically via
        MieScattering.defaultMaxOrder. A value::Float64 is returned.
"""
function backscatteringEfficiency(particle::MieParticle)

    return( backscatteringEfficiency(particle, defaultMaxOrder(particle.sizeParameter)) )
end


"""
`MieScattering.efficiencyFactors(particle::MieScattering.MieParticle)`
    ... the same four efficiencies, choosing the number of multipole orders automatically via
        MieScattering.defaultMaxOrder. A eff::MieScattering.MieEfficiencies is returned.
"""
function efficiencyFactors(particle::MieParticle)

    return( efficiencyFactors(particle, defaultMaxOrder(particle.sizeParameter)) )
end

end # module
