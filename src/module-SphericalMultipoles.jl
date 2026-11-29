"""
`module JAC.SphericalMultipoles`
... a submodule of JAC that builds coupled spherical harmonics -- the Clebsch-Gordan-coupled tensor products
    of ordinary spherical harmonics taken at DIFFERENT solid angles -- as RacahExpressions, ready for
    RacahAlgebra.evaluate() to simplify. These are the natural multipole building blocks for EM multipole
    fields and for nano-optics / quantum-optics radiation-pattern work (Varshalovich et al. 1988); see
    background/Manual-Jac-p.tex, section "Bipolar and tripolar spherical harmonics".

    STATUS, 29-Nov-2026: the maintainer resumed this thread and asked for the tripolar harmonic and its
    alternate coupling sequence (challenges list S46, stage 1) -- both now implemented below, built the same
    way as the bipolar harmonic and verified the same way (a direct numeric Clebsch-Gordan-coupled sum, plus
    the known 6j recoupling relation connecting the two coupling sequences to each other). Not implemented:
    vector/spinor spherical harmonics (S46 stage 2) and anything beyond -- picking either up is a new task.
"""
module  SphericalMultipoles


using   SymEngine,  ..AngularMomentum, ..Basics,  ..Defaults,  ..RacahAlgebra

export  BipolarHarmonic, additionTheorem, TripolarHarmonic, TripolarHarmonicAlt


"""
`struct  SphericalMultipoles.BipolarHarmonic`
    ... defines the bipolar spherical harmonic {Y_l1(Omega1) x Y_l2(Omega2)}_LM, the irreducible tensor
        product of two ordinary spherical harmonics taken at independent solid angles (Varshalovich et al.
        1988); represented by its underlying RacahExpression, ready for RacahAlgebra.evaluate() to simplify.

    + l1, l2    ::Basic                        ... the two coupled ranks
    + L, M      ::Basic                        ... the total rank and its projection
    + rex       ::RacahAlgebra.RacahExpression ... the Clebsch-Gordan-coupled sum of Y_l1m1(Omega1) Y_l2m2(Omega2)
"""
struct   BipolarHarmonic
    l1          ::Basic
    l2          ::Basic
    L           ::Basic
    M           ::Basic
    rex         ::RacahAlgebra.RacahExpression
end


"""
`SphericalMultipoles.BipolarHarmonic(l1::Basic, l2::Basic, L::Basic, M::Basic,
                                        theta1::Basic, phi1::Basic, theta2::Basic, phi2::Basic)`
    ... constructor for the bipolar spherical harmonic {Y_l1(theta1,phi1) x Y_l2(theta2,phi2)}_LM, built
        entirely from the already-existing RacahAlgebra.ClebschGordanExpansion and RacahAlgebra.Ylm -- nothing
        here is reimplemented. A bh::SphericalMultipoles.BipolarHarmonic is returned.
"""
function BipolarHarmonic(l1::Basic, l2::Basic, L::Basic, M::Basic, theta1::Basic, phi1::Basic, theta2::Basic, phi2::Basic)
    wl1 = RacahAlgebra.AngMomentum(l1);    wl2 = RacahAlgebra.AngMomentum(l2)
    wL  = RacahAlgebra.AngMomentum(L);     wM  = RacahAlgebra.AngMomentum(M)
    # Fresh (randomly-suffixed) magnetic quantum numbers, so that two independently-built BipolarHarmonic's
    # can be multiplied together (as the orthogonality integral needs) without colliding on m1, m2
    m1  = Basic("m1_" * string(floor(Int64, 10000*rand())))
    m2  = Basic("m2_" * string(floor(Int64, 10000*rand())))

    cgRex = RacahAlgebra.ClebschGordanExpansion(wl1, m1, wl2, m2, wL, wM)
    y1Rex = RacahExpression( Basic[], RacahAlgebra.Integral[], Basic(0), Basic(1), RacahAlgebra.Kronecker[], RacahAlgebra.Triangle[],
                                RacahAlgebra.W3j[], RacahAlgebra.W6j[], RacahAlgebra.W9j[], [RacahAlgebra.Ylm(wl1, m1, theta1, phi1)], RacahAlgebra.Djpq[] )
    y2Rex = RacahExpression( Basic[], RacahAlgebra.Integral[], Basic(0), Basic(1), RacahAlgebra.Kronecker[], RacahAlgebra.Triangle[],
                                RacahAlgebra.W3j[], RacahAlgebra.W6j[], RacahAlgebra.W9j[], [RacahAlgebra.Ylm(wl2, m2, theta2, phi2)], RacahAlgebra.Djpq[] )
    rex = cgRex * y1Rex * y2Rex

    return( BipolarHarmonic(wl1, wl2, wL, wM, rex) )
end


function Base.string(bh::BipolarHarmonic)
    return( "{Y_$(bh.l1)(Omega1) x Y_$(bh.l2)(Omega2)}_{$(bh.L),$(bh.M)} = " * string(bh.rex) )
end

function Base.show(io::IO, bh::BipolarHarmonic)
    print(io, Base.string(bh))
end


"""
`SphericalMultipoles.additionTheorem(l::Basic, theta1::Basic, phi1::Basic, theta2::Basic, phi2::Basic)`
    ... returns the bipolar harmonic {Y_l(theta1,phi1) x Y_l(theta2,phi2)}_00 -- the same-rank, zero-total-rank
        special case of BipolarHarmonic, which is the spherical-harmonic ADDITION THEOREM in disguise:

            {Y_l x Y_l}_00  =  (-1)^l  sqrt(2l+1)/(4*pi)  P_l(cos gamma)

        where gamma is the angle between the two directions n1, n2 (cos gamma = cos theta1 cos theta2 +
        sin theta1 sin theta2 cos(phi1-phi2)) and P_l is the ordinary Legendre polynomial. This single-rank
        case is the most common real use of the bipolar harmonic: it is the multipole term behind
        Mie-scattering phase functions (nano-optics) and photon/particle angular-correlation functions
        (quantum optics, and atomic cascade correlations already within JAC's own scope). A
        bh::SphericalMultipoles.BipolarHarmonic is returned, with l1 = l2 = l and L = M = 0.

    AUDITED 22-Nov-2026: numerically verified against GSL.sf_legendre_Pl for l = 0..4; see
    project_racah_equivalentform_nondeterminism.md
"""
function additionTheorem(l::Basic, theta1::Basic, phi1::Basic, theta2::Basic, phi2::Basic)
    return( BipolarHarmonic(l, l, Basic(0), Basic(0), theta1, phi1, theta2, phi2) )
end


"""
`struct  SphericalMultipoles.TripolarHarmonic`
    ... defines the tripolar spherical harmonic {Y_l1(Omega1) x {Y_l2(Omega2) x Y_l3(Omega3)}_l23}_LM, the
        rank-l23 pair Y_l2,Y_l3 coupled first and then coupled to Y_l1 (Varshalovich et al. 1988); represented
        by its underlying RacahExpression, ready for RacahAlgebra.evaluate() to simplify.

    + l1, l2, l3 ::Basic                        ... the three coupled ranks
    + l23        ::Basic                        ... the intermediate rank of the Y_l2, Y_l3 pair
    + L, M       ::Basic                        ... the total rank and its projection
    + rex        ::RacahAlgebra.RacahExpression ... the doubly Clebsch-Gordan-coupled sum of
                                                      Y_l1m1(Omega1) Y_l2m2(Omega2) Y_l3m3(Omega3)
"""
struct   TripolarHarmonic
    l1          ::Basic
    l2          ::Basic
    l3          ::Basic
    l23         ::Basic
    L           ::Basic
    M           ::Basic
    rex         ::RacahAlgebra.RacahExpression
end


"""
`SphericalMultipoles.TripolarHarmonic(l1::Basic, l2::Basic, l3::Basic, l23::Basic, L::Basic, M::Basic,
                                        theta1::Basic, phi1::Basic, theta2::Basic, phi2::Basic,
                                        theta3::Basic, phi3::Basic)`
    ... constructor for the tripolar spherical harmonic {Y_l1(theta1,phi1) x {Y_l2(theta2,phi2) x
        Y_l3(theta3,phi3)}_l23}_LM, built entirely from two nested RacahAlgebra.ClebschGordanExpansion layers
        and RacahAlgebra.Ylm, exactly as SphericalMultipoles.BipolarHarmonic is -- nothing here is
        reimplemented. A th::SphericalMultipoles.TripolarHarmonic is returned.
"""
function TripolarHarmonic(l1::Basic, l2::Basic, l3::Basic, l23::Basic, L::Basic, M::Basic,
                            theta1::Basic, phi1::Basic, theta2::Basic, phi2::Basic, theta3::Basic, phi3::Basic)
    wl1 = RacahAlgebra.AngMomentum(l1);    wl2  = RacahAlgebra.AngMomentum(l2)
    wl3 = RacahAlgebra.AngMomentum(l3);    wl23 = RacahAlgebra.AngMomentum(l23)
    wL  = RacahAlgebra.AngMomentum(L);     wM   = RacahAlgebra.AngMomentum(M)
    # Fresh (randomly-suffixed) magnetic quantum numbers, so that two independently-built harmonics can be
    # multiplied together without colliding on m1, m2, m3, m23 -- the same device BipolarHarmonic uses
    m1  = Basic("m1_"  * string(floor(Int64, 10000*rand())))
    m2  = Basic("m2_"  * string(floor(Int64, 10000*rand())))
    m3  = Basic("m3_"  * string(floor(Int64, 10000*rand())))
    m23 = Basic("m23_" * string(floor(Int64, 10000*rand())))

    cgOuter = RacahAlgebra.ClebschGordanExpansion(wl1, m1, wl23, m23, wL, wM)
    cgInner = RacahAlgebra.ClebschGordanExpansion(wl2, m2, wl3, m3, wl23, m23)

    y1Rex = RacahExpression( Basic[], RacahAlgebra.Integral[], Basic(0), Basic(1), RacahAlgebra.Kronecker[], RacahAlgebra.Triangle[],
                                RacahAlgebra.W3j[], RacahAlgebra.W6j[], RacahAlgebra.W9j[], [RacahAlgebra.Ylm(wl1, m1, theta1, phi1)], RacahAlgebra.Djpq[] )
    y2Rex = RacahExpression( Basic[], RacahAlgebra.Integral[], Basic(0), Basic(1), RacahAlgebra.Kronecker[], RacahAlgebra.Triangle[],
                                RacahAlgebra.W3j[], RacahAlgebra.W6j[], RacahAlgebra.W9j[], [RacahAlgebra.Ylm(wl2, m2, theta2, phi2)], RacahAlgebra.Djpq[] )
    y3Rex = RacahExpression( Basic[], RacahAlgebra.Integral[], Basic(0), Basic(1), RacahAlgebra.Kronecker[], RacahAlgebra.Triangle[],
                                RacahAlgebra.W3j[], RacahAlgebra.W6j[], RacahAlgebra.W9j[], [RacahAlgebra.Ylm(wl3, m3, theta3, phi3)], RacahAlgebra.Djpq[] )
    rex = cgOuter * cgInner * y1Rex * y2Rex * y3Rex

    return( TripolarHarmonic(wl1, wl2, wl3, wl23, wL, wM, rex) )
end


function Base.string(th::TripolarHarmonic)
    return( "{Y_$(th.l1)(Omega1) x {Y_$(th.l2)(Omega2) x Y_$(th.l3)(Omega3)}_$(th.l23)}_{$(th.L),$(th.M)} = " * string(th.rex) )
end

function Base.show(io::IO, th::TripolarHarmonic)
    print(io, Base.string(th))
end


"""
`struct  SphericalMultipoles.TripolarHarmonicAlt`
    ... defines the alternate-coupling tripolar spherical harmonic {{Y_l1(Omega1) x Y_l2(Omega2)}_l12 x
        Y_l3(Omega3)}_LM, the rank-l12 pair Y_l1,Y_l2 coupled first and then coupled to Y_l3 -- the "alternate
        coupling sequence (l1+l2)+l3" that this module's own docstring deferred (Varshalovich et al. 1988).
        For general l12, l23 this is a DIFFERENT object from SphericalMultipoles.TripolarHarmonic at the same
        (l1,l2,l3,L,M); the two are related by the standard three-angular-momentum recoupling transformation
        (a Wigner 6j symbol), not equal term by term. Represented by its underlying RacahExpression.

    + l1, l2, l3 ::Basic                        ... the three coupled ranks
    + l12        ::Basic                        ... the intermediate rank of the Y_l1, Y_l2 pair
    + L, M       ::Basic                        ... the total rank and its projection
    + rex        ::RacahAlgebra.RacahExpression ... the doubly Clebsch-Gordan-coupled sum of
                                                      Y_l1m1(Omega1) Y_l2m2(Omega2) Y_l3m3(Omega3)
"""
struct   TripolarHarmonicAlt
    l1          ::Basic
    l2          ::Basic
    l3          ::Basic
    l12         ::Basic
    L           ::Basic
    M           ::Basic
    rex         ::RacahAlgebra.RacahExpression
end


"""
`SphericalMultipoles.TripolarHarmonicAlt(l1::Basic, l2::Basic, l3::Basic, l12::Basic, L::Basic, M::Basic,
                                            theta1::Basic, phi1::Basic, theta2::Basic, phi2::Basic,
                                            theta3::Basic, phi3::Basic)`
    ... constructor for the alternate-coupling tripolar harmonic {{Y_l1(theta1,phi1) x Y_l2(theta2,phi2)}_l12
        x Y_l3(theta3,phi3)}_LM, built the same way as SphericalMultipoles.TripolarHarmonic but coupling the
        (l1,l2) pair first instead of (l2,l3). A th::SphericalMultipoles.TripolarHarmonicAlt is returned.
"""
function TripolarHarmonicAlt(l1::Basic, l2::Basic, l3::Basic, l12::Basic, L::Basic, M::Basic,
                               theta1::Basic, phi1::Basic, theta2::Basic, phi2::Basic, theta3::Basic, phi3::Basic)
    wl1 = RacahAlgebra.AngMomentum(l1);    wl2  = RacahAlgebra.AngMomentum(l2)
    wl3 = RacahAlgebra.AngMomentum(l3);    wl12 = RacahAlgebra.AngMomentum(l12)
    wL  = RacahAlgebra.AngMomentum(L);     wM   = RacahAlgebra.AngMomentum(M)
    m1  = Basic("m1_"  * string(floor(Int64, 10000*rand())))
    m2  = Basic("m2_"  * string(floor(Int64, 10000*rand())))
    m3  = Basic("m3_"  * string(floor(Int64, 10000*rand())))
    m12 = Basic("m12_" * string(floor(Int64, 10000*rand())))

    cgOuter = RacahAlgebra.ClebschGordanExpansion(wl12, m12, wl3, m3, wL, wM)
    cgInner = RacahAlgebra.ClebschGordanExpansion(wl1, m1, wl2, m2, wl12, m12)

    y1Rex = RacahExpression( Basic[], RacahAlgebra.Integral[], Basic(0), Basic(1), RacahAlgebra.Kronecker[], RacahAlgebra.Triangle[],
                                RacahAlgebra.W3j[], RacahAlgebra.W6j[], RacahAlgebra.W9j[], [RacahAlgebra.Ylm(wl1, m1, theta1, phi1)], RacahAlgebra.Djpq[] )
    y2Rex = RacahExpression( Basic[], RacahAlgebra.Integral[], Basic(0), Basic(1), RacahAlgebra.Kronecker[], RacahAlgebra.Triangle[],
                                RacahAlgebra.W3j[], RacahAlgebra.W6j[], RacahAlgebra.W9j[], [RacahAlgebra.Ylm(wl2, m2, theta2, phi2)], RacahAlgebra.Djpq[] )
    y3Rex = RacahExpression( Basic[], RacahAlgebra.Integral[], Basic(0), Basic(1), RacahAlgebra.Kronecker[], RacahAlgebra.Triangle[],
                                RacahAlgebra.W3j[], RacahAlgebra.W6j[], RacahAlgebra.W9j[], [RacahAlgebra.Ylm(wl3, m3, theta3, phi3)], RacahAlgebra.Djpq[] )
    rex = cgOuter * cgInner * y1Rex * y2Rex * y3Rex

    return( TripolarHarmonicAlt(wl1, wl2, wl3, wl12, wL, wM, rex) )
end


function Base.string(th::TripolarHarmonicAlt)
    return( "{{Y_$(th.l1)(Omega1) x Y_$(th.l2)(Omega2)}_$(th.l12) x Y_$(th.l3)(Omega3)}_{$(th.L),$(th.M)} = " * string(th.rex) )
end

function Base.show(io::IO, th::TripolarHarmonicAlt)
    print(io, Base.string(th))
end

end # module
