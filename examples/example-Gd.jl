#
println("Gd) Symbolic simplification of Racah expressions including spherical harmonics and Wigner rotation matrices.")
#
using SymEngine
j1  = Basic(:j1);    j2  = Basic(:j2);    j3  = Basic(:j3);    j4  = Basic(:j4);    j5  = Basic(:j5);   j  = Basic(:j)
l1  = Basic(:l1);    l2  = Basic(:l2);    l3  = Basic(:l3);    l4  = Basic(:l4);    l5  = Basic(:l5)
m1  = Basic(:m1);    m2  = Basic(:m2);    m3  = Basic(:m3);    m4  = Basic(:m4);    m5  = Basic(:m5)
p1  = Basic(:p1);    p2  = Basic(:p2);    p3  = Basic(:p3);    p4  = Basic(:p4);    p5  = Basic(:p5);   p  = Basic(:p)
q1  = Basic(:q1);    q2  = Basic(:q2);    q3  = Basic(:q3);    q4  = Basic(:q4);    q5  = Basic(:q5);   q  = Basic(:q)

alpha  = Basic(:alpha);    beta  = Basic(:beta);    gamma  = Basic(:gamma)
alpha1 = Basic(:alpha1);   beta1 = Basic(:beta1);   gamma1 = Basic(:gamma1)
theta  = Basic(:theta);    phi   = Basic(:phi)
theta1 = Basic(:theta1);   phi1  = Basic(:phi1)
theta2 = Basic(:theta2);   phi2  = Basic(:phi2)
J   = Basic(:J)

if  true
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ...
    # Compute
    w1  = RacahAlgebra.DFunction(j1, p1, q1, alpha, beta, gamma);    println("w1  = $w1")
    w2  = RacahAlgebra.Djpq(j,p,q,beta);                             println("w2  = $w2")
    wa  = RacahAlgebra.Ylm(l1,m1,theta1,phi1);                       println("wa  = $wa")
    rex = RacahAlgebra.symmetricForms(w2);                           println("rex = $rex")
    #
elseif false
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ...
    # SphericalMultipoles.BipolarHarmonic and its l1=l2,L=M=0 special case, the spherical-harmonic ADDITION
    # THEOREM -- the Clebsch-Gordan-coupled product of two ordinary spherical harmonics at two INDEPENDENT
    # solid angles, represented as a RacahExpression. additionTheorem's own result is, after
    # RacahAlgebra.evaluate() simplifies it, a single Legendre polynomial P_l(cos gamma) times a constant,
    # where gamma is the angle between the two directions (Varshalovich et al. 1988).
    bh = SphericalMultipoles.BipolarHarmonic(Basic(1), Basic(2), Basic(2), Basic(0), theta1, phi1, theta2, phi2)
    println("bh = $bh")
    at = SphericalMultipoles.additionTheorem(Basic(3), theta1, phi1, theta2, phi2)
    println("at = $at")
    #
elseif false
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ...
    # SphericalMultipoles.TripolarHarmonic and TripolarHarmonicAlt -- the two different ways to couple
    # three ordinary spherical harmonics to one common total rank L (coupling l2,l3 first, or l1,l2 first).
    # The two are related by a Wigner 6j recoupling coefficient, verified numerically to machine precision
    # when this module was built (see CLAUDE.md's challenges-list entry S46).
    th1 = SphericalMultipoles.TripolarHarmonic(Basic(1), Basic(1), Basic(2), Basic(1), Basic(2), Basic(0),
                                                 theta1, phi1, theta2, phi2, theta, phi)
    println("th1 (l2,l3 coupled first)   = $th1")
    th2 = SphericalMultipoles.TripolarHarmonicAlt(Basic(1), Basic(1), Basic(2), Basic(1), Basic(2), Basic(0),
                                                    theta1, phi1, theta2, phi2, theta, phi)
    println("th2 (l1,l2 coupled first)   = $th2")
    #
elseif false
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ...
    # SphericalMultipoles.VectorSphericalHarmonic, Varshalovich's Y^l_{jm} -- the electromagnetic
    # multipole-field building block behind the challenges-list S46 nano-optics exploration (see also
    # module-AngularCorrelation.jl and module-MieScattering.jl, built the same session). Represented by
    # its three spherical components e_{-1}, e_0, e_{+1}.
    vsh = SphericalMultipoles.VectorSphericalHarmonic(Basic(1), Basic(2), Basic(1), theta1, phi1)
    println("vsh = $vsh")
    for  mu  in  (-1, 0, 1)
        println("  e_{$mu} component = $(SphericalMultipoles.component(vsh, mu))")
    end
    #
end
