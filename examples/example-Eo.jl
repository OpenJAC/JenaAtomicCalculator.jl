#
println("Eo) Apply & test the AngularCorrelation module: the two-step directional cascade correlation W(theta) = Sum_n A_n P_n(cos theta).")
#
if  true
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ...
    # The classic Co-60-type 4(E2)2(E2)0 gamma-gamma cascade: Ji=4 -E2-> J=2 -E2-> Jf=0. Two independent
    # external sources (arXiv:2201.04867; a university physics lab manual) give, for a point detector,
    # A_2 = 5/49 = 0.102041, A_4 = 4/441 = 0.009070 -- the commonly quoted "A2=0.1020, A4=0.0091".
    dc = AngularCorrelation.DirectionalCorrelation(AngularJ64(4), AngularJ64(2), AngularJ64(0),
                                                    AngularCorrelation.CascadeStep(2), AngularCorrelation.CascadeStep(2))
    println(dc)
    println()
    println("W(0 deg)   = ", AngularCorrelation.correlationFunction(dc, 0.0))
    println("W(90 deg)  = ", AngularCorrelation.correlationFunction(dc, pi/2))
    println("W(180 deg) = ", AngularCorrelation.correlationFunction(dc, Float64(pi)))
    #
elseif false
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ...
    # A MIXED-multipole step (M1+E2, delta=0.3): odd ranks must never appear in the final correlation,
    # even though the bare single-step orientationCoefficient is nonzero at odd rank -- that number
    # belongs to a future polarization-sensitive stage, not to this unpolarized directional correlation.
    dcMixed = AngularCorrelation.DirectionalCorrelation(AngularJ64(2), AngularJ64(2), AngularJ64(0),
                                                         AngularCorrelation.CascadeStep(1, 2, 0.3),
                                                         AngularCorrelation.CascadeStep(2))
    println(dcMixed)
    println("ranks present: ", sort(collect(keys(dcMixed.Ak))), "   (must all be even)")
    #
elseif false
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ...
    # A half-integer-spin cascade (atomic, not nuclear): Ji=5/2 -E1-> J=3/2 -E1-> Jf=1/2. A_0 = 1
    # identically for the FULL two-step correlation, even though neither bare single-step F_0 is +1 (both
    # are -1, for half-integer spin) -- see AngularCorrelation.orientationCoefficient's own docstring.
    dcHalf = AngularCorrelation.DirectionalCorrelation(AngularJ64(5//2), AngularJ64(3//2), AngularJ64(1//2),
                                                        AngularCorrelation.CascadeStep(1), AngularCorrelation.CascadeStep(1))
    println(dcHalf)
    #
end
