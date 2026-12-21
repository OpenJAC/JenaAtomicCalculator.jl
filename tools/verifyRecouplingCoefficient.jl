#
# verifyRecouplingCoefficient.jl
#
# Checks a SYMBOLIC recoupling coefficient, as returned by RacahAlgebra.evaluate(leftCsq, rightCsq), against a direct
# numerical evaluation of the same coefficient, for a range of concrete quantum numbers.
#
# WHY THIS EXISTS.  The sum rules of module-RacahAlgebra-inc-sumrules.jl were audited one by one in Nov-2026, each
# against an expression BUILT TO MATCH THAT RULE, and the five bugs then found were all arithmetic inside a single
# rule.  That audit cannot see a defect of the COMPOSITION: a rule that is individually correct but is reached with
# an expression the preceding steps have already damaged, or that ends the chain while a sum over an intermediate is
# still outstanding.  Such a result comes back looking finished.  Measured 19-Dec-2026 on the eight branches of
# examples/example-Gc.jl, the symbolic engine is correct for every coefficient that reduces to a SINGLE 3-nj symbol
# and wrong for all three that need more than one -- which no per-rule check would have reported.
#
# RacahAlgebra.checkRecouplingResult (in src/) tests the SHAPE of a result and is free; it catches an unclosed
# reduction, a surviving projection quantum number, and an orphaned intermediate.  It cannot test the VALUE: a wrong
# phase or a wrong normalisation leaves every label in its proper place.  This script is the value check.
#
# THE REFERENCE IS NOT WHOLLY INDEPENDENT OF JAC, and that is worth knowing when reading a disagreement: the brute
# force is built from AngularMomentum.ClebschGordan, while the symbolic side is evaluated through
# RacahAlgebra.evaluateNumerical, which reaches AngularMomentum.Wigner_3j/6j/9j.  The two sides therefore share
# JAC's Wigner kernels.  That is deliberate -- the object under test is the symbolic REDUCTION, not the kernels,
# which have their own tests -- but it means a kernel defect would cancel out of this comparison rather than be
# reported.  A fully independent check needs a reference built outside JAC.
#
# USAGE, from the JAC root:
#     julia --project=. tools/verifyRecouplingCoefficient.jl
#
# The CASES table at the foot of the file is what to edit to check a new pair of coupling sequences.
#

using JenaAtomicCalculator, Printf
const JAC = JenaAtomicCalculator
using SymEngine

const RA = JenaAtomicCalculator.RacahAlgebra
const AM = JenaAtomicCalculator.AngularMomentum


"""
`leafLabels(csq)`  ... the elementary (uncoupled) momenta of a coupling sequence, in a fixed left-to-right order.
"""
function leafLabels(csq)
    typeof(csq) == RA.Csq  ||  return( [csq] )
    return( vcat(leafLabels(csq.a), leafLabels(csq.b)) )
end


"""
`nodeLabels(csq)`  ... the intermediate and total momenta of a coupling sequence, innermost first.
"""
function nodeLabels(csq)
    typeof(csq) == RA.Csq  ||  return( Basic[] )
    return( vcat(nodeLabels(csq.a), nodeLabels(csq.b), Basic[csq.c]) )
end


"""
`treeAmplitude(csq, jOf, mOf)`  ... the coefficient with which the product of the elementary states, each carrying the
    projection given by mOf, occurs in the coupled state of the sequence csq.  jOf and mOf map a label to its numerical
    value.  The projection of every intermediate is fixed by the leaves below it, so no sum is needed here.
"""
function treeAmplitude(csq, jOf::Dict, mOf::Dict)
    typeof(csq) == RA.Csq  ||  return( 1.0 )
    mA = sum(mOf[l] for l in leafLabels(csq.a));    mB = sum(mOf[l] for l in leafLabels(csq.b))
    jA = typeof(csq.a) == RA.Csq  ?  jOf[csq.a.c]  :  jOf[csq.a]
    jB = typeof(csq.b) == RA.Csq  ?  jOf[csq.b.c]  :  jOf[csq.b]
    # WignerSymbols.wigner3j RAISES on an out-of-range projection where the coefficient is simply zero, so screen first
    jC = jOf[csq.c]
    if  abs(mA) > jA + 1.0e-9  ||  abs(mB) > jB + 1.0e-9  ||  abs(mA + mB) > jC + 1.0e-9   return( 0.0 )   end
    if  jC < abs(jA - jB) - 1.0e-9  ||  jC > jA + jB + 1.0e-9                               return( 0.0 )   end
    cg = AM.ClebschGordan(jA, mA, jB, mB, jC, mA + mB)

    return( cg * treeAmplitude(csq.a, jOf, mOf) * treeAmplitude(csq.b, jOf, mOf) )
end


"""
`bruteForceCoefficient(leftCsq, rightCsq, jOf, M)`  ... the recoupling coefficient <left | right> at total projection M,
    formed as a direct sum over the projections of the elementary momenta.  This is the reference value.
"""
function bruteForceCoefficient(leftCsq, rightCsq, jOf::Dict, M)
    leaves = leafLabels(leftCsq);    total = 0.0
    ranges = [collect(-jOf[l]:1.0:jOf[l]) for l in leaves]
    for  ms in Iterators.product(ranges...)
        abs(sum(ms) - M) < 1.0e-9  ||  continue
        mOf = Dict(zip(leaves, ms))
        wa  = treeAmplitude(leftCsq, jOf, mOf)
        abs(wa) > 1.0e-14          ||  continue
        total = total + wa * treeAmplitude(rightCsq, jOf, mOf)
    end

    return( total )
end


"""
`symbolicValue(rex, jOf, M)`  ... evaluates the symbolic RacahExpression rex at the given numerical quantum numbers, by
    substituting every label as an EXACT rational, summing any index the reduction left outstanding over its allowed
    range, and multiplying out the deltas and triangles.  The phase is formed as (-1)^n with n an integer taken from the
    substituted exponent, rather than through RacahAlgebra.evaluateNumerical, which raises on a Float64-valued one; a
    half-odd exponent is itself a defect and is reported as such.  A wa::Float64 is returned.
"""
function symbolicValue(rex::RA.RacahExpression, jOf::Dict, M)
    exact(v) = Basic(round(Int, 2*v)) / Basic(2)
    
    function valueAt(assigned::Dict)
        phase = rex.phase;    weight = rex.weight
        deltas = rex.deltas;  triangles = rex.triangles
        w3js = rex.w3js;      w6js = rex.w6js;    w9js = rex.w9js
        for (label, v) in assigned
            phase     = SymEngine.subs(phase,  label, exact(v));    weight    = SymEngine.subs(weight, label, exact(v))
            deltas    = RA.subs(deltas,    label, exact(v));        triangles = RA.subs(triangles, label, exact(v))
            w3js      = RA.subs(w3js,      label, exact(v))
            w6js      = RA.subs(w6js,      label, exact(v));        w9js      = RA.subs(w9js,      label, exact(v))
        end
        # A projection that the reduction failed to remove leaves a free symbol behind; M is the only one with a value
        for  name in ("mJ", "mj7", "mJ7", "mj15")
            phase  = SymEngine.subs(phase,  Basic(Symbol(name)), exact(M))
            weight = SymEngine.subs(weight, Basic(Symbol(name)), exact(M))
        end
        length(SymEngine.free_symbols(phase)) == 0   ||  return( nothing )
        length(SymEngine.free_symbols(weight)) == 0  ||  return( nothing )
        
        for  dt in deltas      if  abs(Float64(dt.i) - Float64(dt.k)) > 1.0e-9   return( 0.0 )   end   end
        for  tg in triangles   ja = Float64(tg.ja);  jb = Float64(tg.jb);  jc = Float64(tg.jc)
            if  jc < abs(ja-jb) - 1.0e-9  ||  jc > ja+jb + 1.0e-9  ||  abs(round(ja+jb+jc) - (ja+jb+jc)) > 1.0e-9
                return( 0.0 )
            end
        end
        
        px = Float64(phase)
        abs(round(px) - px) < 1.0e-9  ||  error("the phase exponent evaluates to $px, which is not an integer -- " *
                                                "(-1)^($px) is not defined, and that is a defect of the result itself")
        wa = Float64((-1)^round(Int, px)) * Float64(weight)
        for  w3j in w3js   wa = wa * RA.evaluateNumerical(w3j)   end
        for  w6j in w6js   wa = wa * RA.evaluateNumerical(w6j)   end
        for  w9j in w9js   wa = wa * RA.evaluateNumerical(w9j)   end
        
        return( wa )
    end
    
    openIndices = collect(rex.summations)
    if  length(openIndices) == 0    return( something(valueAt(Dict(jOf)), 0.0) )    end
    
    total = 0.0
    for  vs in Iterators.product([collect(0.0:0.5:12.0) for _ in openIndices]...)
        wa = valueAt( merge(Dict(jOf), Dict(zip(openIndices, vs))) )
        isnothing(wa)  ||  (total = total + wa)
    end

    return( total )
end


"""
`verify(name, leftCsq, rightCsq, jSets, M)`  ... runs the whole comparison for one pair of coupling sequences over the
    given list of concrete quantum-number assignments, printing one line per assignment.  A nDiffer::Int64 is returned.
"""
function verify(name, leftCsq, rightCsq, jSets, M)
    println("\n" * "="^118);    println("  $name");    println("="^118)
    wa = RA.evaluate(leftCsq, rightCsq)
    typeof(wa) == RA.RacahExpression  ||  (println("  evaluate() returned $wa -- nothing to compare");  return( 0 ))
    println("  symbolic result:  $wa")
    @printf("  %-54s %16s %16s   %s\n", "quantum numbers", "brute force", "symbolic", "verdict")
    nDiffer = 0
    for  jOf in jSets
        ref = bruteForceCoefficient(leftCsq, rightCsq, jOf, M)
        val = symbolicValue(wa, jOf, M)
        tag = abs(ref - val) < 1.0e-7 ? "AGREE" :
              (abs(ref) > 1.0e-12 ? @sprintf("DIFFER  ratio=%+.5f", val/ref) : "DIFFER (reference = 0)")
        startswith(tag, "DIFFER")  &&  (nDiffer = nDiffer + 1)
        @printf("  %-54s %16.8f %16.8f   %s\n",
                join([@sprintf("%s=%g", k, v) for (k,v) in sort(collect(jOf), by = x -> string(x[1]))], " "), ref, val, tag)
    end

    return( nDiffer )
end


#####
##### THE CASES.  Edit this table to check a new pair of coupling sequences.  Those below are the branches of
##### examples/example-Gc.jl whose verdict is known, so that a change to the symbolic engine can be judged against
##### them.  ALL OF THEM MUST AGREE as of 21-Dec-2026, and the calibrated number of disagreements is therefore ZERO.
#####
##### THE TWO THAT USED TO DIFFER ARE Gc:60 AND Gc:50, and both were repaired by ONE line in sumRulesForFiveW3j,
##### which rebuilt the expression's 6-j list from an EMPTY list and so discarded every 6-j the chain had already
##### produced.  Their recorded factors -- "6" for Gc:60 and "27.7" for Gc:50 -- were each measured at ONE assignment
##### of a quantity that varies with the momenta: Gc:60 ran 6.00 / 6.55 / 8.37 and Gc:50 from -10.39 to +25.30, sign
##### included.  A single-point ratio is not a characterisation, and that is why both entries read as a constant.
#####
##### Gc:50 NEEDS A HALF-INTEGER PROJECTION.  Its three spin-1/2 electrons make S123 half-integer and hence J, so
##### evaluating at M = 0 returns ZERO for every assignment and the comparison proves nothing.  A whole run of 400
##### assignments came back degenerate that way before the M was corrected; a zero reference reproduces any factor.

j1, j2, j3, j4, j5, j6, j7, j8, j9 = Basic(:j1), Basic(:j2), Basic(:j3), Basic(:j4), Basic(:j5), Basic(:j6),
                                     Basic(:j7), Basic(:j8), Basic(:j9)
j12, j23 = Basic(:j12), Basic(:j23)
L1, L2, L12, S1, S2, S12, T1, T2, J = Basic(:L1), Basic(:L2), Basic(:L12), Basic(:S1), Basic(:S2), Basic(:S12),
                                      Basic(:T1), Basic(:T2), Basic(:J)
L3, L123, S3, S123, T3, T12 = Basic(:L3), Basic(:L123), Basic(:S3), Basic(:S123), Basic(:T3), Basic(:T12)
Jm1, Jp1, Jm2, Jp2, Jm3, Jp3 = Basic(:Jm1), Basic(:Jp1), Basic(:Jm2), Basic(:Jp2), Basic(:Jm3), Basic(:Jp3)
J1, J2, J3, J12 = Basic(:J1), Basic(:J2), Basic(:J3), Basic(:J12)
Xp1, Xm2, Xp2, Xm3 = Basic(:Xp1), Basic(:Xm2), Basic(:Xp2), Basic(:Xm3)
a1, a2, b1, b2 = Basic(:a1), Basic(:a2), Basic(:b1), Basic(:b2)

const C = RA.Csq
nDiffer = 0

nDiffer += verify("Gc:28 -- the textbook (j1 j2) j3 <-> j1 (j2 j3);  EXPECTED: AGREE",
                  C(C(j1,j2,j12), j3, J), C(j1, C(j2,j3,j23), J),
                  [ Dict(j1=>1.0, j2=>1.0, j3=>1.0, j12=>1.0, j23=>1.0, J=>1.0),
                    Dict(j1=>1.0, j2=>1.0, j3=>1.0, j12=>2.0, j23=>2.0, J=>1.0),
                    Dict(j1=>2.0, j2=>1.0, j3=>1.0, j12=>2.0, j23=>2.0, J=>2.0) ], 0.0)

nDiffer += verify("Gc:35 -- LS <-> jj, two open shells;  EXPECTED: AGREE",
                  C(C(L1,L2,L12), C(S1,S2,S12), J), C(C(L1,S1,T1), C(L2,S2,T2), J),
                  [ Dict(L1=>1.0, L2=>1.0, L12=>2.0, S1=>0.5, S2=>0.5, S12=>0.0, T1=>1.5, T2=>0.5, J=>2.0),
                    Dict(L1=>1.0, L2=>2.0, L12=>1.0, S1=>0.5, S2=>0.5, S12=>1.0, T1=>0.5, T2=>1.5, J=>2.0) ], 0.0)

nDiffer += verify("Gc:43 -- jjJ, two open shells, two different trees;  EXPECTED: AGREE",
                  C(C(Jm1,Jp1,J1), C(Jm2,Jp2,J2), J), C(C(C(Jm1,Jp1,Xp1),Jm2,Xm2), Jp2, J),
                  [ Dict(Jm1=>1.0, Jp1=>1.0, Jm2=>1.0, Jp2=>1.0, J1=>1.0, J2=>1.0, Xp1=>1.0, Xm2=>1.0, J=>1.0),
                    Dict(Jm1=>1.0, Jp1=>1.0, Jm2=>1.0, Jp2=>1.0, J1=>2.0, J2=>2.0, Xp1=>2.0, Xm2=>2.0, J=>1.0) ], 0.0)

nDiffer += verify("Gc:60 -- jjJ, THREE open shells;  EXPECTED: AGREE (repaired 21-Dec-2026)",
                  C(C(C(Jm1,Jp1,J1), C(Jm2,Jp2,J2), J12), C(Jm3,Jp3,J3), J),
                  C(C(C(C(C(Jm1,Jp1,Xp1),Jm2,Xm2),Jp2,Xp2),Jm3,Xm3), Jp3, J),
                  [ Dict(Jm1=>1.0, Jp1=>1.0, Jm2=>1.0, Jp2=>1.0, Jm3=>1.0, Jp3=>1.0, J1=>1.0, J2=>1.0,
                         J12=>1.0, J3=>1.0, Xp1=>1.0, Xm2=>1.0, Xp2=>1.0, Xm3=>1.0, J=>1.0) ], 0.0)

nDiffer += verify("Gc:70 -- four momenta, two different trees;  EXPECTED: AGREE (repaired 20-Dec-2026)",
                  C(C(j1,j2,j5), C(j3,j4,j6), j7), C(j1, C(C(j2,j3,j8), j4, j9), j7),
                  [ Dict(j1=>1.0, j2=>1.0, j3=>1.0, j4=>1.0, j5=>1.0, j6=>1.0, j8=>1.0, j9=>1.0, j7=>1.0),
                    Dict(j1=>1.0, j2=>1.0, j3=>1.0, j4=>2.0, j5=>2.0, j6=>2.0, j8=>1.0, j9=>2.0, j7=>1.0) ], 0.0)

nDiffer += verify("Gc:50 -- LSJ, THREE open shells;  EXPECTED: AGREE (repaired 21-Dec-2026).  NOTE THE M = 0.5",
                  C(C(C(L1,L2,L12), L3, L123), C(C(S1,S2,S12), S3, S123), J),
                  C(C(C(L1,S1,T1), C(L2,S2,T2), T12), C(L3,S3,T3), J),
                  [ Dict(L1=>1.0, L2=>1.0, L3=>1.0, L12=>2.0, L123=>1.0, S1=>0.5, S2=>0.5, S3=>0.5, S12=>1.0,
                         S123=>0.5, T1=>0.5, T2=>0.5, T3=>0.5, T12=>1.0, J=>1.5),
                    Dict(L1=>1.0, L2=>0.0, L3=>0.0, L12=>1.0, L123=>1.0, S1=>0.5, S2=>0.5, S3=>0.5, S12=>1.0,
                         S123=>1.5, T1=>1.5, T2=>0.5, T3=>0.5, T12=>1.0, J=>1.5) ], 0.5)

nDiffer += verify("Scan n=4, tree 3 -> tree 15 -- the shape five of the nine cases unclosed BEFORE 20-Dec-2026",
                  C(j1, C(C(j2,j4,a1), j3, a2), J), C(C(C(j1,j4,b1), j3, b2), j2, J),
                  [ Dict(j1=>1.0, j2=>1.0, j3=>1.0, j4=>1.0, a1=>1.0, a2=>1.0, b1=>1.0, b2=>1.0, J=>1.0),
                    Dict(j1=>1.0, j2=>1.0, j3=>1.0, j4=>2.0, a1=>2.0, a2=>2.0, b1=>2.0, b2=>2.0, J=>2.0),
                    Dict(j1=>1.0, j2=>2.0, j3=>1.0, j4=>1.0, a1=>1.0, a2=>2.0, b1=>1.0, b2=>2.0, J=>1.0) ], 0.0)

println("\n" * "="^118)
println("  $nDiffer of the assignments above DISAGREE with the brute force.")
println("  EVERY case above is expected to AGREE since 21-Dec-2026, so the calibrated figure today is ZERO and any")
println("  nonzero count is a regression.  It was 3 while Gc:60 and Gc:50 were still broken.")
println("="^118)
