#
# checkFourW3jSumRule.jl  --  is RacahAlgebra.sumRulesForFourW3j wrong, or wrongly applied?
#
# WHY THIS EXISTS.  tools/traceRecouplingChain.jl measured, on examples/example-Gc.jl branch 70, that the value of the
# expression is 0.2500000000 before sumRulesForFourW3j and 1.5000000000 after it -- a factor of exactly 6 lost in one
# step, with every later step faithfully preserving the wrong number.  Reading the rule against the form written in its
# own source comment, every element agrees: both emitted 3-j symbols, both 6-j symbols, the (2j9+1) weight and all seven
# phase terms.  So the fault is in one of two places, and they need different repairs:
#
#   (A) THE RULE ITSELF IS WRONG -- the relation as written in the comment is not the relation that holds.  Decided by
#       evaluating both sides of that relation numerically from first principles, with no JAC rule machinery involved.
#   (B) THE RULE IS RIGHT AND IS APPLIED WHERE IT DOES NOT HOLD -- the matcher accepts a configuration outside the
#       relation's scope.  Decided by building an expression that IS the relation's left-hand side, handing it to
#       sumRulesForFourW3j, and comparing the value of what comes back.
#
# The per-rule audit of Nov-2026 cannot separate these, because it tested each rule against an expression BUILT TO
# MATCH IT: that is test (B) with a left-hand side guaranteed to be in scope, so it answers (A) only.
#
# THE RELATION, as the source comment states it:
#
#     Sum(m1,m2,m3,m4) (-1)^(-m1-m2-m3-m4) (j1 j5 j2; m1 m5 -m2) (j2 j6 j3; m2 m6 -m3)
#                                          (j3 j7 j4; m3 m7 -m4) (j4 j8 j1; m4 m8 -m1)
#       = (-1)^(-j1-2*j2-j3-j5-j8) Sum(j9,m9) (-1)^(j9-m9) (2*j9+1)
#             (j5 j9 j8; m5 -m9 m8) (j6 j9 j7; m6 m9 m7) {j5 j9 j8; j4 j1 j2} {j6 j9 j7; j4 j3 j2}
#
# WHAT THIS WOULD MISS.  It tests ONE relation at ONE set of quantum numbers at a time.  A rule correct for every
# assignment tried here can still be wrong for a configuration the assignments do not reach -- in particular one with
# half-integer momenta, or with a momentum that makes some triad degenerate -- so the assignments below deliberately
# include both.  It also says nothing about any other rule.
#
# USAGE, from the JAC root:
#     julia --project=. tools/checkFourW3jSumRule.jl
#

using JenaAtomicCalculator, Printf, SymEngine
const JAC = JenaAtomicCalculator
const RA  = JenaAtomicCalculator.RacahAlgebra
const AM  = JenaAtomicCalculator.AngularMomentum


"""
`w3(ja, jb, jc, ma, mb, mc)`
    ... a Wigner 3-j symbol that returns zero where it vanishes instead of raising, screening the projection ranges, the
        projection sum, the triangle condition and the requirement that each `j - m` be a whole number.  `WignerSymbols`
        raises on several of those rather than returning zero, which is why the screen is here.
"""
function w3(ja, jb, jc, ma, mb, mc)
    if  abs(ma) > ja + 1e-9  ||  abs(mb) > jb + 1e-9  ||  abs(mc) > jc + 1e-9              return( 0.0 )   end
    if  abs(ma + mb + mc) > 1e-9                                                           return( 0.0 )   end
    if  jc < abs(ja - jb) - 1e-9  ||  jc > ja + jb + 1e-9                                  return( 0.0 )   end
    for  (j, m) in ((ja, ma), (jb, mb), (jc, mc))
        if  abs((j - m) - round(j - m)) > 1e-9                                             return( 0.0 )   end
    end

    return( AM.Wigner_3j(ja, jb, jc, ma, mb, mc) )
end


"""
`w6(a, b, c, d, e, f)`
    ... a Wigner 6-j symbol that returns zero unless all four of its triads satisfy the triangle condition and have an
        integer sum, instead of raising.
"""
function w6(a, b, c, d, e, f)
    aa = (a, b, c, d, e, f)
    for  (p, q, r) in ((1,2,3), (1,5,6), (4,2,6), (4,5,3))
        x, y, z = aa[p], aa[q], aa[r]
        if  z < abs(x - y) - 1e-9  ||  z > x + y + 1e-9  ||  abs((x+y+z) - round(x+y+z)) > 1e-9   return( 0.0 )   end
    end

    return( AM.Wigner_6j(a, b, c, d, e, f) )
end


"""
`leftHandSide(j::Dict{String,Float64}, m5, m6, m7, m8)`
    ... evaluates the left-hand side of the four-3-j relation directly, summing over `m1, m2, m3, m4` across every value
        their momenta allow, with the 3-j symbols themselves suppressing whatever violates a projection sum.  Returns the
        value::Float64, and nothing of JAC's rule machinery takes part in it.
"""
function leftHandSide(j::Dict{String,Float64}, m5, m6, m7, m8)
    j1, j2, j3, j4 = j["j1"], j["j2"], j["j3"], j["j4"]
    j5, j6, j7, j8 = j["j5"], j["j6"], j["j7"], j["j8"]
    total = 0.0
    for  m1 = -j1:1.0:j1,  m2 = -j2:1.0:j2,  m3 = -j3:1.0:j3,  m4 = -j4:1.0:j4
        wa = w3(j1, j5, j2, m1, m5, -m2) * w3(j2, j6, j3, m2, m6, -m3) *
             w3(j3, j7, j4, m3, m7, -m4) * w3(j4, j8, j1, m4, m8, -m1)
        abs(wa) < 1e-14  &&  continue
        px = -m1 - m2 - m3 - m4
        abs(px - round(px)) > 1e-9  &&  error("left-hand phase exponent $px is not an integer on a non-vanishing term")
        total += (-1.0)^round(Int, px) * wa
    end

    return( total )
end


"""
`rightHandSide(j::Dict{String,Float64}, m5, m6, m7, m8)`
    ... evaluates the right-hand side of the relation exactly as the source comment of `sumRulesForFourW3j` writes it,
        summing over `j9` from zero to the largest momentum the triads can support and over `m9` across its range.
        Returns the value::Float64.
"""
function rightHandSide(j::Dict{String,Float64}, m5, m6, m7, m8)
    j1, j2, j3, j4 = j["j1"], j["j2"], j["j3"], j["j4"]
    j5, j6, j7, j8 = j["j5"], j["j6"], j["j7"], j["j8"]
    jMax  = j5 + j6 + j7 + j8
    outer = -j1 - 2*j2 - j3 - j5 - j8
    abs(outer - round(outer)) > 1e-9  &&  error("outer phase exponent $outer is not an integer")
    total = 0.0
    for  j9 = 0.0:0.5:jMax,  m9 = -j9:1.0:j9
        wa = w3(j5, j9, j8, m5, -m9, m8) * w3(j6, j9, j7, m6, m9, m7) *
             w6(j5, j9, j8, j4, j1, j2)  * w6(j6, j9, j7, j4, j3, j2)
        abs(wa) < 1e-14  &&  continue
        px = j9 - m9
        abs(px - round(px)) > 1e-9  &&  error("inner phase exponent $px is not an integer on a non-vanishing term")
        total += (-1.0)^round(Int, px) * (2*j9 + 1) * wa
    end

    return( (-1.0)^round(Int, outer) * total )
end


const CASES = [
    ("all momenta 1",                 Dict("j1"=>1.0,"j2"=>1.0,"j3"=>1.0,"j4"=>1.0,"j5"=>1.0,"j6"=>1.0,"j7"=>1.0,"j8"=>1.0),  1.0, -1.0,  1.0, -1.0),
    ("all momenta 1, m5..m8 = 0",     Dict("j1"=>1.0,"j2"=>1.0,"j3"=>1.0,"j4"=>1.0,"j5"=>1.0,"j6"=>1.0,"j7"=>1.0,"j8"=>1.0),  0.0,  0.0,  0.0,  0.0),
    ("mixed integers",                Dict("j1"=>1.0,"j2"=>2.0,"j3"=>1.0,"j4"=>2.0,"j5"=>1.0,"j6"=>2.0,"j7"=>1.0,"j8"=>2.0),  1.0, -1.0,  1.0, -1.0),
    ("half-integer j1 and j4",        Dict("j1"=>0.5,"j2"=>1.0,"j3"=>1.5,"j4"=>1.0,"j5"=>0.5,"j6"=>1.0,"j7"=>0.5,"j8"=>1.0),  0.5, -1.0,  0.5,  0.0),
    ("j5 = 0, a degenerate triad",    Dict("j1"=>1.0,"j2"=>1.0,"j3"=>1.0,"j4"=>1.0,"j5"=>0.0,"j6"=>1.0,"j7"=>1.0,"j8"=>1.0),  0.0, -1.0,  1.0,  0.0) ]

println("#"^128)
println("#  TEST (A):  is the RELATION, as sumRulesForFourW3j's own comment writes it, TRUE?")
println("#  Both sides evaluated from first principles through AngularMomentum.Wigner_3j / Wigner_6j; no rule involved.")
println("#"^128, "\n")
@printf("  %-30s  %6s  %16s  %16s  %11s   %s\n", "case", "sum m", "left-hand side", "right-hand side", "ratio", "verdict")
println("  ", "-"^116)
nBad = 0
for  (tag, j, m5, m6, m7, m8) in CASES
    local lhs, rhs
    try    lhs = leftHandSide(j, m5, m6, m7, m8);    rhs = rightHandSide(j, m5, m6, m7, m8)
    catch  err;   @printf("  %-30s  %6.1f  %s\n", tag, m5+m6+m7+m8, "RAISED: " * first(string(err), 70));   global nBad += 1;   continue   end
    agree = abs(lhs - rhs) < 1e-8 * max(1.0, abs(lhs))
    ratio = abs(lhs) > 1e-12 ? rhs/lhs : NaN
    agree  ||  (global nBad += 1)
    @printf("  %-30s  %6.1f  %+16.10f  %+16.10f  %+11.6f   %s\n", tag, m5+m6+m7+m8, lhs, rhs, ratio,
            agree ? "AGREE" : "DIFFER")
end
println("\n  ", nBad == 0 ? "THE RELATION HOLDS for every case tried -- so the rule as DOCUMENTED is right, and the fault is in how it is APPLIED." :
                            "THE RELATION FAILS in $nBad of $(length(CASES)) cases -- the rule as DOCUMENTED is wrong, and the ratio is the factor.")
println("  A case with both sides zero agrees trivially and proves nothing; read the magnitudes, not only the verdict.")
println("#"^128)


"""
`valueOfExpression(rex::RA.RacahExpression, assign::Dict{Basic,Float64})`
    ... evaluates a Racah expression for the given assignment, performing its outstanding summations: an index whose name
        begins with `m` or `M` is treated as a projection and runs over `-jMax ... jMax`, any other as a momentum running
        over `0, 1/2, ... jMax`, with the screened symbols suppressing whatever lies out of range.  Returns the
        value::Float64.
"""
function valueOfExpression(rex::RA.RacahExpression, assign::Dict{Basic,Float64}, jMax::Float64 = 4.0)
    num(x, d) = begin
        wa = x
        for  (k, v) in d    wa = SymEngine.subs(wa, k, Basic(round(Int, 2*v)) / Basic(2))    end
        length(SymEngine.free_symbols(wa)) > 0  &&  error("unassigned $(SymEngine.free_symbols(wa))")
        Float64(SymEngine.N(wa))
    end
    term(d) = begin
        val = 1.0
        for  w in rex.w3js
            val *= w3(num(w.ja,d), num(w.jb,d), num(w.jc,d), num(w.ma,d), num(w.mb,d), num(w.mc,d))
        end
        for  w in rex.w6js
            val *= w6(num(w.a,d), num(w.b,d), num(w.c,d), num(w.d,d), num(w.e,d), num(w.f,d))
        end
        for  w in rex.w9js
            val *= AM.Wigner_9j(num(w.a,d), num(w.b,d), num(w.c,d), num(w.d,d), num(w.e,d),
                                num(w.f,d), num(w.g,d), num(w.h,d), num(w.i,d))
        end
        for  k in rex.deltas    if  abs(num(k.i,d) - num(k.k,d)) > 1e-9   return( 0.0 )   end   end
        abs(val) < 1e-14  &&  return( 0.0 )
        px = num(rex.phase, d)
        abs(px - round(px)) > 1e-9  &&  error("phase exponent $px is not an integer on a non-vanishing term")
        val * (-1.0)^round(Int, px) * num(rex.weight, d)
    end
    function go(pending, d)
        isempty(pending)  &&  return( term(d) )
        s = pending[1];    rest = pending[2:end];    tot = 0.0
        rng = string(s)[1] in ('m','M') ? (-jMax : 1.0 : jMax) : (0.0 : 0.5 : jMax)
        for  v in rng    tot += go(rest, merge(d, Dict(s => v)))    end
        return( tot )
    end

    return( go(Basic[s for s in rex.summations], assign) )
end


println("\n", "#"^128)
println("#  TEST (B):  the rule is handed an expression that IS the relation's left-hand side.")
println("#  This is what the per-rule audit did.  If it agrees while the chain does not, the MATCHER is at fault.")
println("#"^128, "\n")

let  j1 = Basic(:j1), j2 = Basic(:j2), j3 = Basic(:j3), j4 = Basic(:j4), j5 = Basic(:j5), j6 = Basic(:j6),
     j7 = Basic(:j7), j8 = Basic(:j8), m1 = Basic(:m1), m2 = Basic(:m2), m3 = Basic(:m3), m4 = Basic(:m4),
     m5 = Basic(:m5), m6 = Basic(:m6), m7 = Basic(:m7), m8 = Basic(:m8)

    lhsRex = RA.RacahExpression( Basic[m1, m2, m3, m4], RA.Integral[], -m1 - m2 - m3 - m4, Basic(1),
                                 RA.Kronecker[], RA.Triangle[],
                                 RA.W3j[ RA.W3j(j1, j5, j2, m1, m5, -m2), RA.W3j(j2, j6, j3, m2, m6, -m3),
                                         RA.W3j(j3, j7, j4, m3, m7, -m4), RA.W3j(j4, j8, j1, m4, m8, -m1) ],
                                 RA.W6j[], RA.W9j[], RA.Ylm[], RA.Djpq[] )
    println("  handed in:  ", lhsRex, "\n")
    wa = redirect_stdout(devnull) do;   RA.sumRulesForFourW3j(lhsRex)   end
    if  !wa[1]
        println("  >> THE RULE DID NOT MATCH ITS OWN LEFT-HAND SIDE.  That alone is the defect: the matcher cannot")
        println("  >> recognise the very expression the relation is written for.")
    else
        println("  returned:   ", wa[2], "\n")
        @printf("  %-30s  %16s  %16s  %11s   %s\n", "case", "left-hand side", "what the rule gives", "ratio", "verdict")
        println("  ", "-"^100)
        for  (tag, j, p5, p6, p7, p8) in CASES[1:3]
            d = Dict{Basic,Float64}( Basic(Symbol(k)) => v for (k, v) in j )
            d[m5] = p5;   d[m6] = p6;   d[m7] = p7;   d[m8] = p8
            lhs = leftHandSide(j, p5, p6, p7, p8)
            local got
            try    got = valueOfExpression(wa[2], d)
            catch  err;   @printf("  %-30s  %s\n", tag, "RAISED: " * first(string(err), 70));   continue   end
            agree = abs(lhs - got) < 1e-8 * max(1.0, abs(lhs))
            @printf("  %-30s  %+16.10f  %+16.10f  %+11.6f   %s\n", tag, lhs, got,
                    abs(lhs) > 1e-12 ? got/lhs : NaN, agree ? "AGREE" : "DIFFER")
        end
    end
end
println("#"^128)
