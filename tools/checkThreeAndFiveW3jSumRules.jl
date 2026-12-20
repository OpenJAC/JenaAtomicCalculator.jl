#
# checkThreeAndFiveW3jSumRules.jl  --  are the three- and five-3-j chain rules wrong, or wrongly applied?
#
# WHY THIS EXISTS.  examples/example-Gc.jl branch 60 disagrees with a brute-force Clebsch-Gordan construction of the same
# recoupling coefficient by a factor of exactly 6.  Branch 70 disagreed by the same factor and was traced to
# sumRulesForFourW3j being applied outside the relation it implements; that is repaired, and the repair did not move
# branch 60.  tools/probeRuleLegTopology.jl then measured that branch 60's chain never calls that rule at all, and that
# every rule it DOES call received a proper open chain -- so the leg-distinctness defect is not the cause here.
#
# What branch 60's chain does call, in order, is sumRulesForTwoW3j, sumRulesForThreeW3j, sumRulesForFiveW3j, and
# sumRulesForTwoW3j twice more.  The value tracer cannot reach the case -- its construction sums over 14 projections,
# some 4.8 million terms -- so each rule is isolated here instead, by the method that settled the four-3-j rule:
#
#   (A) IS THE RELATION, AS THE SOURCE COMMENT WRITES IT, TRUE?  Both sides evaluated from first principles through
#       AngularMomentum.Wigner_3j / Wigner_6j, with no rule machinery taking part.
#   (B) DOES THE RULE REPRODUCE ITS OWN RELATION?  An expression that IS the relation's left-hand side is handed to the
#       rule and the value of what comes back is compared with the left-hand side.
#
# A rule that passes both is right in itself and right when in scope, and a wrong result from a chain that uses it is
# then a question about WHERE it is applied, not about the rule.  The per-rule audit of Nov-2026 answers (A) only,
# because it tested each rule against an expression BUILT TO MATCH IT.
#
# THE TWO RELATIONS, as the source comments state them:
#
#   three W3j:
#     Sum(m4,m5,m6) (-1)^(-m4-m5-m6) (j5 j1 j6; m5 m1 -m6) (j6 j2 j4; m6 m2 -m4) (j4 j3 j5; m4 m3 -m5)
#       = (-1)^(-j4-j5-j6) (j1 j2 j3; -m1 -m2 -m3) {j1 j2 j3; j4 j5 j6}
#
#   five W3j:
#     Sum(m1..m5) (-1)^(-m1-m2-m3-m4-m5) (j1 j6 j2; m1 m6 -m2) (j2 j7 j3; m2 m7 -m3) (j3 j8 j4; m3 m8 -m4)
#                                        (j4 j9 j5; m4 m9 -m5) (j5 j10 j1; m5 m10 -m1)
#       = (-1)^(-2j1-j7-j6-j9-j8-j2-j3-j4) Sum(x,xi,y,eta) (-1)^(x-xi+y-eta) (2x+1) (2y+1)
#             (j6 j7 x; m6 m7 xi) (x j10 y; -xi m10 -eta) (y j8 j9; eta m8 m9)
#             {j6 j7 x; j3 j1 j2} {x j10 y; j5 j3 j1} {y j8 j9; j4 j5 j3}
#
# WHAT THIS WOULD MISS, stated because a detector owes this sentence.
#   * It tests each relation at a HANDFUL of assignments.  A rule correct at every assignment tried can still be wrong
#     at one they do not reach, so the tables below deliberately include half-integer momenta and a degenerate triad.
#   * A case in which both sides VANISH agrees trivially and proves nothing; the magnitudes are printed so that such a
#     row can be recognised rather than counted as a pass.
#   * Test (B) proves the rule reproduces its relation ONCE, for the symbol ORDER the left-hand side was written in.
#     The matcher reaches the same relation through RacahAlgebra.symmetricForms, and a defect in one symmetry image
#     only would pass here.
#   * Passing both tests does NOT clear a rule of the defect found on 20-Dec-2026, which is a defect of SCOPE: the
#     four-3-j rule passed both of these tests and was still returning wrong numbers in a real chain.
#
# USAGE, from the JAC root:
#     julia --project=. tools/checkThreeAndFiveW3jSumRules.jl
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
    if  ja < -1e-9  ||  jb < -1e-9  ||  jc < -1e-9                                          return( 0.0 )   end
    if  abs(ma) > ja + 1e-9  ||  abs(mb) > jb + 1e-9  ||  abs(mc) > jc + 1e-9               return( 0.0 )   end
    if  abs(ma + mb + mc) > 1e-9                                                            return( 0.0 )   end
    if  jc < abs(ja - jb) - 1e-9  ||  jc > ja + jb + 1e-9                                   return( 0.0 )   end
    if  abs((ja + jb + jc) - round(ja + jb + jc)) > 1e-9                                    return( 0.0 )   end
    for  (j, m) in ((ja, ma), (jb, mb), (jc, mc))
        if  abs((j - m) - round(j - m)) > 1e-9                                              return( 0.0 )   end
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
    for  x in aa    if  x < -1e-9   return( 0.0 )   end   end
    for  (p, q, r) in ((1,2,3), (1,5,6), (4,2,6), (4,5,3))
        x, y, z = aa[p], aa[q], aa[r]
        if  z < abs(x - y) - 1e-9  ||  z > x + y + 1e-9  ||  abs((x+y+z) - round(x+y+z)) > 1e-9   return( 0.0 )   end
    end

    return( AM.Wigner_6j(a, b, c, d, e, f) )
end


"""
`phaseOf(exponent::Float64, what::String)`
    ... returns `(-1)^exponent` as `exp(i*pi*exponent)`, which is exactly `+-1` for a whole-number exponent and `+-i` for a
        half-odd one.  Returns a ComplexF64.  `what` names the phase and is kept for the error messages of callers.

        WHY COMPLEX, measured 20-Dec-2026 rather than assumed.  An earlier version raised on a half-odd exponent, on the
        reasoning that a Racah phase is always integral, and three half-integer cases duly raised: the three-3-j relation
        at j4,j5,j6 = 1.5,0.5,1.5 and the five-3-j relation at j1..j5 = 1/2.  That was the HARNESS at fault, not the
        relations.  At the three-3-j case the right-hand outer exponent -j4-j5-j6 is -3.5 and the single non-vanishing
        term's left-hand exponent -m4-m5-m6 is -1.5: each side alone is half-odd, their DIFFERENCE is +2.0, and only the
        difference enters the identity.  Evaluating the exponent on the unit circle lets each side carry its own `+-i`,
        which then cancels in the comparison, and needs no argument about which combinations happen to be integral --
        the earlier four-3-j harness reported the same symptom and left it unresolved for exactly that reason.
"""
function phaseOf(exponent::Float64, what::String)
    return( cis(pi * exponent) )
end


"""
`fmtC(z::ComplexF64)`
    ... formats a value that may be real or purely imaginary, printing only the real part where the imaginary part vanishes
        so that an ordinary row stays readable, and both parts otherwise.  Returns a String.
"""
function fmtC(z::Number)
    w = ComplexF64(z)
    abs(imag(w)) < 1e-12  &&  return( @sprintf("%+16.10f", real(w)) )

    return( @sprintf("%+8.6f%+8.6fi", real(w), imag(w)) )
end


"""
`threeLeft(j::Dict{String,Float64}, m1, m2, m3)`
    ... evaluates the left-hand side of the three-3-j relation directly, summing over `m4, m5, m6` across every value their
        momenta allow.  Returns the value::ComplexF64, no JAC rule machinery taking part in it.
"""
function threeLeft(j::Dict{String,Float64}, m1, m2, m3)
    j1, j2, j3, j4, j5, j6 = j["j1"], j["j2"], j["j3"], j["j4"], j["j5"], j["j6"]
    total = ComplexF64(0)
    for  m4 = -j4:1.0:j4,  m5 = -j5:1.0:j5,  m6 = -j6:1.0:j6
        wa = w3(j5, j1, j6, m5, m1, -m6) * w3(j6, j2, j4, m6, m2, -m4) * w3(j4, j3, j5, m4, m3, -m5)
        abs(wa) < 1e-14  &&  continue
        total += phaseOf(-m4 - m5 - m6, "three-3-j left-hand") * wa
    end

    return( total )
end


"""
`threeRight(j::Dict{String,Float64}, m1, m2, m3)`
    ... evaluates the right-hand side of the three-3-j relation exactly as the source comment of `sumRulesForThreeW3j`
        writes it: one 3-j symbol, one 6-j symbol and an outer phase, with no summation left.  Returns the value::ComplexF64.
"""
function threeRight(j::Dict{String,Float64}, m1, m2, m3)
    j1, j2, j3, j4, j5, j6 = j["j1"], j["j2"], j["j3"], j["j4"], j["j5"], j["j6"]

    return( phaseOf(-j4 - j5 - j6, "three-3-j outer") * w3(j1, j2, j3, -m1, -m2, -m3) * w6(j1, j2, j3, j4, j5, j6) )
end


"""
`fiveLeft(j::Dict{String,Float64}, m6, m7, m8, m9, m10)`
    ... evaluates the left-hand side of the five-3-j relation directly, summing over `m1 ... m5` across every value their
        momenta allow.  Returns the value::ComplexF64.
"""
function fiveLeft(j::Dict{String,Float64}, m6, m7, m8, m9, m10)
    j1, j2, j3, j4, j5 = j["j1"], j["j2"], j["j3"], j["j4"], j["j5"]
    j6, j7, j8, j9, j10 = j["j6"], j["j7"], j["j8"], j["j9"], j["j10"]
    total = ComplexF64(0)
    for  m1 = -j1:1.0:j1,  m2 = -j2:1.0:j2,  m3 = -j3:1.0:j3,  m4 = -j4:1.0:j4,  m5 = -j5:1.0:j5
        wa = w3(j1, j6, j2, m1, m6, -m2) * w3(j2, j7, j3, m2, m7, -m3) * w3(j3, j8, j4, m3, m8, -m4) *
             w3(j4, j9, j5, m4, m9, -m5) * w3(j5, j10, j1, m5, m10, -m1)
        abs(wa) < 1e-14  &&  continue
        total += phaseOf(-m1 - m2 - m3 - m4 - m5, "five-3-j left-hand") * wa
    end

    return( total )
end


"""
`fiveRight(j::Dict{String,Float64}, m6, m7, m8, m9, m10)`
    ... evaluates the right-hand side of the five-3-j relation exactly as the source comment of `sumRulesForFiveW3j` writes
        it, summing the momenta `x` and `y` over every value the triads can support and the projections `xi` and `eta` over
        their ranges.  Returns the value::ComplexF64.
"""
function fiveRight(j::Dict{String,Float64}, m6, m7, m8, m9, m10)
    j1, j2, j3, j4, j5 = j["j1"], j["j2"], j["j3"], j["j4"], j["j5"]
    j6, j7, j8, j9, j10 = j["j6"], j["j7"], j["j8"], j["j9"], j["j10"]
    outer = phaseOf(-2*j1 - j7 - j6 - j9 - j8 - j2 - j3 - j4, "five-3-j outer")
    total = ComplexF64(0)
    for  x = 0.0:0.5:(j6 + j7),  y = 0.0:0.5:(j8 + j9)
        for  xi = -x:1.0:x,  eta = -y:1.0:y
            wa = w3(j6, j7, x, m6, m7, xi) * w3(x, j10, y, -xi, m10, -eta) * w3(y, j8, j9, eta, m8, m9) *
                 w6(j6, j7, x, j3, j1, j2) * w6(x, j10, y, j5, j3, j1) * w6(y, j8, j9, j4, j5, j3)
            abs(wa) < 1e-14  &&  continue
            total += phaseOf(x - xi + y - eta, "five-3-j inner") * (2*x + 1) * (2*y + 1) * wa
        end
    end

    return( outer * total )
end


"""
`isProjectionIndex(s::SymEngine.Basic)`
    ... decides whether a summation index is a projection, which runs over negative as well as positive values, or a
        momentum, which does not.  A name beginning with `m` or `M` is a projection, and so are the Greek projection names
        `xi`, `eta` and `zeta` that the chain rules introduce beside the momenta `x`, `y` and `z`; anything else is a
        momentum.  Any `_1`-style suffix that `RacahAlgebra.freshIndex` appended is stripped first.  Returns a Bool.
        Getting this wrong is silent: `xi` summed over non-negative values alone gives a plausible wrong number rather
        than an error.
"""
function isProjectionIndex(s::SymEngine.Basic)
    base = replace(string(s), r"_[0-9]+$" => "")

    return( base[1] in ('m', 'M')  ||  base in ("xi", "eta", "zeta") )
end


"""
`valueOfExpression(rex::RA.RacahExpression, assign::Dict{SymEngine.Basic,Float64}, jMax::Float64)`
    ... evaluates a Racah expression for the given assignment, performing whatever summations it still carries, with the
        screened symbols suppressing what lies out of range.  Returns the value::ComplexF64.
"""
function valueOfExpression(rex::RA.RacahExpression, assign::Dict{Basic,Float64}, jMax::Float64 = 4.0)
    num(x, d) = begin
        wa = x
        for  (k, v) in d    wa = SymEngine.subs(wa, k, Basic(round(Int, 2*v)) / Basic(2))    end
        length(SymEngine.free_symbols(wa)) > 0  &&  error("unassigned $(SymEngine.free_symbols(wa))")
        Float64(SymEngine.N(wa))
    end
    term(d) = begin
        val = ComplexF64(1)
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
        for  k in rex.deltas    if  abs(num(k.i,d) - num(k.k,d)) > 1e-9   return( ComplexF64(0) )   end   end
        abs(val) < 1e-14  &&  return( ComplexF64(0) )
        val * phaseOf(num(rex.phase, d), "returned expression") * num(rex.weight, d)
    end
    function go(pending, d)
        isempty(pending)  &&  return( term(d) )
        s = pending[1];    rest = pending[2:end];    tot = ComplexF64(0)
        rng = isProjectionIndex(s) ? (-jMax : 1.0 : jMax) : (0.0 : 0.5 : jMax)
        for  v in rng    tot += go(rest, merge(d, Dict(s => v)))    end
        return( tot )
    end

    return( go(Basic[s for s in rex.summations], assign) )
end


"""
`reportRelation(title::String, cases, lhsOf::Function, rhsOf::Function)`
    ... runs test (A) for one relation: evaluates both sides of every case from first principles and prints a row each.
        Returns the number of cases::Int that did not agree, a raise counting as a disagreement.
"""
function reportRelation(title::String, cases, lhsOf::Function, rhsOf::Function)
    println("\n", "="^130)
    println("  TEST (A) -- $title:  is the RELATION, as the source comment writes it, TRUE?")
    println("  Both sides from first principles through AngularMomentum.Wigner_3j / Wigner_6j; no rule involved.")
    println("="^130)
    @printf("  %-32s  %16s  %16s  %11s   %s\n", "case", "left-hand side", "right-hand side", "ratio", "verdict")
    println("  ", "-"^100)
    nBad = 0;    nInf = 0
    for  (tag, j, ms) in cases
        local lhs, rhs
        try    lhs = lhsOf(j, ms...);    rhs = rhsOf(j, ms...)
        catch  err;   @printf("  %-32s  %s\n", tag, "RAISED: " * first(string(err), 64));   nBad += 1;   continue   end
        agree = abs(lhs - rhs) < 1e-8 * max(1.0, abs(lhs))
        agree  ||  (nBad += 1)
        trivial = abs(lhs) < 1e-12  &&  abs(rhs) < 1e-12
        trivial  ||  (nInf += 1)
        @printf("  %-32s  %18s  %18s  %11s   %s\n", tag, fmtC(lhs), fmtC(rhs),
                abs(lhs) > 1e-12 ? fmtC(rhs/lhs) : "      -", agree ? (trivial ? "both zero -- proves nothing" : "AGREE") : "DIFFER")
    end
    println("  ", nBad == 0 ? "THE RELATION HOLDS on all $nInf informative cases of $(length(cases)) tried." :
                              "THE RELATION FAILS in $nBad of $(length(cases)) cases -- the ratio is the factor.")
    nInf < 3  &&  println("  !! ONLY $nInf CASE(S) WERE INFORMATIVE: a row with both sides zero agrees whatever is wrong.")

    return( nBad )
end


"""
`reportRule(title::String, rule::Function, lhsRex::RA.RacahExpression, cases, lhsOf::Function, legs::Array{SymEngine.Basic,1})`
    ... runs test (B) for one rule: hands it an expression that is its own relation's left-hand side and compares the value
        of what comes back with that left-hand side.  Returns the number of cases::Int that did not agree, a failure to
        match at all counting as the length of the case list.
"""
function reportRule(title::String, rule::Function, lhsRex::RA.RacahExpression, cases, lhsOf::Function,
                    legs::Array{Basic,1})
    println("\n", "="^130)
    println("  TEST (B) -- $title:  the rule is handed an expression that IS its relation's left-hand side.")
    println("  If it agrees here while a real chain does not, the fault is in WHERE the rule is applied.")
    println("="^130)
    println("  handed in:  ", lhsRex, "\n")
    wa = redirect_stdout(devnull) do;   rule(lhsRex)   end
    if  !wa[1]
        println("  >> THE RULE DID NOT MATCH ITS OWN LEFT-HAND SIDE.  That alone is the defect: the matcher cannot")
        println("  >> recognise the very expression the relation is written for.")
        return( length(cases) )
    end
    println("  returned:   ", wa[2], "\n")
    @printf("  %-32s  %16s  %16s  %11s   %s\n", "case", "left-hand side", "what the rule gives", "ratio", "verdict")
    println("  ", "-"^100)
    nBad = 0;    nInf = 0
    for  (tag, j, ms) in cases
        d = Dict{Basic,Float64}( Basic(Symbol(k)) => v for (k, v) in j )
        for  (k, leg) in enumerate(legs)    d[leg] = ms[k]    end
        local lhs, got
        try    lhs = lhsOf(j, ms...);    got = valueOfExpression(wa[2], d)
        catch  err;   @printf("  %-32s  %s\n", tag, "RAISED: " * first(string(err), 64));   nBad += 1;   continue   end
        agree = abs(lhs - got) < 1e-8 * max(1.0, abs(lhs))
        agree  ||  (nBad += 1)
        trivial = abs(lhs) < 1e-12  &&  abs(got) < 1e-12
        trivial  ||  (nInf += 1)
        @printf("  %-32s  %18s  %18s  %11s   %s\n", tag, fmtC(lhs), fmtC(got),
                abs(lhs) > 1e-12 ? fmtC(got/lhs) : "      -", agree ? (trivial ? "both zero -- proves nothing" : "AGREE") : "DIFFER")
    end
    println("  ", nBad == 0 ? "  -> reproduced on all $nInf informative cases of $(length(cases)) tried." : "")
    nInf < 3  &&  println("  !! ONLY $nInf CASE(S) WERE INFORMATIVE: a row with both sides zero agrees whatever is wrong.")

    return( nBad )
end


# THE LEGS OF EACH CHAIN MUST SUM TO ZERO, or every single term vanishes: adding the projection-sum condition of each
# 3-j symbol around the chain cancels the summed indices and leaves exactly that.  The first version of the five-3-j table
# broke it in one row, which then read as a quiet AGREE between two zeros -- which is why the informative-row count above
# exists.  Each row's legs are written so that they sum to zero, and half-integer momenta are carried in both tables.
const THREE_CASES = [
    ("all momenta 1",              Dict("j1"=>1.0,"j2"=>1.0,"j3"=>1.0,"j4"=>1.0,"j5"=>1.0,"j6"=>1.0),  ( 1.0, -1.0,  0.0)),
    ("all momenta 1, other legs",  Dict("j1"=>1.0,"j2"=>1.0,"j3"=>1.0,"j4"=>1.0,"j5"=>1.0,"j6"=>1.0),  ( 1.0,  0.0, -1.0)),
    ("mixed integers",             Dict("j1"=>1.0,"j2"=>2.0,"j3"=>1.0,"j4"=>2.0,"j5"=>1.0,"j6"=>2.0),  ( 1.0, -1.0,  0.0)),
    ("mixed integers, larger",     Dict("j1"=>2.0,"j2"=>2.0,"j3"=>2.0,"j4"=>3.0,"j5"=>2.0,"j6"=>3.0),  ( 1.0,  1.0, -2.0)),
    ("half-integer j1, j3, j4, j6",Dict("j1"=>0.5,"j2"=>1.0,"j3"=>1.5,"j4"=>0.5,"j5"=>1.0,"j6"=>1.5),  ( 0.5, -1.0,  0.5)),
    ("half-integer, other legs",   Dict("j1"=>0.5,"j2"=>1.0,"j3"=>1.5,"j4"=>0.5,"j5"=>1.0,"j6"=>1.5),  (-0.5,  1.0, -0.5)),
    ("half-integer j4, j5, j6",    Dict("j1"=>1.0,"j2"=>1.0,"j3"=>2.0,"j4"=>1.5,"j5"=>0.5,"j6"=>1.5),  ( 1.0,  1.0, -2.0)),
    ("j1 = 0, a degenerate triad", Dict("j1"=>0.0,"j2"=>1.0,"j3"=>1.0,"j4"=>1.0,"j5"=>1.0,"j6"=>1.0),  ( 0.0, -1.0,  1.0)) ]

const FIVE_CASES = [
    ("all momenta 1",              Dict("j1"=>1.0,"j2"=>1.0,"j3"=>1.0,"j4"=>1.0,"j5"=>1.0,
                                        "j6"=>1.0,"j7"=>1.0,"j8"=>1.0,"j9"=>1.0,"j10"=>1.0), ( 1.0, -1.0,  1.0, -1.0,  0.0)),
    ("all momenta 1, other legs",  Dict("j1"=>1.0,"j2"=>1.0,"j3"=>1.0,"j4"=>1.0,"j5"=>1.0,
                                        "j6"=>1.0,"j7"=>1.0,"j8"=>1.0,"j9"=>1.0,"j10"=>1.0), ( 1.0,  1.0, -1.0, -1.0,  0.0)),
    ("mixed integers",             Dict("j1"=>1.0,"j2"=>2.0,"j3"=>1.0,"j4"=>2.0,"j5"=>1.0,
                                        "j6"=>1.0,"j7"=>2.0,"j8"=>1.0,"j9"=>2.0,"j10"=>1.0), ( 1.0, -1.0,  1.0, -1.0,  0.0)),
    ("mixed integers, other legs", Dict("j1"=>1.0,"j2"=>2.0,"j3"=>1.0,"j4"=>2.0,"j5"=>1.0,
                                        "j6"=>1.0,"j7"=>2.0,"j8"=>1.0,"j9"=>2.0,"j10"=>1.0), ( 0.0,  2.0, -1.0, -1.0,  0.0)),
    ("half-integer j1 ... j5",     Dict("j1"=>0.5,"j2"=>0.5,"j3"=>0.5,"j4"=>0.5,"j5"=>0.5,
                                        "j6"=>1.0,"j7"=>1.0,"j8"=>1.0,"j9"=>1.0,"j10"=>1.0), ( 1.0, -1.0,  1.0, -1.0,  0.0)),
    ("half-integer j1 ... j5, two", Dict("j1"=>0.5,"j2"=>1.5,"j3"=>0.5,"j4"=>1.5,"j5"=>0.5,
                                        "j6"=>1.0,"j7"=>2.0,"j8"=>1.0,"j9"=>2.0,"j10"=>1.0), ( 1.0,  0.0,  0.0, -1.0,  0.0)),
    ("j6 = 0, a degenerate triad", Dict("j1"=>1.0,"j2"=>1.0,"j3"=>1.0,"j4"=>1.0,"j5"=>1.0,
                                        "j6"=>0.0,"j7"=>1.0,"j8"=>1.0,"j9"=>1.0,"j10"=>1.0), ( 0.0, -1.0,  1.0, -1.0,  1.0)) ]

println("#"^130)
println("#  ISOLATION OF THE THREE- AND FIVE-3-J CHAIN SUM RULES")
println("#  Two questions per rule: is its relation true, and does the rule reproduce it?  See the header for the four")
println("#  things these tests cannot see -- in particular, passing both does NOT clear a rule of a defect of SCOPE.")
println("#"^130)

nA3 = reportRelation("three W3j", THREE_CASES, threeLeft,  threeRight)
nA5 = reportRelation("five W3j",  FIVE_CASES,  fiveLeft,   fiveRight)

j1,j2,j3,j4,j5 = Basic(:j1), Basic(:j2), Basic(:j3), Basic(:j4), Basic(:j5)
j6,j7,j8,j9    = Basic(:j6), Basic(:j7), Basic(:j8), Basic(:j9)
j10            = Basic(:j10)
m1,m2,m3,m4,m5 = Basic(:m1), Basic(:m2), Basic(:m3), Basic(:m4), Basic(:m5)
m6,m7,m8,m9    = Basic(:m6), Basic(:m7), Basic(:m8), Basic(:m9)
m10            = Basic(:m10)

threeRex = RA.RacahExpression( Basic[m4, m5, m6], RA.Integral[], -m4 - m5 - m6, Basic(1),
                               RA.Kronecker[], RA.Triangle[],
                               RA.W3j[ RA.W3j(j5, j1, j6, m5, m1, -m6), RA.W3j(j6, j2, j4, m6, m2, -m4),
                                       RA.W3j(j4, j3, j5, m4, m3, -m5) ],
                               RA.W6j[], RA.W9j[], RA.Ylm[], RA.Djpq[] )

fiveRex  = RA.RacahExpression( Basic[m1, m2, m3, m4, m5], RA.Integral[], -m1 - m2 - m3 - m4 - m5, Basic(1),
                               RA.Kronecker[], RA.Triangle[],
                               RA.W3j[ RA.W3j(j1, j6, j2, m1, m6, -m2), RA.W3j(j2, j7, j3, m2, m7, -m3),
                                       RA.W3j(j3, j8, j4, m3, m8, -m4), RA.W3j(j4, j9, j5, m4, m9, -m5),
                                       RA.W3j(j5, j10, j1, m5, m10, -m1) ],
                               RA.W6j[], RA.W9j[], RA.Ylm[], RA.Djpq[] )

nB3 = reportRule("three W3j", RA.sumRulesForThreeW3j, threeRex, THREE_CASES, threeLeft, Basic[m1, m2, m3])
nB5 = reportRule("five W3j",  RA.sumRulesForFiveW3j,  fiveRex,  FIVE_CASES,  fiveLeft,  Basic[m6, m7, m8, m9, m10])

println("\n", "#"^130)
println("#  SUMMARY")
println("#"^130)
@printf("  three W3j:   relation %s,   rule reproduces it %s\n",
        nA3 == 0 ? "HOLDS" : "FAILS in $nA3", nB3 == 0 ? "YES" : "NO, in $nB3 cases")
@printf("  five W3j:    relation %s,   rule reproduces it %s\n",
        nA5 == 0 ? "HOLDS" : "FAILS in $nA5", nB5 == 0 ? "YES" : "NO, in $nB5 cases")
println()
if  nA3 + nA5 + nB3 + nB5 == 0
    println("  Both rules are right in themselves and right when in scope, so neither explains branch 60 on its own.")
    println("  What remains is a question of SCOPE -- which expressions the matchers accept -- exactly as for the")
    println("  four-3-j rule, whose relation and implementation were also both correct.")
else
    println("  A failing row above is the first thing to repair; the ratio printed beside it IS the missing factor.")
end
println("#"^130)
