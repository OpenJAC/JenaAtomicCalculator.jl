#
# traceRecouplingChain.jl  --  WHICH STEP of the reduction breaks the expression?
#
# WHY THIS EXISTS.  tools/scanRecouplingGaps.jl measures whether RacahAlgebra.evaluate CLOSES and
# tools/verifyRecouplingCoefficient.jl whether the closed result is RIGHT.  Neither says WHERE a failing
# reduction went wrong, and the per-rule audit of Nov-2026 cannot either: it checks each rule against an
# expression built to match it, so a rule that is individually correct but is reached with a damaged
# expression passes.  This script replays the driver loop of RacahAlgebra.evaluate(rex) step by step and
# checks one invariant after every single rule application and every simplification, so the FIRST step at
# which the invariant breaks is named, together with the rule family that did it.
#
# THE INVARIANT, and why it is the right one.  A recoupling coefficient is built by rewriteCsq as a sum over
# the projections of every elementary and every intermediate momentum; only the total projection mJ is
# external.  So each of those projections must either be summed or be gone from the expression entirely.  An
# index that still occurs inside a 3-nj symbol while having left rex.summations is therefore a bookkeeping
# fault -- and it is a fault with teeth: 45 of the sum rules gate on
# RacahAlgebra.hasAllVars(index, rex.summations), so a dropped-but-live index disables every one of them for
# that index, and the chain then halts exactly as though a rule were missing.
#
# WHAT IT WOULD MISS, stated because a quiet tracer is read as good news.  The invariant is about the
# SUMMATION BOOKKEEPING and nothing else.  A rule with a wrong phase, a wrong 3-nj argument order or a wrong
# integer (2j+1) weight satisfies it perfectly and is reported CLEAN here; so is a chain that merely stops
# early with every index properly summed.  In particular it says nothing about the weight: a sqrt in a sum
# rule is NOT by itself suspect -- sumRulesForOneW3j carries (2j+1)^(1/2) and is correct, and an exponent
# 3/2 on some (2j+1) is just that construction sqrt times an integer factor a rule legitimately added.  Use
# verifyRecouplingCoefficient.jl for value, and this script only to localise a lost summation.
#
# THE SECOND INVARIANT, added 20-Dec-2026 at the maintainer's request: VALUE PRESERVATION.  A rule application must not
# change what the expression is worth.  The November audit checked each rule in ISOLATION, against an expression built to
# match it; verifyRecouplingCoefficient.jl checks the value END TO END.  Neither can see a rule that is right on its own
# and drops a factor when composed -- and a dropped factor is precisely what a wrong ratio such as 6.0 or 13.4 looks
# like.  So the tracer now also evaluates the expression NUMERICALLY after every step, for one concrete assignment of
# quantum numbers, and reports the first step at which the value moves, with the ratio.  The ratio IS the missing factor.
#
# Evaluating an intermediate expression means summing over its remaining indices, which evaluateNumerical does not do --
# it multiplies the symbols and carries the summation list through untouched.  The summation is done here instead.  With
# every momentum set to 1 each projection index takes only three values, so even eight outstanding summations cost a few
# thousand terms.
#
# USAGE, from the JAC root:
#     julia --project=. tools/traceRecouplingChain.jl [nLeaves] [leftTree] [rightTree]
#
# With no arguments it traces the n=4 pair (tree 3 against tree 15) that scanRecouplingGaps.jl found five of
# its nine unclosed cases share the stopping shape of.
#

using JenaAtomicCalculator, Printf
const JAC = JenaAtomicCalculator
using SymEngine

const RA = JenaAtomicCalculator.RacahAlgebra


"""
`treeShapes(items::Array{Int,1})`
    ... enumerates every binary tree over the given leaf indices, as nested pairs, each tree exactly once; the first item is
        always placed in the left part of the top split.  Returns an `Array{Any,1}` of `(2n-3)!!` entries.
"""
function treeShapes(items::Array{Int,1})
    if  length(items) == 1      return( Any[ items[1] ] )      end
    
    out  = Any[]
    rest = items[2:end]
    for  mask = 0:(2^length(rest) - 1)
        leftRest  = Int[ rest[i] for i = 1:length(rest) if  (mask >> (i-1)) & 1 == 1 ]
        rightPart = Int[ rest[i] for i = 1:length(rest) if  (mask >> (i-1)) & 1 == 0 ]
        if  isempty(rightPart)   continue   end
        for  left in treeShapes(vcat([items[1]], leftRest)),  right in treeShapes(rightPart)
            push!(out, (left, right))
        end
    end

    return( out )
end


"""
`buildCsq(shape, leaves::Array{Basic,1}, prefix::String, counter::Array{Int,1}, isRoot::Bool)`
    ... turns one shape into a Csq tree, naming each internal node `<prefix><k>` in post-order and the root `J`, so that the
        two sides of a coefficient share only their leaves and their total.  Returns a `RacahAlgebra.Csq`, or a bare `Basic`
        label for a leaf.
"""
function buildCsq(shape, leaves::Array{Basic,1}, prefix::String, counter::Array{Int,1}, isRoot::Bool)
    if  typeof(shape) == Int   return( leaves[shape] )   end
    
    a = buildCsq(shape[1], leaves, prefix, counter, false)
    b = buildCsq(shape[2], leaves, prefix, counter, false)
    if  isRoot   c = Basic(:J)
    else         counter[1] = counter[1] + 1;   c = Basic(Symbol(prefix * string(counter[1])))
    end

    return( RA.Csq(a, b, c) )
end


"""
`symbolNamesOf(rex::RA.RacahExpression)`
    ... collects the names of every variable that occurs inside a 3-nj symbol, a Kronecker delta, a triangle delta, a
        spherical harmonic or a D-function of the given expression, i.e. everything except the phase and the weight.  Returns
        a `Set{String}`; a variable in this set is LIVE, in the sense that the expression still depends on it structurally.
"""
function symbolNamesOf(rex::RA.RacahExpression)
    bare = RA.RacahExpression( Basic[], rex.integrals, Basic(0), Basic(1), rex.deltas, rex.triangles, rex.w3js,
                               rex.w6js, rex.w9js, rex.ylms, rex.djpqs )

    return( Set{String}( RA.usedVariableNames(bare) ) )
end


"""
`summationNamesOf(rex::RA.RacahExpression)`
    ... returns the names of the summation indices of the given expression as a `Set{String}`.
"""
function summationNamesOf(rex::RA.RacahExpression)
    names = Set{String}()
    for  s in rex.summations   for  v in SymEngine.free_symbols(s)   push!(names, string(v))   end   end

    return( names )
end


"""
`numberOf(x::Basic, assign::Dict{Basic,Float64})`
    ... substitutes every label of `assign` into the given expression and returns it as a `Float64`; an expression that
        still carries a free symbol afterwards is an error rather than a number, and is reported as such.
"""
function numberOf(x::Basic, assign::Dict{Basic,Float64})
    wa = x
    for  (k, v) in assign    wa = SymEngine.subs(wa, k, Basic(round(Int, 2*v)) / Basic(2))    end
    if  length(SymEngine.free_symbols(wa)) > 0   error("unassigned symbol(s) $(SymEngine.free_symbols(wa)) in $x")   end

    return( Float64(SymEngine.N(wa)) )
end


"""
`termValue(rex::RA.RacahExpression, assign::Dict{Basic,Float64})`
    ... evaluates ONE term of the given expression -- its phase, weight, Kronecker and triangle deltas and all its 3-nj
        symbols -- for the fully specified assignment, with no summation performed.  A triangle or a Kronecker delta that
        is not satisfied makes the term vanish, and so does a 3-nj symbol whose arguments are out of range, which is
        screened here because `WignerSymbols` raises on a projection larger than its momentum instead of returning zero.
        Returns the term's value::Float64.
"""
function termValue(rex::RA.RacahExpression, assign::Dict{Basic,Float64})
    # The symbols decide FIRST and the phase only afterwards, which is not a detail: a summation index runs over
    # half-integers as well as integers, and on a half-integer step of an otherwise integer problem the 3-nj symbols
    # vanish while the phase exponent comes out half-odd.  Computing the phase first turns a term that is simply zero
    # into an undefined (-1)^(6.5).  With this order a half-odd exponent can only be reached by a term that does NOT
    # vanish, and there it is a genuine defect worth raising on.
    val = 1.0
    for  d in rex.deltas      if  abs(numberOf(d.i, assign) - numberOf(d.k, assign)) > 1.0e-9   return( 0.0 )   end   end
    for  t in rex.triangles
        ja = numberOf(t.ja, assign);   jb = numberOf(t.jb, assign);   jc = numberOf(t.jc, assign)
        if  jc < abs(ja - jb) - 1.0e-9  ||  jc > ja + jb + 1.0e-9   return( 0.0 )   end
    end
    
    for  w in rex.w3js
        ja, jb, jc = numberOf(w.ja, assign), numberOf(w.jb, assign), numberOf(w.jc, assign)
        ma, mb, mc = numberOf(w.ma, assign), numberOf(w.mb, assign), numberOf(w.mc, assign)
        if  abs(ma) > ja + 1e-9  ||  abs(mb) > jb + 1e-9  ||  abs(mc) > jc + 1e-9    return( 0.0 )   end
        if  abs(ma + mb + mc) > 1e-9  ||  jc < abs(ja - jb) - 1e-9  ||  jc > ja + jb + 1e-9   return( 0.0 )   end
        # j - m must be a whole number; WignerSymbols raises on (0.5, 0.0) where the symbol is simply zero
        for  (j, m) in ((ja, ma), (jb, mb), (jc, mc))
            if  abs((j - m) - round(j - m)) > 1e-9   return( 0.0 )   end
        end
        val = val * JAC.AngularMomentum.Wigner_3j(ja, jb, jc, ma, mb, mc)
    end
    # A 6-j vanishes unless all four of its triads are triangles, and a 9-j unless all six of its rows and columns
    # are; screening here rather than letting WignerSymbols raise keeps a vanishing term a zero
    triad(a, b, c) = !(c < abs(a - b) - 1e-9  ||  c > a + b + 1e-9  ||  abs((a + b + c) - round(a + b + c)) > 1e-9)
    for  w in rex.w6js
        aa = Float64[ numberOf(x, assign) for x in (w.a, w.b, w.c, w.d, w.e, w.f) ]
        for  (p, q, r) in ((1,2,3), (1,5,6), (4,2,6), (4,5,3))
            triad(aa[p], aa[q], aa[r])  ||  return( 0.0 )
        end
        val = val * JAC.AngularMomentum.Wigner_6j(aa...)
    end
    for  w in rex.w9js
        aa = Float64[ numberOf(x, assign) for x in (w.a, w.b, w.c, w.d, w.e, w.f, w.g, w.h, w.i) ]
        for  (p, q, r) in ((1,2,3), (4,5,6), (7,8,9), (1,4,7), (2,5,8), (3,6,9))
            triad(aa[p], aa[q], aa[r])  ||  return( 0.0 )
        end
        val = val * JAC.AngularMomentum.Wigner_9j(aa...)
    end
    if  abs(val) < 1.0e-14   return( 0.0 )   end
    
    px = numberOf(rex.phase, assign)
    if  abs(px - round(px)) > 1.0e-9   error("phase exponent $px is not an integer on a NON-VANISHING term")   end

    return( val * (-1.0)^round(Int, px) * numberOf(rex.weight, assign) )
end


"""
`numericalValue(rex::RA.RacahExpression, assign::Dict{Basic,Float64}, jMax::Float64)`
    ... evaluates the given expression for the assignment, performing every outstanding summation explicitly, and so
        returns a number that a rule application must leave unchanged.  A summation index whose name begins with `m` or
        `M` is a projection and runs over `-j ... j` of whichever of `<root>`, `j<root>` or `J<root>` is already known;
        any other index is a momentum and runs over `0, 1/2, ... jMax`, the 3-nj symbols themselves suppressing whatever
        lies outside the triangle.  Returns the value::Float64 of the whole expression.
"""
function numericalValue(rex::RA.RacahExpression, assign::Dict{Basic,Float64}, jMax::Float64 = 4.0)
    sums        = Basic[ s for s in rex.summations ]
    magnitudes  = Basic[ s for s in sums  if  !(string(s)[1] in ('m', 'M')) ]
    projections = Basic[ s for s in sums  if    string(s)[1] in ('m', 'M')  ]
    
    function partnerOf(m::Basic, known::Dict{Basic,Float64})
        root = string(m)[2:end]
        for  cand in (root, "j" * root, "J" * root)
            key = Basic(Symbol(cand))
            if  haskey(known, key)   return( known[key] )   end
        end
        return( jMax )
    end
    
    function recurse(pending::Array{Basic,1}, known::Dict{Basic,Float64}, isProjection::Bool)
        if  isempty(pending)
            if  isProjection   return( termValue(rex, known) )                                     end
            return( recurse(projections, known, true) )
        end
        s = pending[1];    rest = pending[2:end];    total = 0.0
        range = isProjection ? (-partnerOf(s, known) : 1.0 : partnerOf(s, known)) : (0.0 : 0.5 : jMax)
        for  v in range
            total += recurse(rest, merge(known, Dict(s => v)), isProjection)
        end
        return( total )
    end

    return( recurse(magnitudes, assign, false) )
end


"""
`violations(rex::RA.RacahExpression, internal::Set{String})`
    ... returns, as a sorted `Array{String,1}`, every index of `internal` -- the projections the construction summed over --
        that still occurs inside a symbol of `rex` while no longer appearing among its summation indices.  An empty result
        means the summation bookkeeping of `rex` is sound; a non-empty one names indices for which all 45 rules gated on
        `hasAllVars(index, rex.summations)` have been silently disabled.
"""
function violations(rex::RA.RacahExpression, internal::Set{String})

    return( sort( collect( setdiff( intersect(symbolNamesOf(rex), internal), summationNamesOf(rex) ) ) ) )
end


"""
`traceChain(leftCsq::RA.Csq, rightCsq::RA.Csq)`
    ... replays the driver loop of `RacahAlgebra.evaluate(rex)` on the recoupling coefficient of the two coupling sequences,
        applying the 26 rule families in the driver's own order and the three simplification steps after them, and printing
        one line per step that changes the expression.  The first step at which the summation invariant breaks is marked
        `<== INVARIANT BROKEN HERE`.  Returns the final `RacahAlgebra.RacahExpression`.
"""
function traceChain(leftCsq::RA.Csq, rightCsq::RA.Csq, assign::Dict{Basic,Float64} = Dict{Basic,Float64}())
    lrex = redirect_stdout(devnull) do;   RA.rewriteCsq(leftCsq,  "m")   end
    rrex = redirect_stdout(devnull) do;   RA.rewriteCsq(rightCsq, "m")   end
    rex  = lrex * rrex;    rex = RA.RacahExpression(rex, summations = unique(rex.summations))
    rex  = RA.RacahExpression( rex.summations, rex.integrals, RA.purifyPhase(rex.phase), rex.weight,
                               rex.deltas, rex.triangles, rex.w3js, rex.w6js, rex.w9js, rex.ylms, rex.djpqs )
    
    internal = summationNamesOf(rex)
    println("THE CONSTRUCTION SUMS OVER:  ", join(sort(collect(internal)), ", "))
    println("EXTERNAL (never summed):     mJ, and the momenta themselves")
    
    doValue = !isempty(assign)
    value0  = 0.0
    if  doValue
        println("QUANTUM NUMBERS:             ", join([string(k) * "=" * string(v) for (k,v) in sort(collect(assign), by = x -> string(x[1]))], " "))
        value0 = numericalValue(rex, assign)
        @printf("VALUE OF THE CONSTRUCTION:   %+.10f   -- every step below must reproduce this\n", value0)
        if  abs(value0) < 1.0e-10
            println("!! THE ASSIGNMENT IS DEGENERATE: this coefficient VANISHES for these quantum numbers, so every step")
            println("!! below will reproduce zero whatever factor it drops.  THE VALUE CHECK PROVES NOTHING HERE -- choose")
            println("!! another assignment.  (Reported rather than hidden: a quiet detector is read as good news.)")
            doValue = false
        end
    end
    println()
    @printf("%-4s  %-28s  %-5s  %-7s  %-18s  %-14s  %s\n", "pass", "step", "#sum", "#3j/6j/9j", "indices that left",
            "VALUE", "INVARIANTS")
    println("-"^150)
    
    families = [:sumRulesForTwoW6jOneW9j, :sumRulesForOneW6jTwoW9j, :sumRulesForFourW6j, :sumRulesForOneW3j,
                :sumRulesForOneW6j, :sumRulesForOneW9j, :sumRulesForTwoW3j, :sumRulesForTwoW6j,
                :sumRulesForOneW6jOneW9j, :sumRulesForTwoW9j, :sumRulesForThreeW3j, :sumRulesForTwoW3jOneW6j,
                :sumRulesForThreeW6j, :sumRulesForThreeW9j, :sumRulesForFourW3j, :sumRulesForThreeW6jOneW9j,
                :sumRulesForTwoW6jTwoW9j, :sumRulesForOneW6jThreeW9j, :sumRulesForFiveW3j, :sumRulesForSixW3j,
                :integralRulesForOneYlm, :integralRulesForTwoYlm, :integralRulesForThreeYlm,
                :integralRulesForOneDjpq, :integralRulesForTwoDjpq, :integralRulesForThreeDjpq]
    simplifiers = [:simplifyDeltas, :simplifyTriangles, :simplifyTrivialSummations]
    
    broken = false;    culprit = "";    valueBroken = false;    valueCulprit = ""
    for  pass = 1:40
        cont = false
        for  step in vcat(families, simplifiers)
            before   = summationNamesOf(rex)
            fn       = getfield(RA, step)
            newrex   = rex
            if  step in simplifiers
                newrex = redirect_stdout(devnull) do;   fn(rex)   end
                changed = string(newrex) != string(rex)
            else
                wa = redirect_stdout(devnull) do;   fn(rex)   end
                changed = wa[1];     if  changed   newrex = wa[2];   cont = true   end
            end
            if  !changed   continue   end
            
            rex  = newrex
            left = sort(collect(setdiff(before, summationNamesOf(rex))))
            bad  = violations(rex, internal)
            mark = isempty(bad) ? "ok" : ("BROKEN: " * join(bad, ", "))
            if  !isempty(bad)  &&  !broken   mark = mark * "  <== BOOKKEEPING BROKEN HERE";   broken = true;   culprit = string(step)   end
            
            vtxt = "-";    whyNaN = ""
            if  doValue
                vnow = NaN
                try    vnow = numericalValue(rex, assign)
                catch  err;   vnow = NaN;   whyNaN = first(string(err), 110)   end
                vtxt = @sprintf("%+.10f", vnow)
                if  isnan(vnow)
                    mark = mark * "   value not evaluable: " * whyNaN
                elseif  abs(vnow - value0) > 1.0e-8 * max(1.0, abs(value0))
                    ratio = abs(value0) > 1e-12 ? vnow / value0 : NaN
                    mark  = mark * @sprintf("   VALUE MOVED  ratio=%+.6f", ratio)
                    if  !valueBroken   mark = mark * "  <== FIRST VALUE CHANGE";   valueBroken = true;   valueCulprit = string(step)   end
                    value0 = vnow
                end
            end
            @printf("%-4d  %-28s  %-5d  %d/%d/%-3d  %-18s  %-14s  %s\n", pass, string(step), length(rex.summations),
                    length(rex.w3js), length(rex.w6js), length(rex.w9js), isempty(left) ? "-" : join(left, ","), vtxt, mark)
        end
        if  !cont   break   end
    end
    
    println("-"^150)
    println("\nFINAL:  ", rex, "\n")
    if  broken   println(">> THE FIRST STEP TO BREAK THE SUMMATION BOOKKEEPING WAS:  ", culprit)
    else         println(">> THE SUMMATION BOOKKEEPING HELD THROUGHOUT -- whatever is wrong here, it is not a lost summation index.")
    end
    if       !doValue       println(">> NO VALUE CHECK WAS ASKED FOR -- pass an assignment of quantum numbers to get one.")
    elseif   valueBroken    println(">> THE FIRST STEP TO CHANGE THE VALUE WAS:  ", valueCulprit, "   -- the ratio printed beside it IS the missing factor.")
    else                    println(">> THE VALUE WAS PRESERVED BY EVERY STEP -- no rule in this chain dropped a factor.")
    end

    return( rex )
end


# The branches of examples/example-Gc.jl are reachable by name, since they are the cases with a recorded verdict; any
# other pair of trees is named by its leaf count and its two tree numbers, as scanRecouplingGaps.jl numbers them
# gc60 DOES NOT RUN WITH THIS EVALUATOR, and the entry is kept so that nobody spends an afternoon rediscovering it.
# Its construction sums over 14 projections, 3^14 = 4.78 million terms per evaluation against gc70's 3^8 = 6561, and on
# 20-Dec-2026 a detached attempt was killed by the kernel after reaching 14.7 GB resident on a 15 GB machine:
#
#     kernel: Out of memory: Killed process (julia)  total-vm:18293652kB, anon-rss:14728240kB
#
# THE FIRST ESTIMATE WAS WRONG IN THE DIMENSION THAT MATTERED.  It scaled WALL TIME from the gc70 trace -- 25.6 s
# including some 15 s of JAC start-up, about 0.3 ms a term -- and put gc60 at one to two hours, expensive but possible.
# Memory was never considered, and memory is what binds: termValue calls SymEngine.subs about twenty times per term, and
# each substitution allocates a C-side object that Julia sees only as a pointer.  Julia's garbage collector therefore
# never feels the pressure and never collects, so some 10^8 foreign objects accumulate.  The case is not slow, it is
# unbounded in memory, and no wall-clock budget reaches it.
#
# THE REPAIR, if the trace is ever wanted: hoist the symbolic work out of the inner loop.  Substitute each symbol's
# arguments ONCE into a numeric closure over the summation indices, and let the sum allocate nothing foreign at all.
# Until then gc60 is bounded by the other two instruments rather than traced: tools/probeRuleLegTopology.jl establishes
# that its leg topology is clean throughout, and tools/checkThreeAndFiveW3jSumRules.jl that both chain rules it uses are
# sound in themselves and reproduce their own relations.
const NAMED = Dict{String,Tuple{RA.Csq,RA.Csq}}()
let  j1 = Basic(:j1), j2 = Basic(:j2), j3 = Basic(:j3), j4 = Basic(:j4), j5 = Basic(:j5), j6 = Basic(:j6),
     j7 = Basic(:j7), j8 = Basic(:j8), j9 = Basic(:j9), j12 = Basic(:j12), j23 = Basic(:j23), J = Basic(:J),
     J1 = Basic(:J1), J2 = Basic(:J2), J3 = Basic(:J3), J12 = Basic(:J12),
     Jm1 = Basic(:Jm1), Jm2 = Basic(:Jm2), Jm3 = Basic(:Jm3), Jp1 = Basic(:Jp1), Jp2 = Basic(:Jp2), Jp3 = Basic(:Jp3),
     Xp1 = Basic(:Xp1), Xm2 = Basic(:Xm2), Xp2 = Basic(:Xp2), Xm3 = Basic(:Xm3)
    NAMED["gc28"] = ( RA.Csq(RA.Csq(j1,j2,j12), j3, J),  RA.Csq(j1, RA.Csq(j2,j3,j23), J) )
    NAMED["gc70"] = ( RA.Csq(RA.Csq(j1,j2,j5), RA.Csq(j3,j4,j6), j7),
                      RA.Csq(j1, RA.Csq(RA.Csq(j2,j3,j8), j4, j9), j7) )
    NAMED["gc60"] = ( RA.Csq(RA.Csq(RA.Csq(Jm1,Jp1,J1), RA.Csq(Jm2,Jp2,J2), J12), RA.Csq(Jm3,Jp3,J3), J),
                      RA.Csq(RA.Csq(RA.Csq(RA.Csq(RA.Csq(Jm1,Jp1,Xp1), Jm2, Xm2), Jp2, Xp2), Jm3, Xm3), Jp3, J) )
end

name = length(ARGS) > 0 && haskey(NAMED, lowercase(ARGS[1])) ? lowercase(ARGS[1]) : ""
if  name != ""
    left, right = NAMED[name];    n = 0;    pL = 0;    pR = 0
    header = "NAMED CASE  $name"
else
    n  = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 4
    pL = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 3
    pR = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 15
    leaves = Basic[ Basic(Symbol("j" * string(i))) for i = 1:n ]
    shapes = treeShapes( collect(1:n) )
    left   = buildCsq(shapes[pL], leaves, "a", [0], true)
    right  = buildCsq(shapes[pR], leaves, "b", [0], true)
    header = "n = $n,  tree $pL  ->  tree $pR"
end

println("#"^136)
println("#  TRACE OF THE RECOUPLING CHAIN:   $header")
println("#     left   = ", left)
println("#     right  = ", right)
println("#  Two invariants are tested: the summation bookkeeping and value preservation.  See the header for what")
println("#  neither of them can see.")
println("#"^136, "\n")

# Every momentum is set to 1 and the total projection to 0: all-ones satisfies every triangle condition, and it keeps
# each projection index to three values, so even eight outstanding summations cost only a few thousand terms
assign = Dict{Basic,Float64}()
for  label in unique( vcat(RA.csqLabels(left), RA.csqLabels(right)) )   assign[label] = 1.0   end
# the EXTERNAL projection -- the one belonging to the total -- is fixed rather than summed; a projection that the
# construction does sum over is given its loop value in numericalValue and the entry made here is overridden there
for  label in unique( vcat(RA.csqLabels(left), RA.csqLabels(right)) )
    assign[Basic(Symbol("m" * string(label)))] = 0.0
end
assign[Basic(:mJ)] = 0.0

traceChain(left, right, assign)
