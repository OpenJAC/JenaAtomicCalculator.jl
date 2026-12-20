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
function traceChain(leftCsq::RA.Csq, rightCsq::RA.Csq)
    lrex = redirect_stdout(devnull) do;   RA.rewriteCsq(leftCsq,  "m")   end
    rrex = redirect_stdout(devnull) do;   RA.rewriteCsq(rightCsq, "m")   end
    rex  = lrex * rrex;    rex = RA.RacahExpression(rex, summations = unique(rex.summations))
    rex  = RA.RacahExpression( rex.summations, rex.integrals, RA.purifyPhase(rex.phase), rex.weight,
                               rex.deltas, rex.triangles, rex.w3js, rex.w6js, rex.w9js, rex.ylms, rex.djpqs )
    
    internal = summationNamesOf(rex)
    println("THE CONSTRUCTION SUMS OVER:  ", join(sort(collect(internal)), ", "))
    println("EXTERNAL (never summed):     mJ, and the momenta themselves\n")
    @printf("%-4s  %-28s  %-5s  %-7s  %s\n", "pass", "step", "#sum", "#3j/6j/9j", "indices that left  /  INVARIANT")
    println("-"^136)
    
    families = [:sumRulesForTwoW6jOneW9j, :sumRulesForOneW6jTwoW9j, :sumRulesForFourW6j, :sumRulesForOneW3j,
                :sumRulesForOneW6j, :sumRulesForOneW9j, :sumRulesForTwoW3j, :sumRulesForTwoW6j,
                :sumRulesForOneW6jOneW9j, :sumRulesForTwoW9j, :sumRulesForThreeW3j, :sumRulesForTwoW3jOneW6j,
                :sumRulesForThreeW6j, :sumRulesForThreeW9j, :sumRulesForFourW3j, :sumRulesForThreeW6jOneW9j,
                :sumRulesForTwoW6jTwoW9j, :sumRulesForOneW6jThreeW9j, :sumRulesForFiveW3j, :sumRulesForSixW3j,
                :integralRulesForOneYlm, :integralRulesForTwoYlm, :integralRulesForThreeYlm,
                :integralRulesForOneDjpq, :integralRulesForTwoDjpq, :integralRulesForThreeDjpq]
    simplifiers = [:simplifyDeltas, :simplifyTriangles, :simplifyTrivialSummations]
    
    broken = false;    culprit = ""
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
            if  !isempty(bad)  &&  !broken   mark = mark * "   <== INVARIANT BROKEN HERE";   broken = true;   culprit = string(step)   end
            @printf("%-4d  %-28s  %-5d  %d/%d/%-3d  %-18s  %s\n", pass, string(step), length(rex.summations),
                    length(rex.w3js), length(rex.w6js), length(rex.w9js), isempty(left) ? "-" : join(left, ","), mark)
        end
        if  !cont   break   end
    end
    
    println("-"^136)
    println("\nFINAL:  ", rex, "\n")
    if  broken   println(">> THE FIRST STEP TO BREAK THE SUMMATION INVARIANT WAS:  ", culprit)
    else         println(">> THE SUMMATION INVARIANT HELD THROUGHOUT -- whatever is wrong here, it is not a lost summation index.")
    end

    return( rex )
end


n  = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 4
pL = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 3
pR = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 15

leaves = Basic[ Basic(Symbol("j" * string(i))) for i = 1:n ]
shapes = treeShapes( collect(1:n) )
left   = buildCsq(shapes[pL], leaves, "a", [0], true)
right  = buildCsq(shapes[pR], leaves, "b", [0], true)

println("#"^136)
println("#  TRACE OF THE RECOUPLING CHAIN:   n = $n,  tree $pL  ->  tree $pR")
println("#     left   = ", left)
println("#     right  = ", right)
println("#  The invariant tested is the SUMMATION BOOKKEEPING only; see the file header for what it cannot see.")
println("#"^136, "\n")
traceChain(left, right)
