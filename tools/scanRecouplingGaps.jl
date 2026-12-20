#
# scanRecouplingGaps.jl  --  is the Racah-algebra rule set CLOSED?
#
# WHY THIS EXISTS.  RacahAlgebra.evaluate(leftCsq, rightCsq) drives a chain of sum rules, applying the FIRST rule that
# matches and stopping when no rule fires.  Such a driver reaches the answer for every reducible expression PROVIDED
# that at least one rule applies, and makes progress, at every step; order matters only where some reducible expression
# has no applicable progress rule.  Whether the implemented set has that property is not a matter of judgement -- it is
# measurable.  This scan measures it: it generates recoupling coefficients systematically, runs each one, and for every
# case that does not reduce to a closed form it PRINTS THE EXPRESSION THE ENGINE STOPPED AT.  If that expression can
# still be reduced by hand, a rule is missing or a match is too narrow, and the printout says which symbols are in it.
#
# WHAT IT WOULD MISS, stated because a quiet detector is read as good news.  This scan tests only whether the engine
# CLOSES, never whether what it returned is RIGHT.  The two failures are independent and both occur: measured
# 19-Dec-2026, examples/example-Gc.jl branch 50 stayed OPEN and is wrong by a factor 27.7, while branches 60 and 70
# both CLOSED to a single 6-j symbol and are wrong by factors 6 and 13.  So a case counted CLOSED here may be wrong in
# value, and -- the worse direction -- a genuinely missing rule can be MASKED here by an unsound rule firing in its
# place, which is exactly the shape of branches 60 and 70.  Value is decided only by tools/verifyRecouplingCoefficient.jl.
#
# THE CORPUS.  A recoupling coefficient is a pair of binary coupling trees over the same leaves with the same total J.
# For n leaves there are (2n-3)!! distinct trees -- 3 for n=3, 15 for n=4, 105 for n=5 -- and the scan pairs them.
# Intermediate labels are a1,a2,... on the left tree and b1,b2,... on the right, so the two sides share only the leaves
# and the root, as the physics requires.  Cases run in order of n, and within n in a seeded random order, so a partial
# run is still a fair sample of the sizes it reached.
#
# USAGE, from the JAC root:
#     julia --project=. tools/scanRecouplingGaps.jl [nMax] [casesPerSize] [seed]
#
# It streams one line per case to stdout AND flushes after each, so a run killed by a wall-clock cap still leaves every
# result it had reached.  (Julia manages its own buffering; stdbuf does not reach it.  The explicit flush is what makes
# a capped run usable, and is not decoration.)
#

using JenaAtomicCalculator, Printf, Random
const JAC = JenaAtomicCalculator
using SymEngine

const RA = JenaAtomicCalculator.RacahAlgebra


"""
`treeShapes(items::Array{Int,1})`
    ... enumerates every binary tree over the given leaf indices, as nested pairs of `Any`, with each tree generated
        exactly once.  The first item is always placed in the left part of the top split, which is what removes the
        factor 2 that counting ordered splits would introduce.  Returns an `Array{Any,1}` of `(2n-3)!!` entries, each
        either a bare `Int` (a leaf) or a two-element `Tuple`.
"""
function treeShapes(items::Array{Int,1})
    if  length(items) == 1      return( Any[ items[1] ] )      end
    
    out   = Any[]
    rest  = items[2:end]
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
    ... turns one shape from RacahAlgebra's treeShapes into a Csq tree, naming each internal node `<prefix><k>` in
        post-order and the root `J`.  The prefix keeps the two sides of a coefficient apart: with `a` on the left and
        `b` on the right, the trees share only their leaves and their total, as a recoupling coefficient requires.
        Returns a `RacahAlgebra.Csq` for an internal node and a bare `Basic` leaf label otherwise.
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
`classifyResult(rex::RA.RacahExpression)`
    ... reads the shape of a reduced recoupling coefficient and returns a `(verdict::String, census::String)` pair.
        A proper closed form carries no summation, no 3-j symbol and no surviving projection, and the verdict is then
        `CLOSED`; `OPEN` names the case this scan exists to collect, where a summation is still outstanding.  The
        census counts the symbols of each rank, so an OPEN case can be read without printing the whole expression.
        `PROJECTION` names a reduction that finished but left an `m` label able to change the value of a rotationally
        invariant scalar -- in the weight, or in the phase with an odd coefficient.  A projection entering the phase with
        an EVEN coefficient is deliberately NOT reported: `(-1)^(2*m)` has the same parity as `(-1)^(2*j)`, so the value
        cannot depend on it, and reporting those made this detector cry wolf on seven correct coefficients.  The test
        keys on a leading `m` or `M` in the variable name, the convention `RacahAlgebra.simplifyTrivialSummations`
        relies upon, and would mis-fire on a user-chosen label such as `M12`; the scan names its own leaves `j1...jn`,
        so it cannot here.
"""
function classifyResult(rex::RA.RacahExpression)
    n3 = length(rex.w3js);    n6 = length(rex.w6js);    n9 = length(rex.w9js);    ns = length(rex.summations)
    census = @sprintf("%ds %dx3j %dx6j %dx9j", ns, n3, n6, n9)
    
    sumNames    = String[ string(s) for s in rex.summations ]
    weightNames = String[ string(s) for s in SymEngine.free_symbols(rex.weight) ]
    scalarNames = String[ string(s) for s in union(SymEngine.free_symbols(rex.phase), SymEngine.free_symbols(rex.weight)) ]
    # A projection surviving only in the PHASE with an EVEN coefficient cannot change the value, since a projection and
    # its momentum share their half-integerness and (-1)^(2m) is therefore fixed by the momentum alone; reporting those
    # as a defect made this detector cry wolf on seven coefficients that were numerically correct, 20-Dec-2026
    projections = sort( [name for name in scalarNames
                              if  name[1] in ('m', 'M')  &&  !(name in sumNames)  &&
                                  ( name in weightNames  ||  !RA.isParityNeutral(rex.phase, Basic(Symbol(name))) )] )
    
    if       ns > 0                   return( ("OPEN",        census) )
    elseif   n3 > 0                   return( ("THREE-J",     census) )
    elseif   length(projections) > 0  return( ("PROJECTION",  census * " [" * join(projections, ",") * "]") )
    else                              return( ("CLOSED",      census) )
    end
end


"""
`scanOneSize(n::Int, maxCases::Int, rng::AbstractRNG)`
    ... generates every pair of binary coupling trees over `n` leaves, draws at most `maxCases` of them in a seeded
        random order, evaluates each through `RacahAlgebra.evaluate` and prints one line per case.  The engine's own
        running commentary and the Rule-shape guard are suppressed, so the printed line is this scan's verdict alone.
        Returns the tallies as a `Dict{String,Int}` keyed by verdict.
"""
function scanOneSize(n::Int, maxCases::Int, rng::AbstractRNG)
    leaves = Basic[ Basic(Symbol("j" * string(i))) for i = 1:n ]
    shapes = treeShapes( collect(1:n) )
    pairs  = [ (p, q) for p = 1:length(shapes), q = 1:length(shapes) if  p != q ]
    pairs  = vec(pairs);    shuffle!(rng, pairs);    pairs = pairs[1:min(maxCases, length(pairs))]
    tally  = Dict{String,Int}()
    
    println("\n### n = $n leaves:  $(length(shapes)) trees, $(length(shapes)*(length(shapes)-1)) ordered pairs, " *
            "$(length(pairs)) drawn\n")
    flush(stdout)
    for  (k, (p, q)) in enumerate(pairs)
        left  = buildCsq(shapes[p], leaves, "a", [0], true)
        right = buildCsq(shapes[q], leaves, "b", [0], true)
        tag   = @sprintf("n=%d  %3d/%-3d  tree %3d -> %3d", n, k, length(pairs), p, q)
        t0    = time()
        local verdict, census, rex
        try
            rex = redirect_stdout(devnull)  do;   RA.evaluate(left, right)   end
            if  typeof(rex) == RA.RacahExpression   verdict, census = classifyResult(rex)
            else                                    verdict, census = ("NO-EXPRESSION", string(typeof(rex)))
            end
        catch  err
            verdict = "RAISED";    census = first(string(err), 90);    rex = nothing
        end
        dt = time() - t0
        tally[verdict] = get(tally, verdict, 0) + 1
        @printf("%-32s  %-14s  %-22s  %7.1f s\n", tag, verdict, census, dt)
        if  verdict in ("OPEN", "THREE-J", "PROJECTION")
            println("     left   = ", left)
            println("     right  = ", right)
            println("     STOPPED AT: ", rex)
        end
        flush(stdout)
    end

    return( tally )
end


nMax     = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 5
maxCases = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 40
seed     = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 20261219

println("#"^120)
println("#  Racah-algebra RULE-GAP SCAN -- does RacahAlgebra.evaluate CLOSE?   nMax = $nMax, " *
        "at most $maxCases cases per size, seed = $seed")
println("#  A verdict of CLOSED says NOTHING about the value; see tools/verifyRecouplingCoefficient.jl for that.")
println("#"^120)
flush(stdout)

total = Dict{String,Int}()
for  n = 3:nMax
    tally = scanOneSize(n, maxCases, MersenneTwister(seed + n))
    for  (k, v) in tally   total[k] = get(total, k, 0) + v   end
    println("\n--- n = $n tally: ", sort(collect(tally), by = x -> -x[2]))
    flush(stdout)
end

println("\n", "#"^120)
println("#  OVERALL: ", sort(collect(total), by = x -> -x[2]))
println("#  Every OPEN case above printed the expression the engine stopped at.  An OPEN case that a human can still")
println("#  reduce is a MISSING RULE or a match too narrow; one that no rule should be expected to reduce is not.")
println("#"^120)
flush(stdout)
