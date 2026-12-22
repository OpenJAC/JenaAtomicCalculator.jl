#
# probeRuleLegTopology.jl  --  does a sum rule get handed a CLOSED graph it does not describe?
#
# WHY THIS EXISTS.  On 20-Dec-2026 sumRulesForFourW3j was found to fire on an expression outside the relation it
# implements.  The relation sums four 3-j symbols in a chain with FOUR DANGLING LEGS: four projections are summed and
# occur in two symbols each, four more are FREE and occur in exactly one.  The matcher verified the chain links and the
# distinctness of the four symbols, but never that the legs are distinct -- so a CLOSED graph, in which every projection
# occurs twice and all of them are summed, passed every check and the rule returned a factor 6 too large.  The relation
# itself and the code implementing it were both correct; only the decision to apply it was wrong.
#
# Three other rule families carry the same shape of check -- summed indices verified exhaustively, free legs not verified
# at all: sumRulesForTwoW3j (all three of its sub-rules), sumRulesForThreeW3j, and by inspection the larger W3j
# families.  Whether that gap is REACHABLE is a separate question from whether it exists, and this probe answers it by
# measurement rather than by reading: it replays the driver loop and, for every rule that fires, censuses the
# projections of the symbols that rule CONSUMED.
#
# WHAT IT REPORTS, per step:
#     consumed             how many W3j/W6j/W9j symbols the rule took
#     projection census    for each projection in the consumed W3j symbols: in how many of them it occurs, and
#                          whether it was a summation index at that moment
#     verdict              OPEN   -- at least one projection occurs in exactly one consumed symbol and is free;
#                                    the chain has dangling legs and a chain relation may legitimately apply
#                          CLOSED -- every projection occurs twice and every one is summed; the consumed
#                                    sub-expression is a scalar, and a relation producing dangling legs does NOT
#                                    describe it.  This is the Gc:70 signature.
#
# WHAT THIS PROBE CANNOT SEE, stated because a detector owes this sentence.
#   * It judges TOPOLOGY, not value.  A rule handed an OPEN graph can still be wrong about a phase, an argument order
#     or a (2j+1) weight, and this probe calls it OPEN and says nothing.  Use verifyRecouplingCoefficient.jl for value.
#   * CLOSED is a QUESTION, not a verdict of wrongness.  A rule whose own relation describes a closed graph -- the
#     orthogonality relations of sumRulesForOneW3j, for instance -- is correctly applied to one, and this probe will
#     label it CLOSED.  The reading is: CLOSED next to a rule documented with dangling legs is a defect; CLOSED next
#     to a rule documented without them is right and proper.  The probe does not know which is which and does not
#     pretend to.
#   * It censuses PROJECTIONS ONLY.  For a rule consuming 6-j or 9-j symbols the analogous quantity is the momenta,
#     and this probe says nothing about those; a leg-distinctness defect in sumRulesForThreeW6j would be invisible here.
#   * A rule that never fires in the traced chain is not examined at all.  A quiet run means the corpus did not
#     exercise those rules, never that they are sound.
#   * "Consumed" is decided by comparing the STRING forms of the symbols before and after, so a symbol that was merely
#     REWRITTEN -- by simplifyDeltas substituting one index for another, say -- counts as consumed and gets censused
#     as though a rule had taken it.  Read a simplifier's row as "these symbols changed", not "these were used up";
#     the rows that matter for this defect are the sumRulesFor* ones.
#
# USAGE, from the JAC root:
#     julia --project=. tools/probeRuleLegTopology.jl gc60
#     julia --project=. tools/probeRuleLegTopology.jl gc70
#     julia --project=. tools/probeRuleLegTopology.jl 4 3 15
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
    shapes = Any[]
    first  = items[1];      rest = items[2:end]
    for  k = 1:length(rest)
        for  subset in Base.Iterators.product(ntuple(i -> [true, false], length(rest))...)
            sel = [rest[i]  for i = 1:length(rest)  if subset[i]]
            if  length(sel) != k   continue   end
            other = [rest[i]  for i = 1:length(rest)  if !subset[i]]
            leftItems = vcat([first], sel)
            for  lt in treeShapes(leftItems),  rt in treeShapes(other)
                push!(shapes, (lt, rt))
            end
        end
    end

    return( unique(shapes) )
end


"""
`buildCsq(shape, leaves::Array{Basic,1}, tag::String, counter::Array{Int,1}, isRoot::Bool)`
    ... turns one nested-pair shape into a RacahAlgebra.Csq, naming each internal momentum `<tag><k>` and the root `J`.
        Returns a `RacahAlgebra.Csq`, or the bare leaf momentum as a `SymEngine.Basic` for a single-leaf shape.
"""
function buildCsq(shape, leaves::Array{Basic,1}, tag::String, counter::Array{Int,1}, isRoot::Bool)
    if  isa(shape, Int)   return( leaves[shape] )   end
    lt = buildCsq(shape[1], leaves, tag, counter, false)
    rt = buildCsq(shape[2], leaves, tag, counter, false)
    if  isRoot      return( RA.Csq(lt, rt, Basic(:J)) )     end
    counter[1] += 1

    return( RA.Csq(lt, rt, Basic(Symbol(tag * string(counter[1])))) )
end


"""
`projectionsOf(w::RacahAlgebra.W3j)`
    ... returns the three projection entries of the given Wigner 3-j symbol, each reduced to its bare symbol name so that
        `m5` and `-m5` count as the same index.  Returns an `Array{String,1}` of length three.
"""
function projectionsOf(w::RA.W3j)
    out = String[]
    for  mx in [w.ma, w.mb, w.mc]
        fs = SymEngine.free_symbols(mx)
        if  length(fs) == 1    push!(out, string(fs[1]))
        else                   push!(out, "<" * string(mx) * ">")
        end
    end

    return( out )
end


"""
`symbolStrings(rex::RacahAlgebra.RacahExpression)`
    ... returns the string form of every Wigner symbol the expression carries, as three separate lists for the 3-j, 6-j and
        9-j symbols, so that two expressions can be compared to find which symbols a rule consumed.  Returns a
        `Tuple{Array{String,1},Array{String,1},Array{String,1}}`.
"""
function symbolStrings(rex::RA.RacahExpression)
    return( (String[string(w) for w in rex.w3js], String[string(w) for w in rex.w6js], String[string(w) for w in rex.w9js]) )
end


"""
`consumedW3js(before::RacahAlgebra.RacahExpression, after::RacahAlgebra.RacahExpression)`
    ... returns those Wigner 3-j symbols of `before` that are no longer present in `after`, compared as a multiset of their
        string forms so that two identical symbols are handled correctly.  Returns an `Array{RacahAlgebra.W3j,1}`.
"""
function consumedW3js(before::RA.RacahExpression, after::RA.RacahExpression)
    remaining = String[string(w) for w in after.w3js]
    gone      = RA.W3j[]
    for  w in before.w3js
        s = string(w);     k = findfirst(isequal(s), remaining)
        if  k === nothing   push!(gone, w)   else   deleteat!(remaining, k)   end
    end

    return( gone )
end


"""
`censusOf(consumed::Array{RacahAlgebra.W3j,1}, summations::Array{SymEngine.Basic,1})`
    ... counts, for each projection occurring in the consumed Wigner 3-j symbols, in how many of them it occurs and whether
        it was a summation index at that moment.  Returns a `Tuple{String,String}` of the printable census and the verdict,
        the verdict being `"OPEN"`, `"CLOSED"` or `"-"` where no projection was consumed at all.
"""
function censusOf(consumed::Array{RA.W3j,1}, summations::Array{Basic,1})
    if  isempty(consumed)    return( ("-", "-") )    end
    sumNames = Set{String}()
    for  s in summations
        for  v in SymEngine.free_symbols(s)   push!(sumNames, string(v))   end
    end
    counts = Dict{String,Int}()
    for  w in consumed,  p in projectionsOf(w)
        if  p == "0"  ||  startswith(p, "<")   continue   end
        counts[p] = get(counts, p, 0) + 1
    end
    isempty(counts)  &&  return( ("no projections", "-") )

    # The defining property of a dangling leg is that the projection occurs in EXACTLY ONE of the consumed symbols.
    # Whether it is also a summation index is a different question, answered by the bookkeeping invariant of
    # traceRecouplingChain.jl, and classifying on it was wrong: in the Gc:70 defect one of the six projections was free
    # yet occurred TWICE, so a classifier keyed on "free" rather than on "occurs once" labelled the very case this
    # probe was written for as something else.  Calibrated against both graphs by calibrate() below.
    parts = String[];    nLegs = 0
    for  p in sort(collect(keys(counts)))
        nOcc   = counts[p];      isSummed = p in sumNames
        push!(parts, @sprintf("%s:%d%s", p, nOcc, isSummed ? "S" : "f"))
        if  nOcc == 1    nLegs += 1    end
    end
    verdict = nLegs > 0 ? @sprintf("OPEN (%d legs)", nLegs) : "CLOSED (no legs)"

    return( (join(parts, " "), verdict) )
end


"""
`probeChain(leftCsq::RacahAlgebra.Csq, rightCsq::RacahAlgebra.Csq)`
    ... replays the driver loop of `RacahAlgebra.evaluate` and reports, for every rule that fires, the projection census of
        the Wigner 3-j symbols it consumed, so that a rule handed a closed graph can be told from one handed a chain with
        dangling legs.  Prints its findings and returns the number of steps classified `CLOSED`.
"""
function probeChain(leftCsq::RA.Csq, rightCsq::RA.Csq; maxPass::Int = 40)
    lrex = redirect_stdout(devnull) do;   RA.rewriteCsq(leftCsq,  "m")   end
    rrex = redirect_stdout(devnull) do;   RA.rewriteCsq(rightCsq, "m")   end
    rex  = lrex * rrex;    rex = RA.RacahExpression(rex, summations = unique(rex.summations))
    rex  = RA.RacahExpression( rex.summations, rex.integrals, RA.purifyPhase(rex.phase), rex.weight,
                               rex.deltas, rex.triangles, rex.w3js, rex.w6js, rex.w9js, rex.ylms, rex.djpqs )

    @printf("CONSTRUCTION:  %d summations,  %d/%d/%d symbols (3j/6j/9j)\n\n",
            length(rex.summations), length(rex.w3js), length(rex.w6js), length(rex.w9js))
    @printf("%-4s  %-28s  %-9s  %-46s  %-18s  %s\n", "pass", "rule that fired", "consumed",
            "projection census of consumed 3-j", "remaining", "verdict")
    println("-"^142)

    families = [:sumRulesForTwoW6jOneW9j, :sumRulesForOneW6jTwoW9j, :sumRulesForFourW6j, :sumRulesForOneW3j,
                :sumRulesForOneW6j, :sumRulesForOneW9j, :sumRulesForTwoW3j, :sumRulesForTwoW6j,
                :sumRulesForOneW6jOneW9j, :sumRulesForTwoW9j, :sumRulesForThreeW3j, :sumRulesForTwoW3jOneW6j,
                :sumRulesForThreeW6j, :sumRulesForThreeW9j, :sumRulesForFourW3j, :sumRulesForThreeW6jOneW9j,
                :sumRulesForTwoW6jTwoW9j, :sumRulesForOneW6jThreeW9j, :sumRulesForFiveW3j, :sumRulesForSixW3j,
                :integralRulesForOneYlm, :integralRulesForTwoYlm, :integralRulesForThreeYlm,
                :integralRulesForOneDjpq, :integralRulesForTwoDjpq, :integralRulesForThreeDjpq]
    simplifiers = [:simplifyDeltas, :simplifyTriangles, :simplifyTrivialSummations]

    nClosed = 0;   closedRules = String[]
    for  pass = 1:maxPass
        cont = false
        for  step in vcat(families, simplifiers)
            fn = getfield(RA, step);     newrex = rex;    changed = false
            if  step in simplifiers
                newrex  = redirect_stdout(devnull) do;   fn(rex)   end
                changed = string(newrex) != string(rex)
            else
                wa = redirect_stdout(devnull) do;   fn(rex)   end
                changed = wa[1];     if  changed   newrex = wa[2];   cont = true   end
            end
            if  !changed   continue   end

            gone  = consumedW3js(rex, newrex)
            nSym  = length(gone) + max(0, length(rex.w6js) - length(newrex.w6js)) + max(0, length(rex.w9js) - length(newrex.w9js))
            census, verdict = censusOf(gone, rex.summations)
            if  startswith(verdict, "CLOSED")   nClosed += 1;   push!(closedRules, string(step))   end
            @printf("%-4d  %-28s  %-9s  %-46s  %-18s  %s\n", pass, string(step),
                    @sprintf("%d 3j%s", length(gone), nSym > length(gone) ? "+" : ""), census,
                    @sprintf("%d sums %d/%d/%d", length(newrex.summations), length(newrex.w3js),
                             length(newrex.w6js), length(newrex.w9js)), verdict)
            flush(stdout)    # Gc:78 exhausts memory mid-chain and is killed, so a row printed and not
                             # flushed is a row lost;  the table at the end banks nothing on a kill.
            rex = newrex
        end
        if  !cont   break   end
    end

    println("-"^142)
    @printf("REMAINING:  %d summations,  %d/%d/%d symbols (3j/6j/9j)\n",
            length(rex.summations), length(rex.w3js), length(rex.w6js), length(rex.w9js))
    println("\nRESULT:  ", rex)
    println()
    if  nClosed == 0
        println(">> NO RULE IN THIS CHAIN WAS HANDED A CLOSED GRAPH.  Whatever is wrong here, it is not the")
        println(">> leg-distinctness defect of 20-Dec-2026.  Note this probe judges topology only -- see the header.")
    else
        println(">> $nClosed STEP(S) WERE HANDED A CLOSED GRAPH: ", join(unique(closedRules), ", "))
        println(">> Read each rule's own documented relation.  Where it produces DANGLING LEGS, applying it to a closed")
        println(">> graph is the defect; where the relation itself describes a closed graph, this is correct.")
    end

    return( nClosed )
end


"""
`calibrate()`
    ... censuses two hand-built sets of four Wigner 3-j symbols whose topology is known in advance -- the left-hand side of
        the four-3-j relation, which has four dangling legs, and the closed four-symbol graph of examples/example-Gc.jl
        branch 70, which has none -- and checks that the census separates them.  A detector that cannot tell these two
        apart would report nothing useful, so this runs before every probe.  Prints both verdicts and raises if either
        is not the expected one.
"""
function calibrate()
    j1,j2,j3,j4,j5,j6,j7,j8,j9 = [Basic(Symbol("j" * string(i)))  for i = 1:9]
    m1,m2,m3,m4,m5,m6,m7,m8    = [Basic(Symbol("m" * string(i)))  for i = 1:8]
    mj1,mj2,mj5,mj6,mj7,mj9    = Basic(:mj1), Basic(:mj2), Basic(:mj5), Basic(:mj6), Basic(:mj7), Basic(:mj9)

    # the relation's OWN left-hand side: m1..m4 summed and doubled, m5..m8 free and occurring once -- four dangling legs
    lhs = RA.W3j[ RA.W3j(j1,j5,j2, m1,m5,-m2), RA.W3j(j2,j6,j3, m2,m6,-m3),
                  RA.W3j(j3,j7,j4, m3,m7,-m4), RA.W3j(j4,j8,j1, m4,m8,-m1) ]
    cL, vL = censusOf(lhs, Basic[m1,m2,m3,m4])

    # the four symbols the Gc:70 chain offered that rule: six projections over twelve slots, every one doubled
    bad = RA.W3j[ RA.W3j(j1,j2,j5, mj1,mj2,-mj5), RA.W3j(j5,j6,j7, mj5,mj6,-mj7),
                  RA.W3j(j1,j9,j7, mj1,mj9,-mj7), RA.W3j(j2,j9,j6, mj2,-mj9,mj6) ]
    cB, vB = censusOf(bad, Basic[mj1,mj2,mj5,mj6,mj9])

    println("CALIBRATION:")
    println("   relation's own left-hand side   ", rpad(cL, 46), vL)
    println("   the Gc:70 four-symbol graph     ", rpad(cB, 46), vB)
    if  !startswith(vL, "OPEN")     error("calibration failed: the relation's own left-hand side was not seen as OPEN")   end
    if  !startswith(vB, "CLOSED")   error("calibration failed: the Gc:70 graph was not seen as CLOSED")                   end
    println("   -> the census separates the two graphs this probe exists to tell apart.\n")

    return( nothing )
end


const NAMED = Dict{String,Tuple{RA.Csq,RA.Csq}}()
let  j1 = Basic(:j1), j2 = Basic(:j2), j3 = Basic(:j3), j4 = Basic(:j4), j5 = Basic(:j5), j6 = Basic(:j6),
     j7 = Basic(:j7), j8 = Basic(:j8), j9 = Basic(:j9), j12 = Basic(:j12), j23 = Basic(:j23), J = Basic(:J),
     J1 = Basic(:J1), J2 = Basic(:J2), J3 = Basic(:J3), J12 = Basic(:J12),
     Jm1 = Basic(:Jm1), Jm2 = Basic(:Jm2), Jm3 = Basic(:Jm3), Jp1 = Basic(:Jp1), Jp2 = Basic(:Jp2), Jp3 = Basic(:Jp3),
     Xp1 = Basic(:Xp1), Xm2 = Basic(:Xm2), Xp2 = Basic(:Xp2), Xm3 = Basic(:Xm3),
     j10 = Basic(:j10), j11 = Basic(:j11), j13 = Basic(:j13), j14 = Basic(:j14), j15 = Basic(:j15),
     j16 = Basic(:j16), j17 = Basic(:j17), j18 = Basic(:j18), j19 = Basic(:j19), j20 = Basic(:j20),
     j21 = Basic(:j21), Jp3 = Basic(:Jp3)
    NAMED["gc28"] = ( RA.Csq(RA.Csq(j1,j2,j12), j3, J),  RA.Csq(j1, RA.Csq(j2,j3,j23), J) )
    NAMED["gc70"] = ( RA.Csq(RA.Csq(j1,j2,j5), RA.Csq(j3,j4,j6), j7),
                      RA.Csq(j1, RA.Csq(RA.Csq(j2,j3,j8), j4, j9), j7) )
    NAMED["gc60"] = ( RA.Csq(RA.Csq(RA.Csq(Jm1,Jp1,J1), RA.Csq(Jm2,Jp2,J2), J12), RA.Csq(Jm3,Jp3,J3), J),
                      RA.Csq(RA.Csq(RA.Csq(RA.Csq(RA.Csq(Jm1,Jp1,Xp1), Jm2, Xm2), Jp2, Xp2), Jm3, Xm3), Jp3, J) )
    # RETIRED AS AN EXAMPLE 22-Dec-2026, KEPT HERE AS AN INSTRUMENT.  The eight-momentum branch this case replays no
    # longer exists in examples/example-Gc.jl;  it is kept so the measurement that justified retiring it can be repeated.
    # Expect it to be OOM-killed on a 16 GB machine after about eight minutes, every verdict OPEN, no CLOSED anywhere.
    # (The gcNN names are the line numbers the branches had when the cases were written, and have since drifted.)
    NAMED["gc78"] = ( RA.Csq(RA.Csq(RA.Csq(j1,j2,j9), j3, j10),
                             RA.Csq(RA.Csq(RA.Csq(j4,j5,j11), j6, j12), RA.Csq(j7,j8,j13), j14), j15),
                      RA.Csq(RA.Csq(RA.Csq(j1,j4,j16), j7, j17),
                             RA.Csq(RA.Csq(RA.Csq(j2,j5,j18), RA.Csq(j8,j3,j19), j20), j6, j21), j15) )
end

name = length(ARGS) > 0 && haskey(NAMED, lowercase(ARGS[1])) ? lowercase(ARGS[1]) : ""
if  name != ""
    left, right = NAMED[name];      header = "NAMED CASE  $name"
else
    n      = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 4
    pL     = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 3
    pR     = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 15
    leaves = Basic[ Basic(Symbol("j" * string(i))) for i = 1:n ]
    shapes = treeShapes( collect(1:n) )
    left   = buildCsq(shapes[pL], leaves, "a", [0], true)
    right  = buildCsq(shapes[pR], leaves, "b", [0], true)
    header = "n = $n,  tree $pL  ->  tree $pR"
end

println("#"^142)
println("#  RULE LEG TOPOLOGY:   $header")
println("#     left   = ", left)
println("#     right  = ", right)
println("#  CLOSED next to a rule documented with dangling legs is the 20-Dec-2026 defect; see the header for the")
println("#  three things this probe cannot see.")
println("#"^142, "\n")

calibrate()
maxPass = length(ARGS) > 1 && all(isdigit, ARGS[2]) ? parse(Int, ARGS[2]) : 40
probeChain(left, right; maxPass = maxPass)
