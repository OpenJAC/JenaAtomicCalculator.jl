#
# probeZeroArgConstructors.jl -- the zero-argument constructors that the suite CANNOT test, and a cross-check on those it does.
#
#   Run from the JAC root:   julia --project=. tools/probeZeroArgConstructors.jl
#
# WHAT IT IS FOR, AND WHAT IT IS NOT -- REWRITTEN 10-Dec-2026, THE DAY THIS FILE LOST ITS ORIGINAL PURPOSE.  The decidable
# invariant `typeof(T()) === T` is a standing suite test, `TestFrames.testMethod_ZeroArgConstructors` under "JAC structs", and
# that test now sweeps THE SAME TWO SCOPES THIS PROBE DOES -- every type in the module tree, exported and internal alike.  So
# the header that stood here, claiming this file reaches "the scope the suite deliberately leaves alone", is no longer true,
# and three narrower uses are what honestly remain:  it prints the per-name BREAKDOWN that a one-line `@test` cannot;  it is an
# INDEPENDENT implementation of the same sweep, so its counts cross-check the test's own 243 exported and 367 internal;  and it
# keeps the one mechanism a suite test may never contain -- `unsafeToCall`, for a type whose `()` form CORRUPTS the session
# rather than raising.
#
# THAT MECHANISM IS EMPTY TODAY AND IS KEPT ANYWAY.  `Cascade.Block()`, whose body called itself and so failed by
# StackOverflowError, was the single stated reason the suite test could not be widened;  it was repaired on 10-Dec-2026
# (priority item 7) and the skip went with the defect.  A StackOverflowError does not stay inside the test that provoked it, so
# if such a constructor ever appears again it must be measured HERE, named, and reported as a KNOWN rather than called.
#
# WHY BOTH SCOPES ARE SWEPT, AND WHY NEITHER ALONE WOULD DO.  On 07-Nov-2026 two zero-argument constructors in the tree were
# wrong, and the two sit on opposite sides of the export boundary.  `Basics.LinearMesh()` RAN and returned a `GLegenreMesh` --
# a default constructor copy-pasted from a neighbour with the type name left behind, same field shape, no error, no warning,
# only a different mesh than the one asked for.  `Pulse.GaussianSimplified()` could never construct at all, and that type is
# NOT exported, so a check scoped to the promised surface cannot see it.
#
# WHETHER THIS FILE SHOULD OUTLIVE ITS OWN PURPOSE IS THE MAINTAINER'S CALL, and it is written down rather than decided
# quietly:  the suite now does the checking, and a probe kept for its breakdown is a convenience rather than a guard.
#
# THE INVARIANT IS DECIDABLE, so no physics judgement enters.  WHAT IT WOULD MISS is most of what a constructor can get wrong:
# a DEFAULT VALUE that is wrong but of the right type.  A `LinearMesh()` with a wrong node count passes every check here and
# is a real defect.  This covers the IDENTITY of the type and nothing else -- a floor, never a verdict.
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator

# Names that are NOT called, and why.  EMPTY SINCE 10-Dec-2026: `Cascade.Block()`, whose body called itself, is repaired, so
# the whole internal scope is now swept by actually calling it.  Keep the mechanism -- a type whose `()` form corrupts the
# session rather than raising cannot be measured any other way -- and write the reason beside any name added back.
const unsafeToCall = Dict{String,String}()
# the one name allowed to refuse, as in the suite test;  a raise is not accepted wholesale
const mayRefuse    = ["DeformedFermiNucleus"]

mods = Module[JAC]
function collectModules(M::Module)
    for  nm in names(M, all=true, imported=false)
        isdefined(M, nm) || continue
        val = getfield(M, nm)
        if  val isa Module  &&  val !== M  &&  !(val in mods)    push!(mods, val);   collectModules(val)    end
    end
end
collectModules(JAC)

# the exported scope: exactly what the suite test covers, re-derived here so a divergence between the two is itself a signal
seen = Set{Any}();   exported = Tuple{String,Any}[]
for  M in mods,  nm in names(M)
    isdefined(M, nm) || continue
    val = getfield(M, nm)
    if  val isa Type  &&  !(val in seen)    push!(seen, val);   push!(exported, (string(nm), val))    end
end

# the internal scope: every type reachable by name in a submodule and exported by none of them -- the probe's own job
internal = Tuple{String,Any}[]
for  M in mods,  nm in names(M, all=true, imported=false)
    occursin('#', string(nm))  &&  continue
    isdefined(M, nm) || continue
    val = getfield(M, nm)
    if  val isa Type  &&  !(val in seen)    push!(seen, val);   push!(internal, (string(M) * "." * string(nm), val))    end
end

function sweep(list)
    noZeroArg = String[];   ok = String[];   wrongType = Tuple{String,String}[]
    raised    = Tuple{String,String}[];   skipped = Tuple{String,String}[]
    for  (n, T)  in  sort(list, by=first)
        if  !hasmethod(T, Tuple{})                  push!(noZeroArg, n);   continue   end
        short = last(split(n, '.'))
        if  haskey(unsafeToCall, short)             push!(skipped, (n, unsafeToCall[short]));   continue   end
        try
            x = Base.invokelatest(T)
            if  typeof(x) === T   push!(ok, n)
            else                  push!(wrongType, (n, string(typeof(x))))
            end
        catch e
            push!(raised, (n, first(split(sprint(showerror, e), '\n'))))
        end
    end

    return( (noZeroArg = noZeroArg, ok = ok, wrongType = wrongType, raised = raised, skipped = skipped) )
end

ex = sweep(exported);   in_ = sweep(internal)

function report(title, r, total)
    println("\n  [", title, "]  types ", total)
    println("      with NO zero-argument form (not in scope)       ", length(r.noZeroArg))
    println("      built and returned their own type               ", length(r.ok))
    println("      built and returned a DIFFERENT type -- A DEFECT ", length(r.wrongType))
    println("      raised                                          ", length(r.raised))
    println("      NOT CALLED, unsafe (see unsafeToCall)            ", length(r.skipped))
    for (n, got) in r.wrongType   println("      WRONG TYPE  ", rpad(n, 44), " ()  gave  ", got)   end
    for (n, msg) in r.raised
        tag = last(split(n, '.')) in mayRefuse ? "REFUSES AS DESIGNED" : "RAISES"
        println("      ", rpad(tag, 20), rpad(n, 44), " ", first(msg, 88))
    end
    for (n, why) in r.skipped     println("      NOT CALLED  ", rpad(n, 44), " ", why)   end
end

report("EXPORTED -- the suite's own scope, cross-checked", ex, length(exported))
report("NOT EXPORTED -- what no suite test may cover", in_, length(internal))

println("\n  READ THE TWO BLOCKS DIFFERENTLY.  A defect in the first is a SUITE FAILURE and needs no probe to find it, so a")
println("  finding there means the probe and the test disagree about their own scope -- repair that before reading anything")
println("  else.  A raise in the second is a finding in its own right, and DO NOT DISMISS IT AS UNREACHABLE: a type that no")
println("  module exports is still reached by its MODULE PATH, which is JAC's own calling convention, so \"not exported\" is")
println("  NOT \"not user-facing\".  Measured 10-Dec-2026: `Plasma.SahaBoltzmannScheme()` raised here while `example-Jc.jl`")
println("  built the same type field-wise at four places and ran.  What IS true of these is that nothing CALLS the zero-")
println("  argument form, so repairing one moves no computed number -- check the callers before concluding anything else.")
println()
