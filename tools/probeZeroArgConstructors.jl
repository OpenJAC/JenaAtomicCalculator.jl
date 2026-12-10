#
# probeZeroArgConstructors.jl -- the zero-argument constructors that the suite CANNOT test, and a cross-check on those it does.
#
#   Run from the JAC root:   julia --project=. tools/probeZeroArgConstructors.jl
#
# WHAT IT IS FOR, AND WHAT IT IS NOT.  The decidable invariant `typeof(T()) === T` is already a standing suite test,
# `TestFrames.testMethod_ZeroArgConstructors` under "JAC structs", over every type exported by JAC or by one of its submodules.
# This probe does NOT duplicate that: it exists for the scope the suite deliberately leaves alone -- the types that are not
# exported anywhere -- and it prints the breakdown that a one-line `@test` cannot.
#
# WHY THAT SCOPE IS LEFT TO A PROBE.  On 07-Nov-2026 two zero-argument constructors in the tree were wrong, and the two sit on
# opposite sides of the export boundary.  `Basics.LinearMesh()` RAN and returned a `GLegenreMesh` -- a default constructor
# copy-pasted from a neighbour with the type name left behind, same field shape, no error, no warning, only a different mesh
# than the one asked for.  `Pulse.GaussianSimplified()` could never construct at all, and that type is NOT exported.  A check
# scoped to the exported surface cannot see the second;  a suite test scoped to every internal name cannot be written, because
# one such constructor fails by StackOverflowError, which does not stay inside the test that provoked it.
#
# SO THE UNSAFE ONE IS NAMED AND NOT CALLED, which is the one judgement in this file.  `Cascade.Block()` recurses without
# bound;  it is listed in `unsafeToCall` below, with its reason, and reported as a KNOWN rather than re-measured on each run.
# Everything else is actually called.
#
# THE INVARIANT IS DECIDABLE, so no physics judgement enters.  WHAT IT WOULD MISS is most of what a constructor can get wrong:
# a DEFAULT VALUE that is wrong but of the right type.  A `LinearMesh()` with a wrong node count passes every check here and
# is a real defect.  This covers the IDENTITY of the type and nothing else -- a floor, never a verdict.
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator

# the one name that is not called, and why
const unsafeToCall = Dict("Block" => "Cascade.Block() recurses without bound (StackOverflowError); a raise here does not stay local")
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
println("  else.  A raise in the second is a finding in its own right: not one of those types is exported or called, so no")
println("  number moves and nothing fails, which is exactly why nothing has reported them.")
println()
