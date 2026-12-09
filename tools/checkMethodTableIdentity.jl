#  THE METHOD TABLE AND THE DOCSTRING BINDINGS, AS TEXT -- the check a pure text pass cannot do for itself.
#
#  WHY IT EXISTS.  `tools/reorderBannerSections.py` moves whole function blocks to satisfy Rule 15.2, and proves
#  that its output is a PERMUTATION of the file's lines.  That invariant is free and it is not sufficient: a block
#  cut at the wrong boundary -- a docstring left behind, a function split at a stray `end` -- is a permutation
#  too.  What such a mistake WOULD change is the method table: a method lost, duplicated, or bound to a different
#  name, and a docstring no longer attached to its function.
#
#  SO THE PASS IS VERIFIED BY RUNNING THIS BEFORE AND AFTER AND DIFFING THE TWO FILES.  It prints one line per
#  method -- module, name and the method's own signature -- with the source FILE AND LINE deliberately omitted,
#  since those are exactly what a reordering is allowed to change.  The docstring count per module follows.
#
#  WHAT IT WOULD MISS, stated because a quiet check has been read as good news in this project before: it sees
#  only what `names(M, all=true)` reaches and what `methods()` reports, so a change inside a function BODY is
#  invisible to it, as is a change to a constant, a type definition or module-level code.  It verifies that the
#  same methods exist, not that they compute the same thing -- which is what the test suite is for.
#
#  USAGE   julia --project=. tools/checkMethodTableIdentity.jl <output file>

using JenaAtomicCalculator

const JAC = JenaAtomicCalculator

function collectModules(M::Module, mods::Vector{Module})
    for  nm in names(M, all=true, imported=false)
        isdefined(M, nm) || continue
        val = getfield(M, nm)
        if  val isa Module  &&  val !== M  &&  !(val in mods)
            push!(mods, val);   collectModules(val, mods)
        end
    end

    return( mods )
end

mods = collectModules(JAC, Module[JAC])
out  = String[]
for  M in mods,  nm in names(M, all=true)
    isdefined(M, nm) || continue
    val = getfield(M, nm)
    (val isa Function || val isa Type) || continue
    for  m in methods(val)
        push!(out, string(M) * "." * string(nm) * "   " * string(m.sig))
    end
end
sort!(out);   unique!(out)

docs = String[]
for  M in mods
    n = 0
    try
        n = length(Base.Docs.meta(M))
    catch
    end
    n > 0  &&  push!(docs, string(M) * "   docstrings " * string(n))
end
sort!(docs)

open(ARGS[1], "w") do f
    println(f, "modules ", length(mods), "   methods ", length(out))
    for  l in out    println(f, l)    end
    println(f, "----")
    for  l in docs   println(f, l)    end
end
println("   ", length(mods), " modules, ", length(out), " distinct methods, ",
        sum(parse(Int, split(d)[end]) for d in docs), " docstring bindings  -> ", ARGS[1])
