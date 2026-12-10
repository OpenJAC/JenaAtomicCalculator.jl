#
# derivePublicSurface.jl -- item 3 clause (a): the POSITIVE statement of what 1.0.0 would promise, re-derived and never kept by hand.
#
#   Run from the JAC root:   julia --project=. tools/derivePublicSurface.jl
#
# WHAT 1.0.0 MEANS is only this: we promise to keep this API, and after it a removal costs a 2.0.0.  Clause (a)'s first two
# thirds are done -- `TestFrames` is no longer exported and the 20 names that resolved to nothing are deleted.  What remained
# was the statement of what IS promised, and Rule 16's own requirement is that every number in it be re-derivable rather than
# hand-kept: a stale allowlist is the defect that rule exists to remove.  This file is that derivation.
#
# THE PROMISED SURFACE IS THE PACKAGE'S OWN EXPORT LIST, `names(JenaAtomicCalculator)`, AND NOTHING WIDER.  Every `export`
# line in `src/` together is a much larger set, but a module-level export only makes a name reachable as `Module.x`;  it is
# not a promise.  That distinction was got wrong once already -- see `tools/checkApiStability.py`, whose first version
# measured the wide set -- so it is stated here rather than assumed.
#
# WHY REFLECTION AND NOT A TEXT PARSE.  Whether a type is ABSTRACT, and whether a type can be CONSTRUCTED at all, are
# properties of the running code.  `tools/checkApiStability.py` parses `src/` because it must read git history, and it needed
# three calibrations to do it (a one-line marker struct truncating a file, a mis-blamed docstring, a bare-name struct key that
# hid 16 of 20 field changes).  This file answers a question about TODAY's tree, where reflection cannot be fooled that way.
#
# THE ONE CLASS THAT IS PROMISED BY NAME AND NOT BY CONTENT: the abstract types.  Promising the NAME `AbstractPlasmaScheme`
# while NOT promising its list of subtypes is what keeps a new scheme addable without a major bump.  The subtype counts below
# are therefore printed as INFORMATION and are explicitly outside the promise.
#
# WHAT THIS DERIVATION CANNOT SEE, so that a clean run is not read as a verdict:
#   * a name that keeps its signature while its RETURN UNITS or a KEYWORD DEFAULT change -- a breaking change that every
#     mechanical surface check calls stable.  Register H says so of `checkApiStability.py` and it is just as true here.
#   * whether a struct's FIELD LIST is part of the promise.  Positional constructors make it so in practice;  whether 1.0.0
#     says it is the maintainer's decision and is printed below as an OPEN DECISION rather than answered.
#   * the `examples/` usage column is INFORMATION AND NOT THE CRITERION.  Rule 16 records that "used in an example" was tried
#     as an inclusion rule at function level and REJECTED -- users call `perform(...)`, so `AngularMomentum` scores 0 of 32
#     while being central.  A promised name used in no example is not thereby unpromised.
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator

# every module of the package, reached by walking the module tree once
mods = Module[JAC]
function collectModules(M::Module)
    for  nm in names(M, all=true, imported=false)
        isdefined(M, nm) || continue
        val = getfield(M, nm)
        if  val isa Module  &&  val !== M  &&  !(val in mods)    push!(mods, val);   collectModules(val)    end
    end
end
collectModules(JAC)

function classify(v)
    v isa Module  &&  return :module
    if  v isa Type
        T = v isa UnionAll ? Base.unwrap_unionall(v) : v
        if  T isa DataType  &&  isabstracttype(T)    return :abstractType    end
        return  length(methods(v)) > 0 ? :constructableType : :typeWithoutConstructor
    end
    v isa Function  &&  return :function

    return( :constant )
end

promised = Dict{Symbol,Vector{String}}(k => String[] for k in
           [:module, :abstractType, :constructableType, :typeWithoutConstructor, :function, :constant])
promisedValue = Dict{String,Any}()
for  nm in sort(names(JAC))
    string(nm) == "JenaAtomicCalculator"  &&  continue
    isdefined(JAC, nm) || continue
    v = getfield(JAC, nm)
    push!(promised[classify(v)], string(nm));   promisedValue[string(nm)] = v
end

# the abstract types: their names are promised, their subtype lists are NOT.  Only subtypes defined inside JAC are counted.
allTypes = Any[]
for  M in mods,  nm in names(M, all=true, imported=false)
    occursin('#', string(nm))  &&  continue
    isdefined(M, nm) || continue
    v = getfield(M, nm)
    v isa Type  &&  push!(allTypes, v)
end
function subtypeCount(A)
    n = 0
    for  T in allTypes
        T === A  &&  continue
        try   (T <: A)  &&  (n = n + 1)   catch   end
    end

    return( n )
end

# what is reachable but NOT promised: a name exported by a submodule that never reaches the package's own list
wide = Set{String}()
for  M in mods,  nm in names(M)
    M === JAC  &&  continue
    push!(wide, string(nm))
end
packageNames = Set(string.(names(JAC)))
moduleOnly   = sort(collect(setdiff(wide, packageNames)))

# INFORMATION ONLY: which promised names appear in example CODE, comments stripped.  Never the criterion -- see the header.
function readExampleCode()
    io = IOBuffer()
    for  f in sort(readdir(joinpath(@__DIR__, "..", "examples"), join=true))
        endswith(f, ".jl") || continue
        for  line in eachline(f)
            i = findfirst('#', line)
            println(io, isnothing(i) ? line : line[1:prevind(line, i)])
        end
    end

    return( String(take!(io)) )
end
const exampleText = readExampleCode()
usedInExamples(name) = occursin(Regex("\\b" * name * "\\b"), exampleText)

total = sum(length(v) for v in values(promised))
println("\n", "="^140)
println("  THE PROMISED SURFACE OF JAC -- re-derived from `names(JenaAtomicCalculator)`, ", total, " names, ",
        length(mods), " modules walked")
println("="^140)

order = [:module => "modules -- promised as a NAMESPACE: the module exists and keeps its name",
         :constructableType => "types that can be CONSTRUCTED -- promised with their constructors",
         :abstractType => "abstract types -- promised BY NAME ONLY;  the subtype list is NOT promised, so a new scheme stays addable",
         :typeWithoutConstructor => "types with NO constructor -- promised as a name used in dispatch",
         :function => "functions -- promised as callable names",
         :constant => "constants"]
for  (k, title) in order
    names_ = promised[k];   used = count(usedInExamples, names_)
    println("\n  ", uppercase(string(k)), "  ", length(names_), "   (", used, " appear in example code)")
    println("      ", title)
    if  k == :abstractType
        for  n in names_
            println("        ", rpad(n, 42), rpad(string(subtypeCount(promisedValue[n]), " subtypes today"), 22), "NOT promised")
        end
    end
end

println("\n", "="^140)
println("  AND WHAT IS EXPLICITLY NOT PROMISED")
println("="^140)
println("\n  ", length(moduleOnly), " names are exported by a SUBMODULE and never reach the package's own list.")
println("      They are reachable as `Module.name` and are NOT part of the promise;  a 1.0.x release may change any of them.")
println("      The first ten, as a sample:  ", join(first(moduleOnly, 10), ", "))
println("\n  the SUBTYPE LIST of every abstract type above -- that is the whole point of promising those by name alone")
println("  every name that no module exports -- internals, including ", length(allTypes), " types reachable only by their module path")
println("\n  OPEN DECISION, NOT DERIVABLE HERE: whether a struct's FIELD LIST is part of the promise.  Positional constructors")
println("      make it so in practice, and `tools/checkApiStability.py` measured 20 structs gaining or losing a field between")
println("      26-Oct and 08-Dec-2026.  If the field list is promised, that churn must stop before 1.0.0;  if only the keyword")
println("      copy-constructors are promised, it need not.  The maintainer's call, and the one question this file cannot answer.")
println()

# THE STATEMENT ITSELF, derived and not written, so that adopting it cannot introduce a hand-kept number.  It is printed
# only: `docs/` is not written here, since where this lands is a release decision and that folder carries its own deferral.
if  "--statement" in ARGS
    println("="^140)
    println("  PASTE-READY STATEMENT -- the numbers above in prose, between markers so a later pass can rewrite it mechanically.")
    println("="^140, "\n")
    print("""
<!-- BEGIN derived public surface -- regenerate with `julia --project=. tools/derivePublicSurface.jl --statement` -->
## What this version promises

From 1.0.0 the names exported by `JenaAtomicCalculator` itself are a promise: they keep their meaning until the next
major version.  Today that surface is **$(total) names**, and it is the whole of the promise:

* **$(length(promised[:module])) modules**, promised as namespaces: each keeps its name, so a `Module.function` call keeps resolving.
* **$(length(promised[:constructableType])) types that can be constructed**, promised together with their constructors.
* **$(length(promised[:abstractType])) abstract types**, promised BY NAME ONLY.  Their subtype lists are deliberately NOT promised,
  which is what lets a new scheme, model or settings type be added without a major version.
* **$(length(promised[:function])) functions** and **$(length(promised[:constant])) constants**, promised as callable or readable names.

Everything else is not promised and may change in any release:

* the **$(length(moduleOnly)) names that a submodule exports but the package does not** -- reachable as `Module.name`, useful,
  and no part of the promise;
* the subtype list of every abstract type above;
* every name that no module exports.

The promise is about NAMES and their meaning.  It is not a promise that a result will not improve: a bug fix that changes
a computed number is not a breaking change, and the `Last successful` dates in `examples/` are where such a change is
recorded.
<!-- END derived public surface -->
""")
end
