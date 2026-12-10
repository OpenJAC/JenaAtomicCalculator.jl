#
# probeZeroArgConstructors.jl -- every PROMISED type that can be built with no arguments must return ITS OWN type.
#
#   Run from the JAC root:   julia --project=. tools/probeZeroArgConstructors.jl
#
# WHY THIS EXISTS.  Item 3 clause (d) asks whether the public surface has, for each promised name, a test that
# would FAIL if it broke.  `tools/auditPublicSurfaceTests.py` answers the weaker question -- which promised names
# the suite EXECUTES -- and named eleven certain gaps plus four names mentioned in a test whose own method never
# runs.  Three of those four turned out to be ZERO-ARGUMENT constructors: the suite builds `GreenExpansion` and
# `MeanFieldMultiplet` through the compiler-generated field-wise constructor, so the hand-written `()` form beside
# it is never called.
#
# AND THAT IS NOT A HYPOTHETICAL RISK, which is why this is worth a probe rather than eleven ad-hoc tests.  On
# 07-Nov-2026 exactly two zero-argument constructors in the tree returned a SIBLING type -- a default constructor
# copy-pasted from a neighbour with the type name left behind.  `Basics.LinearMesh()` RAN and returned a
# `GLegenreMesh`: same field shape, different nodes, different weights, no error.  `GaussianSimplified()` could
# never construct at all.  NEITHER was called anywhere in src/, examples/ or test/, so no number moved and nothing
# failed -- they were found by reading docstrings, not by any check.
#
# THE INVARIANT IS DECIDABLE, so no physics judgement enters: typeof(T()) === T.  It is also the right shape for
# this class -- the quiet failure is a WRONG TYPE that constructs successfully, which no "does it run" test sees.
#
# WHAT THIS WOULD MISS, and it is most of what a constructor can get wrong: a DEFAULT VALUE that is wrong but of
# the right type.  `LinearMesh()` returning a LinearMesh with a wrong node count passes this and is a real defect.
# The invariant covers the identity of the type and nothing else;  it is a floor on the promised surface, not a
# verdict on it.  It also says nothing about a type with no zero-argument form, which is most of them.
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator

promised = sort(string.(names(JenaAtomicCalculator)))
types    = Any[]
for n in promised
    isdefined(JenaAtomicCalculator, Symbol(n))  ||  continue
    v = getfield(JenaAtomicCalculator, Symbol(n))
    v isa Type  &&  push!(types, (n, v))
end

noZeroArg = String[];   ok = String[];   wrongType = Tuple{String,String}[];   raised = Tuple{String,String}[]
for (n, T)  in  types
    if  !hasmethod(T, Tuple{})
        push!(noZeroArg, n);   continue
    end
    try
        x = T()
        if  typeof(x) === T   push!(ok, n)
        else                  push!(wrongType, (n, string(typeof(x))))
        end
    catch e
        push!(raised, (n, first(split(sprint(showerror, e), '\n'))))
    end
end

println("\n  [ZERO-ARG]  promised names ", length(promised), ", of which types ", length(types))
println("      with NO zero-argument form (not in scope here)   ", length(noZeroArg))
println("      built and returned their own type                ", length(ok))
println("      built and returned a DIFFERENT type -- A DEFECT  ", length(wrongType))
println("      raised                                           ", length(raised))

if  !isempty(wrongType)
    println("\n  WRONG TYPE -- a sibling's constructor with the name left behind;  this is the 07-Nov-2026 shape:")
    for (n, got) in wrongType   println("      ", rpad(n, 34), " ()  gave  ", got)   end
end
if  !isempty(raised)
    println("\n  RAISED -- read each: a PARKED module's type is expected to refuse (Rule 13), anything else is not:")
    for (n, msg) in raised   println("      ", rpad(n, 34), " ", first(msg, 96))   end
end
println()
