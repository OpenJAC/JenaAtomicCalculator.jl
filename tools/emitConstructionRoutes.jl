#
# emitConstructionRoutes.jl -- what `1.0.0`'s gate actually promises, emitted for one state of the code.
#
#   Run from the JAC root:   julia --project=. tools/emitConstructionRoutes.jl
#
# WHY THIS EXISTS, AND WHY IT IS A SEPARATE FILE FROM THE CHECKER.  Item 3's 1.0.0 gate was re-worded on
# 11-Dec-2026 (option C): the promise is about CONSTRUCTION ROUTES and PROPERTY ACCESS rather than field lists,
# because in Julia a field list is not callable and what a user's code touches is the constructors and the
# property names.  Deciding whether that promise held over a window is a DIFF between two states, and
# `tools/checkApiStability.py` -- which reads git text and never loads the package -- cannot see a constructor.
# So this script emits the facts for ONE state and the checker diffs two runs of it, each in its own worktree.
#
# IT IS DELIBERATELY DUMB.  It decides nothing, compares nothing and has no notion of a window;  it prints rows.
# That is what lets the checker run it at a commit where this file did not yet exist -- the script is taken from
# the CURRENT tree and pointed at the worktree's project, so the emitter never has to be back-dated.
#
# THE THREE BUCKETS ARE DERIVED FROM TWO REFLECTED PROPERTIES, never from a list, which is the whole reason
# option C beats a hand-maintained two-tier promise (the staleness trap of Rule 16):
#
#   absorbing   some accepted positional arity differs from the field count, so a route survives a field
#               ADDITION and the field list is free.  54 of 180 on 11-Dec-2026.
#   marker      zero fields;  the emptiness IS the semantics (`NoProcess`, `Auger`, `PointNucleus`).  81.
#   valuetype   field-wise only AND it has fields, so the FIELD LIST IS the API -- `W3j(6)`, `SolidAngle(2)`,
#               `Triangle(3)`, the field vectors, the parameterised selection markers.  45.
#
# A type moves bucket the day it gains a convenience constructor, with nothing to edit anywhere.
#
# WHAT THESE ROWS CANNOT EXPRESS, so that a clean diff of them is not over-read: a field keeping its name and
# position while its MEANING or UNITS change;  a DEFAULT VALUE that changes, so `Settings()` returns something
# else;  a field whose TYPE widens or narrows (`Int64` -> `Union{Nothing,Int64}` moves neither arity nor name);
# and a method keeping its signature while its return changes.  All of those are the gate's clause (4), which is
# a judgement and belongs to the maintainer.
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator

"""
`arities(T)` ... the set of POSITIONAL argument counts the constructors of `T` accept, counting methods that
    also carry optional keywords -- which is where JAC's compatibility constructors live.  An earlier pass
    excluded them and so reported `AtomicState.Representation` as having lost the 5-argument route its 55
    example call sites use;  a sorted Array{Int64,1} is returned.
"""
function arities(T)
    return( sort(unique([length(Base.unwrap_unionall(m.sig).parameters) - 1  for m in methods(T)])) )
end


"""
`promisedRows()` ... one tab-separated row per promised constructable type -- the name, its field count, its
    bucket, its accepted positional arities and its field NAMES -- for `tools/checkApiStability.py --routes` to
    diff against the same rows taken at another commit.  The promised surface is `names(JenaAtomicCalculator)`
    and nothing wider: a module-level `export` only makes a name reachable as `Module.x` and is not a promise.
    A rowList::Array{String,1} is returned.
"""
function promisedRows()
    rows = String[]
    for  nm in sort(string.(names(JAC)))
        sym = Symbol(nm)
        isdefined(JAC, sym) || continue
        T = getfield(JAC, sym)
        (T isa Type  &&  length(methods(T)) > 0)  ||  continue
        nFields = try   fieldcount(T)                          catch;   -1   end
        names_  = try   join(string.(fieldnames(T)), ",")      catch;   ""   end
        aa      = arities(T)
        bucket  = nFields < 0                      ? "unmeasurable" :
                  any(a -> a != nFields, aa)       ? "absorbing"    :
                  nFields == 0                     ? "marker"       :  "valuetype"
        push!(rows, join(["ROUTE", nm, string(nFields), bucket, join(aa, ","), names_], "\t"))
    end

    return( rows )
end

for  row in promisedRows()    println(row)    end
println("ROUTEEND")
