#
# checkSpecialValues.jl
#
# Checks the SPECIAL VALUES of the Wigner n-j symbols -- RacahAlgebra.evaluate(rex, special=true) -- against a direct
# numerical evaluation of the symbol they claim to replace, for a range of concrete quantum numbers.
#
# WHY THIS EXISTS, and it is a narrow reason.  JAC already carries three tests of this machinery,
# TestFrames.testEvaluation_Wigner_3j/6j/9j_specialValues, and they are NOT value checks.  Each builds a symbol,
# takes two of its symmetric forms, evaluates both with special=true and fails if the two results differ.  Measured
# 14-Dec-2026, an injected phase defect -- (-1)^(j-m) -> (-1)^(j-2m) in module-RacahAlgebra-inc-special.jl -- left
# the 3-j test at [OK], both forms returning the identically wrong expression.  The cause is at
# module-RacahAlgebra.jl:833: evaluate(rex; special=true) RE-SYMMETRIZES its own argument before matching a rule, so
# both forms reach the same rule with the same canonical arguments and the comparison is near-tautological for
# values.  What those tests DO assert is determinism of the rule match, which is worth having and is not this.
#
# So this script compares against something else entirely: the symbol's own numerical value.  Both sides of the
# comparison are substituted and evaluated through the SAME code path -- symbolicValue below, lifted from
# tools/verifyRecouplingCoefficient.jl -- so a difference can only come from the special-value expression itself.
#
# WHAT IT WOULD MISS, stated because a quiet detector is read as good news:
#
#   - THE WIGNER KERNELS THEMSELVES.  The reference reaches AngularMomentum.Wigner_3j/6j/9j through
#     RacahAlgebra.evaluateNumerical.  A defect in a kernel would be reported here as the special value agreeing
#     with a wrong number.  The object under test is the symbolic rule, not the kernel.
#   - A SYMBOL WHOSE SPECIAL VALUE IS NEVER FOUND.  If no rule matches, evaluate returns the symbol unchanged and
#     this script then compares the symbol with itself, which agrees trivially.  Such a row is reported as
#     NO RULE rather than as AGREE, and the two must not be added together.
#   - A ROW WHERE BOTH SIDES VANISH.  Two zeros agree quietly, and most random assignments of a Wigner symbol are
#     zero.  Only rows with a non-vanishing reference are INFORMATIVE, they are counted separately, and a case
#     that reaches fewer than three of them is reported as UNDER-SAMPLED rather than as passing.
#   - AN ASSIGNMENT THE DRAW DID NOT REACH.  The assignments are SAMPLED, not enumerated, because the full product
#     is 9^k for k free symbols; so this is a sample of the symbol's domain and not a proof over it.  The seed is
#     fixed, so a surprising row reproduces exactly.
#   - HALF-INTEGER ARGUMENTS, unless the grid offers them.  A phase that differs by (-1)^(2x) is invisible at
#     integer arguments and is exactly the defect class a special-value rule is prone to, since such a factor is
#     silently dropped when a rule is derived by hand.  The grid below therefore runs in steps of 1/2.
#
# USAGE, from the JAC root:
#     julia --project=. tools/checkSpecialValues.jl [first] [last] [drawsPerSymbol]
#
# With no arguments it checks every symbol of RacahAlgebra.selectW3j, selectW6j and selectW9j.  These are the
# symbols that examples/example-Ga.jl branches 8, 9 and 10 exercise one at a time.
#

using JenaAtomicCalculator, Printf, Random
const JAC = JenaAtomicCalculator
using SymEngine

const RA = JenaAtomicCalculator.RacahAlgebra
const AM = JenaAtomicCalculator.AngularMomentum


"""
`symbolicValue(rex::RA.RacahExpression, assigned::Dict)`  ... evaluates a RacahExpression numerically at one concrete
    assignment of its symbols, returning a Float64, or `nothing` when a free symbol survives the substitution.  Any
    residual summation is summed over 0, 1/2, ... 12.  Lifted from tools/verifyRecouplingCoefficient.jl so that the
    reference and the special value under test travel the identical substitution path.
"""
function symbolicValue(rex::RA.RacahExpression, assigned::Dict)
    exact(v) = Basic(round(Int, 2*v)) / Basic(2)

    function valueAt(assignment::Dict)
        phase = rex.phase;    weight = rex.weight
        deltas = rex.deltas;  triangles = rex.triangles
        w3js = rex.w3js;      w6js = rex.w6js;    w9js = rex.w9js
        for (label, v) in assignment
            phase     = SymEngine.subs(phase,  label, exact(v));    weight    = SymEngine.subs(weight, label, exact(v))
            deltas    = RA.subs(deltas,    label, exact(v));        triangles = RA.subs(triangles, label, exact(v))
            w3js      = RA.subs(w3js,      label, exact(v))
            w6js      = RA.subs(w6js,      label, exact(v));        w9js      = RA.subs(w9js,      label, exact(v))
        end
        # free_symbols RAISES on a pure number, which a fully substituted phase or weight usually is, so the test is
        # "are there any free symbols left" asked in the one way that does not throw on the success case.
        hasFree(x) = try    length(SymEngine.free_symbols(x)) > 0    catch ex    false    end
        hasFree(phase)   &&  return( nothing )
        hasFree(weight)  &&  return( nothing )

        # A Kronecker delta against the SYMBOL `even` is a parity condition, not a numerical equality:  the
        # (j1 j2 j3; 0 0 0) rule emits delta(j1+j2+j3, even) because that symbol vanishes for an odd sum.  Reading
        # it numerically raises, which is how it was first mistaken for a defect of the rule.
        for  dt in deltas
            if      string(dt.k) == "even"    isEven = abs(Float64(dt.i) / 2 - round(Float64(dt.i) / 2)) < 1.0e-9
                                              isEven  ||  return( 0.0 )
            elseif  string(dt.k) == "odd"     isOdd  = abs(Float64(dt.i) / 2 - round(Float64(dt.i) / 2)) > 1.0e-9
                                              isOdd   ||  return( 0.0 )
            elseif  abs(Float64(dt.i) - Float64(dt.k)) > 1.0e-9    return( 0.0 )
            end
        end
        for  tg in triangles   ja = Float64(tg.ja);  jb = Float64(tg.jb);  jc = Float64(tg.jc)
            if  jc < abs(ja-jb) - 1.0e-9  ||  jc > ja+jb + 1.0e-9  ||  abs(round(ja+jb+jc) - (ja+jb+jc)) > 1.0e-9
                return( 0.0 )
            end
        end

        px = Float64(phase)
        abs(round(px) - px) < 1.0e-9  ||  return( nothing )
        wa = Float64((-1)^round(Int, px)) * Float64(weight)
        for  w3j in w3js   wa = wa * RA.evaluateNumerical(w3j)   end
        for  w6j in w6js   wa = wa * RA.evaluateNumerical(w6j)   end
        for  w9j in w9js   wa = wa * RA.evaluateNumerical(w9j)   end

        return( wa )
    end

    openIndices = collect(rex.summations)
    if  length(openIndices) == 0    return( valueAt(Dict(assigned)) )    end

    total = 0.0
    for  vs in Iterators.product([collect(0.0:0.5:12.0) for _ in openIndices]...)
        wa = valueAt( merge(Dict(assigned), Dict(zip(openIndices, vs))) )
        isnothing(wa)  ||  (total = total + wa)
    end

    return( total )
end


"""
`bareExpression(wnj)`  ... wraps one Wigner symbol in a RacahExpression carrying nothing else, so that the symbol
    itself can be substituted and evaluated by symbolicValue on the same path as the expression under test.
"""
function bareExpression(wnj::RA.W3j)
    return( RA.RacahExpression( Basic[], RA.Integral[], Basic(0), Basic(1), RA.Kronecker[], RA.Triangle[],
                                [wnj], RA.W6j[], RA.W9j[], RA.Ylm[], RA.Djpq[] ) )
end

function bareExpression(wnj::RA.W6j)
    return( RA.RacahExpression( Basic[], RA.Integral[], Basic(0), Basic(1), RA.Kronecker[], RA.Triangle[],
                                RA.W3j[], [wnj], RA.W9j[], RA.Ylm[], RA.Djpq[] ) )
end

function bareExpression(wnj::RA.W9j)
    return( RA.RacahExpression( Basic[], RA.Integral[], Basic(0), Basic(1), RA.Kronecker[], RA.Triangle[],
                                RA.W3j[], RA.W6j[], [wnj], RA.Ylm[], RA.Djpq[] ) )
end


"""
`freeLabels(wnj)`  ... the free symbols occurring in the arguments of one Wigner symbol, in a fixed order, so that
    an assignment grid can be built over them.
"""
function freeLabels(wnj)
    args = Basic[]
    for  fname in fieldnames(typeof(wnj))    push!(args, getfield(wnj, fname))    end
    labels = Basic[]
    for  arg in args
        # free_symbols RAISES on an argument that is a pure number -- W3j(j1, j2, j3; 0, 0, 0) has three of them --
        # so a numerical argument is skipped rather than asked for its symbols.
        local syms
        try    syms = SymEngine.free_symbols(arg)
        catch  ex    continue    end
        for  sy in syms
            any(isequal(sy), labels)  ||  push!(labels, sy)
        end
    end

    return( labels )
end


"""
`substituted(wnj, assignment::Dict)`  ... substitutes one concrete assignment into every argument of a Wigner symbol,
    returning the symbol with numerical arguments.
"""
function substituted(wnj, assignment::Dict)
    exact(v) = Basic(round(Int, 2*v)) / Basic(2)
    # RacahAlgebra.subs has a three-argument method on a VECTOR of symbols and none on a bare one, so the symbol
    # travels as a one-element vector.  (A one-symbol subs(wnj, subList) exists for W3j and W6j but not for W9j.)
    wa = [wnj]
    for (label, v) in assignment    wa = RA.subs(wa, label, exact(v))    end

    return( wa[1] )
end


"""
`isAdmissible(wnj::RA.W3j)`  ... whether every argument of a substituted symbol lies in the domain of a Wigner
    symbol:  non-negative momenta, projections within their momentum, and projections summing to zero.  An
    inadmissible argument is not a defect of the special value, it is a draw outside the domain, and it must be
    discarded rather than compared -- `AngularMomentum.Wigner_6j` answers a negative momentum with a
    `MethodError(Core.convert, (AbstractString, -0.5))`, which is not a statement about the special value.
"""
function isAdmissible(wnj::RA.W3j)
    ja = Float64(wnj.ja);   jb = Float64(wnj.jb);   jc = Float64(wnj.jc)
    ma = Float64(wnj.ma);   mb = Float64(wnj.mb);   mc = Float64(wnj.mc)
    (ja >= 0 && jb >= 0 && jc >= 0)                              ||  return( false )
    (abs(ma) <= ja && abs(mb) <= jb && abs(mc) <= jc)            ||  return( false )
    abs(ma + mb + mc) < 1.0e-9                                   ||  return( false )

    return( true )
end


"""
`isAdmissible(wnj::RA.W6j)`  ... whether every momentum of a substituted 6-j symbol is non-negative.
"""
function isAdmissible(wnj::RA.W6j)
    for  fname in fieldnames(typeof(wnj))    Float64(getfield(wnj, fname)) >= 0  ||  return( false )    end

    return( true )
end


"""
`isAdmissible(wnj::RA.W9j)`  ... whether every momentum of a substituted 9-j symbol is non-negative.
"""
function isAdmissible(wnj::RA.W9j)
    for  fname in fieldnames(typeof(wnj))    Float64(getfield(wnj, fname)) >= 0  ||  return( false )    end

    return( true )
end


"""
`checkOne(name, wnj, grid, nDraw, seed)`  ... compares the special value of one Wigner symbol against its own
    numerical value over `nDraw` assignments drawn from `grid` to its free symbols, or over the whole product where
    that is smaller.  A tuple (nInformative, nDiffer, worst, verdict) is returned, where `verdict` is one of "AGREE",
    "DIFFER", "NO RULE" or "UNDER-SAMPLED" and `worst` the largest deviation seen.
"""
function checkOne(name, wnj, grid, nDraw, seed)
    rex    = RA.evaluate( bareExpression(wnj), special=true )
    noRule = (length(rex.w3js) + length(rex.w6js) + length(rex.w9js) == 1)  &&  (rex.phase == Basic(0))  &&
             (rex.weight == Basic(1))
    labels = freeLabels(wnj)

    # The full product over the grid is 9^k assignments for k free symbols and reaches 59049 at k = 5, so the
    # assignments are DRAWN rather than enumerated, from a fixed seed so that a surprising row reproduces.  A draw
    # is cheap when it is discarded: the reference is one substitution and one kernel call, and the special-value
    # expression is only evaluated for a draw that survives both the domain test and the non-vanishing test.
    rng = MersenneTwister(seed)
    assignments = Dict{Basic,Float64}[]
    if  length(grid)^length(labels) <= nDraw
        for  vs in Iterators.product([grid for _ in labels]...)    push!(assignments, Dict(zip(labels, vs)))    end
    else
        # THE DRAW IS BIASED SO THAT TWO LABELS MAY COINCIDE, and that is not a cosmetic choice.  A symbol such as
        # W6j{j1, j2, j3; l1, l2, 0} vanishes unless l2 = j1 and l1 = j2, and W9j{a, b, c; d, ee, f; g, h, 0} unless
        # c = f and g = h.  With independent draws from a 9-point grid those coincidences arrive at 1/81, so a run
        # of 300 reaches one informative row and the case is reported UNDER-SAMPLED -- which is what happened on the
        # first run of this script.  Each label therefore copies an earlier label's value with probability 1/2.
        for  _ = 1:nDraw
            assignment = Dict{Basic,Float64}()
            for  l in labels
                if  !isempty(assignment)  &&  rand(rng) < 0.5    assignment[l] = rand(rng, collect(values(assignment)))
                else                                             assignment[l] = rand(rng, grid)
                end
            end
            push!(assignments, assignment)
        end
    end

    nInformative = 0;    nDiffer = 0;    worst = 0.0
    for  assignment in assignments
        wsub = substituted(wnj, assignment)
        isAdmissible(wsub)  ||  continue
        local reference
        try    reference = RA.evaluateNumerical(wsub)
        catch  ex    continue    end
        abs(reference) < 1.0e-12    &&  continue
        nInformative = nInformative + 1
        value = symbolicValue(rex, assignment)
        if  isnothing(value)    nDiffer = nDiffer + 1;   worst = Inf
        else
            dev = abs(value - reference)
            dev > worst  &&  (worst = dev)
            dev > 1.0e-9 * max(1.0, abs(reference))  &&  (nDiffer = nDiffer + 1)
        end
    end

    verdict = noRule           ? "NO RULE"       :
              nDiffer > 0      ? "DIFFER"        :
              nInformative < 3 ? "UNDER-SAMPLED" : "AGREE"
    @printf("  %-14s  %-54s  %5d informative  %4d differ  worst %10.3e   %s\n",
            name, first(string(wnj), 54), nInformative, nDiffer, worst, verdict)

    return( (nInformative, nDiffer, worst, verdict) )
end


#####  The run  #####

first_ = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 1
last_  = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 99

grid  = collect(0.0:0.5:4.0)
nDraw = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 120
seed  = 20261221

println("="^140)
println("  SPECIAL VALUES OF THE WIGNER n-j SYMBOLS, against their own numerical value.  Grid 0 : 1/2 : 4 over every")
println("  free symbol.  A row needs a NON-VANISHING reference to be informative, and three of them to be judged.")
println("="^140)

tally = Dict("AGREE" => 0, "DIFFER" => 0, "NO RULE" => 0, "UNDER-SAMPLED" => 0)

for  (tag, selector, nMax) in [("selectW3j", RA.selectW3j, 16), ("selectW6j", RA.selectW6j, 22),
                               ("selectW9j", RA.selectW9j, 2)]
    println("\n--- $tag ---")
    for  n = max(1,first_):min(nMax, last_)
        wnj = nothing
        try    wnj = selector(n)
        catch  ex     @printf("  %-14s  raised %s\n", "$tag($n)", first(string(ex), 60));   continue    end
        isnothing(wnj)  &&  continue
        local res
        try    res = checkOne("$tag($n)", wnj, grid, nDraw, seed)
        catch  ex     @printf("  %-14s  raised %s\n", "$tag($n)", first(string(ex), 80));   continue    end
        tally[res[4]] = tally[res[4]] + 1
    end
end

println("\n" * "="^140)
println("  TALLY: $tally")
println("  AGREE means the special value reproduces the symbol.  NO RULE means no special value was found, and that")
println("  row proves nothing -- the symbol was compared with itself.  UNDER-SAMPLED means fewer than three")
println("  non-vanishing references were reached, so the comparison carries no weight either.")
println("="^140)
