#
# checkAngularMemoEquivalence.jl
#
# THE ASSERTION HARNESS for priority item 4 (Route A of the CSF-generator idea), written 10-Dec-2026 and run
# BEFORE any line of `src/module-Hamiltonian.jl` was touched, because that is what the item demands: the memo's
# values are identical BY CONSTRUCTION, and a construction argument is worth exactly as much as the number of
# pairs on which it has been checked.  This script turns "identical by construction" into "identical, checked
# half a million times".
#
# WHAT IS BEING CLAIMED.  `SpinAngular`'s angular path contains ZERO reads of a subshell's principal quantum
# number (established 15-Nov-2026 by reading all 148 kB of it), so two CSF pairs whose occupations, seniorities,
# couplings and KAPPA sequence agree produce coefficient VALUES that are identical and differ only in the
# `Subshell` LABELS the coefficients carry.  A memo can therefore store one pair's coefficients with the labels
# replaced by UNION-RELATIVE SLOT INDICES, and rebuild them for any later pair of the same class by substituting
# that pair's own subshells.
#
# WHAT THIS HARNESS CHECKS, and the first three are each a way the claim could be false:
#
#   1. VALUES.  Every `T` and `V` is compared both BITWISE and by ULP DISTANCE, and the maxima are reported.
#      Bitwise identity is what a byte-identical printed baseline would need;  the ULP figure is what decides
#      whether a non-identical value is machine precision (acceptable under the maintainer's ruling of
#      15-Sep-2026) or a genuinely different number (which would refute the memo).  The two questions are
#      SEPARATE and a single pass/fail count conflates them -- measured 10-Dec-2026: a first version of this
#      harness reported `7002 FAILURES` where every one of them was 1-2 ulp.
#   2. LABELS.  Every rebuilt `a`, `b`, `c`, `d` must equal the directly computed one.  This is the half the
#      class id does NOT cover -- the id is deliberately position-free, and the masks plus the slot table are
#      what put the labels back.
#   3. ORDER AND LENGTH.  The coefficient lists must agree element by element, not merely as multisets:  a
#      matrix element is a FLOATING-POINT SUM over them, and re-ordering a sum changes its last digits.
#   4. TOTALITY OF THE MAPPING.  Every label a coefficient carries must lie inside the pair's union of occupied
#      subshells.  If one ever did not, the memo would index outside its slot table -- so this is asserted
#      rather than assumed, and it is reported separately from a value mismatch.
#
# WHAT THIS HARNESS WOULD NOT SEE, stated because a detector owes that sentence:  it compares the memo against
# `SpinAngular.computeCoefficients` and therefore cannot see an error INSIDE that function, nor anything about
# the radial half, nor a thread-safety defect -- the run below is single-threaded by construction.  Item 4's
# memo is per-chunk, exactly as the radial caches in `setupMatrix` already are, so the concurrency question is
# the one this harness leaves to the suite.
#
# It needs NO orbitals and NO SCF:  the angular coefficients do not depend on a radial function, which is why a
# full sweep over every pair of a 1724-CSF block is minutes rather than hours.
#
using JenaAtomicCalculator, Printf
const JAC = JenaAtomicCalculator


"""
`buildBlock(refConfigs::Array{Configuration,1}, fromShells::Array{Shell,1}, toShells::Array{Shell,1})`
    ... generates the single- and double-excited configuration set, makes it relativistic, builds the CSFs and returns
        `(block::Array{CsfR,1}, subshells::Array{Subshell,1}, occupations::Array{Array{Int64,1},1}, sym)` for the LARGEST
        (J, parity) block, since `Hamiltonian.setupMatrix` builds one block at a time and the quadratic cost is per block.
        Kept deliberately identical to `tools/probeAngularSkeletonReuse.jl`'s own version, so that the reuse measured
        there and the equivalence checked here are statements about the SAME blocks.
"""
function buildBlock(refConfigs::Array{Configuration,1}, fromShells::Array{Shell,1}, toShells::Array{Shell,1})
    confs    = Basics.generateConfigurations(refConfigs, fromShells, toShells, 2)
    relConfs = ConfigurationR[]
    for  conf in confs
        append!(relConfs, Basics.generateConfigurations(Basics.RelativisticConfigurations(), conf))
    end
    subshells = Basics.generateSubshellList(relConfs);    ns = length(subshells)
    csfs      = CsfR[]
    for  relConf in relConfs    append!(csfs, Basics.generateCsfRs(relConf, subshells))    end

    blocks = Dict{Tuple{Int64,String},Array{CsfR,1}}()
    for  csf in csfs
        key = (Basics.twice(csf.J), string(csf.parity))
        haskey(blocks, key) ? push!(blocks[key], csf) : (blocks[key] = CsfR[csf])
    end
    sym   = argmax(k -> length(blocks[k]), collect(keys(blocks)))
    block = blocks[sym]
    occs  = [ Int64[ i <= length(c.occupation) ? c.occupation[i] : 0  for i = 1:ns ]  for c in block ]

    return( (block, subshells, occs, sym) )
end


"""
`classIds(block::Array{CsfR,1}, subshells::Array{Subshell,1}, occs::Array{Array{Int64,1},1})`
    ... assigns each CSF one integer class id from its POSITION-FREE angular content: for every occupied subshell, in
        order, its kappa, occupation, seniority, subshellJ and subshellX, plus the CSF's own J and parity.  Two CSFs of
        one n-family share an id, and the cost is O(N) rather than O(N^2), which is what makes the memo cheap enough to
        be worth having.  Returns `(ids::Array{Int32,1}, nClasses::Int64)`.
"""
function classIds(block::Array{CsfR,1}, subshells::Array{Subshell,1}, occs::Array{Array{Int64,1},1})
    ns = length(subshells);    n = length(block)
    classOf = Dict{Tuple,Int32}();    ids = zeros(Int32, n)
    for  i = 1:n
        csf = block[i];    parts = Any[ Basics.twice(csf.J), string(csf.parity) ]
        for  p = 1:ns
            occs[i][p] == 0  &&  continue
            push!(parts, subshells[p].kappa, occs[i][p], csf.seniorityNr[p],
                         Basics.twice(csf.subshellJ[p]), Basics.twice(csf.subshellX[p]))
        end
        ids[i] = get!(classOf, Tuple(parts), Int32(length(classOf)+1))
    end

    return( (ids, length(classOf)) )
end


"""
`unionSlots(occR::Array{Int64,1}, occS::Array{Int64,1})`
    ... enumerates the subshell POSITIONS occupied by either member of the pair, in order, and returns
        `(slots::Array{Int64,1}, maskL::UInt32, maskR::UInt32)`.  The two masks say which of those slots the left and
        the right CSF occupies, and together with the two class ids they make the memo key:  the class ids fix what each
        occupied subshell CONTAINS and the masks fix WHERE, so that the kappa sequence of the union is determined while
        the principal quantum numbers are not.  This is the union-relative form;  keying on ABSOLUTE positions instead
        understates the reuse as 1.2x rather than 2.77x, because it treats a 2s->3p pair as unlike a 2s->4p one.
"""
function unionSlots(occR::Array{Int64,1}, occS::Array{Int64,1})
    slots = Int64[];    maskL = UInt32(0);    maskR = UInt32(0);    slot = 0
    @inbounds for  i = 1:length(occR)
        (occR[i] == 0  &&  occS[i] == 0)  &&  continue
        push!(slots, i)
        occR[i] > 0  &&  (maskL |= UInt32(1) << slot)
        occS[i] > 0  &&  (maskR |= UInt32(1) << slot)
        slot += 1
    end

    return( (slots, maskL, maskR) )
end


"""
`encode1p(coeffs, slotOf::Dict{Subshell,Int64})`
    ... replaces the two `Subshell` labels of every one-particle coefficient by its union-relative slot index, giving the
        form the memo stores.  Returns an `Array{Tuple{Int64,Int64,Int64,Float64},1}` of `(nu, slotA, slotB, T)`, or
        `nothing` if any label lies OUTSIDE the pair's union -- which would refute the memo's central assumption and is
        therefore reported rather than indexed around.
"""
function encode1p(coeffs, slotOf::Dict{Subshell,Int64})
    out = Tuple{Int64,Int64,Int64,Float64}[]
    for  c in coeffs
        (haskey(slotOf, c.a)  &&  haskey(slotOf, c.b))  ||  return( nothing )
        push!(out, (c.nu, slotOf[c.a], slotOf[c.b], c.T))
    end

    return( out )
end


"""
`encode2p(coeffs, slotOf::Dict{Subshell,Int64})`
    ... the two-particle counterpart of `encode1p`, giving `(nu, slotA, slotB, slotC, slotD, V)` per coefficient, and
        `nothing` if any of the four labels lies outside the pair's union.
"""
function encode2p(coeffs, slotOf::Dict{Subshell,Int64})
    out = Tuple{Int64,Int64,Int64,Int64,Int64,Float64}[]
    for  c in coeffs
        (haskey(slotOf, c.a) && haskey(slotOf, c.b) && haskey(slotOf, c.c) && haskey(slotOf, c.d))  ||  return( nothing )
        push!(out, (c.nu, slotOf[c.a], slotOf[c.b], slotOf[c.c], slotOf[c.d], c.V))
    end

    return( out )
end


"""
`ulpDistance(x::Float64, y::Float64)`
    ... returns the number of representable Float64 values between `x` and `y`, i.e. 0 where the two are bitwise
        identical and 1 where they are adjacent.  Used instead of a tolerance because the question here is whether a
        difference is MACHINE PRECISION or a different number, and a relative tolerance cannot tell those apart near
        zero, where the 2p coefficients of a weakly contributing pair actually live.  Returns `typemax(Int64)` for a
        sign disagreement or a non-finite value, both of which are real differences however small they look.
"""
function ulpDistance(x::Float64, y::Float64)
    x === y                              &&  return( 0 )
    (isfinite(x) && isfinite(y))         ||  return( typemax(Int64) )
    (signbit(x) != signbit(y))           &&  return( typemax(Int64) )
    ix = reinterpret(Int64, x);    iy = reinterpret(Int64, y)

    return( abs(ix - iy) )
end


"""
`check(label::String, refConfigs::Array{Configuration,1}, fromShells::Array{Shell,1}, toShells::Array{Shell,1};
       maxPairs::Int64=0)`
    ... sweeps every upper-triangle pair of the largest symmetry block, computes the angular coefficients DIRECTLY and
        then again THROUGH the memo, and asserts that the two agree bitwise in value, exactly in label, and element by
        element in order and length.  `maxPairs > 0` stops the sweep early, for a quick first pass.  Returns a named
        tuple carrying the pair and class counts, the memo hits and misses, and the four failure counts -- which are the
        point of the exercise and must all be zero.
"""
function check(label::String, refConfigs::Array{Configuration,1}, fromShells::Array{Shell,1},
               toShells::Array{Shell,1}; maxPairs::Int64=0)
    block, subshells, occs, sym = buildBlock(refConfigs, fromShells, toShells)
    n  = length(block);    ns = length(subshells)
    ids, nClasses = classIds(block, subshells, occs)
    op1 = SpinAngular.OneParticleOperator(0, plus);    op2 = SpinAngular.TwoParticleOperator(0, plus)

    memo1 = Dict{Tuple{Int32,Int32,UInt32,UInt32},Any}()
    memo2 = Dict{Tuple{Int32,Int32,UInt32,UInt32},Any}()
    nPairs = 0;   nHit = 0;   nMiss = 0
    badValue = 0;  badLabel = 0;  badOrder = 0;  badOutside = 0
    nValues = 0;  nInexact = 0;  maxUlp = 0;  maxRel = 0.0;  maxAbs = 0.0;  worst = "";  worstAbs = ""
    firstFailure = ""

    # Compares one stored value against one freshly computed one, accumulating the four statistics that decide the
    # question:  how many values are not bitwise identical, and the largest ULP, RELATIVE and ABSOLUTE deviations.
    #
    # THE ABSOLUTE FIGURE IS THE ONE THAT CALIBRATES THE OTHER TWO, and leaving it out is what made a first run of
    # this harness report `274 failures` on 10-Dec-2026.  A coefficient of 4.07e-05 reproduced to 1024 ulp sounds
    # alarming and is an absolute deviation of 7e-18:  the recoupling chain cancels, so a small coefficient carries
    # few significant bits of its own, and ULP and RELATIVE both measure that smallness rather than an error.  A
    # value is therefore a FAILURE only when it is a genuinely DIFFERENT number -- relative deviation above 1e-9
    # together with an absolute one above 1e-12 -- and everything below that is machine precision, reported with
    # its magnitude and not counted as a defect.
    #
    # WHAT THIS CANNOT SEE, since a detector owes the sentence:  a systematic bias that stays under 1e-9 relative
    # on every one of 1.3 million values.  Nothing here would distinguish that from rounding.  What makes it
    # implausible rather than merely unobserved is that the labels, the ranks and the ORDER come out exact, so the
    # two paths are the same function of the same arguments and differ only in the sequence of its arithmetic.
    compareValue = function(stored, fresh, what)
        nValues += 1
        stored === fresh  &&  return( true )
        nInexact += 1
        u = ulpDistance(stored, fresh)
        a = abs(stored - fresh)
        r = a / max(abs(stored), abs(fresh), 1e-300)
        if  u > maxUlp
            maxUlp = u
            worst  = @sprintf("%s  %.17g vs %.17g  (%d ulp, rel %.2e, abs %.2e)", what, stored, fresh, u, r, a)
        end
        if  a > maxAbs
            maxAbs   = a
            worstAbs = @sprintf("%s  %.17g vs %.17g  (abs %.2e, rel %.2e, %d ulp)", what, stored, fresh, a, r, u)
        end
        maxRel = max(maxRel, r)
        if  r > 1e-9  &&  a > 1e-12
            badValue += 1
            return( false )
        end

        return( true )
    end

    tStart = time()
    for  r = 1:n,  s = r:n
        maxPairs > 0  &&  nPairs >= maxPairs  &&  break
        nPairs += 1
        slots, maskL, maskR = unionSlots(occs[r], occs[s])
        slotOf = Dict{Subshell,Int64}( subshells[slots[k]] => k  for k = 1:length(slots) )
        key    = (ids[r], ids[s], maskL, maskR)

        waG1 = SpinAngular.computeCoefficients(op1, block[r], block[s], subshells)
        waG2 = SpinAngular.computeCoefficients(op2, block[r], block[s], subshells)
        enc1 = encode1p(waG1, slotOf);    enc2 = encode2p(waG2, slotOf)
        if  enc1 === nothing  ||  enc2 === nothing
            badOutside += 1
            isempty(firstFailure)  &&  (firstFailure = "pair ($r,$s): a coefficient label lies outside the union")
            continue
        end

        if  haskey(memo1, key)
            nHit += 1
            # Rebuild from the memo exactly as `setupMatrix` would have to, then compare with what was just computed.
            st1 = memo1[key];    st2 = memo2[key]
            if  length(st1) != length(enc1)  ||  length(st2) != length(enc2)
                badOrder += 1
                isempty(firstFailure)  &&  (firstFailure = "pair ($r,$s): coefficient COUNT differs from its class " *
                                                           "($(length(st1))/$(length(enc1)) 1p, " *
                                                           "$(length(st2))/$(length(enc2)) 2p)")
                continue
            end
            for  k = 1:length(st1)
                (st1[k][1] == enc1[k][1])                                  ||  (badOrder += 1; break)
                (st1[k][2] == enc1[k][2]  &&  st1[k][3] == enc1[k][3])     ||  (badLabel += 1; break)
                compareValue(st1[k][4], enc1[k][4], "T")                   ||  break
            end
            for  k = 1:length(st2)
                (st2[k][1] == enc2[k][1])                                  ||  (badOrder += 1; break)
                (st2[k][2] == enc2[k][2]  &&  st2[k][3] == enc2[k][3]  &&
                 st2[k][4] == enc2[k][4]  &&  st2[k][5] == enc2[k][5])     ||  (badLabel += 1; break)
                compareValue(st2[k][6], enc2[k][6], "V")                   ||  break
            end
            if  isempty(firstFailure)  &&  badValue + badLabel + badOrder > 0
                firstFailure = "pair ($r,$s), class $(key): rebuilt coefficients differ from the computed ones"
            end
        else
            nMiss += 1
            memo1[key] = enc1;    memo2[key] = enc2
        end
    end
    tRun = time() - tStart

    nBad = badValue + badLabel + badOrder + badOutside
    @printf("  %-15s %3d sub %5d CSF %5d cls | %8d pairs %7d miss %8d hit (%5.2fx) | %6.1f s | %s\n",
            label, ns, n, nClasses, nPairs, nMiss, nHit, nPairs/max(nMiss,1), tRun,
            nBad == 0 ? "LABELS+ORDER EXACT" : "$nBad FAILURES (value $badValue, label $badLabel, " *
                                               "order $badOrder, outside $badOutside)")
    @printf("      %d values compared, %d not bitwise identical (%.2f %%), worst %d ulp, rel %.2e, abs %.2e\n",
            nValues, nInexact, 100*nInexact/max(nValues,1), maxUlp, maxRel, maxAbs)
    isempty(worst)         ||  println("      worst by ulp:  ", worst)
    isempty(worstAbs)      ||  println("      worst by abs:  ", worstAbs)
    isempty(firstFailure)  ||  println("      first failure: ", firstFailure)

    return( (label=label, nSub=ns, nCsf=n, nClasses=nClasses, nPairs=nPairs, nMiss=nMiss, nHit=nHit,
             badValue=badValue, badLabel=badLabel, badOrder=badOrder, badOutside=badOutside,
             nValues=nValues, nInexact=nInexact, maxUlp=maxUlp, maxRel=maxRel, maxAbs=maxAbs, seconds=tRun) )
end


# The generator regime is a FIXED reference with a GROWING orbital set: each added layer contributes n-shells of the
# same kappa, which is exactly where the angular structure repeats and where item 4's 74.8 % share was measured.
neon = [Configuration("1s^2 2s^2 2p^6")]
from = [Shell("2s"), Shell("2p")]
sili = [Configuration("1s^2 2s^2 2p^6 3s^2 3p^2")]
fromSi = [Shell("3s"), Shell("3p")]

println("\n  checkAngularMemoEquivalence.jl -- item 4, Route A:  the memo must reproduce the DIRECT coefficients")
println("  bitwise in value, exactly in label, and element by element in order.  Every failure count must be 0.\n")

results = Any[]
push!(results, check("Ne-like n<=3",  neon, from, [Shell("3s"), Shell("3p"), Shell("3d")]))
push!(results, check("Ne-like n<=4",  neon, from, [Shell("3s"), Shell("3p"), Shell("3d"),
                                                   Shell("4s"), Shell("4p"), Shell("4d"), Shell("4f")]))
push!(results, check("Si-like n<=4",  sili, fromSi, [Shell("4s"), Shell("4p"), Shell("4d"), Shell("4f")]))
# The three-layer case is the one item 4's 74.8 % angular share and 2.77x reuse were measured on, so it is the
# case whose verdict actually decides the item;  the two smaller ones above are there because a disagreement is
# easier to read off a small block.
push!(results, check("Ne-like n<=5",  neon, from, [Shell("3s"), Shell("3p"), Shell("3d"),
                                                   Shell("4s"), Shell("4p"), Shell("4d"), Shell("4f"),
                                                   Shell("5s"), Shell("5p"), Shell("5d"), Shell("5f"),
                                                   Shell("5g")]))

nBadTotal  = sum(r.badValue + r.badLabel + r.badOrder + r.badOutside  for r in results)
nPairTotal = sum(r.nPairs  for r in results)
nValTotal  = sum(r.nValues  for r in results)
nInexTotal = sum(r.nInexact  for r in results)
ulpTotal   = maximum(r.maxUlp  for r in results)
relTotal   = maximum(r.maxRel  for r in results)
absTotal   = maximum(r.maxAbs  for r in results)
@printf("\n  TOTAL: %d pairs, %d coefficient values, %d genuinely different values.\n", nPairTotal, nValTotal,
        nBadTotal)
@printf("         not bitwise identical: %d of %d (%.2f %%), worst %d ulp, worst rel %.2e, worst ABS %.2e\n",
        nInexTotal, nValTotal, 100*nInexTotal/max(nValTotal,1), ulpTotal, relTotal, absTotal)
if      nBadTotal > 0
    println("\n  THE MEMO IS NOT EQUIVALENT -- read the first failure above before anything else.\n")
elseif  nInexTotal > 0
    println("\n  THE MEMO IS EXACT IN LABEL AND ORDER AND AGREES TO MACHINE PRECISION IN VALUE, BUT IS NOT BITWISE")
    println("  IDENTICAL.  The angular algebra reaches the same quantity by a different ARITHMETIC path when the")
    println("  subshell indices differ, so the last bits move -- acceptable physics under the maintainer's ruling")
    println("  of 15-Sep-2026, and NOT a byte-identical baseline.  That distinction is item 4's to settle.\n")
else
    println("\n  The memo is bitwise identical on every value checked.\n")
end
