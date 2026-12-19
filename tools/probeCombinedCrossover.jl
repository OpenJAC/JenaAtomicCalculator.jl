#
# probeCombinedCrossover.jl
#
# A PROBE, not a module.  probeAngularSkeletonReuse.jl's own seven-layer ladder jumps from 118 CSF (combined
# pass 0.6x -- SLOWER than doing nothing) to 684 CSF (1.4x) in one step, so the crossover where bucketing plus
# the class-pair memo starts to pay for its own overhead is only bracketed, not located.  This probe fills in
# three intermediate points between those two layers to find it more precisely.  Written 19-Dec-2026, for the
# module-boundary plan in b26.09 section 6.
#
# Deliberately a SEPARATE, self-contained script rather than a refactor of probeAngularSkeletonReuse.jl: that
# file's seven-row table is already referenced byte-for-byte in b26.09, and splitting it into a shared core
# risks disturbing it for no gain here.  The probe files already in this directory (probe-liLikeKvacancyBlock-
# Merge.jl, probe-radiativeAugerPhotonPrefactor.jl) are standalone in the same way.
#
using JenaAtomicCalculator, Printf, Random
const JAC = JenaAtomicCalculator

function buildBlock(refConfigs, fromShells, toShells)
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

    return( (block, subshells, occs) )
end

function classIds(block, subshells, occs)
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

    return( ids )
end

function combinedPass(block, subshells, occs, ids, n, ns)
    bucketOf = Dict{Array{Int64,1},Int32}();    reps = Array{Int64,1}[];    members = Vector{Int32}[]
    for  i = 1:n
        occ = occs[i]
        if  haskey(bucketOf, occ)
            push!(members[bucketOf[occ]], Int32(i))
        else
            bucketOf[occ] = Int32(length(reps)+1);    push!(reps, occ);    push!(members, Int32[i])
        end
    end
    M = length(reps)

    op1 = SpinAngular.OneParticleOperator(0, plus);    op2 = SpinAngular.TwoParticleOperator(0, plus)
    cache = Dict{Tuple{Int32,Int32,UInt32,UInt32},Nothing}()
    nCheapPairs = Ref(0)

    function evalPair(r::Int32, s::Int32)
        nCheapPairs[] += 1
        ml = UInt32(0);   mr = UInt32(0);   slot = 0
        @inbounds for  i = 1:ns
            (occs[r][i] == 0  &&  occs[s][i] == 0)  &&  continue
            occs[r][i] > 0  &&  (ml |= UInt32(1) << slot)
            occs[s][i] > 0  &&  (mr |= UInt32(1) << slot)
            slot += 1
        end
        key = (ids[r], ids[s], ml, mr)
        haskey(cache, key)  &&  return
        SpinAngular.computeCoefficients(op1, block[r], block[s], subshells)
        SpinAngular.computeCoefficients(op2, block[r], block[s], subshells)
        cache[key] = nothing

        return
    end

    tStart = time()
    for  A = 1:M,  B = A:M
        d = 0;    @inbounds for  i = 1:ns   d += abs(reps[A][i] - reps[B][i])   end
        d > 4  &&  continue
        if  A == B
            mem = members[A];    len = length(mem)
            for  i = 1:len,  j = i:len   evalPair(mem[i], mem[j])   end
        else
            for  r in members[A],  s in members[B]   evalPair(r, s)   end
        end
    end
    tCombined = time() - tStart

    return( (tCombined, nCheapPairs[]) )
end

function probeCrossover(label, refConfigs, fromShells, toShells; reps::Int64=7)
    block, subshells, occs = buildBlock(refConfigs, fromShells, toShells)
    n  = length(block);    ns = length(subshells)
    ids = classIds(block, subshells, occs)

    dist(r, s) = ( d = 0;  for i = 1:ns   d += abs(occs[r][i] - occs[s][i])   end;  d )

    nLe2 = 0;   nEq4 = 0;   nGt4 = 0
    for  r = 1:n,  s = r:n
        d = dist(r, s)
        d >  4  ?  (nGt4 += 1)  :  (d == 4  ?  (nEq4 += 1)  :  (nLe2 += 1))
    end
    nContrib = nLe2 + nEq4

    Random.seed!(15112026)
    pick = Dict(:le2 => Tuple{Int,Int}[], :eq4 => Tuple{Int,Int}[], :gt4 => Tuple{Int,Int}[])
    tries = 0
    while  (length(pick[:le2]) < 400 || length(pick[:eq4]) < 400 || length(pick[:gt4]) < 400)  &&  tries < 400_000
        tries += 1
        r = rand(1:n);   s = rand(1:n);   r, s = min(r,s), max(r,s);   d = dist(r, s)
        k = d <= 2 ? :le2 : (d == 4 ? :eq4 : :gt4)
        length(pick[k]) < 400  &&  push!(pick[k], (r,s))
    end
    op1 = SpinAngular.OneParticleOperator(0, plus);    op2 = SpinAngular.TwoParticleOperator(0, plus)
    for  k in (:le2, :eq4, :gt4),  (r,s) in pick[k][1:min(end,25)]
        SpinAngular.computeCoefficients(op1, block[r], block[s], subshells)
        SpinAngular.computeCoefficients(op2, block[r], block[s], subshells)
    end
    us = Dict{Symbol,Float64}()
    for  k in (:le2, :eq4, :gt4)
        ps = pick[k];    isempty(ps) && (us[k] = 0.0; continue)
        tStart = time()
        for (r,s) in ps
            SpinAngular.computeCoefficients(op1, block[r], block[s], subshells)
            SpinAngular.computeCoefficients(op2, block[r], block[s], subshells)
        end
        us[k] = 1e6 * (time() - tStart) / length(ps)
    end
    tFull = (nLe2*us[:le2] + nEq4*us[:eq4] + nGt4*us[:gt4]) / 1e6

    # Warm-up, UNTIMED: the first call to combinedPass at a NEW block pays Julia's own JIT cost for the
    # closure, which single-shot sub-second timing cannot separate from the algorithm.  Then take the
    # MEDIAN of several timed repeats, not one sample, since GC pauses alone moved one single-shot reading
    # by 6x in an earlier run here.
    combinedPass(block, subshells, occs, ids, n, ns)
    times = Float64[]
    for  rep = 1:reps
        tCombined, nCheapPairs = combinedPass(block, subshells, occs, ids, n, ns)
        @assert nCheapPairs == nContrib   "combined pass must walk exactly the contributing pairs"
        push!(times, tCombined)
    end
    sort!(times);    tMedian = times[(length(times)+1)÷2]

    @printf("  %-16s %6d CSF | full %7.3f s | combined median %7.3f s [min %7.3f, max %7.3f]  (%5.2fx on median)\n",
            label, n, tFull, tMedian, times[1], times[end], tFull/max(tMedian, 1e-9))

    return( (label=label, nCsf=n, tFull=tFull, tMedian=tMedian, tMin=times[1], tMax=times[end]) )
end

neon = [Configuration("1s^2 2s^2 2p^6")]
from = [Shell("2s"), Shell("2p")]
sh3  = [Shell("3s"), Shell("3p"), Shell("3d")]

layers = [ ("SD + n3",        sh3),
           ("SD + n3,4s",     vcat(sh3, [Shell("4s")])),
           ("SD + n3,4s4p",   vcat(sh3, [Shell("4s"), Shell("4p")])),
           ("SD + n3,4s4p4d", vcat(sh3, [Shell("4s"), Shell("4p"), Shell("4d")])),
           ("SD + n3,n4",     vcat(sh3, [Shell("4s"), Shell("4p"), Shell("4d"), Shell("4f")])) ]

println("\n", "="^80)
println("LOCATING THE COMBINED-PASS CROSSOVER -- between the 118-CSF and 684-CSF points of the main probe")
println("="^80)
for (label, toShells) in layers
    try    probeCrossover(label, neon, from, toShells)
    catch err   @printf("  %-16s RAISED: %s\n", label, sprint(showerror, err)[1:min(end,140)])    end
end
println("="^80)
