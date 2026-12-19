#
# checkBucketedPairsEquivalence.jl
#
# Verifies, independently of the test suite, that Hamiltonian.pairsToEvaluate / Hamiltonian.bucketedPairs
# (module-Hamiltonian-inc-bucketing.jl) returns EXACTLY the same pair set as the plain double loop it replaced
# in Hamiltonian.setupMatrix, on real CSF blocks -- including one deliberately built above
# Hamiltonian.CI_MATRIX_BUCKETING_MIN_CSF, so the bucketed path is actually exercised rather than only the
# small-block fallback. Written 19-Dec-2026, for the implementation in internal/maintainance/b26.09 section 8.
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator

function buildOccupations(refConfigs, fromShells, toShells)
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

    return( occs )
end

function naivePairs(occs::Array{Array{Int64,1},1}, n::Int64, ns::Int64)
    pairs = Tuple{Int64,Int64}[]
    for  r = 1:n,  s = r:n
        d = 0;    for  i = 1:ns   d += abs(occs[r][i] - occs[s][i])   end
        d <= 4  &&  push!(pairs, (r, s))
    end

    return( pairs )
end

function checkCase(label::String, refConfigs, fromShells, toShells)
    occs = buildOccupations(refConfigs, fromShells, toShells)
    n  = length(occs);    ns = length(occs[1])

    expected = Set(naivePairs(occs, n, ns))
    got      = Set(Hamiltonian.bucketedPairs(occs, n))

    ok = expected == got
    println("  $label : n=$n (bucketing active: $(n >= Hamiltonian.CI_MATRIX_BUCKETING_MIN_CSF))  ",
            "expected=$(length(expected)) got=$(length(got))  ", ok ? "MATCH" : "MISMATCH")
    if  !ok
        missing = setdiff(expected, got);    extra = setdiff(got, expected)
        println("    missing (in expected, not in got): ", length(missing), "  extra: ", length(extra))
    end

    return( ok )
end

neon = [Configuration("1s^2 2s^2 2p^6")]
from = [Shell("2s"), Shell("2p")]
sh3  = [Shell("3s"), Shell("3p"), Shell("3d")]
sh4  = [Shell("4s"), Shell("4p"), Shell("4d"), Shell("4f")]
sh5  = [Shell("5s"), Shell("5p"), Shell("5d"), Shell("5f")]

println("\n", "="^100)
println("BUCKETED PAIRS vs NAIVE d<=4 SCAN -- must match EXACTLY on every case")
println("="^100)
allOk = true
allOk &= checkCase("SD + n3",        neon, from, sh3)
allOk &= checkCase("SD + n3,n4",     neon, from, vcat(sh3, sh4))
allOk &= checkCase("SD + n3,n4,n5",  neon, from, vcat(sh3, sh4, sh5))   # n = 6977, well above the bucketing floor
println("="^100)
println(allOk ? "ALL CASES MATCH" : "AT LEAST ONE MISMATCH -- DO NOT SHIP")
