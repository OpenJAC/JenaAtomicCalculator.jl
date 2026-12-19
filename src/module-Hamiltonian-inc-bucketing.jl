
#####################################################################################################################
#####  CSF-pair enumeration by occupation-vector bucketing, so that non-contributing pairs are never built  #######
#####################################################################################################################

# THE SELECTION RULE THIS RELIES ON IS EXACT, NOT A PERFORMANCE HEURISTIC. A one-particle operator connects two
# CSFs only if their occupation vectors differ in at most one creation and one annihilation (occupation-vector
# distance d <= 2); a two-particle operator, at most two of each (d <= 4). A pair with d > 4 is ORTHOGONAL to both
# operators JAC builds a CI matrix from, so SpinAngular.computeCoefficients returns an EMPTY coefficient list for
# it and Hamiltonian.setupMatrix's own `computeElement` then leaves that matrix entry at its `me = 0.` initial
# value -- bit-identical to the `zeros(Float64,n,n)` the matrix starts from. Leaving such a pair out of the list
# `setupMatrix` iterates over therefore changes nothing about the matrix, only how many pairs are visited to build
# it. See internal/maintainance/b26.09, section 8, for the measurements this is built from.
#
# THIS IS NOT THE PER-PAIR `d > 4` PRE-FILTER ALREADY REJECTED AT 2 % (register_J_decided_against.md, the CsfG
# row). That idea tested the distance of ONE pair at a time, which barely undercuts SpinAngular's own ~0.6 us
# internal exit for an orthogonal pair. Bucketing tests the distance of a whole BUCKET PAIR at once -- every CSF
# sharing one occupation vector is interchangeable for this test -- so one integer comparison can rule out every
# CSF pair in an entire block of them without visiting any of its members individually. Measured,
# tools/probeAngularSkeletonReuse.jl, 19-Dec-2026: CSFs collapse into buckets at a converging ~3.4x ratio, and the
# combined scan this enables is ~11x cheaper than the per-pair scan it replaces at the deepest case tested.


"""
`Hamiltonian.bucketedPairs(occupationOf::Array{Array{Int64,1},1}, n::Int64)`
    ... enumerates every (r,s) CSF-index pair with 1<=r<=s<=n whose occupation-vector distance is d<=4, by
        grouping the n CSFs into buckets of identical occupation vector first and testing the distance once per
        BUCKET pair rather than once per CSF pair -- see the file header above for why omitting a d>4 pair leaves
        the CI matrix unchanged. Returns `pairs::Array{Tuple{Int64,Int64},1}`, always with r<=s.
"""
function bucketedPairs(occupationOf::Array{Array{Int64,1},1}, n::Int64)
    ns = length(occupationOf[1])

    bucketOf = Dict{Array{Int64,1},Int32}();    reps = Array{Int64,1}[];    members = Vector{Int32}[]
    for  r = 1:n
        occ = occupationOf[r]
        if  haskey(bucketOf, occ)
            push!(members[bucketOf[occ]], Int32(r))
        else
            bucketOf[occ] = Int32(length(reps)+1);    push!(reps, occ);    push!(members, Int32[r])
        end
    end
    M = length(reps)

    pairs = Tuple{Int64,Int64}[]
    for  A = 1:M,  B = A:M
        d = 0;    @inbounds for  i = 1:ns   d += abs(reps[A][i] - reps[B][i])   end
        d > 4  &&  continue
        if  A == B
            mem = members[A];    len = length(mem)
            # mem is ascending by construction (CSFs were scanned r = 1:n in order), so mem[i] <= mem[j] for i<=j.
            for  i = 1:len,  j = i:len   push!(pairs, (Int64(mem[i]), Int64(mem[j])))   end
        else
            # members[A] and members[B] are each ascending, but interleaved in CSF-index space with one another,
            # so the smaller of the two indices must be picked explicitly to keep the r<=s convention.
            for  r in members[A],  s in members[B]
                push!(pairs, r <= s ? (Int64(r), Int64(s)) : (Int64(s), Int64(r)))
            end
        end
    end

    return( pairs )
end


"""
`Hamiltonian.pairsToEvaluate(occupationOf::Array{Array{Int64,1},1}, n::Int64, diagonalOnly::Bool)`
    ... builds the list of (r,s) CSF-index pairs Hamiltonian.setupMatrix needs to visit to fill the CI matrix of
        one symmetry block: every r==s pair if `diagonalOnly` (settings.eeInteractionCI == DiagonalCoulomb()),
        otherwise every (r,s) with d<=4 via Hamiltonian.bucketedPairs once n reaches
        Hamiltonian.CI_MATRIX_BUCKETING_MIN_CSF, or the plain full double loop below that size, where bucketing's
        own overhead is not worth paying. Returns `pairs::Array{Tuple{Int64,Int64},1}`.
"""
function pairsToEvaluate(occupationOf::Array{Array{Int64,1},1}, n::Int64, diagonalOnly::Bool)
    diagonalOnly  &&  return( Tuple{Int64,Int64}[ (r, r)  for r = 1:n ] )

    if  n >= CI_MATRIX_BUCKETING_MIN_CSF
        return( bucketedPairs(occupationOf, n) )
    end

    return( Tuple{Int64,Int64}[ (r, s)  for r = 1:n  for s = r:n ] )
end
