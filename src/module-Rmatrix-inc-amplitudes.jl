
#####################################################################################################################
#####  The channel surface amplitudes at r = a  #####################################################################
#####################################################################################################################

"""
`Rmatrix.extractSurfaceAmplitudes(eigen::Basics.Eigen, channels::Array{Rmatrix.Channel,1},
                                   subshells::Array{Subshell,1}, csfs::Array{CsfR,1},
                                   csfRanges::Dict{Int64,UnitRange{Int64}},
                                   channelSubshells::Dict{Int64,Array{Subshell,1}},
                                   primitiveVectors::Dict{Subshell,Vector{Float64}}, primitives::Bsplines.Primitives)`
    ... extracts, for every channel and every retained pole of `eigen` (the caller's own diagonalization of
        `Rmatrix.setupHamiltonianMatrix`'s matrix, via the plain, already-existing `Basics.diagonalize` -- this
        function does NOT diagonalize anything itself), the standard R-matrix surface amplitude `w_ik = sum_c
        A_kc * P_c(a)`: the sum, over every CSF `c` in channel `i`'s own range (`csfRanges[i]`, exactly as
        `Rmatrix.generateContinuumLadder` laid them out), of that CSF's CI mixing coefficient in pole `k`
        (`eigen.vectors[k][c]`) times the exact boundary value `P_c(a)` of whichever continuum subshell of
        channel `i` CSF `c` carries (found from `csf.occupation`, exactly one by `Rmatrix.
        generateContinuumLadder`'s own invariant).

        `P_c(a)` needs no interpolation: a clamped B-spline basis makes the LAST large-component spline equal
        EXACTLY 1 at the true box edge `r = a = primitives.grid.tL[end]`, and every other spline exactly 0
        there (the identity `Bsplines.setupBlochSurfaceMatrix`'s own derivation already relies on) -- so
        `P_c(a)` is simply `primitiveVectors[sh][primitives.grid.nsL]`, the coefficient of that one spline in
        the continuum subshell's own generating eigenvector. This is also why `Rmatrix.generateContinuumLadder`
        was fixed (22-Dec-2026) to keep its orbitals' sign identical to `primitiveVectors`' own sign: reading a
        boundary value from one and a CI coefficient tied to the other would otherwise silently disagree.

        The small component `Q_c(a)` carries no independent information at fixed `blochConstant` -- every
        retained eigenvector of Stage R-4's own continuum basis satisfies the SAME imposed ratio `Q(a)/P(a) =
        p` (Stage R-3's own check 3) -- so only `P_c(a)` is used, matching the standard (non-relativistic-
        shaped) R-matrix convention. Assembling `R_ij(E) = sum_k w_ik(E) w_jk / (2a(E_k-E))` itself, and
        anything beyond it, is left to whichever process-specific driver consumes these amplitudes (`b26.11`);
        this module's own stated scope ends at the eigenstates and their surface amplitudes.

        Returns `amplitudes::Dict{Int64,Vector{Float64}}`, keyed by the channel's own index into `channels`
        (matching every other per-channel Dict this module returns); `amplitudes[i][k]` is channel `i`'s
        surface amplitude for pole `k`, in `eigen`'s own pole order.
"""
function extractSurfaceAmplitudes(eigen::Basics.Eigen, channels::Array{Rmatrix.Channel,1},
                                   subshells::Array{Subshell,1}, csfs::Array{CsfR,1},
                                   csfRanges::Dict{Int64,UnitRange{Int64}},
                                   channelSubshells::Dict{Int64,Array{Subshell,1}},
                                   primitiveVectors::Dict{Subshell,Vector{Float64}}, primitives::Bsplines.Primitives)
    length(channels) == 0   &&   return( Dict{Int64,Vector{Float64}}() )

    nsL    = primitives.grid.nsL
    nPoles = length(eigen.values)
    amplitudes = Dict{Int64,Vector{Float64}}()

    for  (idx, ch)  in  enumerate(channels)
        shList    = channelSubshells[idx]
        posOf     = Dict{Subshell,Int64}( sh => findfirst(==(sh), subshells)   for  sh  in  shList )
        boundaryP = Dict{Subshell,Float64}( sh => primitiveVectors[sh][nsL]    for  sh  in  shList )

        w = zeros(Float64, nPoles)
        for  r  in  csfRanges[idx]
            csf   = csfs[r]
            shOcc = nothing
            for  sh  in  shList
                if  csf.occupation[posOf[sh]] == 1    shOcc = sh;   break    end
            end
            isnothing(shOcc)   &&   error("Rmatrix.extractSurfaceAmplitudes(): CSF $r in channel $idx's own " *
                                           "range carries no occupied continuum subshell of that channel, " *
                                           "although generateContinuumLadder said it should.")
            Pa = boundaryP[shOcc]
            for  k = 1:nPoles    w[k] = w[k] + eigen.vectors[k][r] * Pa    end
        end
        amplitudes[idx] = w
    end

    return( amplitudes )
end
