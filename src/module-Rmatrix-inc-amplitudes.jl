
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
        function does NOT diagonalize anything itself), the standard R-matrix surface amplitude `w_ik = sum_tc C_ti A_k,tc P_c(a)`. The
        sum runs over the CSF `t` of the target level of channel `i`, with the mixing coefficient `C_ti` in this level, and over the
        states `c` of the free electron. `A_k,tc` is the CI mixing coefficient in pole `k` of the CSF in which `c` is coupled to `t`, and
        `P_c(a)` the exact boundary value of this state. For a target level with a single CSF, this is the sum over the CSF in the
        channel's own range; for mixed target levels, several channels share the same CSF.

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

    nsL     = primitives.grid.nsL
    vectors = reduce(hcat, eigen.vectors)
    ladder  = Set{Subshell}( keys(primitiveVectors) )

    # The CSF of the ladder and their boundary values, for each target CSF and kappa of the free electron.
    rowsOf  = Dict{Any,Array{Tuple{Int64,Float64},1}}()
    for  (idx, ch)  in  enumerate(channels)
        positions = [ (findfirst(==(sh), subshells), sh)   for  sh  in  channelSubshells[idx] ]
        for  r  in  csfRanges[idx]
            found = findfirst( pos -> csfs[r].occupation[pos[1]] == 1, positions )
            isnothing(found)   &&   error("Rmatrix.extractSurfaceAmplitudes(): CSF $r in channel $idx's own " *
                                           "range carries no occupied continuum subshell of that channel, " *
                                           "although generateContinuumLadder said it should.")
            rows  = get!( rowsOf, (Rmatrix.extractCsfKey(csfs[r], subshells, ladder), ch.kappa), Tuple{Int64,Float64}[] )
            push!( rows, (r, primitiveVectors[positions[found][2]][nsL]) )
        end
    end

    # The projection on the target levels.
    amplitudes = Dict{Int64,Vector{Float64}}()
    for  (idx, ch)  in  enumerate(channels)
        w = zeros(Float64, length(eigen.values))
        for  (key, mc)  in  Rmatrix.extractTargetCsfs(ch.targetLevel)
            for  (r, Pa)  in  get(rowsOf, (key, ch.kappa), Tuple{Int64,Float64}[])    w .+= mc * Pa .* vectors[r,:]    end
        end
        amplitudes[idx] = w
    end

    return( amplitudes )
end


"""
`Rmatrix.computeButtleCorrection(epsilon::Float64, kappa::Int64, basis::Basics.Eigen, primitives::Bsplines.Primitives,
                                 settings::Rmatrix.Settings, Znuc::Float64)`
    ... computes the part of the pole sum `sum_k w_k(a)^2 / (E_k-E)` that is missing because only finitely many states are
        retained. The missing high poles are taken from the zero-order ONE-ELECTRON problem in the nuclear potential, the same
        problem whose eigenstates `basis = basisDict[kappa]` (`Rmatrix.generateContinuumBasis`) carry the ladder: its complete
        sum follows from the exact regular solution at `r = a`, and the retained states are subtracted from it. `epsilon` is
        the kinetic energy of the free electron and `Znuc` the bare nuclear charge.

        That regular solution is `F + K0 G` in Coulomb functions of charge `Znuc`. `K0` is zero for a point nucleus, but not for a
        basis that is orthogonal to the target orbitals. It is therefore read from the retained eigenstates, which satisfy the
        boundary condition exactly at their own energies; its phase is defined up to a multiple of pi only, and neighbouring
        phases are taken as close to each other as possible.
        The complete sum and the retained sum both diverge at each of these energies while their difference is smooth; the
        difference is therefore evaluated midway between them and interpolated linearly in `epsilon`.

        WITHOUT THIS TERM the error of `R(E)` is largest midway between two poles and vanishes at the poles, so that a cross
        section oscillates with the pole spacing: by about 20 % for Be^+ with a cutoff of 40 Ha. A check made next to a pole
        cannot see it.

        Raises an error if `epsilon` lies above the range that the retained states cover. Returns `buttle::Float64`, to be
        added to the pole sum, i.e. in units of `2a R(E)`.
"""
function computeButtleCorrection(epsilon::Float64, kappa::Int64, basis::Basics.Eigen, primitives::Bsplines.Primitives,
                                 settings::Rmatrix.Settings, Znuc::Float64)
    a     = primitives.grid.tL[end];    nsL = primitives.grid.nsL
    b     = settings.blochConstant;     l   = Basics.subshell_l( Subshell(9, kappa) )
    w     = [ v[nsL]   for  v in basis.vectors ]
    # Coulomb functions become unreliable very close to threshold; the correction is smooth and is extrapolated there.
    poles = [ en   for  en in basis.values   if  en > 0.05 ]
    length(poles) < 3   &&   error("Rmatrix.computeButtleCorrection(): only $(length(poles)) retained states of kappa = $kappa " *
                                   "lie above threshold, at least 3 are needed; enlarge continuumEnergyCutoff.")
    mids  = [ (poles[i] + poles[i+1]) / 2   for  i = 1:length(poles)-1 ]
    epsilon > mids[end]   &&   error("Rmatrix.computeButtleCorrection(): the electron energy $epsilon Ha is above the range " *
                                     "covered by the retained states of kappa = $kappa (up to $(mids[end]) Ha); enlarge " *
                                     "continuumEnergyCutoff.")
    # The charge has the sign of V(r) in the Coulomb functions, i.e. it is negative for an attractive nucleus.
    pairAt(en)  = Continuum.coulombMatchingPair(a, Znuc, en, kappa, l, -Znuc)
    phaseAt(en) = begin
        p = pairAt(en)
        atan( -exteriorBracket(p.fu, p.fl, a, kappa, b) / exteriorBracket(p.gu, p.gl, a, kappa, b) )
    end

    i     = clamp( searchsortedlast(mids, epsilon), 1, length(mids)-1 )
    tails = Float64[]
    for  j in (i, i+1)
        p     = pairAt(mids[j])
        d1    = phaseAt(poles[j]);    d2 = phaseAt(poles[j+1]);    d2 = d2 - pi * round((d2 - d1) / pi)
        K0    = tan( (d1 + d2) / 2 )
        exact = 2a * (p.fu + K0*p.gu) / exteriorBracket(p.fu + K0*p.gu, p.fl + K0*p.gl, a, kappa, b)
        push!( tails, exact - sum( w.^2 ./ (basis.values .- mids[j]) ) )
    end
    buttle = tails[1] + (tails[2] - tails[1]) * (epsilon - mids[i]) / (mids[i+1] - mids[i])

    return( buttle )
end


"""
`Rmatrix.computeEnergyNormalizedMixing(energy::Float64, openIdx::Array{Int64,1}, channels::Array{Rmatrix.Channel,1},
                                        poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                                        primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64,
                                        buttle::Array{Float64,1})`
    ... computes the real, energy-normalized mixing coefficients that express the continuum states at `energy` as `Psi_E^(j) =
        sum_k A[k,j] Psi_k` over the inner-region eigenstates, one state j per open channel. With the K-matrix of
        `Rmatrix.computeKmatrix` and `bracket(P,Q)` from `Rmatrix.exteriorBracket`,

            A = [1/(2a(E_k-E))] sum_i w_ik(a) bracket(P,Q)_ij n_j (1+K^2)^(-1/2),      P = F + G K,

        where `n_j = sqrt(q_j/(pi*epsilon_j))` is the energy normalization that `Continuum.matchAtRadius` uses for every
        continuum orbital in JAC and `(1+K^2)^(-1/2)` makes the states orthonormal. The states are standing waves: they give
        the total cross section as `sum_j |sum_k A[k,j] d_k|^2`, but neither partial cross sections per channel nor angular
        distributions, for which the complex `(1-iK)^-1` transform would be needed.

        `A` is regular across a pole. This also means that near a pole it hardly depends on `K` or on `buttle`; the result must
        be tested between poles. For poles close to `energy`, where this formula is a product of zero and infinity, the
        coefficients are taken from `Rmatrix.solveBoundaryRelation` instead, so that `energy` may lie at a pole itself.

        Returns `A::Matrix{Float64}` with one row per pole, in the order of `poleEnergies`, and one column per open channel.
"""
function computeEnergyNormalizedMixing(energy::Float64, openIdx::Array{Int64,1}, channels::Array{Rmatrix.Channel,1},
                                        poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                                        primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64,
                                        buttle::Array{Float64,1})
    ex = exteriorSolutions(energy, openIdx, channels, primitives, settings, Zbar)
    K, near, nearMixing = solveBoundaryRelation(energy, openIdx, ex, poleEnergies, amplitudes, primitives, buttle)
    a  = primitives.grid.tL[end]
    W  = reduce( hcat, [ amplitudes[i]   for  i in openIdx ] )

    # computeKmatrix refers to energy-normalized functions n_i F_i, n_i G_i; so do the brackets here.
    brackets = LinearAlgebra.Diagonal(ex.norm .* ex.bF)  +  LinearAlgebra.Diagonal(ex.norm .* ex.bG) * K
    # (1+K^2)^(-1/2) from the eigenvalues of K; near a pole of K, rounding would remove the small eigenvalues of 1+K^2.
    eigenK   = LinearAlgebra.eigen( LinearAlgebra.Symmetric(K) )
    ortho    = eigenK.vectors * LinearAlgebra.Diagonal( 1 ./ sqrt.(1 .+ eigenK.values.^2) ) * eigenK.vectors'
    A        = ( W ./ (2a .* (poleEnergies .- energy)) ) * brackets * ortho
    A[near,:] = nearMixing * ortho

    return( Matrix{Float64}(A) )
end


"""
`Rmatrix.computeKmatrix(energy::Float64, openIdx::Array{Int64,1}, channels::Array{Rmatrix.Channel,1},
                         poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                         primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64,
                         buttle::Array{Float64,1})`
    ... computes the real, symmetric K-matrix of the open channels `openIdx` at `energy`, for energy-normalized Coulomb functions;
        for a single open channel it is the tangent of the non-Coulomb phase shift. It follows from the R-matrix boundary
        relation `P_i(a) = sum_l R_il(E) [2ac Q_l(a) - (b+kappa_l) P_l(a)]` (Norrington's DARC manual, eq. 1.20/1.21; the
        bracket matches `Bsplines.setupBlochSurfaceMatrix`). With the exterior solutions `P = F + G K`,

            [ G - R bracket(G,G_Q) ] K = R bracket(F,F_Q) - F,

        where `2a R_il(E) = sum_k w_ik(a) w_lk(a) / (E_k-E) + delta_il buttle_i`. `buttle` holds, for every open channel, the
        contribution of the states that are not retained (`Rmatrix.computeButtleCorrection`). It is a required argument, since
        omitting it gives a `K` that is right at the poles and wrong between them.

        CLOSED CHANNELS need no boundary condition of their own as long as their functions vanish at `r = a`; their coupling to
        the open channels is contained in the poles. This holds well below the threshold of a closed channel and fails close
        to it, where its Rydberg states no longer fit into the box.

        `Zbar` is the (positive) residual charge of the ion. For a pure Coulomb problem `K = 0` at every energy, which is the
        test to apply to any change of this function.

        `K` is finite at the poles of R(E) as well, and `energy` may lie at a pole; see `Rmatrix.solveBoundaryRelation`.

        Raises an error if one of the given channels is closed. Returns `K::Matrix{Float64}`, in the order of `openIdx`.
"""
function computeKmatrix(energy::Float64, openIdx::Array{Int64,1}, channels::Array{Rmatrix.Channel,1},
                         poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                         primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64,
                         buttle::Array{Float64,1})
    ex = exteriorSolutions(energy, openIdx, channels, primitives, settings, Zbar)

    return( solveBoundaryRelation(energy, openIdx, ex, poleEnergies, amplitudes, primitives, buttle).K )
end


"""
`Rmatrix.exteriorBracket(P::Float64, Q::Float64, a::Float64, kappa::Int64, blochConstant::Float64)`
    ... evaluates `2ac Q - (b+kappa) P` for the two components at `r = a`; it vanishes for every eigenstate of the
        Bloch-corrected problem. A value::Float64 is returned.
"""
function exteriorBracket(P::Float64, Q::Float64, a::Float64, kappa::Int64, blochConstant::Float64)
    return( 2 * a * Defaults.getDefaults("speed of light: c") * Q  -  (blochConstant + kappa) * P )
end


"""
`Rmatrix.exteriorSolutions(energy::Float64, openIdx::Array{Int64,1}, channels::Array{Rmatrix.Channel,1},
                            primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64)`
    ... evaluates, for every open channel, the regular and irregular Coulomb functions `F, G` at `r = a`, their brackets
        `bF, bG` (`Rmatrix.exteriorBracket`), and the factor `norm = sqrt(q/(pi*epsilon))` that normalizes them on the energy
        scale. Raises an error if one of the channels is closed at `energy`. A `(F, G, bF, bG, norm)::NamedTuple` of vectors
        is returned.
"""
function exteriorSolutions(energy::Float64, openIdx::Array{Int64,1}, channels::Array{Rmatrix.Channel,1},
                            primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64)
    a = primitives.grid.tL[end];    b = settings.blochConstant
    F = Float64[];    G = Float64[];    bF = Float64[];    bG = Float64[];    norm = Float64[]
    for  i in openIdx
        kappa   = channels[i].kappa
        epsilon = energy - channels[i].thresholdEnergy
        epsilon <= 0.0   &&   error("Rmatrix.exteriorSolutions(): energy = $energy is below the threshold " *
                                    "$(channels[i].thresholdEnergy) of channel $i; the channel is closed and cannot be " *
                                    "matched to Coulomb functions of an open one.")
        # Z(r) = -r V(r) is +Zbar, but the charge has the sign of V(r) in the Coulomb functions: attractive is negative.
        pair = Continuum.coulombMatchingPair(a, Zbar, epsilon, kappa, Basics.subshell_l( Subshell(9, kappa) ), -Zbar)
        push!(F, pair.fu);    push!(bF, exteriorBracket(pair.fu, pair.fl, a, kappa, b))
        push!(G, pair.gu);    push!(bG, exteriorBracket(pair.gu, pair.gl, a, kappa, b))
        push!(norm, sqrt( pair.x / a / (pi*epsilon) ))
    end

    return( (F=F, G=G, bF=bF, bG=bG, norm=norm) )
end


"""
`Rmatrix.solveBoundaryRelation(energy::Float64, openIdx::Array{Int64,1}, exterior::NamedTuple, poleEnergies::Array{Float64,1},
                               amplitudes::Dict{Int64,Vector{Float64}}, primitives::Bsplines.Primitives, buttle::Array{Float64,1})`
    ... solves the R-matrix boundary relation, as given in `Rmatrix.computeKmatrix`, for the K-matrix at any `energy`, including the
        poles of R(E). `exterior` are the Coulomb functions of the open channels from `Rmatrix.exteriorSolutions`.

        R(E) is infinite at a pole E_p, but neither K nor the wave function is. For all poles within 1.0e-3 Ha of `energy`, the
        coefficient x_p of the wave function is therefore kept as an unknown of its own, and only the other poles are summed up in R'(E).
        With the brackets B = bF + bG K, the linear system

            (E_p-E) x_p - w_p B / 2a = 0,              [ G - R' bG ] K - sum_p w_p x_p = R' bF - F

        has finite coefficients everywhere. Without such poles, it is the ordinary relation for K.

        A pole that does not couple to any open channel has no width, and there is no solution at its energy itself; an error is
        raised in this case. A `(K, near, nearMixing)::NamedTuple` is returned with K for energy-normalized Coulomb functions, the
        indices of the poles close to `energy`, and their coefficients x_p (one row per pole, one column per open channel).
"""
function solveBoundaryRelation(energy::Float64, openIdx::Array{Int64,1}, exterior::NamedTuple, poleEnergies::Array{Float64,1},
                               amplitudes::Dict{Int64,Vector{Float64}}, primitives::Bsplines.Primitives, buttle::Array{Float64,1})
    length(openIdx) == length(buttle)  >  0   ||
        error("Rmatrix.solveBoundaryRelation(): $(length(openIdx)) open channels but $(length(buttle)) Buttle corrections are given; " *
              "one is needed for each of at least one open channel.")
    ex   = exterior;    a = primitives.grid.tL[end]
    W    = reduce( hcat, [ amplitudes[i]   for  i in openIdx ] )
    near = findall( en -> abs(en - energy) < 1.0e-3, poleEnergies );    far = setdiff(1:length(poleEnergies), near)
    R    = ( W[far,:]' * (W[far,:] ./ (poleEnergies[far] .- energy))  +  LinearAlgebra.Diagonal(buttle) ) / (2a)
    w    = W[near,:]

    # The unknowns are x_p for the poles nearby, followed by K; one column for each open channel.
    left     = [ LinearAlgebra.Diagonal(poleEnergies[near] .- energy)    (-w * LinearAlgebra.Diagonal(ex.bG) / (2a));
                 -w'    (LinearAlgebra.Diagonal(ex.G) - R * LinearAlgebra.Diagonal(ex.bG)) ]
    right    = [ w * LinearAlgebra.Diagonal(ex.bF) / (2a);    R * LinearAlgebra.Diagonal(ex.bF) - LinearAlgebra.Diagonal(ex.F) ]
    factors  = LinearAlgebra.lu(left; check=false)
    solution = LinearAlgebra.issuccess(factors)  ?  factors \ right  :  fill(NaN, size(right))
    all(isfinite, solution)   ||
        error("Rmatrix.solveBoundaryRelation(): no solution at energy = $energy, since it coincides with a pole that does not couple to " *
              "any open channel; choose a slightly different energy.")

    nNear = length(near)
    K     = LinearAlgebra.Diagonal(1 ./ ex.norm) * solution[nNear+1:end,:] * LinearAlgebra.Diagonal(ex.norm)

    return( (K=Matrix{Float64}(K), near=near, nearMixing=Matrix{Float64}(solution[1:nNear,:] * LinearAlgebra.Diagonal(ex.norm))) )
end
