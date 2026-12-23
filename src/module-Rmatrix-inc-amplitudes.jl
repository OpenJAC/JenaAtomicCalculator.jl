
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


"""
`Rmatrix.computeButtleCorrection(epsilon::Float64, kappa::Int64, basis::Basics.Eigen, primitives::Bsplines.Primitives,
                                 settings::Rmatrix.Settings, Znuc::Float64)`
    ... computes the part of the pole sum `sum_k w_k(a)^2 / (E_k-E)` that is missing because only finitely many states are
        retained. The missing high poles are taken from the zero-order ONE-ELECTRON problem in the nuclear potential, the same
        problem whose eigenstates `basis = basisDict[kappa]` (`Rmatrix.generateContinuumBasis`) carry the ladder: its complete
        sum follows from the exact regular solution at `r = a`, and the retained states are subtracted from it. `epsilon` is
        the kinetic energy of the free electron and `Znuc` the bare nuclear charge.

        That regular solution is `F + K0 G` in Coulomb functions of charge `Znuc`. `K0` (zero for a point nucleus) is not
        assumed but read from the retained eigenstates, which satisfy the boundary condition exactly at their own energies.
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
    phaseAt(en) = begin   p = pairAt(en);   atan( -exteriorBracket(p.fu, p.fl, a, kappa, b) / exteriorBracket(p.gu, p.gl, a, kappa, b) )   end

    i     = clamp( searchsortedlast(mids, epsilon), 1, length(mids)-1 )
    tails = Float64[]
    for  j in (i, i+1)
        p     = pairAt(mids[j])
        K0    = tan( (phaseAt(poles[j]) + phaseAt(poles[j+1])) / 2 )
        exact = 2a * (p.fu + K0*p.gu) / exteriorBracket(p.fu + K0*p.gu, p.fl + K0*p.gl, a, kappa, b)
        push!( tails, exact - sum( w.^2 ./ (basis.values .- mids[j]) ) )
    end
    buttle = tails[1] + (tails[2] - tails[1]) * (epsilon - mids[i]) / (mids[i+1] - mids[i])

    return( buttle )
end


"""
`Rmatrix.computeEnergyNormalizedMixing(energy::Float64, channelIdx::Int64, channels::Array{Rmatrix.Channel,1},
                                        poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                                        primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64,
                                        buttle::Float64)`
    ... computes the real, energy-normalized mixing coefficients `A_Ek` (DARC eq. 1.20/1.75, real K-matrix form) that express
        the single-channel continuum state at `energy` as `Psi_E = sum_k A_Ek Psi_k` over the inner-region eigenstates. With
        the boundary relation `P(a) = R(E) bracket(P,Q)(a)` of `Rmatrix.computeSingleChannelKmatrix`, one obtains for one
        open channel

            A_Ek = w_k(a) P(a) / [ (E_k-E) * 2a R(E) ],      P(a) = N (F(a) + K G(a)),

        where `2a R(E)` includes the `buttle` term (`Rmatrix.computeButtleCorrection`) and `N = sqrt(q/(pi*epsilon)) /
        sqrt(1+K^2)` is the energy normalization that `Continuum.matchAtRadius` uses for every continuum orbital in JAC.

        `A_Ek` is regular across a pole: `R(E)` and `1/(E_k-E)` both diverge there, but their ratio tends to `P(a)/w_k(a)`.
        This also means that near a pole `A_Ek` hardly depends on `K` or on `buttle`; the result must be tested between poles.

        Only the real, standing-wave form is given, which is sufficient for total cross sections; the complex `(1+iK)^-1`
        transform (DARC eq. 1.28) is needed for angle-resolved observables only and is not attempted.

        Returns `A::Vector{Float64}`, one entry per pole, in the order of `poleEnergies`.
"""
function computeEnergyNormalizedMixing(energy::Float64, channelIdx::Int64, channels::Array{Rmatrix.Channel,1},
                                        poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                                        primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64,
                                        buttle::Float64)
    w       = amplitudes[channelIdx]
    kappa   = channels[channelIdx].kappa
    l       = Basics.subshell_l( Subshell(9, kappa) )
    a       = primitives.grid.tL[end]
    epsilon = energy - channels[channelIdx].thresholdEnergy

    K = computeSingleChannelKmatrix(energy, channelIdx, channels, poleEnergies, amplitudes, primitives, settings, Zbar, buttle)

    pair = Continuum.coulombMatchingPair(a, Zbar, epsilon, kappa, l, -Zbar)
    q    = pair.x / a
    N    = sqrt( q / (pi*epsilon) ) / sqrt(1 + K^2)
    Pa   = N * (pair.fu + K*pair.gu)

    poleSum = sum( w[k]^2 / (poleEnergies[k] - energy)   for  k = 1:length(w) )  +  buttle

    A = [ w[k] * Pa / ( (poleEnergies[k] - energy) * poleSum )   for  k = 1:length(w) ]

    return( A )
end


"""
`Rmatrix.computeSingleChannelKmatrix(energy::Float64, channelIdx::Int64, channels::Array{Rmatrix.Channel,1},
                                      poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                                      primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64,
                                      buttle::Float64)`
    ... computes the single-channel K-matrix, the tangent of the non-Coulomb phase shift, at `energy` for exactly one open
        channel. It is derived from the R-matrix boundary relation `P(a) = R(E) [2ac Q(a) - (b+kappa) P(a)]` (Norrington's
        DARC manual, eq. 1.20/1.21; the bracket matches `Bsplines.setupBlochSurfaceMatrix`). With the exterior solution
        `P = F + K G` and `bracket` linear in `(P,Q)`,

            K = [ R(E) bracket(F,F_Q) - F(a) ] / [ G(a) - R(E) bracket(G,G_Q) ],

        where `2a R(E) = sum_k w_k(a)^2 / (E_k-E) + buttle` and `buttle` is the contribution of the states that are not
        retained (`Rmatrix.computeButtleCorrection`). It is a required argument, since omitting it gives a `K` that is right
        at the poles and wrong between them.

        `Zbar` is the (positive) residual charge of the ion. The Coulomb functions need the free electron's kinetic energy
        `energy - thresholdEnergy`, not the total energy of the pole sum. For a pure Coulomb problem `K = 0` at every energy,
        which is the test to apply to any change of this function.

        Raises an error if `energy` lies within `1.0e-6` of a pole, if the channel is closed at `energy`, or if the matching
        denominator vanishes, i.e. if the phase shift is exactly `pi/2`. Returns `K::Float64`.
"""
function computeSingleChannelKmatrix(energy::Float64, channelIdx::Int64, channels::Array{Rmatrix.Channel,1},
                                      poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                                      primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64,
                                      buttle::Float64)
    w     = amplitudes[channelIdx]
    kappa = channels[channelIdx].kappa
    l     = Basics.subshell_l( Subshell(9, kappa) )
    a     = primitives.grid.tL[end]
    b     = settings.blochConstant

    minimum( abs.(poleEnergies .- energy) ) < 1.0e-6   &&
        error("Rmatrix.computeSingleChannelKmatrix(): energy = $energy lies within 1.0e-6 of a pole; " *
              "the R-matrix sum is singular there by construction.")

    epsilon = energy - channels[channelIdx].thresholdEnergy
    epsilon <= 0.0   &&
        error("Rmatrix.computeSingleChannelKmatrix(): energy = $energy is below channel $channelIdx's own " *
              "threshold $(channels[channelIdx].thresholdEnergy) -- the channel is closed there, and the exterior " *
              "Coulomb-function matching this function builds on is only meaningful for an open channel.")

    R = ( sum( w[k]^2 / (poleEnergies[k] - energy)   for  k = 1:length(w) ) + buttle )  /  (2*a)

    # Z(r) = -r V(r) is +Zbar, but the charge has the sign of V(r) in the Coulomb functions: attractive is negative.
    pair = Continuum.coulombMatchingPair(a, Zbar, epsilon, kappa, l, -Zbar)

    numerator   = R * exteriorBracket(pair.fu, pair.fl, a, kappa, b) - pair.fu
    denominator = pair.gu - R * exteriorBracket(pair.gu, pair.gl, a, kappa, b)

    abs(denominator) < 1.0e-13   &&
        error("Rmatrix.computeSingleChannelKmatrix(): the exterior matching denominator vanishes at energy = " *
              "$energy -- the extra phase shift is exactly pi/2 here, and K itself diverges.")

    return( numerator / denominator )
end


"""
`Rmatrix.exteriorBracket(P::Float64, Q::Float64, a::Float64, kappa::Int64, blochConstant::Float64)`
    ... evaluates `2ac Q - (b+kappa) P` for the two components at `r = a`; it vanishes for every eigenstate of the
        Bloch-corrected problem. A value::Float64 is returned.
"""
function exteriorBracket(P::Float64, Q::Float64, a::Float64, kappa::Int64, blochConstant::Float64)
    return( 2 * a * Defaults.getDefaults("speed of light: c") * Q  -  (blochConstant + kappa) * P )
end
