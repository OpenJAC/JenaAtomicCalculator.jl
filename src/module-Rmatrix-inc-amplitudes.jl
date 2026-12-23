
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
`Rmatrix.computeSingleChannelKmatrix(energy::Float64, channelIdx::Int64, channels::Array{Rmatrix.Channel,1},
                                      poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                                      primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64)`
    ... computes the single-channel K-matrix (the tangent of the extra, non-Coulomb phase shift) at `energy`, for a
        calculation with exactly ONE channel open and none closed. Re-derived directly from the R-matrix boundary
        relation `P(a) = R(E) [2ac Q(a) - (b+kappa) P(a)]` (Norrington's DARC manual, eq. 1.20/1.21, whose own
        conventions already match `Bsplines.setupBlochSurfaceMatrix`'s `Q(a)/P(a) = (b+kappa)/(2ac)` exactly) rather
        than from that source's multichannel `X`/`K` matrix indexing, whose transcription left real ambiguity for the
        case of two or more channels. Writing `bracket(P,Q) = 2ac Q(a) - (b+kappa) P(a)` and `P = F + K G` for the
        exterior (r>a) solution, linearity of the bracket in `(P,Q)` gives

            K = [ R(E) bracket(F,F_Q) - F(a) ] / [ G(a) - R(E) bracket(G,G_Q) ]

        with `R(E) = (1/2a) sum_k w_k(a)^2 / (E_k-E)` built from `amplitudes[channelIdx]` and `poleEnergies`, and
        `F, F_Q, G, G_Q` the regular/irregular Dirac-Coulomb reference solutions and their small components at `r=a`,
        read from `Continuum.coulombMatchingPair`. That call needs the free ELECTRON's own kinetic energy, `energy -
        channels[channelIdx].thresholdEnergy` -- NOT the total (N+1)-electron `energy` the pole sum itself runs on --
        exactly as `PhotoIonizationRmatrix.computeCrossSections` already forms its own `omega` the same way; passing
        `energy` unchanged to `coulombMatchingPair` sends a many-electron energy into a single-electron asymptotic
        formula and fails outright (`q^2 < 0`) the moment the two differ by more than the free electron's own
        kinetic energy. `K` is independent of any common rescaling of `F` and `G` together, so the result does not
        depend on which energy-normalization convention that pair happens to carry.

        This is a PHASE-SHIFT diagnostic only -- it says nothing yet about the absolute, energy-normalized amplitude
        a photoionization cross section needs; that is left to a later stage. Raises an error if `energy` lies within
        `1.0e-6` of a pole (the sum is singular there by construction), if `energy` is below the channel's own
        threshold (the channel is closed, and the exterior matching this builds on is only meaningful when open), or
        if the exterior matching denominator vanishes (the extra phase shift is exactly `pi/2` at that energy).
        Returns `K::Float64`.
"""
function computeSingleChannelKmatrix(energy::Float64, channelIdx::Int64, channels::Array{Rmatrix.Channel,1},
                                      poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                                      primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64)
    w     = amplitudes[channelIdx]
    kappa = channels[channelIdx].kappa
    l     = Basics.subshell_l( Subshell(9, kappa) )
    a     = primitives.grid.tL[end]
    α     = Defaults.getDefaults("alpha");   wc = 1/α
    b     = settings.blochConstant

    minimum( abs.(poleEnergies .- energy) ) < 1.0e-6   &&
        error("Rmatrix.computeSingleChannelKmatrix(): energy = $energy lies within 1.0e-6 of a pole; " *
              "the R-matrix sum is singular there by construction.")

    epsilon = energy - channels[channelIdx].thresholdEnergy
    epsilon <= 0.0   &&
        error("Rmatrix.computeSingleChannelKmatrix(): energy = $energy is below channel $channelIdx's own " *
              "threshold $(channels[channelIdx].thresholdEnergy) -- the channel is closed there, and the exterior " *
              "Coulomb-function matching this function builds on is only meaningful for an open channel.")

    R = sum( w[k]^2 / (poleEnergies[k] - energy)   for  k = 1:length(w) )   / (2*a)

    pair = Continuum.coulombMatchingPair(a, Zbar, epsilon, kappa, l, Zbar)

    bracket(P, PQ) = 2*a*wc*PQ - (b + kappa)*P

    numerator   = R * bracket(pair.fu, pair.fl) - pair.fu
    denominator = pair.gu - R * bracket(pair.gu, pair.gl)

    abs(denominator) < 1.0e-13   &&
        error("Rmatrix.computeSingleChannelKmatrix(): the exterior matching denominator vanishes at energy = " *
              "$energy -- the extra phase shift is exactly pi/2 here, and K itself diverges.")

    return( numerator / denominator )
end


"""
`Rmatrix.computeEnergyNormalizedMixing(energy::Float64, channelIdx::Int64, channels::Array{Rmatrix.Channel,1},
                                        poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                                        primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64)`
    ... computes the real, energy-normalized mixing coefficients `A_Ek` (DARC eq. 1.20/1.75, real K-matrix form)
        that express the PHYSICAL, energy-normalized single-channel continuum state at `energy` as `Psi_E =
        sum_k A_Ek Psi_k` over Stage R-6/R-7's own CI eigenstates -- the quantity Stage R-8's K-matrix alone
        does not give. Re-derived from the SAME trusted boundary relation `P(a) = R(E) bracket(P,Q)(a)` Stage
        R-8 builds on: since that relation gives `bracket(P,Q)(a) = P(a)/R(E)` directly, DARC's own `A_Ek =
        [1/2a(E_k-E)] sum_i w_ik(a) bracket(P,Q)_i(a)` collapses, for one channel, to

            A_Ek = w_k(a) P(a) / [ (E_k-E) * 2a R(E) ]

        with `P(a) = N (F(a) + K G(a))`, `K` taken from `Rmatrix.computeSingleChannelKmatrix` (reused, not
        re-derived -- its own guard clauses, near a pole or below threshold, therefore apply here too), and `N
        = cos(atan(K)) sqrt(q/(pi*epsilon)) = sqrt(q/(pi*epsilon)) / sqrt(1+K^2)` -- the SAME energy-
        normalization convention `Continuum.matchAtRadius` already uses for any continuum orbital JAC builds
        (`q` read off `pair.x/a` rather than recomputed), so this needs no reconciliation with DARC's own
        cross-section prefactor at all (see Stage R-8's closing note in `b26.11`).

        REGULAR ACROSS A POLE BY CONSTRUCTION, not merely by luck: both `R(E)` and the `1/(E_k-E)` weight
        diverge as `energy -> poleEnergies[k]`, but their RATIO does not -- `2a R(E) ~ w_k(a)^2/
        (poleEnergies[k]-energy)` dominates the sum near that pole, so `A_Ek -> P(a)/w_k(a)`, finite. Checked
        numerically (approaching from both sides), not merely asserted; see `b26.11`.

        ONLY THE REAL, STANDING-WAVE FORM is given here -- sufficient for the TOTAL (angle-integrated)
        photoionization cross sections `PhotoIonizationRmatrix.jl` computes. The complex `(1+iK)^-1`
        "minus"-state transform (DARC eq. 1.28), needed only for angle- or polarization-resolved observables,
        is explicitly NOT attempted; do not extend this function toward it without asking first.

        Returns `A::Vector{Float64}`, one entry per pole, in `poleEnergies`'s own order -- NOT yet wired into
        any cross-section formula; that is left to a later stage.
"""
function computeEnergyNormalizedMixing(energy::Float64, channelIdx::Int64, channels::Array{Rmatrix.Channel,1},
                                        poleEnergies::Array{Float64,1}, amplitudes::Dict{Int64,Vector{Float64}},
                                        primitives::Bsplines.Primitives, settings::Rmatrix.Settings, Zbar::Float64)
    w       = amplitudes[channelIdx]
    kappa   = channels[channelIdx].kappa
    l       = Basics.subshell_l( Subshell(9, kappa) )
    a       = primitives.grid.tL[end]
    epsilon = energy - channels[channelIdx].thresholdEnergy

    K = computeSingleChannelKmatrix(energy, channelIdx, channels, poleEnergies, amplitudes, primitives, settings, Zbar)

    pair = Continuum.coulombMatchingPair(a, Zbar, epsilon, kappa, l, Zbar)
    q    = pair.x / a
    N    = sqrt( q / (pi*epsilon) ) / sqrt(1 + K^2)
    Pa   = N * (pair.fu + K*pair.gu)

    denomSum = sum( w[k]^2 / (poleEnergies[k] - energy)   for  k = 1:length(w) )

    A = [ w[k] * Pa / ( (poleEnergies[k] - energy) * denomSum )   for  k = 1:length(w) ]

    return( A )
end
