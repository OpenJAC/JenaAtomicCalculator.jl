
#####################################################################################################################
#####  The per-kappa Bloch-corrected continuum radial basis  #######################################################
#####################################################################################################################

"""
`Rmatrix.generateContinuumBasis(channels::Array{Rmatrix.Channel,1}, settings::Rmatrix.Settings, nm::Nuclear.Model,
                                 primitives::Bsplines.Primitives)`
    ... builds the Bloch-corrected one-electron radial basis for the inner-region R-matrix method, ONCE PER
        DISTINCT `kappa` found among `channels` -- a channel list commonly repeats a `kappa` across several
        targets, and the basis for a given `kappa` depends on nothing channel-specific, so it is built once and
        shared rather than rebuilt per channel. For each distinct `kappa`, `Bsplines.setupLocalMatrix` is formed
        from the nuclear potential of `nm` on `primitives.grid`, the Bloch surface correction
        `Bsplines.setupBlochSurfaceMatrix(kappa, settings.blochConstant, primitives)` is added, and the result is
        diagonalized with `Bsplines.diagonalizeLocalMatrixBloch` -- the ONLY diagonalization in this module that
        keeps the outer-boundary splines rather than dropping them, since the R-matrix method wants the Bloch
        operator's own arbitrary boundary condition at `r = a`, not the ordinary box's `P(a) = Q(a) = 0`.

        Of the resulting spectrum, only the states from `Bsplines.findPositiveBranchStart` onward are kept -- this
        excludes the unphysical Dirac sea, following `Bsplines.diagonalizeLocalMatrixBloch`'s own verification in
        `tools/checkRmatrixBlochOperator.jl` -- and, among those, only the ones at or below
        `settings.continuumEnergyCutoff`; `settings.continuumEnergyCutoff == 0.` (the default) means NO cutoff,
        keeping every state on the positive branch. `settings.boundaryRadius`, when given, must agree with
        `primitives.grid.tL[end]` -- the true clamped box edge, NOT the Gauss-Legendre sample point
        `primitives.grid.r[end]`, exactly the distinction `Bsplines.setupBlochSurfaceMatrix`'s own docstring
        warns about -- or this function REFUSES rather than silently enforcing the Bloch boundary condition at
        the wrong radius.

        Returns `basisDict::Dict{Int64,Basics.Eigen}`, keyed by `kappa`; `basisDict[kappa].values` and
        `.vectors` are the kept eigenvalues and B-spline-primitive eigenvectors, in ascending energy order,
        inheriting whatever order `Bsplines.diagonalizeLocalMatrixBloch` itself returns them in.
"""
function generateContinuumBasis(channels::Array{Rmatrix.Channel,1}, settings::Rmatrix.Settings, nm::Nuclear.Model,
                                 primitives::Bsplines.Primitives)
    if  !isnothing(settings.boundaryRadius)  &&  !isapprox(primitives.grid.tL[end], settings.boundaryRadius, atol=1.0e-6)
        error("Rmatrix.generateContinuumBasis(): primitives's own box edge grid.tL[end] = $(primitives.grid.tL[end]) " *
              "does not match settings.boundaryRadius = $(settings.boundaryRadius); the Bloch boundary condition " *
              "would be enforced at the wrong radius. Build primitives for this boundaryRadius before calling this " *
              "function.")
    end

    kappas  = unique( [ch.kappa for ch in channels] )
    pot     = Nuclear.nuclearPotential(nm, primitives.grid)
    storage = Dict{String,Array{Float64,2}}()
    nsL     = primitives.grid.nsL;    nsS = primitives.grid.nsS
    oLL     = Bsplines.generateTTpMatrix!("LL-overlap", 0, primitives, storage)
    oSS     = Bsplines.generateTTpMatrix!("SS-overlap", 0, primitives, storage)
    overlap = zeros(nsL+nsS, nsL+nsS)
    overlap[1:nsL,1:nsL]                           = oLL
    overlap[nsL+1:nsL+nsS, nsL+1:nsL+nsS]          = oSS

    basisDict = Dict{Int64,Basics.Eigen}()
    for  kappa  in  kappas
        localMatrix = Bsplines.setupLocalMatrix(kappa, primitives, pot, storage)
        blochMatrix = localMatrix + Bsplines.setupBlochSurfaceMatrix(kappa, settings.blochConstant, primitives)
        eig         = Bsplines.diagonalizeLocalMatrixBloch(kappa, blochMatrix, overlap, primitives)
        startIdx    = Bsplines.findPositiveBranchStart(eig.values)
        keepIdx     = settings.continuumEnergyCutoff == 0.   ?   collect(startIdx:length(eig.values))   :
                      [i   for  i = startIdx:length(eig.values)   if  eig.values[i] <= settings.continuumEnergyCutoff]
        length(keepIdx) == 0   &&   error("Rmatrix.generateContinuumBasis(): kappa = $kappa keeps no state below " *
                                           "continuumEnergyCutoff = $(settings.continuumEnergyCutoff); check the " *
                                           "cutoff or the boundary radius.")
        basisDict[kappa] = Basics.Eigen( eig.values[keepIdx], eig.vectors[keepIdx] )
    end

    return( basisDict )
end
