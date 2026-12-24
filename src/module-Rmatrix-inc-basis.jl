
#####################################################################################################################
#####  The per-kappa Bloch-corrected continuum radial basis  #######################################################
#####################################################################################################################

"""
`Rmatrix.generateContinuumBasis(channels::Array{Rmatrix.Channel,1}, settings::Rmatrix.Settings, nm::Nuclear.Model,
                                 primitives::Bsplines.Primitives; orthogonalTo::Array{Orbital,1}=Orbital[])`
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

        ORTHOGONALITY TO THE TARGET.  With the orbitals `orthogonalTo`, usually `Rmatrix.occupiedTargetOrbitals(channels)`, the
        problem of each `kappa` is solved in the space orthogonal to the given orbitals of this `kappa`. This is needed for every
        many-electron target that has occupied orbitals of the same `kappa` as the free electron, such as an s wave on 1s^2: the
        Hamiltonian matrix assumes orthogonal orbitals. What is lost by this condition, the free electron in the given orbitals
        themselves, is returned by `Rmatrix.generateContinuumLadder` as additional bound-type CSF. Without `orthogonalTo`, the
        basis is that of the bare nucleus.

        Returns `basisDict::Dict{Int64,Basics.Eigen}`, keyed by `kappa`; `basisDict[kappa].values` and
        `.vectors` are the kept eigenvalues and B-spline-primitive eigenvectors, in ascending energy order,
        inheriting whatever order `Bsplines.diagonalizeLocalMatrixBloch` itself returns them in.
"""
function generateContinuumBasis(channels::Array{Rmatrix.Channel,1}, settings::Rmatrix.Settings, nm::Nuclear.Model,
                                 primitives::Bsplines.Primitives; orthogonalTo::Array{Orbital,1}=Orbital[])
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
        orbs        = [ orb   for  orb in orthogonalTo   if  orb.subshell.kappa == kappa ]
        length(orbs) > 0   &&   (blochMatrix = projectOutOrbitals(orbs, blochMatrix, overlap, primitives))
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


"""
`Rmatrix.occupiedTargetOrbitals(channels::Array{Rmatrix.Channel,1})`
    ... collects the orbitals that are occupied in at least one configuration of the targets of `channels`. All targets must share their
        orbitals: an error is raised if two targets have different orbitals of the same label, since the Hamiltonian matrix knows
        the orbitals by their labels only. An orbitals::Array{Orbital,1} is returned.
"""
function occupiedTargetOrbitals(channels::Array{Rmatrix.Channel,1})
    orbitals = Dict{Subshell,Orbital}()
    for  ch in channels,  conf in Rmatrix.uniqueTargetConfigurations(ch.targetLevel),  sh in keys(conf.subshells)
        orbital = ch.targetLevel.basis.orbitals[sh]
        if  !haskey(orbitals, sh)    orbitals[sh] = orbital;    continue    end
        other   = orbitals[sh];    n = min(length(other.P), length(orbital.P))
        other === orbital   ||   maximum(abs.(other.P[1:n] .- orbital.P[1:n])) < 1.0e-4   ||
            error("Rmatrix.occupiedTargetOrbitals(): the targets have different orbitals $sh; all target levels must be built from " *
                  "one common set of orbitals.")
    end

    return( [ orbitals[sh]   for  sh in Base.sort( collect(keys(orbitals)), lt=Base.isless ) ] )
end


"""
`Rmatrix.projectOutOrbitals(orbitals::Array{Orbital,1}, matrix::Array{Float64,2}, overlap::Array{Float64,2},
                            primitives::Bsplines.Primitives)`
    ... restricts a one-electron matrix of one kappa to the space orthogonal to the given orbitals, which must all have this kappa. With
        the B-spline coefficients `C` of the orbitals and the overlap matrix `S`, the matrix becomes `T' H T + shift * S C C' S`,
        where `T = 1 - C C' S`. Its eigenvectors are the solutions of the restricted problem and the given orbitals themselves; the
        `shift` puts the latter far below the negative continuum, so that they are discarded together with it.

        Raises an error if an orbital cannot be represented by the B-splines, i.e. if it was generated for another grid, or if the
        orbitals are not orthonormal. A matrix::Array{Float64,2} is returned.
"""
function projectOutOrbitals(orbitals::Array{Orbital,1}, matrix::Array{Float64,2}, overlap::Array{Float64,2},
                            primitives::Bsplines.Primitives)
    grid  = primitives.grid;    nsL = grid.nsL;    nsS = grid.nsS;    kappa = orbitals[1].subshell.kappa
    dropP, dropQ = Bsplines.boundaryDropCounts(kappa, grid)
    keep  = vcat( collect(dropP+1:nsL), collect(nsL+dropQ+1:nsL+nsS) )
    C     = zeros(nsL+nsS, length(orbitals))

    # The coefficients follow from the overlaps with the B-splines.
    project(spline, f) = sum( spline.bs[j-spline.lower+1] * f[j] * grid.wr[j]
                                                                       for  j = spline.lower:min(spline.upper, length(f)); init=0. )
    for  (i, orb) in enumerate(orbitals)
        b         = vcat( [ project(sp, orb.P)   for  sp in primitives.bsplinesL ],
                          [ project(sp, orb.Q)   for  sp in primitives.bsplinesS ] )
        C[keep,i] = overlap[keep,keep] \ b[keep]
    end
    deviation = maximum( abs.(C' * overlap * C - LinearAlgebra.I) )
    deviation > 1.0e-4   &&
        error("Rmatrix.projectOutOrbitals(): the B-spline representation of the orbitals $([orb.subshell for orb in orbitals]) deviates " *
              "by $deviation from orthonormality. The target orbitals must be orthonormal and generated on the grid of this calculation.")
    C     = C * inv( LinearAlgebra.cholesky( LinearAlgebra.Symmetric(C' * overlap * C) ).U )

    T     = LinearAlgebra.I - C * C' * overlap
    shift = -10 * Defaults.getDefaults("speed of light: c")^2

    return( T' * matrix * T  +  shift * overlap * C * C' * overlap )
end
