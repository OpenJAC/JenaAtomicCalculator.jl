
#####################################################################################################################
#####  The Bloch-corrected (N+1)-electron Hamiltonian matrix  ######################################################
#####################################################################################################################

"""
`Rmatrix.setupHamiltonianMatrix(symmetry::Basics.LevelSymmetry, channels::Array{Rmatrix.Channel,1},
                                 subshells::Array{Subshell,1}, continuumOrbitals::Dict{Subshell,Orbital},
                                 primitiveVectors::Dict{Subshell,Vector{Float64}}, csfs::Array{CsfR,1},
                                 settings::Rmatrix.Settings, nm::Nuclear.Model, primitives::Bsplines.Primitives)`
    ... assembles the Bloch-corrected (N+1)-electron Hamiltonian matrix of `symmetry` over the continuum CSF
        ladder of `Rmatrix.generateContinuumLadder`, whose five trailing arguments are exactly that function's
        own return values. The VOLUME term -- the ordinary kinetic+nuclear-attraction one-electron part and the
        Coulomb two-electron part, for every CSF pair, bound or continuum alike -- is built by JAC's own
        `Hamiltonian.setupMatrix`, reusing its threading, bucketing and radial-integral caching unchanged; this
        function assembles it a `ManyElectron.Basis` from `csfs`/`subshells` and the union of every channel's
        own target orbitals with `continuumOrbitals`, together with a Coulomb-only, no-QED default
        `ManyElectron.AsfSettings()` -- matching `Rmatrix.Settings`, which carries no interaction-type field of
        its own -- and with `settings.corePolarization`. The latter is negligible outside of the box.

        `RadialIntegrals.GrantIab`, which `Hamiltonian.setupMatrix` calls for the one-electron part, is a pure
        volume quadrature with NO boundary term -- its Hermiticity relies entirely on every orbital vanishing at
        the box edge, which `Rmatrix.generateContinuumLadder`'s continuum orbitals do NOT do by design. So a
        second, SPARSE pass adds the missing many-electron Bloch surface correction on top: for every CSF pair
        connected by a one-particle operator (`SpinAngular.OneParticleOperator(0, plus)`, the SAME coefficients
        `Hamiltonian.setupMatrix` itself computes for the volume term) whose two subshells are both
        continuum-ladder subshells, the correction adds `coeff.T * (v_a' * L(kappa) * v_b)`, where `L(kappa)` is
        `Bsplines.setupBlochSurfaceMatrix(kappa, settings.blochConstant, primitives)` -- the SAME, already-
        verified single-particle Bloch matrix Stage R-4 diagonalized against -- and `v_a`, `v_b` are the two
        orbitals' own generating primitive eigenvectors from `primitiveVectors`. A target-target or target-
        continuum pair gets no correction: a Rule-12-sized target orbital already satisfies `P(a) = Q(a) = 0`
        to the grid's own tabulated range, CHECKED below rather than assumed -- a target orbital whose P, Q are
        not already negligible at the grid's outer edge makes this function refuse outright, since silently
        omitting its surface term there would be a wrong number, not a missing feature.

        Diagonalizing the returned matrix and extracting the surface amplitudes are Stage R-7, NOT part of this
        function.

        Returns `matrix::Array{Float64,2}`, of dimension `length(csfs)`, in the CSF order `csfs` itself carries
        -- the SAME convention `Hamiltonian.setupMatrix`/`Hamiltonian.diagonalizeCiMatrix` already use, so the
        result is ready for `Basics.diagonalize` without any further reindexing.
"""
function setupHamiltonianMatrix(symmetry::Basics.LevelSymmetry, channels::Array{Rmatrix.Channel,1},
                                 subshells::Array{Subshell,1}, continuumOrbitals::Dict{Subshell,Orbital},
                                 primitiveVectors::Dict{Subshell,Vector{Float64}}, csfs::Array{CsfR,1},
                                 settings::Rmatrix.Settings, nm::Nuclear.Model, primitives::Bsplines.Primitives)
    length(csfs) == 0   &&   return( zeros(Float64, 0, 0) )

    for  csf  in  csfs
        LevelSymmetry(csf.J, csf.parity) == symmetry   ||
            error("Rmatrix.setupHamiltonianMatrix(): csfs must all carry the requested symmetry $symmetry; " *
                  "found $(LevelSymmetry(csf.J, csf.parity)) for one of them.")
    end

    grid = primitives.grid

    # (1) The Basis that Hamiltonian.setupMatrix needs: the union of every channel's own target orbitals with the
    #     continuum orbitals of the ladder.
    targetOrbitals = Dict{Subshell,Orbital}()
    for  ch  in  channels    merge!(targetOrbitals, ch.targetLevel.basis.orbitals)    end

    # A target orbital must already vanish at the grid's own outer edge, or the plain volume quadrature
    # GrantIab uses is missing a surface term this function does not correct for; see the docstring.
    for  (sh, orb)  in  targetOrbitals
        length(orb.P) < length(grid.r)   &&   continue
        if  abs(orb.P[end]) > 1.0e-6   ||   abs(orb.Q[end]) > 1.0e-6
            error("Rmatrix.setupHamiltonianMatrix(): target subshell $sh does not vanish at the grid's outer edge " *
                  "(P = $(orb.P[end]), Q = $(orb.Q[end])); a Bloch surface correction for a target-continuum or " *
                  "target-target pair would be needed here and is not implemented. Enlarge the atomic-structure " *
                  "box so this target orbital vanishes well inside the R-matrix boundary radius (Rule 12).")
        end
    end

    orbitals = merge(targetOrbitals, continuumOrbitals)
    basis    = ManyElectron.Basis(true, sum(csfs[1].occupation), subshells, csfs, Subshell[], orbitals)

    # (2) The ordinary volume-term matrix, via JAC's own CI machinery.
    asfSettings = ManyElectron.AsfSettings(ManyElectron.AsfSettings(), corePolarization=settings.corePolarization)
    xlc         = InteractionStrength.XLCache()
    matrix      = Hamiltonian.setupMatrix(symmetry, basis, nm, grid, asfSettings, xlc)

    # (3) The sparse many-electron Bloch surface correction, continuum-continuum pairs only.
    n           = length(csfs)
    blochMatrixOf = Dict{Int64,Array{Float64,2}}()
    for  r = 1:n,  s = r:n
        opa  = SpinAngular.OneParticleOperator(0, plus)
        waG1 = SpinAngular.computeCoefficients(opa, csfs[r], csfs[s], subshells)
        for  coeff  in  waG1
            (haskey(primitiveVectors, coeff.a)  &&  haskey(primitiveVectors, coeff.b))   ||   continue
            coeff.a.kappa == coeff.b.kappa   ||
                error("Rmatrix.setupHamiltonianMatrix(): a rank-0 one-particle coefficient connected subshells " *
                      "$(coeff.a) and $(coeff.b) of different kappa, which should be impossible.")
            bm = get!(blochMatrixOf, coeff.a.kappa) do
                     Bsplines.setupBlochSurfaceMatrix(coeff.a.kappa, settings.blochConstant, primitives)
                 end
            matrix[r,s] = matrix[r,s] + coeff.T * LinearAlgebra.dot(primitiveVectors[coeff.a], bm * primitiveVectors[coeff.b])
        end
    end

    return( matrix )
end
