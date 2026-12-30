
"""
`module  JAC.Rmatrix`
    ... a submodel of JAC that builds the (N+1)-electron INNER-REGION basis of the B-spline R-matrix method --
        a shared, PROCESS-AGNOSTIC engine that couples a set of target ASF levels to a scattering electron's
        partial waves inside a sphere of radius `a`, adds the Bloch surface operator that makes the resulting
        Hamiltonian Hermitian for an arbitrary boundary logarithmic derivative, and diagonalizes it to give the
        channel-coupled eigenstates and their surface amplitudes at `r = a`.

        THIS MODULE KNOWS NOTHING ABOUT ANY PARTICULAR OBSERVABLE. A photoionization driver
        (`PhotoIonizationRmatrix`, not yet started) consumes its eigenstates through a dipole operator onto a
        bound initial state; an electron-impact-excitation driver, if one is ever built, would instead hand the
        same eigenstates to an outer-region propagator for a K/S-matrix. This split mirrors how RMATRX, DARC and
        BSR themselves keep one inner-region stage shared by both kinds of calculation -- it is the field's own
        architecture, not a JAC invention.

        STATUS, 23-Dec-2026 -- UNDER CONSTRUCTION, STAGES R-1 THROUGH R-9 (data model, channel determination,
        channel-CSF generation, the Bloch surface operator, the per-kappa continuum radial basis, the
        per-(channel,basis-state) CSF ladder, the Bloch-corrected Hamiltonian matrix, and the surface-
        amplitude extraction; the K-matrix, energy-normalized mixing) IN PLACE. Argued, planned and recorded in `internal/maintainance/b26.11` before
        a single line of this file was written. WHAT EXISTS: `Rmatrix.Channel`/`Rmatrix.Settings` (Stage
        R-1); `Rmatrix.determineChannels` (Stage R-2a), which applies the angular-momentum triangle/parity
        rule to decide which (targetLevel,kappa) pairs reach a given total symmetry and assigns each survivor
        a placeholder continuum subshell; `Rmatrix.generateChannelCsfs` (Stage R-2b), which extends EVERY
        unique configuration of each channel's own target (not only its dominant CSF) by one electron in
        that channel's SINGLE placeholder subshell, giving an illustrative (N+1)-electron CSF list -- used
        for Stage R-2a/R-2b's own testing, superseded for a real build by Stage R-5 below; `Bsplines.
        setupBlochSurfaceMatrix`/`Bsplines.diagonalizeLocalMatrixBloch` (Stage R-3, additive to
        `module-Bsplines.jl`, not here), the Hermiticity-restoring surface term for an arbitrary boundary
        logarithmic derivative; `Rmatrix.generateContinuumBasis` (Stage R-4), which builds that Bloch-
        corrected one-electron radial basis ONCE PER DISTINCT kappa among a channel list -- shared by every
        channel using it, not rebuilt per channel -- keeping every state from `Bsplines.
        findPositiveBranchStart` up to `settings.continuumEnergyCutoff`; `Rmatrix.generateContinuumLadder`
        (Stage R-5), which expands each channel's SINGLE placeholder subshell into one DISTINCT subshell PER
        RETAINED basis state of Stage R-4's own continuum basis, converts each kept eigenvector into a real,
        normalized `Radial.Orbital` (`Bsplines.generateOrbitalFromVector`, with `canonicalize=false` -- fixed
        22-Dec-2026, so its sign always matches the continuum orbital's own generating `primitiveVectors`
        entry), and regenerates the channel-type CSF list over this expanded subshell set -- the ladder a
        real Hamiltonian build actually consumes; `Rmatrix.setupHamiltonianMatrix` (Stage R-6), which builds
        the ordinary CI volume-term matrix over that ladder by reusing `Hamiltonian.setupMatrix` unchanged,
        then adds the SPARSE many-electron Bloch surface correction `Hamiltonian.setupMatrix`'s own
        `RadialIntegrals.GrantIab` is missing by construction -- continuum-continuum CSF pairs only, built
        from the SAME `SpinAngular` one-particle coefficients and the SAME Stage-R3 Bloch matrix, contracted
        against the retained primitive eigenvectors; it REFUSES if a target orbital does not already vanish
        at the grid's outer edge, rather than silently omitting its own surface term; `Rmatrix.
        extractSurfaceAmplitudes` (Stage R-7), which takes a CALLER-SUPPLIED diagonalization of that matrix
        (plain `Basics.diagonalize`, no R-matrix-specific wrapper needed for pure linear algebra) and sums,
        per channel and per pole, each CSF's CI coefficient against its own continuum subshell's EXACT
        boundary value `P(a) = primitiveVectors[sh][nsL]` -- the clamped-B-spline identity that the last
        large-component spline equals exactly 1 at `r = a`, every other spline exactly 0 there. For
        many-electron targets, the basis is made orthogonal to the occupied target orbitals (`orthogonalTo` in
        `Rmatrix.generateContinuumBasis`, 24-Dec-2026), and the ladder adds the bound-type CSF that this condition removes;
        for an s wave on Li^+ 1s^2 it reproduces the relativistic Hartree-Fock energy of 2s to 1e-5 Ha. Stage
        R-8/R-9 add the outer-region matching for any number of open channels: `Rmatrix.computeKmatrix`,
        `Rmatrix.computeEnergyNormalizedMixing` and the Buttle correction `Rmatrix.computeButtleCorrection`
        both need. Target levels with configuration mixing
        are supported since 30-Dec-2026, if all levels built from the same CSF are given (`Rmatrix.checkMixedTargetLevels`).
        WHAT DOES NOT EXIST YET: further correlation CSF for many-electron targets, targets
        with individually optimized orbitals (all targets must share one set), and closed channels close to threshold.

        SCOPE, STATED SO IT IS NOT MISREAD LATER: this module and its planned companion
        `PhotoIonizationRmatrix` are bounded to PHOTOIONIZATION rate coefficients. Electron-impact excitation,
        electron-impact ionization, and the outer-region propagator (`RmatrixOuter`, see b26.11 section 4)
        are explicitly DEFERRED, not merely unbuilt -- do not extend this module toward them without asking
        first.
"""
module Rmatrix


using  LinearAlgebra, ..AngularMomentum, ..Basics, ..Bsplines, ..Continuum, ..Defaults, ..Hamiltonian,
       ..InteractionStrength, ..ManyElectron, ..Nuclear, ..Radial, ..RadialIntegrals, ..SpinAngular


"""
`struct  Rmatrix.Channel`
    ... defines a type for one scattering channel of the inner-region basis: a target ASF level coupled to one
        partial wave of the free (N+1)-th electron, inside the boundary radius `a`.

    + targetLevel           ::Level        ... The (N)-electron target level this channel is built on.
    + kappa                 ::Int64        ... Relativistic angular quantum number of the free electron in this channel.
    + continuumSubshell      ::Subshell     ... Placeholder subshell label for the free electron's own B-spline expansion
                                                inside `a`, following the same `Subshell(1000+k, kappa)` convention
                                                `PhotoIonizationPseudostates` already uses for its own pseudostate ladder.
    + thresholdEnergy          ::Float64      ... Energy of `targetLevel` [a.u.] -- the energy above which this channel is open.
"""
struct  Channel
    targetLevel              ::Level
    kappa                    ::Int64
    continuumSubshell        ::Subshell
    thresholdEnergy          ::Float64
end


"""
`Rmatrix.Channel()`
    ... constructor for an `empty` instance of Rmatrix.Channel; a channel::Channel is returned.
"""
function Channel()
    Channel( Level(), 0, Subshell(1000, -1), 0. )
end


# `Base.show(io::IO, channel::Rmatrix.Channel)`  ... prepares a proper printout of channel.
function Base.show(io::IO, channel::Rmatrix.Channel)
    println(io, "targetLevel:         $(channel.targetLevel)  ")
    println(io, "kappa:               $(channel.kappa)  ")
    println(io, "continuumSubshell:   $(channel.continuumSubshell)  ")
    println(io, "thresholdEnergy:     $(channel.thresholdEnergy)  ")
end


"""
`struct  Rmatrix.Settings`
    ... defines a type for the numerical settings of the inner-region R-matrix basis -- the boundary radius,
        the partial waves of the free electron to include as channels, the Bloch surface-operator constant, and
        how many continuum basis states are kept per channel.

    + boundaryRadius          ::Union{Nothing,Float64}   ... The R-matrix radius `a` [a.u.]; `nothing` leaves it to be
                                                              derived automatically from the target orbitals, following
                                                              the same Rule-12 box-matching reasoning JAC already applies
                                                              to an ordinary continuum box -- NOT YET IMPLEMENTED.
    + kappaList                ::Array{Int64,1}           ... Partial waves of the free electron to build channels for.
    + blochConstant            ::Float64                  ... The fixed logarithmic-derivative constant `b` the Bloch
                                                              operator enforces at `r = a`; the standard R-matrix choice
                                                              is `b = 0`.
    + continuumEnergyCutoff   ::Float64                  ... Upper energy [Hartree] a Bloch-corrected continuum basis
                                                              state (`Rmatrix.generateContinuumBasis`) may have and still
                                                              be kept; 0. (the default) means NO cutoff -- every state on
                                                              the positive branch (`Bsplines.findPositiveBranchStart`,
                                                              i.e. everything but the unphysical Dirac sea) is kept.
    + corePolarization        ::CorePolarization         ... Polarization of the closed core by the valence electrons in the
                                                              Hamiltonian matrix, see InteractionStrength.corePolarization; the
                                                              target levels must be generated with the same values.
    + printBefore              ::Bool                     ... True, if a summary is to be printed before the computation starts.
"""
struct  Settings
    boundaryRadius            ::Union{Nothing,Float64}
    kappaList                 ::Array{Int64,1}
    blochConstant              ::Float64
    continuumEnergyCutoff      ::Float64
    corePolarization           ::CorePolarization
    printBefore                ::Bool
end


"""
`Rmatrix.Settings()`
    ... constructor for an `empty` instance of Rmatrix.Settings; a settings::Settings is returned.
"""
function Settings()
    Settings( nothing, Int64[-1, 1], 0., 0., CorePolarization(), false )
end


"""
`Rmatrix.Settings(set::Rmatrix.Settings;
                   boundaryRadius::Union{Nothing,Float64}=nothing,          kappaList::Union{Nothing,Array{Int64,1}}=nothing,
                   blochConstant::Union{Nothing,Float64}=nothing,           continuumEnergyCutoff::Union{Nothing,Float64}=nothing,
                   corePolarization::Union{Nothing,CorePolarization}=nothing,   printBefore::Union{Nothing,Bool}=nothing)`

    ... keyword copy-constructor for re-defining selected values of a settings::Rmatrix.Settings; a settings::Settings
        is returned.
"""
function Settings(set::Rmatrix.Settings;
    boundaryRadius::Union{Nothing,Float64}=nothing,              kappaList::Union{Nothing,Array{Int64,1}}=nothing,
    blochConstant::Union{Nothing,Float64}=nothing,                continuumEnergyCutoff::Union{Nothing,Float64}=nothing,
    corePolarization::Union{Nothing,CorePolarization}=nothing,    printBefore::Union{Nothing,Bool}=nothing)

    if  isnothing(boundaryRadius)          boundaryRadiusx         = set.boundaryRadius          else   boundaryRadiusx         = boundaryRadius          end
    if  isnothing(kappaList)               kappaListx              = set.kappaList               else   kappaListx              = kappaList               end
    if  isnothing(blochConstant)           blochConstantx          = set.blochConstant           else   blochConstantx          = blochConstant           end
    if  isnothing(continuumEnergyCutoff)   continuumEnergyCutoffx  = set.continuumEnergyCutoff   else   continuumEnergyCutoffx  = continuumEnergyCutoff   end
    if  isnothing(corePolarization)        corePolarizationx       = set.corePolarization        else   corePolarizationx       = corePolarization        end
    if  isnothing(printBefore)             printBeforex            = set.printBefore             else   printBeforex            = printBefore             end

    Settings( boundaryRadiusx, kappaListx, blochConstantx, continuumEnergyCutoffx, corePolarizationx, printBeforex )
end


# `Base.show(io::IO, settings::Rmatrix.Settings)`  ... prepares a proper printout of settings.
function Base.show(io::IO, settings::Rmatrix.Settings)
    println(io, "boundaryRadius:          $(settings.boundaryRadius)  ")
    println(io, "kappaList:               $(settings.kappaList)  ")
    println(io, "blochConstant:           $(settings.blochConstant)  ")
    println(io, "continuumEnergyCutoff:   $(settings.continuumEnergyCutoff)  ")
    println(io, "corePolarization:        $(settings.corePolarization)  ")
    println(io, "printBefore:             $(settings.printBefore)  ")
end

include("module-Rmatrix-inc-channels.jl")
include("module-Rmatrix-inc-basis.jl")
include("module-Rmatrix-inc-ladder.jl")
include("module-Rmatrix-inc-hamiltonian.jl")
include("module-Rmatrix-inc-amplitudes.jl")

end # module
