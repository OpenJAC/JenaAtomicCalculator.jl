
"""
`module  JAC.PhotoIonizationRmatrix`
    ... a submodel of JAC that computes photoionization cross sections from `Rmatrix.jl`'s inner-region
        B-spline R-matrix engine: a dipole matrix element from a bound initial level to every retained
        inner-region pole, converted to a cross section via a DENSITY-OF-STATES approximation rather than
        true R-matrix outer-region (Coulomb-function) energy normalization.

        STATUS, 22-Dec-2026 -- FIRST VERSION, A DELIBERATE SIMPLIFICATION, NOT YET A RESONANCE-RESOLVED
        R-MATRIX CROSS SECTION. `Rmatrix.jl` stops at eigenstates and their surface amplitudes (Stage R-7);
        the genuinely correct next step -- matching the single-channel R-matrix `R_ii(E) = sum_k w_ik^2 /
        (2a(E_k-E))` to the outer asymptotic Coulomb functions, giving a SMOOTH, resonance-resolving cross
        section at any continuous energy -- needs a matching formula verified against a primary source
        (Burke's R-matrix theory book, or the Froese Fischer & Zatsarinny paper already used for the Bloch
        operator), which has NOT been done here. This module instead treats every retained pole as a
        BOX-NORMALIZED discrete state (exactly what it is, by construction) and converts its dipole
        oscillator strength into a cross section using the LOCAL POLE SPACING as the density of states --
        the same convention JAC already uses for its other box-discretized continuum modules
        (`PhotoIonizationPseudostates`, `MultiPhotonIonization`). This is ACCURATE far from resonances, for a
        ladder dense enough that the local spacing resolves the smooth background, and WRONG at a resonance,
        where it gives sharp box-contaminated spikes rather than the true Lorentzian/Fano profile. Do not
        read a spike in this module's output as a resonance's true width or height. The true R-matrix
        normalization is deferred (`b26.11`), not abandoned -- do not silently drop this caveat if this
        module is ever extended.

        THIS MODULE REUSES `PhotoEmission.amplitudeAndCancellation`'s EXISTING, BASIS-AGNOSTIC dipole engine
        UNCHANGED: a pole is simply a `ManyElectron.Level` built directly from `Rmatrix.setupHamiltonianMatrix`'s
        own `Basis` and one CI eigenvector (`Hamiltonian.performCI`'s own pattern, without the per-symmetry-
        block re-embedding that function needs and this one does not). No `BiOrthogonal` step is applied: the
        ladder's own target orbitals must already be IDENTICAL to whatever the initial bound level's
        calculation used for the same subshells, or the dipole matrix element is silently wrong -- the
        caller's responsibility, exactly as for ordinary `PhotoIonization` when `calcBiorthogonal=false`.
"""
module PhotoIonizationRmatrix


using  ..Basics, ..Bsplines, ..Defaults, ..ManyElectron, ..Nuclear, ..PhotoEmission, ..Radial, ..Rmatrix


"""
`struct  PhotoIonizationRmatrix.Settings`
    ... defines a type for the numerical settings of an R-matrix photoionization cross-section computation.

    + boundaryRadius          ::Union{Nothing,Float64}   ... The R-matrix radius `a` [a.u.]; `nothing` leaves it to
                                                              `Rmatrix.generateContinuumBasis`'s own default handling.
    + kappaList                ::Array{Int64,1}           ... Partial waves of the free electron to build channels for.
    + blochConstant            ::Float64                  ... The Bloch surface-operator constant `b`; `Rmatrix.
                                                              Settings`'s own default (`b = 0`) is the standard choice.
    + continuumEnergyCutoff   ::Float64                  ... Upper energy [Hartree] a retained continuum basis state
                                                              may have; 0. (the default) means NO cutoff.
    + multipole                ::Basics.EmMultipole       ... The radiation multipole, `Basics.E1` by default.
    + printBefore              ::Bool                     ... True, if a summary is to be printed before the computation starts.
"""
struct  Settings
    boundaryRadius            ::Union{Nothing,Float64}
    kappaList                 ::Array{Int64,1}
    blochConstant              ::Float64
    continuumEnergyCutoff      ::Float64
    multipole                  ::Basics.EmMultipole
    printBefore                ::Bool
end


"""
`PhotoIonizationRmatrix.Settings()`
    ... constructor for an `empty` instance of PhotoIonizationRmatrix.Settings; a settings::Settings is returned.
"""
function Settings()
    Settings( nothing, Int64[-1, 1], 0., 0., Basics.E1, false )
end


"""
`PhotoIonizationRmatrix.Settings(set::PhotoIonizationRmatrix.Settings;
                   boundaryRadius::Union{Nothing,Float64}=nothing,          kappaList::Union{Nothing,Array{Int64,1}}=nothing,
                   blochConstant::Union{Nothing,Float64}=nothing,           continuumEnergyCutoff::Union{Nothing,Float64}=nothing,
                   multipole::Union{Nothing,Basics.EmMultipole}=nothing,    printBefore::Union{Nothing,Bool}=nothing)`

    ... keyword copy-constructor for re-defining selected values of a settings::PhotoIonizationRmatrix.Settings;
        a settings::Settings is returned.
"""
function Settings(set::PhotoIonizationRmatrix.Settings;
    boundaryRadius::Union{Nothing,Float64}=nothing,              kappaList::Union{Nothing,Array{Int64,1}}=nothing,
    blochConstant::Union{Nothing,Float64}=nothing,                continuumEnergyCutoff::Union{Nothing,Float64}=nothing,
    multipole::Union{Nothing,Basics.EmMultipole}=nothing,         printBefore::Union{Nothing,Bool}=nothing)

    if  isnothing(boundaryRadius)          boundaryRadiusx         = set.boundaryRadius          else   boundaryRadiusx         = boundaryRadius          end
    if  isnothing(kappaList)               kappaListx              = set.kappaList               else   kappaListx              = kappaList               end
    if  isnothing(blochConstant)           blochConstantx          = set.blochConstant           else   blochConstantx          = blochConstant           end
    if  isnothing(continuumEnergyCutoff)   continuumEnergyCutoffx  = set.continuumEnergyCutoff   else   continuumEnergyCutoffx  = continuumEnergyCutoff   end
    if  isnothing(multipole)               multipolex              = set.multipole               else   multipolex              = multipole               end
    if  isnothing(printBefore)             printBeforex            = set.printBefore             else   printBeforex            = printBefore             end

    Settings( boundaryRadiusx, kappaListx, blochConstantx, continuumEnergyCutoffx, multipolex, printBeforex )
end


# `Base.show(io::IO, settings::PhotoIonizationRmatrix.Settings)`  ... prepares a proper printout of settings.
function Base.show(io::IO, settings::PhotoIonizationRmatrix.Settings)
    println(io, "boundaryRadius:          $(settings.boundaryRadius)  ")
    println(io, "kappaList:               $(settings.kappaList)  ")
    println(io, "blochConstant:           $(settings.blochConstant)  ")
    println(io, "continuumEnergyCutoff:   $(settings.continuumEnergyCutoff)  ")
    println(io, "multipole:               $(settings.multipole)  ")
    println(io, "printBefore:             $(settings.printBefore)  ")
end


"""
`struct  PhotoIonizationRmatrix.CrossSection`
    ... one computed R-matrix photoionization cross section, at one retained pole's own photon energy.

    + photonEnergy    ::Float64            ... Photon energy [Hartree] = this pole's energy minus the initial level's.
    + crossSection    ::Basics.EmProperty  ... Cross section [a.u.] in the Coulomb and Babushkin gauges, via the
                                               density-of-states approximation this module's own docstring describes.
"""
struct  CrossSection
    photonEnergy      ::Float64
    crossSection      ::Basics.EmProperty
end


"""
`PhotoIonizationRmatrix.computeCrossSections(initialLevel::Level, targetLevels::Array{Level,1},
                                              finalSymmetry::Basics.LevelSymmetry, nm::Nuclear.Model,
                                              grid::Radial.Grid, settings::PhotoIonizationRmatrix.Settings)`
    ... runs `Rmatrix.jl`'s full inner-region pipeline for `finalSymmetry` (channels, continuum basis, CSF
        ladder, Bloch-corrected Hamiltonian matrix, diagonalization), builds a `ManyElectron.Level` for every
        retained pole directly from the ladder's own `Basis` and that pole's CI eigenvector (no `performCI`
        call needed, since the ladder is already `finalSymmetry`-pure), and computes the electric dipole
        (or `settings.multipole`) absorption amplitude from `initialLevel` to every pole whose energy lies
        above BOTH the lowest channel threshold and `initialLevel`'s own energy, via `PhotoEmission.
        amplitude(Basics.Absorption(), ...)` UNCHANGED. Each pole's cross section is `8*pi^3/alpha/omega/g_i`
        times its squared amplitude, divided by its own LOCAL POLE SPACING -- the density-of-states
        approximation this module's docstring describes; see there for what this can and cannot be trusted
        to show near a resonance. At least 3 poles must lie in the physically usable range, or this function
        REFUSES rather than guess at a density from too few points.

        Returns `results::Array{PhotoIonizationRmatrix.CrossSection,1}`, one entry per usable pole, in
        ascending photon-energy order.
"""
function computeCrossSections(initialLevel::Level, targetLevels::Array{Level,1}, finalSymmetry::Basics.LevelSymmetry,
                               nm::Nuclear.Model, grid::Radial.Grid, settings::PhotoIonizationRmatrix.Settings)
    rSettings = Rmatrix.Settings( Rmatrix.Settings(); boundaryRadius=settings.boundaryRadius, kappaList=settings.kappaList,
                                   blochConstant=settings.blochConstant, continuumEnergyCutoff=settings.continuumEnergyCutoff )
    channels  = Rmatrix.determineChannels(targetLevels, finalSymmetry, rSettings)
    length(channels) == 0   &&   error("PhotoIonizationRmatrix.computeCrossSections(): no channel reaches symmetry " *
                                        "$finalSymmetry from the given target levels with settings.kappaList = " *
                                        "$(settings.kappaList).")

    primitives = Bsplines.generatePrimitives(grid)
    basisDict  = Rmatrix.generateContinuumBasis(channels, rSettings, nm, primitives)
    subshells, orbitals, csfs, csfRanges, channelSubshells, primitiveVectors =
        Rmatrix.generateContinuumLadder(channels, basisDict, finalSymmetry, primitives)
    matrix = Rmatrix.setupHamiltonianMatrix(finalSymmetry, channels, subshells, orbitals, primitiveVectors, csfs,
                                             rSettings, nm, primitives)
    eigen  = Basics.diagonalize(Basics.MatrixWithLinearAlgebra(), matrix)

    targetOrbitals = Dict{Subshell,Orbital}()
    for  ch  in  channels    merge!(targetOrbitals, ch.targetLevel.basis.orbitals)    end
    poleBasis = ManyElectron.Basis(true, sum(csfs[1].occupation), subshells, csfs, Subshell[],
                                    merge(targetOrbitals, orbitals))

    lowestThreshold = minimum( ch.thresholdEnergy   for  ch  in  channels )
    openIdx = [ k   for  k = 1:length(eigen.values)
                    if  eigen.values[k] > lowestThreshold   &&   eigen.values[k] > initialLevel.energy ]
    length(openIdx) < 3   &&   error("PhotoIonizationRmatrix.computeCrossSections(): only $(length(openIdx)) " *
                                      "pole(s) lie above threshold and above the initial level's energy; at " *
                                      "least 3 are needed to estimate a local pole density. Enlarge settings." *
                                      "continuumEnergyCutoff or the boundary radius.")

    gi      = Basics.twice(initialLevel.J) + 1.0
    results = CrossSection[]
    for  (ii, k)  in  enumerate(openIdx)
        omega     = eigen.values[k] - initialLevel.energy
        poleLevel = Level(finalSymmetry.J, AngularM64(finalSymmetry.J.num//finalSymmetry.J.den), finalSymmetry.parity,
                           k, eigen.values[k], 0., true, poleBasis, eigen.vectors[k])

        ampCoulomb   = PhotoEmission.amplitude(Absorption(), settings.multipole, Coulomb,   omega, poleLevel, initialLevel, grid)
        ampBabushkin = PhotoEmission.amplitude(Absorption(), settings.multipole, Babushkin, omega, poleLevel, initialLevel, grid)

        if      ii == 1                  deltaE = eigen.values[openIdx[2]]     - eigen.values[k]
        elseif  ii == length(openIdx)    deltaE = eigen.values[k]              - eigen.values[openIdx[ii-1]]
        else                              deltaE = (eigen.values[openIdx[ii+1]] - eigen.values[openIdx[ii-1]]) / 2
        end

        csFactor = 8 * pi^3 / Defaults.getDefaults("alpha") / omega / gi
        cs       = Basics.EmProperty( csFactor * abs2(ampCoulomb) / deltaE, csFactor * abs2(ampBabushkin) / deltaE )

        push!(results, CrossSection(omega, cs))
    end

    return( results )
end

end # module
