
"""
`module  JAC.PhotoIonizationRmatrix`
    ... a submodel of JAC that computes photoionization cross sections from `Rmatrix.jl`'s inner-region
        B-spline R-matrix engine: a dipole matrix element from a bound initial level to every retained
        inner-region pole, converted to a cross section either via a DENSITY-OF-STATES approximation
        (`computeCrossSections`) or via the genuine R-matrix outer-region energy normalization
        (`computeCrossSectionsResolved`, Stage R-9/R-10).

        STATUS, 23-Dec-2026 -- BOTH PATHS NOW EXIST, DELIBERATELY SIDE BY SIDE. `computeCrossSections` (22-
        Dec-2026) treats every retained pole as a BOX-NORMALIZED discrete state (exactly what it is, by
        construction) and converts its dipole oscillator strength into a cross section using the LOCAL POLE
        SPACING as the density of states -- the same convention JAC already uses for its other box-
        discretized continuum modules (`PhotoIonizationPseudostates`, `MultiPhotonIonization`). This is
        ACCURATE far from resonances, for a ladder dense enough that the local spacing resolves the smooth
        background, and WRONG at a resonance, where it gives sharp box-contaminated spikes rather than the
        true Lorentzian/Fano profile. `computeCrossSectionsResolved` (23-Dec-2026) instead uses `Rmatrix.
        computeEnergyNormalizedMixing`'s real energy-normalized mixing coefficients `A_Ek` to form `D(E) =
        sum_k A_Ek(E) d_k` at any CALLER-chosen photon energy, giving a SMOOTH, resonance-resolving cross
        section -- the genuinely correct next step `Rmatrix.jl` itself stops short of (its own scope ends at
        Stage R-7's eigenstates and surface amplitudes). Both are kept, not one replacing the other.

        CROSS SECTIONS OF `computeCrossSectionsResolved` FROM BEFORE THIS CORRECTION (23-Dec-2026) ARE WRONG. The exterior
        solution was matched to Coulomb waves of a repulsive instead of an attractive ion, and the pole sum lacked the
        contribution of the states above `continuumEnergyCutoff`, so that the cross section oscillated with the pole spacing.
        Both errors vanish at the poles: A COMPARISON OF THE TWO PATHS MUST BE MADE MIDWAY BETWEEN TWO POLES. For Be^+
        (1s^2 2s) and a cutoff of 40 Ha, the resolved cross section there now agrees to better than 1 % with the logarithmic
        interpolation of `computeCrossSections`, and the two gauges agree to about 1 %. It lies 14-18 % above ordinary
        `PhotoIonization` with exchange; this difference is not yet explained.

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


"""
`struct  PhotoIonizationRmatrix.ResolvedCrossSection`
    ... one R-matrix photoionization cross section at a CALLER-CHOSEN photon energy, via the genuine R-matrix
        outer-region (energy-normalized) amplitude -- `Rmatrix.computeEnergyNormalizedMixing` (Stage R-9), NOT
        the density-of-states approximation `PhotoIonizationRmatrix.CrossSection` uses. Smooth and meaningful
        at a resonance, unlike that approximation.

    + photonEnergy    ::Float64            ... Photon energy [Hartree], exactly as the caller supplied it.
    + crossSection    ::Basics.EmProperty  ... Cross section [a.u.] in the Coulomb and Babushkin gauges.
"""
struct  ResolvedCrossSection
    photonEnergy      ::Float64
    crossSection      ::Basics.EmProperty
end


"""
`PhotoIonizationRmatrix.computeCrossSectionsResolved(initialLevel::Level, targetLevels::Array{Level,1},
                               finalSymmetry::Basics.LevelSymmetry, nm::Nuclear.Model, grid::Radial.Grid,
                               photonEnergies::Array{Float64,1}, settings::PhotoIonizationRmatrix.Settings)`
    ... runs the SAME `Rmatrix.jl` inner-region pipeline as `computeCrossSections`, but converts the discrete
        pole sum into a cross section via Stage R-9's energy-normalized mixing coefficients
        `Rmatrix.computeEnergyNormalizedMixing`, rather than a local-pole-spacing density of states, giving a
        SMOOTH, resonance-resolved cross section at every energy in `photonEnergies` -- an array the CALLER
        chooses freely, not tied to any pole's own energy (e.g. a fine scan across a known resonance).

        The per-pole dipole amplitude `d_k = <initialLevel|D|pole_k>` is computed ONCE for EVERY retained
        pole whose energy lies ABOVE `initialLevel`'s own (not only the smaller "usable" subset
        `computeCrossSections` restricts itself to, since `Rmatrix.computeEnergyNormalizedMixing`'s own sum
        runs over the WHOLE spectrum) -- measured cheap, about 2 ms per pole per gauge on this module's own
        test case, so no truncation or energy window is applied. A pole AT OR BELOW `initialLevel`'s own
        energy is given `d_k = 0 + 0im` rather than an amplitude computed from a non-positive photon energy,
        which `PhotoEmission.amplitude(Absorption(), ...)`'s own sign convention is not built for; this did
        not arise on the module's own test case (every retained pole lay above `initialLevel.energy` there)
        and is a documented, deliberate boundary rather than a silently wrong number if it ever does.

        The residual ionic charge `Zbar` the exterior matching needs is derived as `nm.Z` minus
        `targetLevels[1]`'s own electron count, after checking every given target level shares that same
        count (one ion, possibly several of its levels -- not several different ions in one call).

        SEVERAL CHANNELS MAY REACH `finalSymmetry` -- `Rmatrix.computeEnergyNormalizedMixing` itself stays
        single-channel (Stage R-9), but a channel that is CLOSED at the requested energy (its own target
        threshold above it) needs no outer-region treatment at all: its basis functions already decay to
        ~0 well inside a box matched to their own extent (Rule 12), so the many-electron diagonalization
        already captures everything about how a closed channel's admixture affects the open one -- this is
        what lets a genuine autoionizing resonance appear from the SAME single-channel formula, unmodified
        (Stage R-11, see `b26.11`). What is refused, at EACH requested energy independently (since which
        channels are open can change as `photonEnergies` sweeps past a second threshold), is more than one
        channel being OPEN there: that needs the full multichannel K-matrix this module does not build.

        A photon energy too close to a pole, or below every channel's own threshold, is NOT silently
        skipped: `Rmatrix.computeEnergyNormalizedMixing`'s own guard clauses raise, naming which energy and
        why, exactly as for `Rmatrix.computeSingleChannelKmatrix`.

        Returns `results::Array{PhotoIonizationRmatrix.ResolvedCrossSection,1}`, one entry per energy in
        `photonEnergies`, in that array's own order.
"""
function computeCrossSectionsResolved(initialLevel::Level, targetLevels::Array{Level,1}, finalSymmetry::Basics.LevelSymmetry,
                                       nm::Nuclear.Model, grid::Radial.Grid, photonEnergies::Array{Float64,1},
                                       settings::PhotoIonizationRmatrix.Settings)
    nElectrons = sum( targetLevels[1].basis.csfs[1].occupation )
    any( sum(tl.basis.csfs[1].occupation) != nElectrons   for  tl  in  targetLevels )   &&
        error("PhotoIonizationRmatrix.computeCrossSectionsResolved(): the given target levels do not all have " *
              "the same number of electrons -- this function assumes one residual ion, not several.")
    Zbar = nm.Z - nElectrons

    rSettings = Rmatrix.Settings( Rmatrix.Settings(); boundaryRadius=settings.boundaryRadius, kappaList=settings.kappaList,
                                   blochConstant=settings.blochConstant, continuumEnergyCutoff=settings.continuumEnergyCutoff )
    channels  = Rmatrix.determineChannels(targetLevels, finalSymmetry, rSettings)
    length(channels) == 0   &&   error("PhotoIonizationRmatrix.computeCrossSectionsResolved(): no channel reaches " *
                                        "symmetry $finalSymmetry from the given target levels with settings.kappaList " *
                                        "= $(settings.kappaList).")

    primitives = Bsplines.generatePrimitives(grid)
    basisDict  = Rmatrix.generateContinuumBasis(channels, rSettings, nm, primitives)
    subshells, orbitals, csfs, csfRanges, channelSubshells, primitiveVectors =
        Rmatrix.generateContinuumLadder(channels, basisDict, finalSymmetry, primitives)
    matrix = Rmatrix.setupHamiltonianMatrix(finalSymmetry, channels, subshells, orbitals, primitiveVectors, csfs,
                                             rSettings, nm, primitives)
    eigen  = Basics.diagonalize(Basics.MatrixWithLinearAlgebra(), matrix)
    poleAmplitudes = Rmatrix.extractSurfaceAmplitudes(eigen, channels, subshells, csfs, csfRanges, channelSubshells,
                                                        primitiveVectors, primitives)

    targetOrbitals = Dict{Subshell,Orbital}()
    for  ch  in  channels    merge!(targetOrbitals, ch.targetLevel.basis.orbitals)    end
    poleBasis = ManyElectron.Basis(true, sum(csfs[1].occupation), subshells, csfs, Subshell[],
                                    merge(targetOrbitals, orbitals))

    nPoles       = length(eigen.values)
    ampCoulomb   = zeros(ComplexF64, nPoles)
    ampBabushkin = zeros(ComplexF64, nPoles)
    for  k = 1:nPoles
        omega_k = eigen.values[k] - initialLevel.energy
        omega_k <= 0.0   &&   continue

        poleLevel = Level(finalSymmetry.J, AngularM64(finalSymmetry.J.num//finalSymmetry.J.den), finalSymmetry.parity,
                           k, eigen.values[k], 0., true, poleBasis, eigen.vectors[k])
        ampCoulomb[k]   = PhotoEmission.amplitude(Absorption(), settings.multipole, Coulomb,   omega_k, poleLevel, initialLevel, grid)
        ampBabushkin[k] = PhotoEmission.amplitude(Absorption(), settings.multipole, Babushkin, omega_k, poleLevel, initialLevel, grid)
    end

    gi      = Basics.twice(initialLevel.J) + 1.0
    results = ResolvedCrossSection[]
    for  omega  in  photonEnergies
        energy  = omega + initialLevel.energy
        openIdx = findall( ch -> ch.thresholdEnergy < energy, channels )
        length(openIdx) == 1   ||
            error("PhotoIonizationRmatrix.computeCrossSectionsResolved(): $(length(openIdx)) of the " *
                  "$(length(channels)) channels reaching $finalSymmetry are open at omega = $omega (energy = " *
                  "$energy) -- exactly one must be, since Rmatrix.computeEnergyNormalizedMixing builds only " *
                  "the single-channel K-matrix (Stage R-9); a SECOND simultaneously open channel needs the " *
                  "full multichannel K-matrix this module does not build.")
        open    = channels[openIdx[1]]
        buttle  = Rmatrix.computeButtleCorrection(energy - open.thresholdEnergy, open.kappa, basisDict[open.kappa], primitives,
                                                  rSettings, nm.Z)
        A = Rmatrix.computeEnergyNormalizedMixing(energy, openIdx[1], channels, eigen.values, poleAmplitudes, primitives,
                                                    rSettings, Zbar, buttle)
        dCoulomb   = sum( A .* ampCoulomb )
        dBabushkin = sum( A .* ampBabushkin )

        csFactor = 8 * pi^3 / Defaults.getDefaults("alpha") / omega / gi
        cs       = Basics.EmProperty( csFactor * abs2(dCoulomb), csFactor * abs2(dBabushkin) )

        push!(results, ResolvedCrossSection(omega, cs))
    end

    return( results )
end

end # module
