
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

        CROSS-CHECKED, 23-Dec-2026, AND THE COMPARISON POINT MATTERS MORE THAN EITHER FORMULA. Both paths use
        the IDENTICAL `w_k`/`d_k` from the SAME diagonalization, so in the complete-basis limit they are two
        readings of one number and must agree; querying `computeCrossSectionsResolved` at a FIXED, arbitrary
        photon energy and comparing against `computeCrossSections`'s NEAREST pole, or against a 2-point linear
        interpolation between two widely separated poles, first looked like a persistent ~8% excess that grew
        monotonically with `continuumEnergyCutoff` and then FLATTENED to a stable, clearly non-unit ratio
        (1.070 at 53 poles to 1.084 at 146 poles) -- the signature of a real, basis-independent discrepancy,
        not of under-convergence. It was neither a formula bug nor physics: the two widely-spaced poles
        bracketing that fixed query energy differ in cross section by some 20%, and NEITHER nearest-neighbour
        lookup NOR a straight line across that much curvature is a fair stand-in for the true, smooth value
        there. Querying `computeCrossSectionsResolved` instead at an actual DOS pole's OWN photon energy, offset
        by only `1.0e-3` of the LOCAL pole spacing (so no interpolation is needed at all -- regularity of
        `A_Ek` across a pole, already verified in Stage R-9, guarantees that tiny offset changes nothing),
        gives agreement to under 1%, stable from 53 to 146 poles. Independently, `Rmatrix.
        computeEnergyNormalizedMixing`'s own `P(a)` was checked against the textbook box-to-energy-
        normalization identity `P(a)^2 ~ w_k(a)^2/deltaE_k` at several interior poles and agreed to 0.1-2%. A
        third, fully independent check against ordinary `PhotoIonization` (ordinary continuum orbital, exchange
        on/off) at that same matched energy gives cross sections 10-15% below the R-matrix pair -- plausible
        and unsurprising, since toggling exchange alone moves the simple-potential answer by about 7% there,
        and the R-matrix calculation's CI treatment is a materially different, more complete approximation,
        not a repeat of the same one. So: do NOT compare `computeCrossSectionsResolved` at a general energy
        against `computeCrossSections` by nearest-pole lookup or short-range linear interpolation -- compare at
        (or within a negligible offset of) an actual pole, exactly as `TestFrames.testModule_PhotoIonizationRmatrix`
        now does. Do not read a `computeCrossSections` spike as a resonance's true width or height; use
        `computeCrossSectionsResolved` for that, once a genuine multichannel/resonance example exists to
        demonstrate it on (not yet built, `b26.11`).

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
        count (one ion, possibly several of its levels -- not several different ions in one call). Refuses if
        more than one channel reaches `finalSymmetry`, since `Rmatrix.computeEnergyNormalizedMixing` is
        single-channel only (Stage R-9; see `b26.11`).

        A photon energy too close to a pole, or below the lowest open channel's threshold, is NOT silently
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
    length(channels) > 1    &&   error("PhotoIonizationRmatrix.computeCrossSectionsResolved(): $(length(channels)) " *
                                        "channels reach $finalSymmetry; Rmatrix.computeEnergyNormalizedMixing is " *
                                        "single-channel only (Stage R-9), see b26.11.")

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
        energy = omega + initialLevel.energy
        A = Rmatrix.computeEnergyNormalizedMixing(energy, 1, channels, eigen.values, poleAmplitudes, primitives,
                                                    rSettings, Zbar)
        dCoulomb   = sum( A .* ampCoulomb )
        dBabushkin = sum( A .* ampBabushkin )

        csFactor = 8 * pi^3 / Defaults.getDefaults("alpha") / omega / gi
        cs       = Basics.EmProperty( csFactor * abs2(dCoulomb), csFactor * abs2(dBabushkin) )

        push!(results, ResolvedCrossSection(omega, cs))
    end

    return( results )
end

end # module
