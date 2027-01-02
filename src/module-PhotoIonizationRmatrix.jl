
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
        interpolation of `computeCrossSections`.

        COMPARISON WITH OTHER MODULES, 26-Dec-2026.  For Be^+ (1s^2 2s), the resolved cross sections agree within 0.3 % with ordinary
        `PhotoIonization` and with `PhotoIonizationPseudostates` at electron energies of 0.5-5 Ha, if both include the exact exchange
        (`continuumExchange = true`). With their local exchange instead, they differ by up to about 30 %.

        THE TWO GAUGES NEED NOT AGREE FOR A FROZEN CORE.  The exchange with the core is nonlocal, so that the Coulomb and Babushkin
        cross sections of Be^+ differ by 6-14 % between 0.3 and 10 Ha if the 2s orbital is generated with exact exchange as well
        (`ALField`); in one common local potential, they agree within 0.04 %. The agreement of about 1 % near 2.4 Ha with the 2s orbital
        of the default `DFSField` is therefore accidental and no measure of the accuracy. The Babushkin gauge is not affected.
        With `settings.coreExchange = true`, the missing term is added to the Coulomb amplitude (`computeCoreExchangeAmplitude`), and
        the two gauges then agree for orbitals with exact exchange. It is not added by default. Since 29-Dec-2026, this term also
        contains the orthogonality of the active electrons to the core and, with core polarization, the dipole moment of the core.

        TWO-ELECTRON SYSTEMS, 24-Dec-2026.  If all targets have one electron, the target orbitals, the free electron and the initial
        level use ONE set of orbitals, the eigenfunctions of the bare nucleus in the box, with one label `nl_j` per function
        (`generateInnerRegion`). This makes a correlated initial level possible (`generateCorrelatedLevel`) and further CSF of two
        correlated electrons in the final states (`settings.correlationCutoff`). Both are needed for a resonance profile: for
        2s2p ^1P^o of helium, `examples/example-Sb.jl` reproduces the published energy, width and q within 0.03 eV, 2 % and 4 %, whereas a
        bare 1s^2 initial level gives q = -0.15 instead of -2.8. For many-electron targets, there is neither yet; their
        ladder is orthogonal to the target orbitals, so that s waves on 1s^2 and the like are possible.

        THIS MODULE REUSES `PhotoEmission.amplitudeAndCancellation`'s EXISTING, BASIS-AGNOSTIC dipole engine
        UNCHANGED: a pole is simply a `ManyElectron.Level` built directly from `Rmatrix.setupHamiltonianMatrix`'s
        own `Basis` and one CI eigenvector (`Hamiltonian.performCI`'s own pattern, without the per-symmetry-
        block re-embedding that function needs and this one does not). No `BiOrthogonal` step is applied: the
        ladder's own target orbitals must already be IDENTICAL to whatever the initial bound level's
        calculation used for the same subshells, or the dipole matrix element is silently wrong -- the
        caller's responsibility, exactly as for ordinary `PhotoIonization` when `calcBiorthogonal=false`.
"""
module PhotoIonizationRmatrix


using  ..AngularMomentum, ..Basics, ..Bsplines, ..Defaults, ..Hamiltonian, ..InteractionStrength, ..ManyElectron, ..Nuclear,
       ..PhotoEmission, ..Radial, ..RadialIntegrals, ..Rmatrix, ..SpinAngular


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
    + correlationCutoff       ::Float64                  ... One-electron targets only: add the CSF of all pairs of orbitals whose
                                                              one-electron energies sum up to at most this value [Hartree], to
                                                              describe the correlation of the two electrons; 0. (the default) means
                                                              NO such CSF. Their number grows with the square of the box size.
    + correlationMaxL         ::Int64                    ... Largest orbital angular momentum l in these pairs.
    + coreExchange            ::Bool                     ... True, if the exchange with the closed subshells and the orthogonality to them
                                                              are to be included in the Coulomb-gauge amplitude; see
                                                              `computeCoreExchangeAmplitude`.
    + corePolarization        ::CorePolarization         ... Polarization of the closed core by the valence electrons, in the
                                                              Hamiltonian and, for E1, in the amplitudes of both gauges
                                                              (`computeCorePolarizationAmplitude`). The target levels must be
                                                              generated with the same AsfSettings.corePolarization.
    + multipole                ::Basics.EmMultipole       ... The radiation multipole, `Basics.E1` by default.
    + printBefore              ::Bool                     ... True, if a summary is to be printed before the computation starts.
"""
struct  Settings
    boundaryRadius            ::Union{Nothing,Float64}
    kappaList                 ::Array{Int64,1}
    blochConstant              ::Float64
    continuumEnergyCutoff      ::Float64
    correlationCutoff          ::Float64
    correlationMaxL            ::Int64
    coreExchange               ::Bool
    corePolarization           ::CorePolarization
    multipole                  ::Basics.EmMultipole
    printBefore                ::Bool
end


"""
`PhotoIonizationRmatrix.Settings()`
    ... constructor for an `empty` instance of PhotoIonizationRmatrix.Settings; a settings::Settings is returned.
"""
function Settings()
    Settings( nothing, Int64[-1, 1], 0., 0., 0., 2, false, CorePolarization(), Basics.E1, false )
end


"""
`PhotoIonizationRmatrix.Settings(set::PhotoIonizationRmatrix.Settings;
                   boundaryRadius::Union{Nothing,Float64}=nothing,          kappaList::Union{Nothing,Array{Int64,1}}=nothing,
                   blochConstant::Union{Nothing,Float64}=nothing,           continuumEnergyCutoff::Union{Nothing,Float64}=nothing,
                   correlationCutoff::Union{Nothing,Float64}=nothing,       correlationMaxL::Union{Nothing,Int64}=nothing,
                   coreExchange::Union{Nothing,Bool}=nothing,               corePolarization::Union{Nothing,CorePolarization}=nothing,
                   multipole::Union{Nothing,Basics.EmMultipole}=nothing,    printBefore::Union{Nothing,Bool}=nothing)`

    ... keyword copy-constructor for re-defining selected values of a settings::PhotoIonizationRmatrix.Settings;
        a settings::Settings is returned.
"""
function Settings(set::PhotoIonizationRmatrix.Settings;
    boundaryRadius::Union{Nothing,Float64}=nothing,              kappaList::Union{Nothing,Array{Int64,1}}=nothing,
    blochConstant::Union{Nothing,Float64}=nothing,                continuumEnergyCutoff::Union{Nothing,Float64}=nothing,
    correlationCutoff::Union{Nothing,Float64}=nothing,            correlationMaxL::Union{Nothing,Int64}=nothing,
    coreExchange::Union{Nothing,Bool}=nothing,                    corePolarization::Union{Nothing,CorePolarization}=nothing,
    multipole::Union{Nothing,Basics.EmMultipole}=nothing,         printBefore::Union{Nothing,Bool}=nothing)

    if  isnothing(boundaryRadius)          boundaryRadiusx         = set.boundaryRadius          else   boundaryRadiusx         = boundaryRadius          end
    if  isnothing(kappaList)               kappaListx              = set.kappaList               else   kappaListx              = kappaList               end
    if  isnothing(blochConstant)           blochConstantx          = set.blochConstant           else   blochConstantx          = blochConstant           end
    if  isnothing(continuumEnergyCutoff)   continuumEnergyCutoffx  = set.continuumEnergyCutoff   else   continuumEnergyCutoffx  = continuumEnergyCutoff   end
    if  isnothing(correlationCutoff)       correlationCutoffx      = set.correlationCutoff       else   correlationCutoffx      = correlationCutoff       end
    if  isnothing(correlationMaxL)         correlationMaxLx        = set.correlationMaxL         else   correlationMaxLx        = correlationMaxL         end
    if  isnothing(coreExchange)            coreExchangex           = set.coreExchange            else   coreExchangex           = coreExchange            end
    if  isnothing(corePolarization)        corePolarizationx       = set.corePolarization        else   corePolarizationx       = corePolarization        end
    if  isnothing(multipole)               multipolex              = set.multipole               else   multipolex              = multipole               end
    if  isnothing(printBefore)             printBeforex            = set.printBefore             else   printBeforex            = printBefore             end

    Settings( boundaryRadiusx, kappaListx, blochConstantx, continuumEnergyCutoffx, correlationCutoffx, correlationMaxLx,
              coreExchangex, corePolarizationx, multipolex, printBeforex )
end


# `Base.show(io::IO, settings::PhotoIonizationRmatrix.Settings)`  ... prepares a proper printout of settings.
function Base.show(io::IO, settings::PhotoIonizationRmatrix.Settings)
    println(io, "boundaryRadius:          $(settings.boundaryRadius)  ")
    println(io, "kappaList:               $(settings.kappaList)  ")
    println(io, "blochConstant:           $(settings.blochConstant)  ")
    println(io, "continuumEnergyCutoff:   $(settings.continuumEnergyCutoff)  ")
    println(io, "correlationCutoff:       $(settings.correlationCutoff)  ")
    println(io, "correlationMaxL:         $(settings.correlationMaxL)  ")
    println(io, "coreExchange:            $(settings.coreExchange)  ")
    println(io, "corePolarization:        $(settings.corePolarization)  ")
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
    inner     = generateInnerRegion(targetLevels, finalSymmetry, nm, grid, settings)
    channels  = inner.channels;    eigen = inner.eigen;    poleBasis = inner.basis
    checkSharedOrbitals(initialLevel, poleBasis, grid)

    lowestThreshold = minimum( ch.thresholdEnergy   for  ch  in  channels )
    openIdx = [ k   for  k = 1:length(eigen.values)
                    if  eigen.values[k] > lowestThreshold   &&   eigen.values[k] > initialLevel.energy ]
    length(openIdx) < 3   &&   error("PhotoIonizationRmatrix.computeCrossSections(): only $(length(openIdx)) " *
                                      "pole(s) lie above threshold and above the initial level's energy; at " *
                                      "least 3 are needed to estimate a local pole density. Enlarge settings." *
                                      "continuumEnergyCutoff or the boundary radius.")

    exchanged = settings.coreExchange  ?  generateExchangeOrbitals(initialLevel, poleBasis, settings.multipole, nm, grid,
                                                                   settings.corePolarization)  :  nothing

    gi      = Basics.twice(initialLevel.J) + 1.0
    results = CrossSection[]
    for  (ii, k)  in  enumerate(openIdx)
        omega     = eigen.values[k] - initialLevel.energy
        poleLevel = Level(finalSymmetry.J, AngularM64(finalSymmetry.J.num//finalSymmetry.J.den), finalSymmetry.parity,
                           k, eigen.values[k], 0., true, poleBasis, eigen.vectors[k])

        ampCoulomb   = PhotoEmission.amplitude(Absorption(), settings.multipole, Coulomb,   omega, poleLevel, initialLevel, grid)
        ampBabushkin = PhotoEmission.amplitude(Absorption(), settings.multipole, Babushkin, omega, poleLevel, initialLevel, grid)
        if  settings.coreExchange
            ampCoulomb = ampCoulomb + computeCoreExchangeAmplitude(poleLevel, initialLevel, exchanged, settings.multipole, omega,
                                                                   settings.corePolarization, grid)
        end
        if  settings.corePolarization.doApply
            cp           = settings.corePolarization
            mp           = settings.multipole
            ampCoulomb   = ampCoulomb   + computeCorePolarizationAmplitude(poleLevel, initialLevel, mp, Coulomb,   omega, cp, grid)
            ampBabushkin = ampBabushkin + computeCorePolarizationAmplitude(poleLevel, initialLevel, mp, Babushkin, omega, cp, grid)
        end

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

        The dipole amplitudes `d_k = <initialLevel|D|pole_k>` enter for EVERY retained pole, and all of them are taken at the
        requested photon energy (`computePoleAmplitudes`), not at the energy of the pole: the operator depends on the photon
        energy, in Babushkin gauge even proportionally to it. Using the pole energies, as before 24-Dec-2026, adds an oscillation
        of 1-2 % to the Babushkin cross section of helium.

        The residual ionic charge `Zbar` the exterior matching needs is derived as `nm.Z` minus
        `targetLevels[1]`'s own electron count, after checking every given target level shares that same
        count (one ion, possibly several of its levels -- not several different ions in one call).

        ANY NUMBER OF CHANNELS may reach `finalSymmetry`, and which of them are open is decided at each requested energy. The
        open channels are matched to Coulomb functions by their K-matrix (`Rmatrix.computeKmatrix`), and the total cross section
        is summed over them. A closed channel enters through the poles only and gives rise to autoionizing resonances; its
        functions must vanish at the box edge, and a warning is issued if they do not, which happens close to its threshold.

        A photon energy may coincide with a pole, such as at a narrow resonance. If it is below every threshold, an error is raised.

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

    inner     = generateInnerRegion(targetLevels, finalSymmetry, nm, grid, settings)
    channels  = inner.channels
    any(photonEnergies .<= 0.)   &&   error("PhotoIonizationRmatrix.computeCrossSectionsResolved(): photon energies must be positive.")
    checkSharedOrbitals(initialLevel, inner.basis, grid)
    dipole    = computePoleAmplitudes(initialLevel, finalSymmetry, inner, photonEnergies, settings.multipole, nm, grid;
                                      coreExchange=settings.coreExchange, corePolarization=settings.corePolarization)

    gi      = Basics.twice(initialLevel.J) + 1.0
    results = ResolvedCrossSection[]
    for  omega  in  photonEnergies
        energy  = omega + initialLevel.energy
        openIdx = findall( ch -> ch.thresholdEnergy < energy, channels )
        length(openIdx) == 0   &&
            error("PhotoIonizationRmatrix.computeCrossSectionsResolved(): none of the $(length(channels)) channels reaching " *
                  "$finalSymmetry is open at omega = $omega (energy = $energy).")
        buttle  = [ Rmatrix.computeButtleCorrection(energy - channels[i].thresholdEnergy, channels[i].kappa,
                                                    inner.basisDict[channels[i].kappa], inner.primitives, inner.settings, nm.Z)
                    for  i in openIdx ]
        A = Rmatrix.computeEnergyNormalizedMixing(energy, openIdx, channels, inner.eigen.values, inner.surface, inner.primitives,
                                                    inner.settings, Zbar, buttle)

        # The closed channels must have died out at the box edge, or their effect on the open ones is wrong.
        edge(idx) = maximum( [ maximum(abs.(A' * inner.surface[i]))   for  i in idx ]; init=0. )
        leak      = edge( setdiff(1:length(channels), openIdx) ) / edge(openIdx)
        leak > 0.05   &&   @warn("PhotoIonizationRmatrix.computeCrossSectionsResolved(): at omega = $omega, a closed channel still " *
                                 "has $(round(100*leak, digits=1)) % of the open-channel amplitude at the box edge; the energy is " *
                                 "too close to its threshold for this box.")

        dCoulomb   = transpose(A) * dipole(Coulomb, omega)
        dBabushkin = transpose(A) * dipole(Babushkin, omega)

        csFactor = 8 * pi^3 / Defaults.getDefaults("alpha") / omega / gi
        cs       = Basics.EmProperty( csFactor * sum(abs2, dCoulomb), csFactor * sum(abs2, dBabushkin) )

        push!(results, ResolvedCrossSection(omega, cs))
    end

    return( results )
end


"""
`PhotoIonizationRmatrix.applyCoreExchange(orbital::Orbital, coreOrbitals::Array{Orbital,1}, grid::Radial.Grid)`
    ... applies the nonlocal exchange operator X of the given closed subshells, with the sign as in the Hamiltonian, to an orbital that is
        not one of them. This is the operator of `Bsplines.setupExchangeMatrix`, but as a function of r. The result is not normalized;
        an xOrbital::Orbital with the label of the given orbital is returned.
"""
function applyCoreExchange(orbital::Orbital, coreOrbitals::Array{Orbital,1}, grid::Radial.Grid)
    P   = zeros(length(orbital.P));    Q = zeros(length(orbital.Q))
    ja2 = Basics.subshell_2j(orbital.subshell)
    for  core in coreOrbitals
        mtp = min( length(orbital.P), length(core.P) );    jc2 = Basics.subshell_2j(core.subshell)
        rho = orbital.P[1:mtp] .* core.P[1:mtp] .+ orbital.Q[1:mtp] .* core.Q[1:mtp]
        for  k = 0:((ja2 + jc2) ÷ 2)
            cl = AngularMomentum.CL_reduced_me(orbital.subshell, k, core.subshell)
            cl == 0.   &&   continue
            # The occupation 2j_c+1 of the closed subshell cancels the same factor in the denominator.
            yk        = Bsplines.ykOnGrid(k, rho, 1, mtp, mtp, grid);    coeff = cl^2 / (ja2 + 1.0)
            P[1:mtp] .-= coeff .* yk[1:mtp] .* core.P[1:mtp]
            Q[1:mtp] .-= coeff .* yk[1:mtp] .* core.Q[1:mtp]
        end
    end

    return( Orbital(orbital.subshell, orbital.isBound, orbital.useStandardGrid, orbital.energy, P, Q, zeros(length(P)), zeros(length(Q)),
                    orbital.grid) )
end


"""
`PhotoIonizationRmatrix.applyCoreOperator(orbital::Orbital, coreOrbitals::Array{Orbital,1}, nm::Nuclear.Model, grid::Radial.Grid,
                                          cp::Basics.CorePolarization)`
    ... applies the nonlocal part of the one-electron Hamiltonian h of an active electron to an orbital that is orthogonal to the core:

            X |a>  =  K |a>  -  sum_c |c> <c| h |a> ,

        where K is the exchange with the closed subshells c (`applyCoreExchange`). The second term arises since an active electron cannot
        occupy the core, so that h acts between the projectors 1 - sum_c |c><c| only. It would vanish if the core orbitals were
        eigenfunctions of the same h, but these do not feel the polarization of the core. h contains the nucleus, the direct and the
        exchange potential of the core and, if cp.doApply = true, the polarization potential; the interaction of the active electrons with
        each other is not included. The result is not normalized; an xOrbital::Orbital with the label of the given orbital is returned.
"""
function applyCoreOperator(orbital::Orbital, coreOrbitals::Array{Orbital,1}, nm::Nuclear.Model, grid::Radial.Grid,
                           cp::Basics.CorePolarization)
    xOrbital = applyCoreExchange(orbital, coreOrbitals, grid);    P = copy(xOrbital.P);    Q = copy(xOrbital.Q)
    any( core -> core.subshell.kappa == orbital.subshell.kappa, coreOrbitals )   ||   return( xOrbital )

    # The local potential of h apart from the nucleus.
    localV = zeros(length(orbital.P))
    for  core in coreOrbitals
        mtp = min( length(orbital.P), length(core.P) )
        rho = (Basics.subshell_2j(core.subshell) + 1.0) .* (core.P[1:mtp].^2 .+ core.Q[1:mtp].^2)
        localV .+= Bsplines.ykOnGrid(0, rho, 1, mtp, length(orbital.P), grid)[1:length(orbital.P)]
    end
    if  cp.doApply
        rc = Basics.extractCoreRadius(cp, Basics.subshell_l(orbital.subshell))
        for  i = 2:length(localV)
            localV[i] = localV[i] - 0.5 * cp.coreAlpha * InteractionStrength.corePolarizationField(grid.r[i], rc)^2
        end
    end

    potential = Nuclear.nuclearPotential(nm, grid)
    for  core in coreOrbitals
        core.subshell.kappa == orbital.subshell.kappa   ||   continue
        mtp = min( length(orbital.P), length(core.P) );    wa = RadialIntegrals.GrantIab(core, orbital, grid, potential)
        for  i = 2:mtp
            wa = wa + ( core.P[i] * (localV[i] * orbital.P[i] + xOrbital.P[i]) +
                        core.Q[i] * (localV[i] * orbital.Q[i] + xOrbital.Q[i]) ) * grid.wr[i]
        end
        P[1:mtp] .-= wa .* core.P[1:mtp]
        Q[1:mtp] .-= wa .* core.Q[1:mtp]
    end

    return( Orbital(orbital.subshell, orbital.isBound, orbital.useStandardGrid, orbital.energy, P, Q, zeros(length(P)), zeros(length(Q)),
                    orbital.grid) )
end


"""
`PhotoIonizationRmatrix.checkCorePolarization(targetLevels::Array{Level,1}, nm::Nuclear.Model, grid::Radial.Grid,
                                              cp::Basics.CorePolarization)`
    ... checks that the target levels are consistent with the given core polarization: the core must be closed in all their CSF, and their
        energies must be those of the Hamiltonian with this core polarization. Otherwise, the thresholds and the poles of the inner region
        would not belong together. An error is raised if they are inconsistent; nothing is returned.
"""
function checkCorePolarization(targetLevels::Array{Level,1}, nm::Nuclear.Model, grid::Radial.Grid, cp::Basics.CorePolarization)
    cp.doApply   ||   return( nothing )
    asfSettings = AsfSettings(AsfSettings(), corePolarization=cp)
    for  tl in targetLevels
        basis = tl.basis;    symmetry = LevelSymmetry(tl.J, tl.parity)
        for  shell in cp.coreShells
            idx = findall( sh -> sh.n == shell.n   &&   Basics.subshell_l(sh) == shell.l, basis.subshells )
            all( csf -> sum(csf.occupation[idx]; init=0) == 4*shell.l + 2, basis.csfs )   ||
                error("PhotoIonizationRmatrix.checkCorePolarization(): the shell $shell of the polarizable core is not closed in all CSF " *
                      "of the target levels.")
        end
        idx    = findall( csf -> LevelSymmetry(csf.J, csf.parity) == symmetry, basis.csfs )
        matrix = Hamiltonian.setupMatrix(symmetry, basis, nm, grid, asfSettings, InteractionStrength.XLCache())
        energy = 0.
        for  (r, i) in enumerate(idx),  (s, j) in enumerate(idx)
            energy = energy + tl.mc[i] * tl.mc[j] * matrix[min(r,s), max(r,s)]
        end
        abs(energy - tl.energy) > 1.0e-3   &&
            error("PhotoIonizationRmatrix.checkCorePolarization(): a target level of symmetry $symmetry has the energy $(tl.energy) " *
                  "Hartree, but the Hamiltonian with settings.corePolarization gives $energy Hartree. Generate the target levels with the " *
                  "same AsfSettings.corePolarization.")
    end

    return( nothing )
end


"""
`PhotoIonizationRmatrix.checkSharedOrbitals(initialLevel::Level, basis::Basis, grid::Radial.Grid)`
    ... compares the orbitals of the initial level with those of the final states in `basis`. Orbitals with the same label are taken as
        equal in the dipole amplitudes, so that different functions, or functions of opposite sign, would give wrong amplitudes
        without any sign of it. An error is raised if the overlap of two such orbitals is below 0.999; nothing is returned.
"""
function checkSharedOrbitals(initialLevel::Level, basis::Basis, grid::Radial.Grid)
    for  (sh, orbital)  in  initialLevel.basis.orbitals
        (haskey(basis.orbitals, sh)   &&   !(orbital === basis.orbitals[sh]))   ||   continue
        overlap = RadialIntegrals.overlap(orbital, basis.orbitals[sh], grid)
        overlap < 0.999   &&
            error("PhotoIonizationRmatrix.checkSharedOrbitals(): the orbital $sh of the initial level has an overlap of only $overlap " *
                  "with the same orbital of the final states, but the amplitudes assume the two to be equal. Build the initial level " *
                  "from the target orbitals; for two-electron systems, see PhotoIonizationRmatrix.generateCorrelatedLevel.")
    end

    return( nothing )
end


"""
`PhotoIonizationRmatrix.computeCoreExchangeAmplitude(finalLevel::Level, initialLevel::Level, exchanged::NamedTuple,
                                                     multipole::Basics.EmMultipole, omega::Float64, cp::Basics.CorePolarization,
                                                     grid::Radial.Grid)`
    ... computes the part of the Coulomb-gauge absorption amplitude that is due to the closed subshells of the core:

            [ A_B(X f, i) - A_B(f, X i) ] / omega ,

        where A_B is the Babushkin amplitude and X the nonlocal part of the one-electron Hamiltonian, applied to the active orbitals of
        the final (f) or the initial level (i): the exchange with the core and the orthogonality to it; cf. `applyCoreOperator`. X does
        not commute with the position r, and the operator of the Coulomb gauge must then include this commutator in order to be
        equivalent to the Babushkin gauge. The orbitals X f and X i are taken from `generateExchangeOrbitals`. With core polarization,
        A_B includes the dipole moment of the core (`computeCorePolarizationAmplitude`).

        ITS EFFECT:  For Be^+ (1s^2 2s) with `ALField` orbitals, the ratio of the Coulomb to the Babushkin cross section changes from
        0.88-0.94 to 1.003 for E1 at electron energies up to 5 Ha, and from 0.97-1.02 to 1.000-1.009 for E2.
        For calcium with core polarization, the gauges differ by up to 6 % instead of 22 % between the threshold and 0.7 eV, apart from
        12 % just below the 3d5p resonance, where the cross section is small.

        ITS LIMITS:  A_B/omega represents r (or its analogue for higher electric multipoles) up to relativistic corrections. The orbitals
        of the initial level must be generated with exact exchange as well, such as by `ALField`; with the default `DFSField`, the term
        can even increase the difference, for Be^+ up to 12 %. The term does not replace missing correlation: for beryllium with n = 2
        targets, a difference of 10-20 % remains.

        An amplitude::ComplexF64 is returned, which is to be added to the Coulomb amplitude.
"""
function computeCoreExchangeAmplitude(finalLevel::Level, initialLevel::Level, exchanged::NamedTuple,
                                      multipole::Basics.EmMultipole, omega::Float64, cp::Basics.CorePolarization, grid::Radial.Grid)
    replaceOrbitals(level, orbitals) = Level(level.J, level.M, level.parity, level.index, level.energy, level.relativeOcc, true,
            ManyElectron.Basis(true, level.basis.NoElectrons, level.basis.subshells, level.basis.csfs, level.basis.coreSubshells, orbitals),
            level.mc)
    xFinalLevel   = replaceOrbitals(finalLevel, exchanged.final);    xInitialLevel = replaceOrbitals(initialLevel, exchanged.initial)
    xFinal   = PhotoEmission.amplitude(Absorption(), multipole, Babushkin, omega, xFinalLevel, initialLevel, grid)
    xInitial = PhotoEmission.amplitude(Absorption(), multipole, Babushkin, omega, finalLevel, xInitialLevel, grid)
    if  cp.doApply
        xFinal   = xFinal   + computeCorePolarizationAmplitude(xFinalLevel, initialLevel, multipole, Babushkin, omega, cp, grid)
        xInitial = xInitial + computeCorePolarizationAmplitude(finalLevel, xInitialLevel, multipole, Babushkin, omega, cp, grid)
    end

    return( (xFinal - xInitial) / omega )
end


"""
`PhotoIonizationRmatrix.computeCorePolarizationAmplitude(finalLevel::Level, initialLevel::Level, multipole::Basics.EmMultipole,
                                                         gauge::EmGauge, omega::Float64, cp::Basics.CorePolarization, grid::Radial.Grid)`
    ... computes the part of the absorption amplitude that is due to the dipole moment which the valence electrons induce in the core; see
        `InteractionStrength.MabCorePolarization`. It has the phase and normalization of `PhotoEmission.amplitude(Absorption(), ...)` and
        contributes to E1 only. An amplitude::ComplexF64 is returned, which is to be added to the amplitude of the same gauge.
"""
function computeCorePolarizationAmplitude(finalLevel::Level, initialLevel::Level, multipole::Basics.EmMultipole, gauge::EmGauge,
                                          omega::Float64, cp::Basics.CorePolarization, grid::Radial.Grid)
    subshells = Basics.merge(finalLevel.basis.subshells, initialLevel.basis.subshells)
    fLevel    = finalLevel.basis.subshells   == subshells   ?   finalLevel     :   Level(finalLevel, subshells)
    iLevel    = initialLevel.basis.subshells == subshells   ?   initialLevel   :   Level(initialLevel, subshells)
    operator  = SpinAngular.OneParticleOperator(multipole.L, Basics.multipoleParity(multipole));    amplitude = ComplexF64(0.)
    # As in PhotoEmission.amplitude, the absorption amplitude is that of the emission with exchanged levels, so that coeff.a belongs to the
    # initial level.
    for  (r, csfi) in enumerate(iLevel.basis.csfs),  (s, csff) in enumerate(fLevel.basis.csfs)
        LevelSymmetry(csfi.J, csfi.parity) == LevelSymmetry(iLevel.J, iLevel.parity)   ||   continue
        LevelSymmetry(csff.J, csff.parity) == LevelSymmetry(fLevel.J, fLevel.parity)   ||   continue
        for  coeff in SpinAngular.computeCoefficients(operator, csfi, csff, subshells)
            strength  = InteractionStrength.MabCorePolarization(multipole, gauge, omega, fLevel.basis.orbitals[coeff.b],
                                                                iLevel.basis.orbitals[coeff.a], grid, cp; orientation=-1.0)
            amplitude = amplitude + iLevel.mc[r] * fLevel.mc[s] * coeff.T * strength *
                                    sqrt( (Basics.twice(iLevel.J) + 1) / (Basics.subshell_2j(coeff.a) + 1) )
        end
    end

    return( amplitude )
end


"""
`PhotoIonizationRmatrix.computeDipoleCoefficients(initialLevel::Level, finalSymmetry::Basics.LevelSymmetry, basis::Basis,
                                                  multipole::Basics.EmMultipole)`
    ... computes, for each CSF of the final states in `basis`, the coefficients of the one-electron matrix elements in its absorption
        amplitude from `initialLevel`, summed over all CSF of this level. They contain the normalization of `PhotoEmission.amplitude` and
        depend neither on the gauge nor on the photon energy. The CSF are distributed over all threads. An
        `Array{Dict{Tuple{Subshell,Subshell},Float64},1}` is returned with one dictionary per final CSF, whose keys are the subshells of
        the initial level and of the final state.
"""
function computeDipoleCoefficients(initialLevel::Level, finalSymmetry::Basics.LevelSymmetry, basis::Basis, multipole::Basics.EmMultipole)
    subshells = Basics.merge(basis.subshells, initialLevel.basis.subshells)
    iLevel    = initialLevel.basis.subshells == subshells   ?   initialLevel   :   Level(initialLevel, subshells)
    fBasis    = basis.subshells              == subshells   ?   basis          :   Basis(basis, subshells)
    operator  = SpinAngular.OneParticleOperator(multipole.L, Basics.multipoleParity(multipole))
    active    = findall( csf -> LevelSymmetry(csf.J, csf.parity) == LevelSymmetry(iLevel.J, iLevel.parity), iLevel.basis.csfs )

    coefficients = [ Dict{Tuple{Subshell,Subshell},Float64}()   for  csf in fBasis.csfs ]
    Threads.@threads  for  r  in  eachindex(fBasis.csfs)
        csff = fBasis.csfs[r]
        LevelSymmetry(csff.J, csff.parity) == finalSymmetry   ||   continue
        for  s in active,  coeff in SpinAngular.computeCoefficients(operator, iLevel.basis.csfs[s], csff, subshells)
            weight = iLevel.mc[s] * coeff.T * sqrt( (Basics.twice(iLevel.J) + 1) / (Basics.subshell_2j(coeff.a) + 1) )
            coefficients[r][(coeff.a, coeff.b)] = get(coefficients[r], (coeff.a, coeff.b), 0.) + weight
        end
    end

    return( coefficients )
end


"""
`PhotoIonizationRmatrix.computePoleAmplitudes(initialLevel::Level, finalSymmetry::Basics.LevelSymmetry, inner::NamedTuple,
                                              photonEnergies::Array{Float64,1}, multipole::Basics.EmMultipole, nm::Nuclear.Model,
                                              grid::Radial.Grid; coreExchange::Bool=false,
                                              corePolarization::CorePolarization=CorePolarization())`
    ... computes the absorption amplitudes from `initialLevel` to all poles of the inner region (`generateInnerRegion`) as a function of
        the photon energy. They are calculated for the individual CSF at the lowest, middle and highest of the given photon energies,
        and by quadratic interpolation in between; for a single photon energy, there is no interpolation. With `coreExchange`, the
        exchange with the closed subshells is included in the Coulomb gauge (`computeCoreExchangeAmplitude`), and with
        `corePolarization` the dipole moment of the core in both gauges (`computeCorePolarizationAmplitude`).

        The angular coefficients (`computeDipoleCoefficients`) are computed only once for both gauges and all photon energies, and each
        one-electron matrix element only once per gauge and photon energy. The amplitudes are those of `PhotoEmission.amplitude` and of the
        two functions above, apart from rounding. A function `(gauge::EmGauge, omega::Float64) -> amplitudes::Vector{ComplexF64}` is
        returned, with one amplitude per pole.
"""
function computePoleAmplitudes(initialLevel::Level, finalSymmetry::Basics.LevelSymmetry, inner::NamedTuple,
                               photonEnergies::Array{Float64,1}, multipole::Basics.EmMultipole, nm::Nuclear.Model, grid::Radial.Grid;
                               coreExchange::Bool=false, corePolarization::CorePolarization=CorePolarization())
    low, high = extrema(photonEnergies)
    nodes     = high - low < 1.0e-6 * high   ?   [low]   :   [low, (low + high)/2, high]
    vectors   = reduce(hcat, inner.eigen.vectors)
    basis     = inner.basis;    iOrbitals = initialLevel.basis.orbitals
    exchanged = coreExchange  ?  generateExchangeOrbitals(initialLevel, basis, multipole, nm, grid, corePolarization)  :  nothing

    coefficients = computeDipoleCoefficients(initialLevel, finalSymmetry, basis, multipole)
    pairs        = collect( union(Set{Tuple{Subshell,Subshell}}(), keys.(coefficients)...) )

    # The amplitudes of all final CSF with the given orbitals of the initial level and of the final states. As in PhotoEmission.amplitude,
    # the absorption amplitude is the complex conjugate of that of the emission with exchanged levels.
    function csfAmplitudes(gauge, omega, initialOrbitals, finalOrbitals)
        strengths = zeros(ComplexF64, length(pairs))
        Threads.@threads  for  i  in  eachindex(pairs)
            orbi = initialOrbitals[pairs[i][1]];    orbf = finalOrbitals[pairs[i][2]]
            strengths[i] = conj( InteractionStrength.MabEmission(multipole, gauge, omega, orbf, orbi, grid; orientation=-1.0) )
            if  corePolarization.doApply
                strengths[i] = strengths[i] + InteractionStrength.MabCorePolarization(multipole, gauge, omega, orbf, orbi, grid,
                                                                                      corePolarization; orientation=-1.0)
            end
        end
        strengthOf = Dict( zip(pairs, strengths) )
        return( ComplexF64[ sum( weight * strengthOf[pair]   for  (pair, weight) in cs; init=ComplexF64(0.) )   for  cs in coefficients ] )
    end

    amplitudes = Dict{Tuple{EmGauge,Int64},Vector{ComplexF64}}()
    for  gauge in (Coulomb, Babushkin),  (n, omega) in enumerate(nodes)
        ampCsf = csfAmplitudes(gauge, omega, iOrbitals, basis.orbitals)
        if  coreExchange   &&   gauge == Coulomb
            ampCsf = ampCsf + ( csfAmplitudes(Babushkin, omega, iOrbitals, exchanged.final) -
                                csfAmplitudes(Babushkin, omega, exchanged.initial, basis.orbitals) ) / omega
        end
        amplitudes[(gauge, n)] = transpose(vectors) * ampCsf
    end

    # Lagrange interpolation between the nodes.
    weight(n, omega) = prod( [ (omega - nodes[m]) / (nodes[n] - nodes[m])   for  m = 1:length(nodes)  if  m != n ]; init=1.0 )
    interpolate(gauge::EmGauge, omega::Float64) = sum( weight(n, omega) .* amplitudes[(gauge, n)]   for  n = 1:length(nodes) )

    return( interpolate )
end


"""
`PhotoIonizationRmatrix.generateCorrelatedLevel(symmetry::Basics.LevelSymmetry, targetLevels::Array{Level,1}, nm::Nuclear.Model,
                                                grid::Radial.Grid, settings::PhotoIonizationRmatrix.Settings)`
    ... generates the lowest level of the given symmetry of a two-electron system, such as the ground state of helium, as the initial
        level for `computeCrossSectionsResolved` with the SAME targets, grid and settings. It is expanded in all pairs of the common
        orbitals (`generateCommonOrbitals`) up to `settings.correlationCutoff` and `settings.correlationMaxL`, and is therefore
        orthogonal to, and consistent with, the final states.

        THE ENERGY of this level converges slowly with the cutoff; for helium, it lies about 0.01 Ha too high for a cutoff of 5 Ha.
        Photon energies count from this computed energy. To compare with experiment, add the difference to the exact energy.

        Raises an error if a target has more than one electron or if no cutoff is given. A level::Level is returned.
"""
function generateCorrelatedLevel(symmetry::Basics.LevelSymmetry, targetLevels::Array{Level,1}, nm::Nuclear.Model,
                                 grid::Radial.Grid, settings::PhotoIonizationRmatrix.Settings)
    all( tl.basis.NoElectrons == 1   for  tl in targetLevels )   ||
        error("PhotoIonizationRmatrix.generateCorrelatedLevel(): only two-electron systems are supported, i.e. targets with one electron.")
    settings.correlationCutoff == 0.   &&
        error("PhotoIonizationRmatrix.generateCorrelatedLevel(): settings.correlationCutoff must be given; it selects the CSF.")

    rSettings  = innerRegionSettings(settings)
    primitives = Bsplines.generatePrimitives(grid)
    common     = generateCommonOrbitals(targetLevels, nm, primitives, settings, rSettings)
    csfs       = generateCorrelationCsfs(symmetry, common, Set{Set{Subshell}}(), settings)
    length(csfs) == 0   &&   error("PhotoIonizationRmatrix.generateCorrelatedLevel(): no CSF of symmetry $symmetry within the cutoff.")

    channels   = [ Rmatrix.Channel(targetLevels[1], targetLevels[1].basis.subshells[1].kappa, Subshell(1001,-1), targetLevels[1].energy) ]
    matrix     = Rmatrix.setupHamiltonianMatrix(symmetry, channels, common.subshells, common.orbitals, common.vectors, csfs,
                                                rSettings, nm, primitives)
    eigen      = Basics.diagonalize(Basics.MatrixWithLinearAlgebra(), matrix)
    basis      = ManyElectron.Basis(true, 2, common.subshells, csfs, Subshell[], common.orbitals)
    level      = Level(symmetry.J, AngularM64(symmetry.J.num//symmetry.J.den), symmetry.parity, 1, eigen.values[1], 0., true,
                       basis, eigen.vectors[1])

    return( level )
end


"""
`PhotoIonizationRmatrix.generateCommonOrbitals(targetLevels::Array{Level,1}, nm::Nuclear.Model, primitives::Bsplines.Primitives,
                                               settings::PhotoIonizationRmatrix.Settings, rSettings::Rmatrix.Settings)`
    ... generates the common set of orbitals of a two-electron system: the eigenfunctions of the bare nucleus in the box, for all kappa
        that occur in `settings.kappaList`, in the targets or in the correlation CSF. The j-th state of a kappa carries the label
        `Subshell(j+l, kappa)`, so that 1s_1/2, 2p_3/2, ... are what they are called and agree with the labels of the targets.
        The signs follow the target orbitals.

        Raises an error if a target orbital is not an eigenfunction of the bare nucleus. A `(basisDict::Dict{Int64,Basics.Eigen},
        subshells::Array{Subshell,1}, orbitals::Dict{Subshell,Orbital}, vectors::Dict{Subshell,Vector{Float64}},
        energies::Dict{Subshell,Float64})::NamedTuple` is returned, with the B-spline coefficients of the orbitals in `vectors`.
"""
function generateCommonOrbitals(targetLevels::Array{Level,1}, nm::Nuclear.Model, primitives::Bsplines.Primitives,
                                settings::PhotoIonizationRmatrix.Settings, rSettings::Rmatrix.Settings)
    targetOrbitals = Dict{Subshell,Orbital}()
    for  tl in targetLevels,  conf in Rmatrix.uniqueTargetConfigurations(tl),  sh in keys(conf.subshells)
        targetOrbitals[sh] = tl.basis.orbitals[sh]
    end
    kappas = union( settings.kappaList, [sh.kappa   for  sh in keys(targetOrbitals)] )
    if  settings.correlationCutoff != 0.
        for  l = 0:settings.correlationMaxL    kappas = union( kappas, l == 0  ?  [-1]  :  [l, -l-1] )    end
    end

    dummies   = [ Rmatrix.Channel(targetLevels[1], kappa, Subshell(1001,kappa), 0.)   for  kappa in kappas ]
    basisDict = Rmatrix.generateContinuumBasis(dummies, rSettings, nm, primitives)
    orbitals  = Dict{Subshell,Orbital}();    vectors = Dict{Subshell,Vector{Float64}}();    energies = Dict{Subshell,Float64}()
    for  kappa in kappas,  j = 1:length(basisDict[kappa].values)
        sh     = Subshell( j + Basics.subshell_l(Subshell(9,kappa)), kappa )
        energy = basisDict[kappa].values[j];    vector = basisDict[kappa].vectors[j]
        orbital = Bsplines.generateOrbitalFromVector(sh, energy, vector, primitives; canonicalize=false)
        if  haskey(targetOrbitals, sh)
            overlap = RadialIntegrals.overlap(targetOrbitals[sh], orbital, primitives.grid)
            abs(overlap) < 0.999   &&
                error("PhotoIonizationRmatrix.generateCommonOrbitals(): the target orbital $sh has an overlap of only $overlap with " *
                      "the $sh of the bare nucleus. Generate one-electron targets in the field of the nucleus alone, and in a " *
                      "box that is large enough for them.")
            # The orbital and its B-spline coefficients must change sign together.
            if  overlap < 0.
                vector  = -vector;    basisDict[kappa].vectors[j] = vector
                orbital = Bsplines.generateOrbitalFromVector(sh, energy, vector, primitives; canonicalize=false)
            end
        end
        orbitals[sh] = orbital;    vectors[sh] = vector;    energies[sh] = energy
    end
    for  sh in keys(targetOrbitals)
        haskey(orbitals, sh)   ||   error("PhotoIonizationRmatrix.generateCommonOrbitals(): the target orbital $sh is not among the " *
                                          "retained states; enlarge continuumEnergyCutoff.")
    end
    subshells = Base.sort( collect(keys(orbitals)), lt=Base.isless )

    return( (basisDict=basisDict, subshells=subshells, orbitals=orbitals, vectors=vectors, energies=energies) )
end


"""
`PhotoIonizationRmatrix.generateCorrelationCsfs(symmetry::Basics.LevelSymmetry, common::NamedTuple, pairs::Set{Set{Subshell}},
                                                settings::PhotoIonizationRmatrix.Settings)`
    ... generates the two-electron CSF of `symmetry` for all pairs of the common orbitals (`generateCommonOrbitals`) up to
        `settings.correlationCutoff` and `settings.correlationMaxL`, except for those in `pairs`, which are present already. A
        csfs::Array{CsfR,1} is returned.
"""
function generateCorrelationCsfs(symmetry::Basics.LevelSymmetry, common::NamedTuple, pairs::Set{Set{Subshell}},
                                 settings::PhotoIonizationRmatrix.Settings)
    csfs   = CsfR[]
    active = [ sh   for  sh in common.subshells   if  Basics.subshell_l(sh) <= settings.correlationMaxL ]
    for  (i, a) in enumerate(active),  b in active[i:end]
        (common.energies[a] + common.energies[b] > settings.correlationCutoff   ||   Set([a, b]) in pairs)   &&   continue
        append!( csfs, generatePairCsfs(symmetry, a, b, common.subshells) )
    end

    return( csfs )
end


"""
`PhotoIonizationRmatrix.generateExchangeOrbitals(initialLevel::Level, basis::Basis, multipole::Basics.EmMultipole, nm::Nuclear.Model,
                                                 grid::Radial.Grid, cp::Basics.CorePolarization)`
    ... applies the nonlocal operator (`applyCoreOperator`) of the common core to the orbitals of the initial level and to those of the
        final states in `basis`. The core comprises the subshells that are fully occupied in all CSF of both; their own orbitals are
        kept, as they are never active.

        Raises an error if there is no such subshell or if the multipole is not electric, since `settings.coreExchange` would then have
        no meaning. An `(initial::Dict{Subshell,Orbital}, final::Dict{Subshell,Orbital})::NamedTuple` is returned.
"""
function generateExchangeOrbitals(initialLevel::Level, basis::Basis, multipole::Basics.EmMultipole, nm::Nuclear.Model,
                                  grid::Radial.Grid, cp::Basics.CorePolarization)
    multipole.electric   ||   error("PhotoIonizationRmatrix.generateExchangeOrbitals(): settings.coreExchange applies to electric " *
                                    "multipoles only, not to $multipole.")
    closed(b) = [ sh   for  (i, sh) in enumerate(b.subshells)
                       if  all( csf -> csf.occupation[i] == Basics.subshell_2j(sh) + 1, b.csfs ) ]
    core      = intersect( closed(initialLevel.basis), closed(basis) )
    length(core) == 0   &&   error("PhotoIonizationRmatrix.generateExchangeOrbitals(): settings.coreExchange needs a subshell that is " *
                                   "fully occupied in the initial level and in all final states, but there is none.")
    exchange(orbitals) = ( coreOrbitals = Orbital[ orbitals[sh]   for  sh in core ];
                           Dict{Subshell,Orbital}( sh => sh in core  ?  orb  :  applyCoreOperator(orb, coreOrbitals, nm, grid, cp)
                                                   for  (sh, orb) in orbitals ) )

    return( (initial=exchange(initialLevel.basis.orbitals), final=exchange(basis.orbitals)) )
end


"""
`PhotoIonizationRmatrix.generateInnerRegion(targetLevels::Array{Level,1}, finalSymmetry::Basics.LevelSymmetry, nm::Nuclear.Model,
                                            grid::Radial.Grid, settings::PhotoIonizationRmatrix.Settings)`
    ... runs the inner-region calculation of `Rmatrix` for `finalSymmetry`: channels, one-electron basis, CSF, Hamiltonian matrix,
        diagonalization and surface amplitudes. For one-electron targets, the CSF are built from the common set of orbitals
        (`generateCommonOrbitals`), and correlation CSF are added if requested. For all other targets, the ladder of
        `Rmatrix.generateContinuumLadder` is used with a basis that is orthogonal to the target orbitals, and correlation CSF are refused.

        SEVERAL OPEN CHANNELS AND CORRELATION: the correlation CSF contain pairs with target states that are not in `targetLevels`,
        such as 2s + kp if only 1s is given. Above the threshold of such a state, these pairs give false resonances; all targets with
        thresholds below the energies of interest must be given explicitly.

        A `(channels, basisDict, primitives, settings::Rmatrix.Settings, basis::Basis, eigen::Basics.Eigen,
        surface::Dict{Int64,Vector{Float64}})::NamedTuple` is returned.
"""
function generateInnerRegion(targetLevels::Array{Level,1}, finalSymmetry::Basics.LevelSymmetry, nm::Nuclear.Model,
                             grid::Radial.Grid, settings::PhotoIonizationRmatrix.Settings)
    rSettings  = innerRegionSettings(settings)
    channels   = Rmatrix.determineChannels(targetLevels, finalSymmetry, rSettings)
    length(channels) == 0   &&   error("PhotoIonizationRmatrix.generateInnerRegion(): no channel reaches symmetry $finalSymmetry from " *
                                        "the given target levels with settings.kappaList = $(settings.kappaList).")
    checkCorePolarization(targetLevels, nm, grid, settings.corePolarization)
    primitives = Bsplines.generatePrimitives(grid)

    if  all( tl.basis.NoElectrons == 1   for  tl in targetLevels )
        common    = generateCommonOrbitals(targetLevels, nm, primitives, settings, rSettings)
        basisDict = common.basisDict;    subshells = common.subshells;    orbitals = common.orbitals
        csfs      = CsfR[];    pairs = Set{Set{Subshell}}()
        freeOf    = Tuple{Int64,Subshell}[]        # channel and free electron of each channel CSF
        for  (idx, ch) in enumerate(channels)
            confs = Rmatrix.uniqueTargetConfigurations(ch.targetLevel)
            length(confs) == 1   ||   error("PhotoIonizationRmatrix.generateInnerRegion(): a one-electron target level has " *
                                            "$(length(confs)) configurations; apply Basics.generateLevelWithSymmetryReducedBasis to it.")
            shT = first(keys(confs[1].subshells))
            for  sh in subshells
                (sh.kappa == ch.kappa   &&   !(Set([shT, sh]) in pairs))   ||   continue
                push!( pairs, Set([shT, sh]) )
                for  csf in generatePairCsfs(finalSymmetry, shT, sh, subshells)    push!(csfs, csf);    push!(freeOf, (idx, sh))    end
            end
        end
        settings.correlationCutoff == 0.   ||   append!( csfs, generateCorrelationCsfs(finalSymmetry, common, pairs, settings) )
        matrix  = Rmatrix.setupHamiltonianMatrix(finalSymmetry, channels, subshells, orbitals, common.vectors, csfs, rSettings, nm,
                                                 primitives)
        eigen   = Basics.diagonalize(Basics.MatrixWithLinearAlgebra(), matrix)
        surface = Dict{Int64,Vector{Float64}}( idx => zeros(length(eigen.values))   for  idx = 1:length(channels) )
        for  (r, (idx, sh)) in enumerate(freeOf),  k = 1:length(eigen.values)
            surface[idx][k] += eigen.vectors[k][r] * common.vectors[sh][primitives.grid.nsL]
        end
    else
        settings.correlationCutoff == 0.   ||
            error("PhotoIonizationRmatrix.generateInnerRegion(): settings.correlationCutoff is supported only for one-electron targets.")
        basisDict = Rmatrix.generateContinuumBasis(channels, rSettings, nm, primitives;
                                                   orthogonalTo=Rmatrix.occupiedTargetOrbitals(channels))
        subshells, orbitals, csfs, csfRanges, channelSubshells, vectors =
            Rmatrix.generateContinuumLadder(channels, basisDict, finalSymmetry, primitives)
        matrix  = Rmatrix.setupHamiltonianMatrix(finalSymmetry, channels, subshells, orbitals, vectors, csfs, rSettings, nm, primitives)
        eigen   = Basics.diagonalize(Basics.MatrixWithLinearAlgebra(), matrix)
        surface = Rmatrix.extractSurfaceAmplitudes(eigen, channels, subshells, csfs, csfRanges, channelSubshells, vectors,
                                                   primitives)
        for  ch in channels    orbitals = merge(ch.targetLevel.basis.orbitals, orbitals)    end
    end
    basis = ManyElectron.Basis(true, sum(csfs[1].occupation), subshells, csfs, Subshell[], orbitals)

    return( (channels=channels, basisDict=basisDict, primitives=primitives, settings=rSettings, basis=basis, eigen=eigen, surface=surface) )
end


"""
`PhotoIonizationRmatrix.generatePairCsfs(symmetry::Basics.LevelSymmetry, a::Subshell, b::Subshell, subshells::Array{Subshell,1})`
    ... generates the CSF of `symmetry` for two electrons in the subshells `a` and `b`, which may be equal, with regard to the given list
        of subshells. A csfs::Array{CsfR,1} is returned, which is empty if the pair does not reach the symmetry.
"""
function generatePairCsfs(symmetry::Basics.LevelSymmetry, a::Subshell, b::Subshell, subshells::Array{Subshell,1})
    conf = ConfigurationR( a == b  ?  Dict(a => 2)  :  Dict(a => 1, b => 1), 2 )

    return( filter( csf -> LevelSymmetry(csf.J, csf.parity) == symmetry, Basics.generateCsfRs(conf, subshells) ) )
end


"""
`PhotoIonizationRmatrix.innerRegionSettings(settings::PhotoIonizationRmatrix.Settings)`
    ... extracts the settings of the inner region; an rSettings::Rmatrix.Settings is returned.
"""
function innerRegionSettings(settings::PhotoIonizationRmatrix.Settings)
    return( Rmatrix.Settings( Rmatrix.Settings(); boundaryRadius=settings.boundaryRadius, kappaList=settings.kappaList,
                              blochConstant=settings.blochConstant, continuumEnergyCutoff=settings.continuumEnergyCutoff,
                              corePolarization=settings.corePolarization ) )
end

end # module
