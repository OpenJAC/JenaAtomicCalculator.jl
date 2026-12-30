
#####################################################################################################################
#####  Photoionization  #############################################################################################
#####################################################################################################################

"""
`CloseCoupling.computeCrossSections(scheme::CloseCoupling.PhotoIonizationScheme, approach::CloseCoupling.RmatrixApproach,
                                    comp::CloseCoupling.Computation)`
    ... computes the photoionization cross sections of the given scheme by the R-matrix method. It combines the following steps:

            (1) the target levels (`generateTargetLevels`) and, if requested, the additional levels with compact orbitals
                (`generateCompactLevels`);
            (2) the partial waves of the free electron, which are the same for the initial and all final symmetries;
            (3) the initial level as the lowest state of its symmetry in the same inner region (`generateInitialLevel`);
            (4) the cross sections for each final symmetry (`PhotoIonizationRmatrix.computeCrossSectionsResolved`).

        For electric multipoles, the contributions of the closed core to the Coulomb gauge are always included; cf.
        `PhotoIonizationRmatrix.computeCoreExchangeAmplitude`. A `(targetLevels::Array{Level,1}, initialLevel::Level,
        crossSections::Array{CloseCoupling.PhotoCrossSection,1})::NamedTuple` is returned, with the energies in the given order: first
        those of scheme.photonEnergies and then those of scheme.electronEnergies.
"""
function computeCrossSections(scheme::CloseCoupling.PhotoIonizationScheme, approach::CloseCoupling.RmatrixApproach,
                              comp::CloseCoupling.Computation)
    finalSymmetries = length(scheme.finalSymmetries) > 0   ?   scheme.finalSymmetries   :
                      AngularMomentum.allowedMultipoleSymmetries(scheme.initialSymmetry, scheme.multipole)

    targetLevels = CloseCoupling.generateTargetLevels(comp)
    kappas       = length(approach.kappaList) > 0   ?   approach.kappaList   :
                   CloseCoupling.determineKappas(targetLevels, vcat(scheme.initialSymmetry, finalSymmetries))
    append!( targetLevels, CloseCoupling.generateCompactLevels(approach, comp, targetLevels, kappas) )
    Base.sort!( targetLevels, by = level -> level.energy )

    coreExchange = scheme.multipole.electric   &&   length(CloseCoupling.closedSubshells(targetLevels)) > 0
    settings     = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings();
                       kappaList=kappas,                                    continuumEnergyCutoff=approach.continuumEnergyCutoff,
                       correlationCutoff=approach.correlationCutoff,        correlationMaxL=approach.correlationMaxL,
                       coreExchange=coreExchange,                           corePolarization=comp.asfSettings.corePolarization,
                       multipole=scheme.multipole )
    initialLevel = CloseCoupling.generateInitialLevel(scheme.initialSymmetry, targetLevels, comp, settings)

    ionization     = targetLevels[1].energy - initialLevel.energy
    photonEnergies = vcat( Float64[ Defaults.convertUnits("energy: to atomic", en)                for  en in scheme.photonEnergies ],
                           Float64[ Defaults.convertUnits("energy: to atomic", en) + ionization   for  en in scheme.electronEnergies ] )
    any( photonEnergies .<= ionization )   &&
        error("CloseCoupling.computeCrossSections(): all energies must be above the ionization threshold of $ionization Hartree.")

    results = [ PhotoIonizationRmatrix.computeCrossSectionsResolved(initialLevel, targetLevels, symmetry, comp.nuclearModel, comp.grid,
                                                                    photonEnergies, settings)   for  symmetry in finalSymmetries ]
    crossSections = PhotoCrossSection[]
    for  (i, omega) in enumerate(photonEnergies)
        partialCs = [ (symmetry, results[s][i].crossSection)   for  (s, symmetry) in enumerate(finalSymmetries) ]
        total     = EmProperty( sum( cs.Coulomb   for  (sym, cs) in partialCs ), sum( cs.Babushkin   for  (sym, cs) in partialCs ) )
        push!( crossSections, PhotoCrossSection(omega, omega - ionization, total, partialCs) )
    end

    return( (targetLevels=targetLevels, initialLevel=initialLevel, crossSections=crossSections) )
end


"""
`CloseCoupling.displayCrossSections(stream::IO, crossSections::Array{CloseCoupling.PhotoCrossSection,1})`
    ... displays the photoionization cross sections in both gauges in a neat table; nothing is returned.
"""
function displayCrossSections(stream::IO, crossSections::Array{CloseCoupling.PhotoCrossSection,1})
    inEnergy = TableStrings.inUnits("energy");    inCs = TableStrings.inUnits("cross section")
    println(stream, "\n  Photoionization cross sections by a close-coupling computation:\n")
    println(stream, "     Photon energy    Electron energy     Cou -- total cross section -- Bab")
    println(stream, "     " * rpad(inEnergy, 17) * rpad(inEnergy, 26) * inCs)
    println(stream, "  " * "-"^75)
    for  cs in crossSections
        println(stream, "  " * @sprintf("%14.6f", Defaults.convertUnits("energy: from atomic", cs.photonEnergy)) *
                        "   " * @sprintf("%14.6f", Defaults.convertUnits("energy: from atomic", cs.electronEnergy)) *
                        "      " * @sprintf("%.5e", Defaults.convertUnits("cross section: from atomic", cs.crossSection.Coulomb)) *
                        "    " * @sprintf("%.5e", Defaults.convertUnits("cross section: from atomic", cs.crossSection.Babushkin)))
    end
    println(stream, "  " * "-"^75)

    return( nothing )
end


"""
`CloseCoupling.generateInitialLevel(symmetry::LevelSymmetry, targetLevels::Array{Level,1}, comp::CloseCoupling.Computation,
                                    settings::PhotoIonizationRmatrix.Settings)`
    ... generates the initial level as the lowest state of the given symmetry in the inner region with the same target levels. It includes
        the same correlation and orbitals as the final states, but it must vanish at the edge of the box. An error is raised if this state
        is not bound. A level::Level is returned.
"""
function generateInitialLevel(symmetry::LevelSymmetry, targetLevels::Array{Level,1}, comp::CloseCoupling.Computation,
                              settings::PhotoIonizationRmatrix.Settings)
    if  targetLevels[1].basis.NoElectrons == 1
        level  = PhotoIonizationRmatrix.generateCorrelatedLevel(symmetry, targetLevels, comp.nuclearModel, comp.grid, settings)
    else
        region = PhotoIonizationRmatrix.generateInnerRegion(targetLevels, symmetry, comp.nuclearModel, comp.grid, settings)
        level  = Level(symmetry.J, AngularM64(symmetry.J), symmetry.parity, 1, region.eigen.values[1], 0., true, region.basis,
                       region.eigen.vectors[1])
    end
    level.energy < targetLevels[1].energy   ||
        error("CloseCoupling.generateInitialLevel(): the lowest state of symmetry $symmetry has the energy $(level.energy) Hartree and " *
              "lies above the lowest target level with $(targetLevels[1].energy) Hartree; it is not bound.")

    return( level )
end


"""
`CloseCoupling.perform(scheme::CloseCoupling.PhotoIonizationScheme, comp::CloseCoupling.Computation; output::Bool=false)`
    ... performs a photoionization computation and displays the target levels, the ionization energy and the cross sections. If output =
        true, a results::Dict{Any,Any} is returned with the keys CloseCoupling.TargetLevels, CloseCoupling.InitialLevel and
        CloseCoupling.PhotoIonizationScheme, the last of which gives the crossSections::Array{CloseCoupling.PhotoCrossSection,1}; otherwise,
        nothing is returned.
"""
function perform(scheme::CloseCoupling.PhotoIonizationScheme, comp::CloseCoupling.Computation; output::Bool=false)
    length(scheme.photonEnergies) + length(scheme.electronEnergies) > 0   ||
        error("CloseCoupling.perform(): neither scheme.photonEnergies nor scheme.electronEnergies are given.")
    data = CloseCoupling.computeCrossSections(scheme, comp.approach, comp)

    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    ionization = Defaults.convertUnits("energy: from atomic", data.targetLevels[1].energy - data.initialLevel.energy)
    for  stream in (printSummary   ?   [stdout, iostream]   :   [stdout])
        CloseCoupling.displayTargetLevels(stream, data.targetLevels)
        println(stream, "\n  Initial level  $(scheme.initialSymmetry)  with an ionization energy of " * @sprintf("%.6f ", ionization) *
                        TableStrings.inUnits("energy"))
        CloseCoupling.displayCrossSections(stream, data.crossSections)
    end

    output   ||   return( nothing )
    return( Dict{Any,Any}( CloseCoupling.TargetLevels => data.targetLevels,    CloseCoupling.InitialLevel => data.initialLevel,
                           CloseCoupling.PhotoIonizationScheme => data.crossSections ) )
end
