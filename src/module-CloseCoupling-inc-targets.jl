
#####################################################################################################################
#####  Consistency of the input and the levels of the target  #######################################################
#####################################################################################################################

"""
`CloseCoupling.checkComputation(comp::CloseCoupling.Computation)`
    ... checks that all given parameters can be taken into account. An error is raised for a setting that would otherwise be ignored, such
        as a Breit interaction, which is not yet part of the inner region; nothing is returned.
"""
function checkComputation(comp::CloseCoupling.Computation)
    sa = "CloseCoupling.checkComputation(): "
    length(comp.targetConfigs) == 0   &&   error(sa * "no target configurations are given.")
    nElectrons = unique( [ conf.NoElectrons   for  conf in comp.targetConfigs ] )
    length(nElectrons) == 1           ||
        error(sa * "all target configurations must have the same number of electrons; found $nElectrons.")
    comp.nuclearModel.Z > nElectrons[1]   ||
        error(sa * "the target must be a positive ion, but it has $(nElectrons[1]) electrons for Z = $(comp.nuclearModel.Z).")

    settings = comp.asfSettings
    settings.eeInteractionCI isa CoulombInteraction   ||
        error(sa * "asfSettings.eeInteractionCI = $(settings.eeInteractionCI) is not supported; the inner region includes the Coulomb " *
                   "interaction only.")
    settings.qedModel isa NoneQed         ||   error(sa * "asfSettings.qedModel = $(settings.qedModel) is not supported.")
    settings.levelSelectionCI.active      &&
        error(sa * "asfSettings.levelSelectionCI is not supported; select the targetConfigs instead.")
    nElectrons[1] == 1   ||   settings.scField isa Basics.ALField   ||
        error(sa * "asfSettings.scField = $(settings.scField) is not supported for a target with several electrons. The orbitals must " *
                   "include the exact exchange with the core as given by Basics.ALField().")

    if  comp.approach isa RmatrixApproach
        approach = comp.approach
        approach.compactOrbitals >= 0   ||   error(sa * "approach.compactOrbitals must not be negative.")
        nElectrons[1] == 1   ||   approach.correlationCutoff == 0.   ||
            error(sa * "approach.correlationCutoff is supported for targets with one electron only; use approach.compactOrbitals instead.")
        nElectrons[1] == 1   &&   approach.correlationCutoff == 0.   &&
            error(sa * "for a target with one electron, approach.correlationCutoff must be given; it selects the pairs of orbitals that " *
                       "describe the initial level.")
        nElectrons[1] == 1   &&   approach.compactOrbitals != 0   &&
            error(sa * "approach.compactOrbitals is not supported for targets with one electron; use approach.correlationCutoff instead.")
    end

    return( nothing )
end


"""
`CloseCoupling.closedSubshells(targetLevels::Array{Level,1})`
    ... determines the subshells that are fully occupied in all CSF of all target levels, i.e. the core. A subshells::Array{Subshell,1} is
        returned.
"""
function closedSubshells(targetLevels::Array{Level,1})
    closed(level) = [ sh   for  (i, sh) in enumerate(level.basis.subshells)
                           if  all( csf -> csf.occupation[i] == Basics.subshell_2j(sh) + 1, level.basis.csfs ) ]

    return( Base.sort( reduce(intersect, [closed(level)   for  level in targetLevels]), lt=Base.isless ) )
end


"""
`CloseCoupling.determineKappas(targetLevels::Array{Level,1}, symmetries::Array{LevelSymmetry,1})`
    ... determines all partial waves that couple one of the target levels to one of the given total symmetries. A kappas::Array{Int64,1}
        with increasing orbital angular momentum is returned.
"""
function determineKappas(targetLevels::Array{Level,1}, symmetries::Array{LevelSymmetry,1})
    kappas = Int64[]
    for  level in targetLevels,  symmetry in symmetries
        kappas = union( kappas, AngularMomentum.allowedKappaSymmetries(LevelSymmetry(level.J, level.parity), symmetry) )
    end

    return( Base.sort( kappas, by = kappa -> (Basics.subshell_l(Subshell(999,kappa)), -kappa) ) )
end


"""
`CloseCoupling.displayTargetLevels(stream::IO, targetLevels::Array{Level,1})`
    ... displays the target levels with their configuration and excitation energy in a neat table; nothing is returned.
"""
function displayTargetLevels(stream::IO, targetLevels::Array{Level,1})
    core = CloseCoupling.closedSubshells(targetLevels)
    println(stream, "\n  Target levels of the close-coupling computation, with the common core  " * join(string.(core), " ") * " :\n")
    println(stream, "   Level    J^P        Energy [Hartree]      Excitation " * TableStrings.inUnits("energy") * "        Open subshells")
    println(stream, "  " * "-"^100)
    for  (i, level) in enumerate(targetLevels)
        csf  = level.basis.csfs[1]
        open = [ string(sh) * "^$(csf.occupation[k])"   for  (k, sh) in enumerate(level.basis.subshells)
                                                        if  !(sh in core)   &&   csf.occupation[k] > 0 ]
        println(stream, "   " * rpad(string(i), 7) * "  " * rpad(string(LevelSymmetry(level.J, level.parity)), 9) *
                        @sprintf("%18.8f", level.energy) * "    " *
                        @sprintf("%16.6f", Defaults.convertUnits("energy: from atomic", level.energy - targetLevels[1].energy)) *
                        "           " * join(open, " "))
    end
    println(stream, "  " * "-"^100)

    return( nothing )
end


"""
`CloseCoupling.generateCompactLevels(approach::CloseCoupling.RmatrixApproach, comp::CloseCoupling.Computation,
                                     targetLevels::Array{Level,1}, kappas::Array{Int64,1})`
    ... generates the additional target levels with approach.compactOrbitals further orbitals for each of the given partial waves. These
        orbitals are the lowest states of the bare nucleus that are orthogonal to all target orbitals; they carry the next free
        principal quantum numbers and occupy the place of the outermost electron. These are no levels of the ion, but describe how the
        outer electrons avoid each other.

        An error is raised if the targets do not consist of one electron outside of a common closed core, since the place of the
        additional electron would not be defined. A levels::Array{Level,1} is returned.
"""
function generateCompactLevels(approach::CloseCoupling.RmatrixApproach, comp::CloseCoupling.Computation, targetLevels::Array{Level,1},
                               kappas::Array{Int64,1})
    levels = Level[];    approach.compactOrbitals == 0   &&   return( levels )
    core   = CloseCoupling.closedSubshells(targetLevels);    NoCore = sum( Basics.subshell_2j(sh) + 1   for  sh in core;  init=0 )
    NoCore == targetLevels[1].basis.NoElectrons - 1   ||
        error("CloseCoupling.generateCompactLevels(): approach.compactOrbitals is supported only for targets with one electron outside " *
              "of a common closed core; the core  $(join(string.(core), " "))  leaves " *
              "$(targetLevels[1].basis.NoElectrons - NoCore) electrons.")

    orbitals = Dict{Subshell,Orbital}();    for  level in targetLevels    merge!(orbitals, level.basis.orbitals)    end
    channels = [ Rmatrix.Channel(targetLevels[1], kappa, Subshell(1001,kappa), 0.)   for  kappa in kappas ]
    settings = Rmatrix.Settings(Rmatrix.Settings(); kappaList=kappas, continuumEnergyCutoff=approach.continuumEnergyCutoff)
    primitives = Bsplines.generatePrimitives(comp.grid)
    states   = Rmatrix.generateContinuumBasis(channels, settings, comp.nuclearModel, primitives;
                                              orthogonalTo=collect(values(orbitals)))
    nMax     = maximum( [ sh.n   for  sh in keys(orbitals) ] )
    for  kappa in kappas,  i = 1:approach.compactOrbitals
        length(states[kappa].values) >= i   ||
            error("CloseCoupling.generateCompactLevels(): there are only $(length(states[kappa].values)) states with kappa = $kappa " *
                  "below approach.continuumEnergyCutoff.")
        sh           = Subshell( max(nMax, Basics.subshell_l(Subshell(999,kappa))) + i, kappa )
        orbitals[sh] = Bsplines.generateOrbitalFromVector(sh, states[kappa].values[i], states[kappa].vectors[i], primitives;
                                                          canonicalize=false)
        occupation   = Dict{Subshell,Int64}( c => Basics.subshell_2j(c) + 1   for  c in core );    occupation[sh] = 1
        append!( levels, CloseCoupling.generateLevels(ConfigurationR(occupation, NoCore + 1), orbitals, comp) )
    end

    return( levels )
end


"""
`CloseCoupling.generateLevels(conf::ConfigurationR, orbitals::Dict{Subshell,Orbital}, comp::CloseCoupling.Computation)`
    ... generates the levels of a single relativistic configuration with the given orbitals. An error is raised if the configuration has
        several CSF of the same symmetry, since the R-matrix basis needs each configuration to belong to one level of this symmetry. A
        levels::Array{Level,1} is returned.
"""
function generateLevels(conf::ConfigurationR, orbitals::Dict{Subshell,Orbital}, comp::CloseCoupling.Computation)
    levels    = Level[]
    subshells = Base.sort( [ sh   for  (sh, occ) in conf.subshells   if  occ > 0 ], lt=Base.isless )
    csfs      = Basics.generateCsfRs(conf, subshells)
    for  symmetry in unique( [ LevelSymmetry(csf.J, csf.parity)   for  csf in csfs ] )
        symCsfs = filter( csf -> LevelSymmetry(csf.J, csf.parity) == symmetry, csfs )
        length(symCsfs) == 1   ||
            error("CloseCoupling.generateLevels(): the target configuration $conf has $(length(symCsfs)) CSF of symmetry $symmetry. Such " *
                  "open shells are not yet supported, since these CSF contribute to several target levels.")
        basis   = Basis(true, conf.NoElectrons, subshells, symCsfs, Subshell[], Dict(sh => orbitals[sh]   for  sh in subshells))
        energy  = Hamiltonian.setupMatrix(symmetry, basis, comp.nuclearModel, comp.grid, comp.asfSettings,
                                          InteractionStrength.XLCache())[1,1]
        push!( levels, Level(symmetry.J, AngularM64(symmetry.J), symmetry.parity, 1, energy, 0., true, basis, [1.0]) )
    end

    return( levels )
end


"""
`CloseCoupling.generateTargetLevels(comp::CloseCoupling.Computation)`
    ... generates the levels of comp.targetConfigs in the order of increasing energy. For targets with several electrons, all levels share
        one set of orbitals from a mean-field computation for all configurations together. Targets with one electron are generated in the
        field of the nucleus alone.

        EACH LEVEL BELONGS TO ONE RELATIVISTIC CONFIGURATION; the mixing of different configurations in the target is not included. For
        an electron outside of a closed core, this mixing is small, since the orbitals are the solutions of the mean field. A single hole
        in a closed shell, such as 2p^5, is supported as well, but an error is raised for open shells with several levels of the same
        symmetry, such as 2p^3. A targetLevels::Array{Level,1} is returned.
"""
function generateTargetLevels(comp::CloseCoupling.Computation)
    orbitals = Dict{Subshell,Orbital}()
    if  comp.targetConfigs[1].NoElectrons == 1
        # The orbitals of the bare nucleus do not depend on the other configurations.
        for  conf in comp.targetConfigs
            multiplet = SelfConsistent.performSCF([conf], comp.nuclearModel, comp.grid, comp.asfSettings; printout=false)
            merge!( orbitals, multiplet.levels[1].basis.orbitals )
        end
    else
        multiplet = SelfConsistent.performSCF(comp.targetConfigs, comp.nuclearModel, comp.grid, comp.asfSettings; printout=false)
        merge!( orbitals, multiplet.levels[1].basis.orbitals )
    end

    levels = Level[]
    for  conf in comp.targetConfigs
        confLevels = Level[]
        for  confR in Basics.generateConfigurations(Basics.RelativisticConfigurations(), conf)
            append!( confLevels, CloseCoupling.generateLevels(confR, orbitals, comp) )
        end
        allunique( [ LevelSymmetry(level.J, level.parity)   for  level in confLevels ] )   ||
            error("CloseCoupling.generateTargetLevels(): the target configuration $conf has several levels of the same symmetry, which " *
                  "mix strongly. Such open shells are not yet supported.")
        append!( levels, confLevels )
    end

    return( Base.sort(levels, by = level -> level.energy) )
end
