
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
    ... displays the target levels with their excitation energy, their leading CSF and its weight in a neat table; nothing is returned.
"""
function displayTargetLevels(stream::IO, targetLevels::Array{Level,1})
    core = CloseCoupling.closedSubshells(targetLevels)
    println(stream, "\n  Target levels of the close-coupling computation, with the common core  " * join(string.(core), " ") * " :\n")
    println(stream, "   Level    J^P        Energy [Hartree]      Excitation " * TableStrings.inUnits("energy") *
                    "     Weight     Open subshells")
    println(stream, "  " * "-"^100)
    for  (i, level) in enumerate(targetLevels)
        weight, ic = findmax( abs2.(level.mc) );    csf = level.basis.csfs[ic]
        open = [ string(sh) * "^$(csf.occupation[k])"   for  (k, sh) in enumerate(level.basis.subshells)
                                                        if  !(sh in core)   &&   csf.occupation[k] > 0 ]
        println(stream, "   " * rpad(string(i), 7) * "  " * rpad(string(LevelSymmetry(level.J, level.parity)), 9) *
                        @sprintf("%18.8f", level.energy) * "    " *
                        @sprintf("%16.6f", Defaults.convertUnits("energy: from atomic", level.energy - targetLevels[1].energy)) *
                        "      " * @sprintf("%7.3f", weight) * "     " * join(open, " "))
    end
    println(stream, "  " * "-"^100)

    return( nothing )
end


"""
`CloseCoupling.generateCompactOrbitals(approach::CloseCoupling.RmatrixApproach, comp::CloseCoupling.Computation,
                                       targetLevels::Array{Level,1}, kappas::Array{Int64,1})`
    ... generates approach.compactOrbitals further orbitals for each of the given partial waves up to approach.correlationMaxL. These
        orbitals are the lowest states of the bare nucleus that are orthogonal to all orbitals of the target levels, and they carry the
        next free principal quantum numbers. An orbitals::Dict{Subshell,Orbital} with the additional orbitals only is returned.
"""
function generateCompactOrbitals(approach::CloseCoupling.RmatrixApproach, comp::CloseCoupling.Computation, targetLevels::Array{Level,1},
                                 kappas::Array{Int64,1})
    kappas = filter( kappa -> Basics.subshell_l(Subshell(999,kappa)) <= approach.correlationMaxL, kappas )
    length(kappas) > 0   ||
        error("CloseCoupling.generateCompactOrbitals(): approach.correlationMaxL = $(approach.correlationMaxL) excludes all partial waves.")

    targetOrbitals = Dict{Subshell,Orbital}();    for  level in targetLevels    merge!(targetOrbitals, level.basis.orbitals)    end
    channels   = [ Rmatrix.Channel(targetLevels[1], kappa, Subshell(1001,kappa), 0.)   for  kappa in kappas ]
    settings   = Rmatrix.Settings(Rmatrix.Settings(); kappaList=kappas, continuumEnergyCutoff=approach.continuumEnergyCutoff)
    primitives = Bsplines.generatePrimitives(comp.grid)
    states     = Rmatrix.generateContinuumBasis(channels, settings, comp.nuclearModel, primitives;
                                                orthogonalTo=collect(values(targetOrbitals)))
    nMax       = maximum( [ sh.n   for  sh in keys(targetOrbitals) ] )

    orbitals = Dict{Subshell,Orbital}()
    for  kappa in kappas,  i = 1:approach.compactOrbitals
        length(states[kappa].values) >= i   ||
            error("CloseCoupling.generateCompactOrbitals(): there are only $(length(states[kappa].values)) states with kappa = $kappa " *
                  "below approach.continuumEnergyCutoff.")
        sh           = Subshell( max(nMax, Basics.subshell_l(Subshell(999,kappa))) + i, kappa )
        orbitals[sh] = Bsplines.generateOrbitalFromVector(sh, states[kappa].values[i], states[kappa].vectors[i], primitives;
                                                          canonicalize=false)
    end

    return( orbitals )
end


"""
`CloseCoupling.generateLevels(confs::Array{ConfigurationR,1}, orbitals::Dict{Subshell,Orbital}, comp::CloseCoupling.Computation)`
    ... generates all levels of the given relativistic configurations with the given orbitals. The Hamiltonian is diagonalized for all CSF
        of the same symmetry together, so that every level may be a superposition of all configurations. A levels::Array{Level,1} in the
        order of increasing energy is returned.
"""
function generateLevels(confs::Array{ConfigurationR,1}, orbitals::Dict{Subshell,Orbital}, comp::CloseCoupling.Computation)
    levels    = Level[]
    subshells = Base.sort( unique( [ sh   for  conf in confs   for  (sh, occ) in conf.subshells   if  occ > 0 ] ), lt=Base.isless )
    csfs      = reduce( vcat, [ Basics.generateCsfRs(conf, subshells)   for  conf in confs ] )
    for  symmetry in unique( [ LevelSymmetry(csf.J, csf.parity)   for  csf in csfs ] )
        symCsfs = filter( csf -> LevelSymmetry(csf.J, csf.parity) == symmetry, csfs )
        basis   = Basis(true, confs[1].NoElectrons, subshells, symCsfs, Subshell[], Dict(sh => orbitals[sh]   for  sh in subshells))
        matrix  = Hamiltonian.setupMatrix(symmetry, basis, comp.nuclearModel, comp.grid, comp.asfSettings, InteractionStrength.XLCache())
        eigen   = Basics.diagonalize(MatrixWithLinearAlgebra(), matrix)
        for  k = 1:length(symCsfs)
            # The largest coefficient of each level is positive.
            mc = eigen.vectors[k];    mc = sign(mc[argmax(abs.(mc))]) * mc
            push!( levels, Level(symmetry.J, AngularM64(symmetry.J), symmetry.parity, k, eigen.values[k], 0., true, basis, mc) )
        end
    end

    return( Base.sort(levels, by = level -> level.energy) )
end


"""
`CloseCoupling.generateTargetLevels(comp::CloseCoupling.Computation)`
    ... generates the levels of comp.targetConfigs in the order of increasing energy. For targets with several electrons, all levels share
        one set of orbitals from a mean-field computation for all configurations together, and each level is a superposition of all CSF of
        its symmetry. Open shells with several levels of the same symmetry, such as 2p^3, are therefore supported. Targets with one
        electron are generated in the field of the nucleus alone, where the configurations do not mix. A targetLevels::Array{Level,1} is
        returned.
"""
function generateTargetLevels(comp::CloseCoupling.Computation)
    if  comp.targetConfigs[1].NoElectrons == 1
        # The orbitals of the bare nucleus do not depend on the other configurations and are eigenstates already.
        levels = Level[]
        for  conf in unique(comp.targetConfigs)
            multiplet = SelfConsistent.performSCF([conf], comp.nuclearModel, comp.grid, comp.asfSettings; printout=false)
            for  confR in Basics.generateConfigurations(Basics.RelativisticConfigurations(), conf)
                append!( levels, CloseCoupling.generateLevels([confR], multiplet.levels[1].basis.orbitals, comp) )
            end
        end
        return( Base.sort(levels, by = level -> level.energy) )
    end

    multiplet = SelfConsistent.performSCF(comp.targetConfigs, comp.nuclearModel, comp.grid, comp.asfSettings; printout=false)

    return( CloseCoupling.generateLevels(CloseCoupling.relativisticConfigurations(comp), multiplet.levels[1].basis.orbitals, comp) )
end


"""
`CloseCoupling.includeCompactOrbitals(approach::CloseCoupling.RmatrixApproach, comp::CloseCoupling.Computation,
                                      targetLevels::Array{Level,1}, kappas::Array{Int64,1})`
    ... generates the levels of comp.targetConfigs together with those configurations in which ONE electron of an open subshell is replaced
        by a compact orbital; cf. `CloseCoupling.generateCompactOrbitals`. The given targetLevels provide the orbitals and the closed core,
        which remains fully occupied. Apart from the lowest ones, the resulting levels are no levels of the ion, but describe how the
        electrons avoid each other at short distances.

        Since only one electron is replaced, these configurations describe the pair correlation of the N-electron atom, but NOT that of the
        ion: for an ion with two or more electrons in open subshells, the ionization energy becomes too large.

        The targetLevels themselves are returned if no compact orbitals are requested, and an error is raised if the target has no open
        subshells. A levels::Array{Level,1} in the order of increasing energy is returned.
"""
function includeCompactOrbitals(approach::CloseCoupling.RmatrixApproach, comp::CloseCoupling.Computation, targetLevels::Array{Level,1},
                                kappas::Array{Int64,1})
    approach.compactOrbitals == 0   &&   return( targetLevels )
    core     = CloseCoupling.closedSubshells(targetLevels)
    confs    = CloseCoupling.relativisticConfigurations(comp)
    all( conf -> all( sh -> conf.subshells[sh] == 0  ||  sh in core, keys(conf.subshells) ), confs )   &&
        error("CloseCoupling.includeCompactOrbitals(): approach.compactOrbitals needs a target with open subshells, but all electrons " *
              "belong to the closed core  $(join(string.(core), " ")).")
    compact  = CloseCoupling.generateCompactOrbitals(approach, comp, targetLevels, kappas)
    orbitals = copy(compact);    for  level in targetLevels    merge!(orbitals, level.basis.orbitals)    end

    replaced = Dict{Subshell,Int64}[]
    for  conf in confs,  (sh, occ) in conf.subshells
        (occ == 0   ||   sh in core)   &&   continue
        for  new in keys(compact)
            subshells = filter( entry -> entry[2] > 0, conf.subshells );    subshells[sh] = occ - 1;    subshells[new] = 1
            push!( replaced, filter(entry -> entry[2] > 0, subshells) )
        end
    end
    # A fixed order of the configurations makes the computation reproducible.
    byName(subshells) = join( [ "$sh^$(subshells[sh])"   for  sh in Base.sort(collect(keys(subshells)), lt=Base.isless) ], " " )
    append!( confs, [ ConfigurationR(subshells, confs[1].NoElectrons)   for  subshells in Base.sort(unique(replaced), by=byName) ] )

    return( CloseCoupling.generateLevels(confs, orbitals, comp) )
end


"""
`CloseCoupling.relativisticConfigurations(comp::CloseCoupling.Computation)`
    ... determines the relativistic configurations of all comp.targetConfigs, each of them once. A confs::Array{ConfigurationR,1} is
        returned.
"""
function relativisticConfigurations(comp::CloseCoupling.Computation)
    confs = ConfigurationR[]
    for  conf in unique(comp.targetConfigs)
        append!( confs, Basics.generateConfigurations(Basics.RelativisticConfigurations(), conf) )
    end

    return( confs )
end
