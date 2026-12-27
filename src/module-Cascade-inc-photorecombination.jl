
# Functions and methods for scheme::Cascade.RadiativeRecombinationScheme computations


"""
`Cascade.computeContinuumOrbitals(scheme::Cascade.RadiativeRecombinationScheme, comp::Cascade.Computation, level::ManyElectron.Level)` 
    ... computes in turn all the necessary continuum orbitals for the given energy grid and maxKappa value; a tuple
        (cOrbitals, cPhases)::Tuple{Dict{Subshell, Orbital}, Dict{Subshell, Float64}} is returned. The scattering phase is kept
        alongside each orbital because it is needed by the amplitudes: it cancels in a cross section but not in an angular parameter.
"""
function computeContinuumOrbitals(scheme::Cascade.RadiativeRecombinationScheme, comp::Cascade.Computation, level::ManyElectron.Level)
    cOrbitals = Dict{Subshell, Orbital}();    cPhases = Dict{Subshell, Float64}()
    # Generate potential for continuum orbitals for this step
    maxFreeElectronEnergy_au  = Defaults.convertUnits("energy: to atomic", scheme.maxFreeElectronEnergy)
    enGrid       = Radial.GridGL(Radial.GridGaussLegendreFinite(), 0.0, maxFreeElectronEnergy_au, scheme.NoFreeElectronEnergies, printout=false)
    maxKappa     = maximum(scheme.lValues) + 1
    # item 9b: minEnergy is the Gauss-Legendre grid's own lowest node, not 0.0 -- a sine convention would warn
    # (never refuse) near threshold here, since no finite box holds one wavelength at E -> 0.
    nrContinuum  = Continuum.gridConsistency(maximum(enGrid.t) + 0.1, comp.grid; minEnergy=minimum(enGrid.t))
    contSettings = Continuum.Settings(false, nrContinuum);   
    npot         = Nuclear.nuclearPotential(comp.nuclearModel, comp.grid)
    # wp1 = compute("radial potential: core-Hartree", grid, wLevel)
    # wp2 = compute("radial potential: Hartree-Slater", grid, wLevel)
    wp           = Basics.computePotential(Basics.DFSField(1.0), comp.grid, level)
    pot          = Basics.add(npot, wp)
    #  Generate continuum orbitals
    for  (ie, en)  in  enumerate(enGrid.t)
        for  kappa = -maxKappa:maxKappa     
            if  kappa == 0      continue    end
            sh    = Subshell(100+ie, kappa)
            cOrbital, phase, normF  = Continuum.generateOrbitalLocalPotential(en, sh, pot, contSettings)
            cOrbitals[sh]           = cOrbital;      cPhases[sh] = phase
            println(">> New continum orbital generated for $sh and energy $en ")
        end
    end
    
    return( cOrbitals, cPhases )
end


"""
`Cascade.computeSteps(scheme::Cascade.RadiativeRecombinationScheme, comp::Cascade.Computation, stepList::Array{Cascade.Step,1})` 
    ... computes in turn all the requested capture amplitudes as well as PhotoRecombination.Line's, etc. for all pre-specified 
        radiative recombination steps of the cascade. When compared with standard computations of these atomic processes, however, 
        the amount of output is largely reduced and often just printed into the summary file. 
        A set of  data::Cascade.CaptureData  is returned.
"""
function computeSteps(scheme::Cascade.RadiativeRecombinationScheme, comp::Cascade.Computation, stepList::Array{Cascade.Step,1})
    linesRR = PhotoRecombination.Line[]
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    maxFreeElectronEnergy_au  = Defaults.convertUnits("energy: to atomic", scheme.maxFreeElectronEnergy)
    enGrid       = Radial.GridGL(Radial.GridGaussLegendreFinite(), 0.0, maxFreeElectronEnergy_au, scheme.NoFreeElectronEnergies, printout=false)
    nt = 0;   st = 0;   previousMeanEn = 0.
    # First compute all necessary continuum orbitals
    cOrbitals, cPhases = Cascade.computeContinuumOrbitals(scheme, comp, stepList[1].initialMultiplet.levels[1])
    
    for  step  in  stepList
        st = st + 1
        nc = length(step.initialMultiplet.levels) * length(step.finalMultiplet.levels)
        sa = "\n  $st) Perform $(string(step.process)) amplitude computations for up to $nc decay lines (without selection rules): "
        println(sa);    if  printSummary   println(iostream, sa)   end 
                                                
        if      step.process == Basics.Rec()
            newLines = PhotoRecombination.computeLinesWithContinuumOrbital(step.finalMultiplet, step.initialMultiplet, comp.nuclearModel, 
                                                                            comp.grid, cOrbitals, cPhases, enGrid, step.settings, output=true) 
            append!(linesRR, newLines);    nt = length(linesRR)
        else   error("Unsupported atomic process for cascade computations.")
        end
        sa = "     Step $st:: A total of $(length(newLines)) $(string(step.process)) lines are calculated, giving now rise " *
                "to a total of $nt $(string(step.process)) decay lines."
        println(sa);    if  printSummary   println(iostream, sa)   end 
    end

    data = Cascade.Data{PhotoRecombination.Line}(linesRR)
end



"""
`Cascade.determineSteps(scheme::Cascade.RadiativeRecombinationScheme, comp::Cascade.Computation, 
                        initialList::Array{Cascade.Block,1}, capturedList::Array{Cascade.Block,1})`  
    ... determines all step::Cascade.Step's that need to be computed for this radiative recombination cascade. It considers the 
        radiative recombination between the blocks from the initialList and captureList. It checks that at least on pair of
        levels supports such a `radiative stabilization' within the step. A stepList::Array{Cascade.Step,1} is returned, and 
        for which subsequently all required capture amplitudes and rates/cross sections are computed.
"""
function determineSteps(scheme::Cascade.RadiativeRecombinationScheme, comp::Cascade.Computation, 
                        initialList::Array{Cascade.Block,1}, capturedList::Array{Cascade.Block,1})
    # Determine a (free-electron) energy grid 
    println(" ")
    # NB: settings.electronEnergies are in USER units -- PhotoRecombination.determineLines converts them with
    # convertUnits("energy: to atomic", ...).  This grid must therefore be spanned with the RAW
    # scheme.maxFreeElectronEnergy, not the converted one; the *_au value below is only used for the
    # continuum orbitals in computeSteps/computeContinuumOrbitals, which work in atomic units.
    maxFreeElectronEnergy_au  = Defaults.convertUnits("energy: to atomic", scheme.maxFreeElectronEnergy)
    enGrid       = Radial.GridGL(Radial.GridGaussLegendreFinite(), 0.0, scheme.maxFreeElectronEnergy,
                                 scheme.NoFreeElectronEnergies, printout=true)
    println(">> Energy grid points:  $(first(enGrid.t, 3))  ...  $(last(enGrid.t, 3))")
    stepList = Cascade.Step[]
    if  comp.approach  in  [Cascade.AverageSCA(), Cascade.SCA()]
        for  capturedBlock in capturedList
            for  initialBlock in initialList
                if  initialBlock.NoElectrons + 1 != capturedBlock.NoElectrons   error("stop a")     end
                # Check that at least one energy supports radiative stabilization
                maxKappa = maximum(scheme.lValues) + 1
                settings = PhotoRecombination.Settings(scheme.multipoles, [UseCoulomb, UseBabushkin], enGrid.t,
                                                        Float64[], false, false, false, false, true, maxKappa, LineSelection(), nothing)
                push!( stepList, Cascade.Step(Basics.Rec(), settings, initialBlock.confs,     capturedBlock.confs,     
                                                                        initialBlock.multiplet, capturedBlock.multiplet ) )
            end
        end

    else  error("Unsupported cascade approach.")
    end
    return( stepList )
end


"""
`Cascade.generateBlocks(scheme::Cascade.RadiativeRecombinationScheme, comp::Cascade.Computation,
                         confs::Array{Configuration,1}, ionLevel::ManyElectron.Level; printout::Bool=true)`
    ... generate all block::Cascade.Block's, that need to be computed for this radiative recombination cascade, and compute also the 
        corresponding multiplets. The different cascade approaches help realize different strategies how these blocks are 
        selected and computed. In the approach AverageSCA, a configuration with a shell that the initial ion does not have, is built
        from the orbitals of the ion and those of `Cascade.generateOrbitalsForIon`, without any further self-consistent field; all
        other configurations get their own self-consistent field. The result does therefore not depend on the sequence of confs.
        A blockList::Array{Cascade.Block,1} is returned.
"""
function generateBlocks(scheme::Cascade.RadiativeRecombinationScheme, comp::Cascade.Computation, confs::Array{Configuration,1}, 
                        ionLevel::ManyElectron.Level; printout::Bool=true)
    blockList = Cascade.Block[]
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")

    if    comp.approach == AverageSCA()
        sa = "\n* Generate blocks for RR plasma rate coefficient computations: \n" *
                "\n  In the cascade approach $(comp.approach), the following assumptions/simplifications are made: " *
                "\n    + if the electron is captured into a new shell, its orbital is solved in the potential of the initial ion " *
                "\n      with exact exchange, while the orbitals of the ion are kept frozen; " *
                "\n    + otherwise, orbitals are generated independently for the block in a Dirac-Fock-Slater potential; " *
                "\n    + all blocks (multiplets) are generated from single-CSF levels and without any configuration mixing even in the SC; " *
                "\n    + only the Coulomb interaction is considered for the electron capture. " *
                "\n    + only E1 excitations are considered for the stabilization. \n"
        if  printout       println(sa)              end
        if  printSummary   println(iostream, sa)    end

        # Collect the relativistic configurations and subshells of each configuration, and solve all subshells, that the ion does not
        # have, in the potential of this ion. Hydrogenic orbitals for the bare nucleus must not be used here: 2p of C^3+ is then bound by 4.50
        # instead of 2.07 a.u., and its capture cross section becomes too large by an order of magnitude at 500 eV.
        relconfLists  = [Basics.generateConfigurations(Basics.RelativisticConfigurations(), confa)  for  confa in confs]
        subshellLists = [Basics.generateSubshellList(relconfList)                                   for  relconfList in relconfLists]
        newSubshells  = Subshell[subsh  for  subsh in unique(vcat(subshellLists...))   if  !haskey(ionLevel.basis.orbitals, subsh)]
        orbitals      = Base.merge( ionLevel.basis.orbitals, Cascade.generateOrbitalsForIon(newSubshells, ionLevel, comp) )
        
        for  (ia, confa)  in  enumerate(confs)
            sa = "  Multiplet computations for $(string(confa)[1:end])   with $(confa.NoElectrons) electrons ... "
            print(sa);      if  printSummary   println(iostream, sa)   end
            relconfList = relconfLists[ia];    subshellList = subshellLists[ia]
            if  isdisjoint(subshellList, newSubshells)
                multiplet = SelfConsistent.performSCF([confa], comp.nuclearModel, comp.grid, comp.asfSettings; printout=false)
                basis     = multiplet.levels[1].basis
            else
                Defaults.setDefaults("relativistic subshell list", subshellList; printout=false)
                # Generate the relativistic CSF's for the given subshell list
                csfList = CsfR[]
                for  relconf in relconfList
                    newCsfs = Basics.generateCsfRs(relconf, subshellList)
                    append!( csfList, newCsfs)
                end
                # Determine the list of coreSubshells
                coreSubshellList = Subshell[]
                for  k in 1:length(subshellList)
                    mocc = Basics.subshell_2j(subshellList[k]) + 1;    is_filled = true
                    for  csf in csfList
                        if  csf.occupation[k] != mocc    is_filled = false;    break   end
                    end
                    if   is_filled    push!( coreSubshellList, subshellList[k])    end
                end
                basis = Basis(true, confa.NoElectrons, subshellList, csfList, coreSubshellList, 
                              Dict{Subshell, Orbital}( subsh => orbitals[subsh]  for  subsh in subshellList))
            end
            multiplet = Hamiltonian.performCI(basis, comp.nuclearModel, comp.grid, comp.asfSettings, printout=false)
            push!( blockList, Cascade.Block(confa.NoElectrons, [confa], true, multiplet) )
            println("and $(length(multiplet.levels[1].basis.csfs)) CSF done. ")
        end
    elseif    comp.approach == SCA()
        sa = "\n* Generate blocks for electron-capture & decay cascade computations: \n" *
                "\n  In the cascade approach $(comp.approach), the following assumptions/simplifications are made: " *
                "\n    + each single configuration forms an individual cascade block; " *
                "\n    + orbitals are generated independently for each block for a Dirac-Fock-Slater potential; " *
                "\n    + configuration mixing is included for each block, based on H^(DC); " *
                "\n    + all requested multipoles are considered for the stabilization. \n"
        if  printout       println(sa)              end
        if  printSummary   println(iostream, sa)    end

        for  confa  in confs
            print("  Multiplet computations for $(string(confa)[1:end])   with $(confa.NoElectrons) electrons ... ")
            if  printSummary   println(iostream, "\n*  Multiplet computations for $(string(confa)[1:end])   with $(confa.NoElectrons) electrons ... ")   end
            multiplet = SelfConsistent.performSCF([confa], comp.nuclearModel, comp.grid, comp.asfSettings; printout=false)
            push!( blockList, Cascade.Block(confa.NoElectrons, [confa], true, multiplet) )
            println("and $(length(multiplet.levels[1].basis.csfs)) CSF done. ")
        end
    else  error("Unsupported cascade approach.")
    end

    return( blockList )
end


"""
`Cascade.generateOrbitalsForIon(subshells::Array{Subshell,1}, ionLevel::ManyElectron.Level, comp::Cascade.Computation)`
    ... generates the bound orbitals of an electron that is captured into one of the given subshells of the ion in level ionLevel. The 
        electron moves in the potential of the nucleus and in the Hartree potential of all electrons of the ion, to which the exact exchange
        with these electrons is added; the electrons of the ion are kept frozen. No iteration is needed, and the electron sees the charge
        Z - N of an ion with N electrons at large distances, so that this is valid also for highly excited shells. None of the subshells
        should occur in the ion itself. An orbitals::Dict{Subshell, Orbital} is returned.
"""
function generateOrbitalsForIon(subshells::Array{Subshell,1}, ionLevel::ManyElectron.Level, comp::Cascade.Computation)
    orbitals = Dict{Subshell, Orbital}();    if  length(subshells) == 0    return( orbitals )    end
    grid     = comp.grid;    nsL = grid.nsL;    nsS = grid.nsS;    storage = Dict{String,Array{Float64,2}}()
    primitives        = Bsplines.generatePrimitives(grid)
    core, occupations = Continuum.occupiedCoreOf(ionLevel, true)
    pot               = Basics.add(Nuclear.nuclearPotential(comp.nuclearModel, grid), 
                                   Basics.computePotential(Continuum.meanFieldOf(true), grid, ionLevel))
    overlap           = zeros(nsL+nsS, nsL+nsS)
    overlap[1:nsL,1:nsL]                 = Bsplines.generateTTpMatrix!("LL-overlap", 0, primitives, storage)
    overlap[nsL+1:nsL+nsS,nsL+1:nsL+nsS] = Bsplines.generateTTpMatrix!("SS-overlap", 0, primitives, storage)
    
    for  kappa  in  unique([subsh.kappa  for  subsh in subshells])
        matrix = Bsplines.setupLocalMatrix(kappa, primitives, pot, storage) + Bsplines.setupExchangeMatrix(kappa, primitives, core, occupations)
        eigen  = Bsplines.diagonalizeLocalMatrix(kappa, matrix, overlap, primitives)
        for  subsh in subshells
            if  subsh.kappa == kappa    orbitals[subsh] = Bsplines.generateOrbitalFromPrimitives(subsh, eigen, primitives)    end
        end
    end

    return( orbitals )
end


"""
`Cascade.perform(scheme::RadiativeRecombinationScheme, comp::Cascade.Computation; output::Bool=false,
                    outputToFile::Bool=true, outputDirectory::String="")`
    ... to set-up and perform a radiative-recombination (RR) plasma rate coefficient computation, based on all selected electron
        capture steps. It starts from a given set of initial configurations xor initial multiplets and (1) generates all
        singly-excited configurations due to the capture of an electron with a given maximum electron energy and (2) selects all
        steps for radiative recombination due to the given parameters of the scheme::RadiativeRecombinationScheme.
        With output = false, nothing is returned. With output = true, a results::Basics.PerformResults is returned -- an
        AbstractDict{String,Any} -- that carries the initial and the generated multiplets, the individual line lists, and
        under the key "cascade data:" the Cascade.Data{PhotoRecombination.Line} that a subsequent Cascade.Simulation reads. With
        outputToFile = true the same data is written to a zzz-cascade-rr-rate-computations-<date>.jld file, into outputDirectory when one is
        named and into the working directory otherwise.
"""
function perform(scheme::RadiativeRecombinationScheme, comp::Cascade.Computation; output::Bool=false, outputToFile::Bool=true, outputDirectory::String="")
    if  output    results = Dict{String, Any}()    else    results = nothing    end
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")

    # Perform the SCF and CI computation for the intial-state multiplets if initial configurations are given
    if  comp.initialConfigs != Configuration[]
        multiplet  = SelfConsistent.performSCF(comp.initialConfigs, comp.nuclearModel, comp.grid, comp.asfSettings; printout=false)
        multiplets = [Multiplet("initial states", multiplet.levels)]
    else
        multiplets = comp.initialMultiplets
    end
    # Print out initial configurations and levels 
    Cascade.displayLevels(stdout, multiplets, sa="initial ")
    if  printSummary   Cascade.displayLevels(iostream, multiplets, sa="initial ")                            end

    # Generate subsequent cascade configurations as well as display and group them together
    initialConfigs  = Basics.extractConfigurations(Basics.FromMultiplet(), multiplets)
    Basics.displayConfigurations(stdout, initialConfigs, details="initial configurations of the RR cascade ")
    capturedConfigs = Basics.generateConfigurations(Basics.ForPhotoRecombination(comp.scheme.intoShells), initialConfigs)
    Basics.displayConfigurations(stdout, capturedConfigs, details="final configurations of the RR cascade ")

    ionLevel = multiplets[1].levels[1]
    # Determine first all configuration 'blocks' and from them the individual steps of the cascade
    wc1 = Cascade.generateBlocks(scheme, comp::Cascade.Computation, initialConfigs, ionLevel)
    wc2 = Cascade.generateBlocks(scheme, comp::Cascade.Computation, capturedConfigs, ionLevel, printout=false)
    # Shift the initial level energy by -electronEnergyShift
    if  scheme.electronEnergyShift != 0. 
        wc1old = wc1;   wc1 = Cascade.Block[]
        for  block in wc1old
            newMultiplet = Basics.shiftTotalEnergies(block.multiplet, Defaults.convertUnits("energy: to atomic", -scheme.electronEnergyShift))
            push!(wc1, Cascade.Block(block.NoElectrons, block.confs, block.hasMultiplet, newMultiplet))
        end
        println(">> Shift all initial level energies by $(-scheme.electronEnergyShift) $(Defaults.getDefaults("unit: energy"))")
    end

    Cascade.displayBlocks(stdout, wc1, sa="from the initial configurations of the RR cascade ");      
    Cascade.displayBlocks(stdout, wc2, sa="from the final configurations of the RR cascade ")
    if  printSummary   Cascade.displayBlocks(iostream, wc1, sa="from the initial configurations of the DR cascade ");      
                        Cascade.displayBlocks(iostream, wc2, sa="from the final configurations of the RR cascade ")           end      

    # Determine, modify and compute the transition data for all steps, ie. the PhotoIonization.Line's, etc.
    gMultiplets = Multiplet[];     
    for block in wc1  push!(gMultiplets, block.multiplet)    end
    for block in wc2  push!(gMultiplets, block.multiplet)    end
    we = Cascade.determineSteps(scheme, comp, wc1, wc2)
    Cascade.displaySteps(stdout, we, sa="radiative recombination ")
    if  printSummary   Cascade.displaySteps(iostream, we, sa="radiative recombination ")    end      
    wf   = Cascade.modifySteps(we)

    data = Cascade.computeSteps(scheme, comp, wf)
    if output    
        # results = Base.merge( results, Dict("name"                              => comp.name) ) 
        # results = Base.merge( results, Dict("cascade scheme"                    => comp.scheme) ) 
        # results = Base.merge( results, Dict("initial multiplets:"               => multiplets) )    
        # results = Base.merge( results, Dict("generated multiplets:"             => gMultiplets) )    
        # results = Base.merge( results, Dict("photo-recombination line data:"    => data) )

        results["name"]                              = comp.name
        results["cascade scheme"]                    = comp.scheme
        results["initial multiplets:"]               = multiplets  
        results["generated multiplets:"]             = gMultiplets 
        results["photo-recombination line data:"]    = data

        #  Write out the result to file to later continue with simulations on the cascade data
        filename = Basics.newDataFilename(outputDirectory, "zzz-cascade-rr-rate-computations")
        println("\n* Write all results to disk; use:\n   JLD2.save(''$filename'', results) \n   using JLD2 " *
                "\n   results = JLD2.load(''$filename'')    ... to load the results back from file.")
        if  printSummary   println(iostream, "\n* Write all results to disk; use:\n   JLD2.save(''$filename'', results) \n   using JLD2 " *
                                                "\n   results = JLD2.load(''$filename'')    ... to load the results back from file." )      end      
        Cascade.writeDataFile(filename, results)
    end
    # return( results isa Dict{String,Any} ? Basics.PerformResults(results) : results )
    return( results isa Dict{String,Any} ? Basics.PerformResults(results) : results )
end
