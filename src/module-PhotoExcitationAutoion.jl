
"""
`module  PhotoExcitationAutoion`  
... **NOT AVAILABLE IN THIS RELEASE** -- set aside under Rule 13, and its entry points RAISE rather than return a
    number.  The name is exported so that it RESOLVES and this reason is reachable, not because it can be called.
    **JAC offers no replacement for it today**;  the STATUS block below says what is wrong and what reviving it
    would need.

... a submodel of JAC that contains all methods for computing photo-excitation-autoionization cross sections and rates.

    STATUS, 31-Aug-2026: PARKED BY THE MAINTAINER. Do NOT pick this module up as a task without saying so first.

    IT IS A SCAFFOLD AND HAS NEVER COMPUTED ANYTHING. `computeAmplitudesProperties` builds the three channel sets
    correctly -- excitation, Auger, photoionization -- and then substitutes a hardcoded constant for every one of
    them: `amplitude = 1.0im` for the excitation, `amplitude = 1.0` for the Auger, and `EmPropertyC(1.0im)` for
    each photoionization multipole. It then returns `partialCs = EmProperty(-1., -1.)` and
    `qFano = EmProperty(-2., -2.)`. Both observables are NEGATIVE SENTINELS, not computed quantities: a cross
    section of -1 and a Fano q of -2.

    THE EVIDENCE THAT NOTHING WAS EVER RUN THROUGH IT, so nobody re-derives it: only `examples/example-Ec.jl`
    uses the module and that file carries ZERO `Last successful` dates; the test suite touches it once, in
    `testStructConstructors`, which builds an empty `Settings()` and checks nothing physical; every substantive
    commit since 30-Jul-2026 is ANOTHER module's refactor sweeping through it, chiefly the "retire the flat
    channel form" series of 14-15 Aug; and until `a664b96` it built `PhotoIonization.Settings` with NINE
    positional arguments against a SIXTEEN-field struct, so every call raised a MethodError before reaching any
    of the above.

    DO NOT READ THE COMMENTED-OUT CALLS AS PROGRESS. Beside each stub sits the real call, commented out -- e.g.
    `## amplitude = AutoIonization.amplitude(CoulombInteraction(), pw.kappa, phase, newnLevel, newcLevel, grid)`.
    Those lines are what was NEVER WRITTEN, not what was recently disabled. Similarly, `a664b96` repaired the
    `PhotoIonization.Settings` call and that is NOT a step towards a working module; it merely let the failure
    move one level deeper, to `displayPathways` reading `ach.symmetry` where `AutoIonization.PartialWave` now
    carries `(kappa, energy, phase, amplitude)` and no `symmetry` at all (lines 182, 199 and 328-331).

    WHAT IS WORTH KEEPING: the pathway structure is right -- initial -> intermediate -> final, carrying the three
    amplitude sets a Fano treatment needs -- so whoever writes the physics starts from a correct skeleton. Carried
    on the maintainer's decision.
"""
module PhotoExcitationAutoion 

using Printf, ..AngularMomentum, ..AutoIonization, ..Basics, ..Continuum, ..Defaults, ..ManyElectron, ..Nuclear, ..PhotoEmission, 
                ..PhotoIonization, ..Radial, ..TableStrings

"""
`struct  PhotoExcitationAutoion.Settings  <:  AbstractProcessSettings`  
    ... defines a type for the details and parameters of computing photon-impact excitation-autoionization pathways 
        |i(N)>  --> |m(N)>  --> |f(N-1)>.

    + multipoles              ::Array{Basics.EmMultipole,1} ... Specifies the multipoles of the radiation field that are to be included.
    + gauges                  ::Array{Basics.UseGauge,1}    ... Specifies the gauges to be included into the computations.
    + calcPartialCs           ::Bool                        ... Calculate the partial excitation-autoionization cross sections
                                                                sigma(i-e-f), and where the direct photoionization is neglected.
    + calcAngular             ::Bool                        ... Calculate the angular distribution of the resonantly emitted Auger electrons
                                                                at selected solid angles.
    + calcFano                ::Bool                        ... Calculate the Fano parameters of individual cs resonances sigma(i-e-f).
    + printBefore             ::Bool                        ... True, if all energies and lines are printed before their evaluation.
    + incidentStokes          ::ExpStokes                   ... Stokes parameters of the incident radiation.
    + solidAngles             ::Array{SolidAngle,1}         ... List of solid angles [(theta_1, pho_1), ...].  
    + electronEnergyShift     ::Float64                     ... An overall energy shift for all electron energies.
    + maxKappa                ::Int64                       ... Maximum kappa value of partial waves to be included for free electrons.
    + pathwaySelection        ::PathwaySelection            ... Specifies the selected levels/pathways, if any.
"""
struct Settings  <:  AbstractProcessSettings
    multipoles                ::Array{Basics.EmMultipole,1}
    gauges                    ::Array{Basics.UseGauge,1} 
    calcPartialCs             ::Bool
    calcAngular               ::Bool
    calcFano                  ::Bool
    printBefore               ::Bool  
    incidentStokes            ::ExpStokes
    solidAngles               ::Array{SolidAngle,1}
    electronEnergyShift       ::Float64 
    maxKappa                  ::Int64 
    pathwaySelection          ::PathwaySelection  
end 


"""
`PhotoExcitationAutoion.Settings()`
    ... constructor for the default values of photon-impact excitation-autoionizaton settings.
        A `settings::PhotoExcitationAutoion.Settings` is returned.
"""
function Settings()
    Settings( Basics.EmMultipole[], UseGauge[], false, false, false, false, Basics.ExpStokes(), SolidAngle[], 0., 0, PathwaySelection())
end


"""
`PhotoExcitationAutoion.Settings(set::PhotoExcitationAutoion.Settings;
                                 multipoles::Union{Nothing,Array{EmMultipole,1}}=nothing,
                                 gauges::Union{Nothing,Array{UseGauge,1}}=nothing,
                                 calcPartialCs::Union{Nothing,Bool}=nothing,
                                 calcAngular::Union{Nothing,Bool}=nothing,
                                 calcFano::Union{Nothing,Bool}=nothing,
                                 printBefore::Union{Nothing,Bool}=nothing,
                                 incidentStokes::Union{Nothing,ExpStokes}=nothing,
                                 solidAngles::Union{Nothing,Array{SolidAngle,1}}=nothing,
                                 electronEnergyShift::Union{Nothing,Float64}=nothing,               maxKappa::Union{Nothing,Int64}=nothing,
                                 pathwaySelection::Union{Nothing,PathwaySelection}=nothing)`
    ... keyword constructor to modify selected fields of a PhotoExcitationAutoion.Settings object;
        for fields not given, the values of set are used.
        A `settings::PhotoExcitationAutoion.Settings` is returned.
"""
function Settings(set::PhotoExcitationAutoion.Settings;
        multipoles::Union{Nothing,Array{EmMultipole,1}}=nothing,           gauges::Union{Nothing,Array{UseGauge,1}}=nothing,
        calcPartialCs::Union{Nothing,Bool}=nothing,                        calcAngular::Union{Nothing,Bool}=nothing,
        calcFano::Union{Nothing,Bool}=nothing,                             printBefore::Union{Nothing,Bool}=nothing,
        incidentStokes::Union{Nothing,ExpStokes}=nothing,                  solidAngles::Union{Nothing,Array{SolidAngle,1}}=nothing,
        electronEnergyShift::Union{Nothing,Float64}=nothing,               maxKappa::Union{Nothing,Int64}=nothing,
        pathwaySelection::Union{Nothing,PathwaySelection}=nothing)
    if  isnothing(multipoles)            multipolsx           = set.multipoles          else   multipolsx           = multipoles          end
    if  isnothing(gauges)                gaugesx              = set.gauges              else   gaugesx              = gauges              end
    if  isnothing(calcPartialCs)         calcPartialCsx       = set.calcPartialCs       else   calcPartialCsx       = calcPartialCs       end
    if  isnothing(calcAngular)           calcAngularx         = set.calcAngular         else   calcAngularx         = calcAngular         end
    if  isnothing(calcFano)              calcFanox            = set.calcFano            else   calcFanox            = calcFano            end
    if  isnothing(printBefore)           printBeforex         = set.printBefore         else   printBeforex         = printBefore         end
    if  isnothing(incidentStokes)        incidentStokesx      = set.incidentStokes      else   incidentStokesx      = incidentStokes      end
    if  isnothing(solidAngles)           solidAnglesx         = set.solidAngles         else   solidAnglesx         = solidAngles         end
    if  isnothing(electronEnergyShift)   electronEnergyShiftx = set.electronEnergyShift else   electronEnergyShiftx = electronEnergyShift end
    if  isnothing(maxKappa)              maxKappax            = set.maxKappa            else   maxKappax            = maxKappa            end
    if  isnothing(pathwaySelection)      pathwaySelectionx    = set.pathwaySelection    else   pathwaySelectionx    = pathwaySelection    end

    Settings( multipolsx, gaugesx, calcPartialCsx, calcAngularx, calcFanox, printBeforex,
              incidentStokesx, solidAnglesx, electronEnergyShiftx, maxKappax, pathwaySelectionx )
end


function Base.show(io::IO, settings::PhotoExcitationAutoion.Settings) 
    println(io, "multipoles:              $(settings.multipoles)  ")
    println(io, "gauges:                  $(settings.gauges)  ")
    println(io, "calcPartialCs:           $(settings.calcPartialCs)  ")
    println(io, "calcAngular:             $(settings.calcAngular)  ")
    println(io, "calcFano:                $(settings.calcFano)  ")
    println(io, "printBefore:             $(settings.printBefore)  ")
    println(io, "incidentStokes:          $(settings.incidentStokes)  ")
    println(io, "solidAngles:             $(settings.solidAngles)  ")
    println(io, "electronEnergyShift:     $(settings.electronEnergyShift)  ")
    println(io, "maxKappa:                $(settings.maxKappa)  ")
    println(io, "pathwaySelection:        $(settings.pathwaySelection)  ")
end


"""
`struct  PhotoExcitationAutoion.Pathway`  
    ... defines a type for a photon-impact excitation pathway that may include the definition of different 
        excitation and autoionization channels and their corresponding amplitudes.

    + initialLevel        ::Level           ... initial-(state) level
    + intermediateLevel   ::Level           ... intermediate-(state) level
    + finalLevel          ::Level           ... final-(state) level
    + excitEnergy         ::Float64         ... photon excitation energy of this pathway
    + electronEnergy      ::Float64         ... energy of the (finally outgoing, scattered) electron
    + partialCs           ::EmProperty      ... partial cross section sigma(i-e-f) of this pathway
    + qFano               ::EmProperty      ... Fano-q parameter of a resonance (i-e-f)
    + excitChannels       ::Array{MultipoleAmplitude,1}         ... excitation amplitudes, one per multipole, both gauges.
    + augerChannels       ::Array{AutoIonization.PartialWave,1}     ... List of Auger channels of this pathway.
    + photoChannels       ::Array{PhotoIonization.PartialWave,1} ... Partial waves of the photoionization step.
"""
struct  Pathway
    initialLevel          ::Level
    intermediateLevel     ::Level
    finalLevel            ::Level
    excitEnergy           ::Float64
    electronEnergy        ::Float64
    partialCs             ::EmProperty
    qFano                 ::EmProperty 
    excitChannels         ::Array{MultipoleAmplitude,1}     
    augerChannels         ::Array{AutoIonization.PartialWave,1}
    photoChannels         ::Array{PhotoIonization.PartialWave,1}
end 


"""
`PhotoExcitationAutoion.Pathway()`  
    ... 'empty' constructor for an photon-impact excitation-autoionization pathway between a specified initial, intermediate 
        and final level.
        A `pathway::PhotoExcitationAutoion.Pathway` is returned.
"""
function Pathway()
    Pathway(Level(), Level(), Level(), 0., 0., EmProperty(0., 0.), EmProperty(0., 0.), MultipoleAmplitude[], 
            AutoIonization.PartialWave[], PhotoIonization.PartialWave[] )
end


function Base.show(io::IO, pathway::PhotoExcitationAutoion.Pathway) 
    println(io, "initialLevel:               $(pathway.initialLevel)  ")
    println(io, "intermediateLevel:          $(pathway.intermediateLevel)  ")
    println(io, "finalLevel:                 $(pathway.finalLevel)  ")
    println(io, "excitEnergy                 $(pathway.excitEnergy)  ") 
    println(io, "electronEnergy              $(pathway.electronEnergy)  ")
    println(io, "partialCs:                  $(pathway.partialCs)  ")
    println(io, "qFano:                      $(pathway.qFano)  ")
    println(io, "excitChannels:              $(pathway.excitChannels)  ")
    println(io, "augerChannels:              $(pathway.augerChannels)  ")
    println(io, "photoChannels:              $(pathway.photoChannels)  ")
end



"""
`PhotoExcitationAutoion.computeAmplitudesProperties(pathway::PhotoExcitationAutoion.Pathway, nm::Nuclear.Model, grid::Radial.Grid, 
                                                    nrContinuum::Int64, settings::PhotoExcitationAutoion.Settings)` 
    ... to compute all amplitudes and properties of the given pathway; a line::PhotoExcitationAutoion.Pathway is returned for which 
        the amplitudes and properties have now been evaluated.
"""
function  computeAmplitudesProperties(pathway::PhotoExcitationAutoion.Pathway, nm::Nuclear.Model, grid::Radial.Grid, nrContinuum::Int64,
                                        settings::PhotoExcitationAutoion.Settings)
    # Compute all excitation channels
    neweChannels = MultipoleAmplitude[]
    for  ma in pathway.excitChannels
        mp = ma.multipole
        # The amplitude here is the stub this module has always used; the real call is commented out below,
        # exactly as it was.
        amplitude = 1.0im
        push!( neweChannels, MultipoleAmplitude(mp, EmPropertyC(amplitude)))
    end
    # Compute all AutoIonization decay channels
    newaChannels = AutoIonization.PartialWave[];   contSettings = Continuum.Settings(false, nrContinuum)
    for aChannel in pathway.augerChannels
        newnLevel   = Basics.generateLevelWithSymmetryReducedBasis(pathway.intermediateLevel, pathway.intermediateLevel.basis.subshells)
        newnLevel   = Basics.generateLevelWithExtraSubshell(Subshell(101, aChannel.kappa), newnLevel)
        newfLevel   = Basics.generateLevelWithSymmetryReducedBasis(pathway.finalLevel, pathway.finalLevel.basis.subshells)
        cOrbital, phase  = Continuum.generateOrbitalForLevel(pathway.electronEnergy, Subshell(101, aChannel.kappa), newfLevel, nm, grid, contSettings)
        newcLevel   = Basics.generateLevelWithExtraElectron(cOrbital, aChannel.symmetry, newfLevel)
        amplitude = 1.0
        # amplitude = AutoIonization.amplitude(CoulombInteraction(), pw.kappa, phase, newnLevel, newcLevel, grid)
        push!( newaChannels, AutoIonization.PartialWave( aChannel.kappa, aChannel.energy, phase, amplitude))
    end
    # Compute all photoionization channels
    # The photoionization step now carries PARTIAL WAVES, each holding the channels of one kappa and, in
    # each channel, one amplitude per multipole holding both gauges.  The amplitude here is still the stub
    # 1.0im that this module has always used -- the real call is commented out two lines below, as it was.
    newpChannels = PhotoIonization.PartialWave[]
    for  pw in pathway.photoChannels
        # amplitude = PhotoIonization.amplitude("photoionization", ma.multipole, gauge, pw.kappa, pw.phase,
        #                                       pathway.excitEnergy, pathway.intermediateLevel, pathway.initialLevel, grid)
        newChannels = PhotoIonization.Channel[]
        for  ch in pw.channels
            newAmps = MultipoleAmplitude[]
            for  ma in ch.amplitudes    push!( newAmps, MultipoleAmplitude(ma.multipole, EmPropertyC(1.0im)) )    end
            push!( newChannels, PhotoIonization.Channel(ch.symmetry, newAmps) )
        end
        push!( newpChannels, PhotoIonization.PartialWave(pw.kappa, pw.energy, pw.phase, newChannels) )
    end

    partialCs = EmProperty(-1., -1.)
    qFano     = EmProperty(-2., -2.)
    pathway = PhotoExcitationAutoion.Pathway( pathway.initialLevel, pathway.intermediateLevel, pathway.finalLevel, pathway.excitEnergy, 
                                                pathway.electronEnergy, partialCs, qFano, neweChannels, newaChannels, newpChannels)
    return( pathway )
end



"""
`PhotoExcitationAutoion.computePathways(finalMultiplet::Multiplet, intermediateMultiplet::Multiplet, initialMultiplet::Multiplet, 
                                        nm::Nuclear.Model, grid::Radial.Grid, settings::PhotoExcitation.Settings; output=true)`  
    ... to compute the photo-excitation-autoionization amplitudes and all properties as requested by the given settings. A list of 
        lines::Array{PhotoExcitationAutoion.Lines} is returned.
"""
function  computePathways(finalMultiplet::Multiplet, intermediateMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, 
                            grid::Radial.Grid, settings::PhotoExcitationAutoion.Settings; output=true)
    println("")
    printstyled("PhotoExcitationAutoion.computePathways(): The computation of photo-excitation-autoionization amplitudes starts now ... \n", color=:light_green)
    printstyled("---------------------------------------------------------------------------------------------------------------------- \n", color=:light_green)
    println("")
    error("\n\nPhotoExcitationAutoion is PARKED (31-Aug-2026) and gives no number.\n"                              *
          ">>> EVERY amplitude in computeAmplitudesProperties is a HARDCODED STUB -- 1.0im for the excitation,\n"  *
          ">>> 1.0 for the Auger, EmPropertyC(1.0im) for each photoionization multipole -- with the real call\n"   *
          ">>> commented out beside it. The two observables are returned as NEGATIVE SENTINELS:\n"                 *
          ">>>     partialCs = EmProperty(-1., -1.)     qFano = EmProperty(-2., -2.)\n"                            *
          ">>> so a run of this module hands back a cross section of -1 and a Fano q of -2 as though they were\n"  *
          ">>> results. That is why it now refuses instead of returning.\n\n"                                      *
          ">>> Nothing in the package depends on it: no dated example, no physics test. See the STATUS block in\n" *
          ">>> the module docstring for what remains.\n")

    pathways = PhotoExcitationAutoion.determinePathways(finalMultiplet, intermediateMultiplet, initialMultiplet, settings)
    # Display all selected lines before the computations start
    if  settings.printBefore    PhotoExcitationAutoion.displayPathways(stdout, pathways, settings)    end
    # Determine maximum (electron) energy and check for consistency of the grid
    maxEnergy = 0.;          for  pathway in pathways   maxEnergy = max(maxEnergy, pathway.electronEnergy)   end
    minEnergy = maxEnergy;   for  pathway in pathways   minEnergy = min(minEnergy, pathway.electronEnergy)   end
    nrContinuum = Continuum.gridConsistency(maxEnergy, grid; minEnergy=minEnergy)
    # Calculate all amplitudes and requested properties
    newPathways = PhotoExcitationAutoion.Pathway[]
    for  pathway in pathways
        push!( newPathways, PhotoExcitationAutoion.computeAmplitudesProperties(pathway, nm, grid, nrContinuum, settings) )
    end
    # Print all results to screen
    if  settings.calcPartialCs      PhotoExcitationAutoion.displayPartialCs(stdout, newPathways)         end
    if  settings.calcAngular        PhotoExcitationAutoion.displayAngular(stdout, newPathways)           end
    if  settings.calcFano           PhotoExcitationAutoion.displayFanoParameters(stdout, newPathways)    end
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary    
        if  settings.calcPartialCs      PhotoExcitationAutoion.displayPartialCs(iostream, newPathways)         end
        if  settings.calcAngular        PhotoExcitationAutoion.displayAngular(iostream, newPathways)           end
        if  settings.calcFano           PhotoExcitationAutoion.displayFanoParameters(iostream, newPathways)    end
    end

    if    output    return( newPathways )
    else            return( nothing )
    end
end


"""
`PhotoExcitationAutoion.determinePathways(finalMultiplet::Multiplet, intermediateMultiplet::Multiplet, initialMultiplet::Multiplet, 
                                            settings::PhotoExcitationAutoion.Settings)`  
    ... to determine a list of photoexcitation-autoionization pathways between the levels from the given initial-, intermediate- and 
        final-state multiplets and by taking into account the particular selections and settings for this computation; an 
        Array{PhotoExcitationAutoion.Line,1} is returned. Apart from the level specification, all physical properties are set to zero 
        during the initialization process.  
"""
function  determinePathways(finalMultiplet::Multiplet, intermediateMultiplet::Multiplet, initialMultiplet::Multiplet, 
                            settings::PhotoExcitationAutoion.Settings)
    pathways = PhotoExcitationAutoion.Pathway[]
    for  iLevel  in  initialMultiplet.levels
        for  nLevel  in  intermediateMultiplet.levels
            for  fLevel  in  finalMultiplet.levels
                if  Basics.selectLevelTriple(iLevel, nLevel, fLevel, settings.pathwaySelection)
                    eEnergy = nLevel.energy - iLevel.energy
                    aEnergy = nLevel.energy - fLevel.energy
                    pEnergy = fLevel.energy - iLevel.energy
                    if  eEnergy < 0.   ||   aEnergy < 0    continue    end
                    rSettings = PhotoEmission.Settings( settings.multipoles, settings.gauges, false, false, CorePolarization(), LineSelection(), 0., 0., 0., false)
                    eChannels = PhotoEmission.determineChannels(nLevel, iLevel, rSettings) 
                    # KEYWORD FORM, not positional: AutoIonization.Settings has grown twice while this one call was its
                    # only positional caller in the tree, and each growth broke the package load here for no reason of
                    # its own. maxAugerEnergy is named although it looks like a default -- the positional call this
                    # replaces passed 0., where the zero-argument constructor gives 10e5, and converting silently
                    # would have changed which lines pass the energy test.
                    aSettings = AutoIonization.Settings(AutoIonization.Settings(), maxAugerEnergy=0.,
                                                        maxKappa=settings.maxKappa)
                    aChannels = AutoIonization.determineChannels(fLevel, nLevel, aSettings) 
                    # KEYWORD FORM, not positional: PhotoIonization.Settings has SIXTEEN fields and this call
                    # passed NINE, with the Bools landing on electronEnergies and thetas, which are Vector{Float64}.
                    # It raised a MethodError for every use, so no pathway of this module could ever be built
                    # (found 31-Aug-2026 through examples/example-Ec.jl). The keyword form cannot drift that way.
                    pSettings = PhotoIonization.Settings(PhotoIonization.Settings(); multipoles=settings.multipoles,
                                    gauges=settings.gauges, photonEnergies=[pEnergy], printBefore=false)
                    pChannels = PhotoIonization.determineChannels(fLevel, iLevel, pSettings) 
                    push!( pathways, PhotoExcitationAutoion.Pathway(iLevel, nLevel, fLevel, eEnergy, aEnergy, EmProperty(0., 0.), EmProperty(0., 0.), 
                                                                    eChannels, aChannels, pChannels) )
                end
            end
        end
    end
    return( pathways )
end


"""
`PhotoExcitationAutoion.displayPathways(stream::IO, pathways::Array{PhotoExcitationAutoion.Pathway,1},
                                        settings::PhotoExcitationAutoion.Settings)`
    ... to display a list of pathways and channels that have been selected due to the prior settings. A neat table of 
        all selected transitions and energies is printed but nothing is returned otherwise.
"""
function  displayPathways(stream::IO, pathways::Array{PhotoExcitationAutoion.Pathway,1}, settings::PhotoExcitationAutoion.Settings)
    nx = 158
    println(stream, " ")
    println(stream, "  Selected photo-excitation-autoionization pathways to be calculated:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "    ";   sb = "    "
    sa = sa * TableStrings.center(23, "Levels"; na=2);            sb = sb * TableStrings.center(23, "i   --   e   --   f"; na=1);          
    sa = sa * TableStrings.center(23, "J^P symmetries"; na=0);    sb = sb * TableStrings.center(23, "i   --   e   --   f"; na=1);
    sa = sa * TableStrings.center(30, " Energies  " * TableStrings.inUnits("energy"); na=0);              
    sb = sb * TableStrings.center(30, "  e--i         e--f    "; na=0)
    sa = sa * TableStrings.flushleft(57, "List of multipoles, gauges, kappas and total symmetries"; na=4)  
    sb = sb * TableStrings.flushleft(57, "partial (multipole, gauge, total J^P)                  "; na=4)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  pathway in pathways
        sa  = " ";    isym = LevelSymmetry( pathway.initialLevel.J,      pathway.initialLevel.parity)
                        msym = LevelSymmetry( pathway.intermediateLevel.J, pathway.intermediateLevel.parity)
                        fsym = LevelSymmetry( pathway.finalLevel.J,        pathway.finalLevel.parity)
        sa = sa * TableStrings.center(23, TableStrings.levels_imf(pathway.initialLevel.index, pathway.intermediateLevel.index, 
                                                                            pathway.finalLevel.index); na=2)
        sa = sa * TableStrings.center(23, TableStrings.symmetries_imf(isym, msym, fsym);  na=4) 
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", pathway.excitEnergy))    * "   "
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", pathway.electronEnergy)) * "    "
        kappaMultipoleSymmetryList = Tuple{Int64,EmMultipole,EmGauge,LevelSymmetry}[]
        for  ech in pathway.excitChannels
            for  ach in pathway.augerChannels
                # One row per (multipole, GAUGE); the gauge is a property of this table now.
                if  string(ech.multipole)[1] == 'E'
                    push!( kappaMultipoleSymmetryList, (ach.kappa, ech.multipole, Basics.Coulomb,   ach.symmetry) )
                    push!( kappaMultipoleSymmetryList, (ach.kappa, ech.multipole, Basics.Babushkin, ach.symmetry) )
                else
                    push!( kappaMultipoleSymmetryList, (ach.kappa, ech.multipole, Basics.Magnetic,  ach.symmetry) )
                end
            end
        end
        wa = TableStrings.kappaMultipoleSymmetryTupels(85, kappaMultipoleSymmetryList)
        if      length(wa) == 0                       println(stream,  sa ) 
        elseif  length(wa) > 0    sb = sa * wa[1];    println(stream,  sb )                                 end  
        for  i = 2:length(wa)   sb = TableStrings.hBlank( length(sa) ) * wa[i];    println(stream,  sb )    end
    end
    println(stream, "  ", TableStrings.hLine(nx))

    println(stream, "\n  + Given solid angles:  $(settings.solidAngles) ")
    if settings.calcPartialCs  println(stream, "  + Calculate the partial cross sections sigma(i-e-f) at the given solid angles.")           end
    if settings.calcAngular    println(stream, "  + Calculate the angular distribution of the Auger electrons at the given solid angles.")   end
    if settings.calcFano       println(stream, "  + Calculate the Fano parameters of the cross section resonance sigma(i-e-f).")             end

    return( nothing )
end


"""
`PhotoExcitationAutoion.displayAngular(stream::IO, pathways::Array{PhotoExcitationAutoion.Pathway,1})`  
    ... to list all results, energies, cross sections, etc. of the selected lines. A neat table is printed but 
        nothing is returned otherwise.
"""
function  displayAngular(stream::IO, pathways::Array{PhotoExcitationAutoion.Pathway,1})
    nx = 135
    println(stream, " ")
    println(stream, "  Angular parameters of electrons following the photo-excitation & autoionizationof resonances: ... to be adapted !!")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "    ";   sb = "    "
    sa = sa * TableStrings.center(23, "Levels"; na=2);            sb = sb * TableStrings.center(23, "i   --   e   --   f"; na=1);          
    sa = sa * TableStrings.center(23, "J^P symmetries"; na=0);    sb = sb * TableStrings.center(23, "i   --   e   --   f"; na=1);
    sa = sa * TableStrings.center(30, " Energies  " * TableStrings.inUnits("energy"); na=0);              
    sb = sb * TableStrings.center(30, "  e--i         e--f    "; na=0)
    sa = sa * TableStrings.center(10, "Multipoles"; na=3);                        sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(30, "Cou -- Cross sections -- Bab"; na=2);       
    sb = sb * TableStrings.center(30, TableStrings.inUnits("cross section")*"          "*
                                            TableStrings.inUnits("cross section"); na=2)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  pathway in pathways
        sa  = " ";     isym = LevelSymmetry( pathway.initialLevel.J,      pathway.initialLevel.parity)
                        msym = LevelSymmetry( pathway.intermediateLevel.J, pathway.intermediateLevel.parity)
                        fsym = LevelSymmetry( pathway.finalLevel.J,        pathway.finalLevel.parity)
        sa = sa * TableStrings.center(23, TableStrings.levels_imf(pathway.initialLevel.index, pathway.intermediateLevel.index, 
                                                                            pathway.finalLevel.index); na=2)
        sa = sa * TableStrings.center(23, TableStrings.symmetries_imf(isym, msym, fsym);  na=4)
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", pathway.excitEnergy))    * "    "
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", pathway.electronEnergy)) * "    "
        multipoles = EmMultipole[]
        for  ech in pathway.excitChannels
            multipoles = push!( multipoles, ech.multipole)
        end
        multipoles = unique(multipoles);   mpString = TableStrings.multipoleList(multipoles) * "          "
        sa = sa * TableStrings.flushleft(11, mpString[1:10];  na=3)
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("cross section: from atomic", pathway.partialCs.Coulomb))     * "    "
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("cross section: from atomic", pathway.partialCs.Babushkin))   * "    "
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end



"""
`PhotoExcitationAutoion.displayFanoParameters(stream::IO, pathways::Array{PhotoExcitationAutoion.Pathway,1})`  
    ... to list all results, energies, cross sections, etc. of the selected lines. A neat table is printed but 
        nothing is returned otherwise.
"""
function  displayFanoParameters(stream::IO, pathways::Array{PhotoExcitationAutoion.Pathway,1})
    nx = 135
    println(stream, " ")
    println(stream, "  Fano parameters of photo-excited Auger resonances: ... to be adapted !!")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "    ";   sb = "    "
    sa = sa * TableStrings.center(23, "Levels"; na=2);            sb = sb * TableStrings.center(23, "i   --   e   --   f"; na=1);          
    sa = sa * TableStrings.center(23, "J^P symmetries"; na=0);    sb = sb * TableStrings.center(23, "i   --   e   --   f"; na=1);
    sa = sa * TableStrings.center(30, " Energies  " * TableStrings.inUnits("energy"); na=0);              
    sb = sb * TableStrings.center(30, "  e--i         e--f    "; na=0)
    sa = sa * TableStrings.center(10, "Multipoles"; na=3);                        sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(30, "Cou -- Cross sections -- Bab"; na=2);       
    sb = sb * TableStrings.center(30, TableStrings.inUnits("cross section")*"          "*
                                        TableStrings.inUnits("cross section"); na=2)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  pathway in pathways
        sa  = " ";     isym = LevelSymmetry( pathway.initialLevel.J,      pathway.initialLevel.parity)
                        msym = LevelSymmetry( pathway.intermediateLevel.J, pathway.intermediateLevel.parity)
                        fsym = LevelSymmetry( pathway.finalLevel.J,        pathway.finalLevel.parity)
        sa = sa * TableStrings.center(23, TableStrings.levels_imf(pathway.initialLevel.index, pathway.intermediateLevel.index, 
                                                                            pathway.finalLevel.index); na=2)
        sa = sa * TableStrings.center(23, TableStrings.symmetries_imf(isym, msym, fsym);  na=4)
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", pathway.excitEnergy))    * "    "
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", pathway.electronEnergy)) * "    "
        multipoles = EmMultipole[]
        for  ech in pathway.excitChannels
            multipoles = push!( multipoles, ech.multipole)
        end
        multipoles = unique(multipoles);   mpString = TableStrings.multipoleList(multipoles) * "          "
        sa = sa * TableStrings.flushleft(11, mpString[1:10];  na=3)
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("cross section: from atomic", pathway.partialCs.Coulomb))     * "    "
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("cross section: from atomic", pathway.partialCs.Babushkin))   * "    "
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end



"""
`PhotoExcitationAutoion.displayPartialCs(stream::IO, pathways::Array{PhotoExcitationAutoion.Pathway,1})`  
    ... to list all results, energies, cross sections, etc. of the selected lines. A neat table is printed but 
        nothing is returned otherwise.
"""
function  displayPartialCs(stream::IO, pathways::Array{PhotoExcitationAutoion.Pathway,1})
    nx = 135
    println(stream, " ")
    println(stream, "  Partial photo-excitation & autoionization cross sections: ... to be adapted !!")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "    ";   sb = "    "
    sa = sa * TableStrings.center(23, "Levels"; na=2);            sb = sb * TableStrings.center(23, "i   --   e   --   f"; na=1);          
    sa = sa * TableStrings.center(23, "J^P symmetries"; na=0);    sb = sb * TableStrings.center(23, "i   --   e   --   f"; na=1);
    sa = sa * TableStrings.center(30, " Energies  " * TableStrings.inUnits("energy"); na=0);              
    sb = sb * TableStrings.center(30, "  e--i         e--f    "; na=0)
    sa = sa * TableStrings.center(10, "Multipoles"; na=3);                        sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(30, "Cou -- Cross sections -- Bab"; na=2);       
    sb = sb * TableStrings.center(30, TableStrings.inUnits("cross section")*"          "*
                                        TableStrings.inUnits("cross section"); na=2)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  pathway in pathways
        sa  = " ";     isym = LevelSymmetry( pathway.initialLevel.J,      pathway.initialLevel.parity)
                        msym = LevelSymmetry( pathway.intermediateLevel.J, pathway.intermediateLevel.parity)
                        fsym = LevelSymmetry( pathway.finalLevel.J,        pathway.finalLevel.parity)
        sa = sa * TableStrings.center(23, TableStrings.levels_imf(pathway.initialLevel.index, pathway.intermediateLevel.index, 
                                                                            pathway.finalLevel.index); na=2)
        sa = sa * TableStrings.center(23, TableStrings.symmetries_imf(isym, msym, fsym);  na=4)
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", pathway.excitEnergy))    * "    "
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", pathway.electronEnergy)) * "    "
        multipoles = EmMultipole[]
        for  ech in pathway.excitChannels
            multipoles = push!( multipoles, ech.multipole)
        end
        multipoles = unique(multipoles);   mpString = TableStrings.multipoleList(multipoles) * "          "
        sa = sa * TableStrings.flushleft(11, mpString[1:10];  na=3)
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("cross section: from atomic", pathway.partialCs.Coulomb))     * "    "
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("cross section: from atomic", pathway.partialCs.Babushkin))   * "    "
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end

end # module
