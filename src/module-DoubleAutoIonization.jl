
"""
`module  JAC.DoubleAutoIonization`  
... a submodel of JAC that contains all methods for computing double Auger and autoionization amplitudes and rates.

    STATUS, 26-Dec-2026: UNDER DEVELOPMENT -- the absolute rates of this module are not yet reliable. The two free electrons are expanded in
    the bound orbitals of the Green function, and these orbitals usually represent only a small part of a free electron. The rates
    therefore depend on the size of the Green function. This function must also contain the levels with one electron already emitted, for
    instance 1s^2 2s^2 2p^4 nl for the decay of 1s-ionized neon, and <n|V|i> still lacks the one-electron part of the Hamiltonian. The
    symmetry of the rates with regard to an exchange of the two electrons is fulfilled exactly.
"""
module DoubleAutoIonization


using Printf, ..AngularMomentum, ..AtomicState, ..AutoIonization, ..Basics, ..Bsplines, ..Continuum, ..Defaults, ..ManyElectron, ..Nuclear,
      ..Radial, ..RadialIntegrals, ..TableStrings


"""
`struct  DoubleAutoIonization.Settings  <:  AbstractProcessSettings`  
    ... defines a type for the settings in estimating double-Auger and autoionization rates.

    + green                   ::Array{GreenChannel,1}   ... Precalculated and user-specified Green function of the ion.
    + NoEnergySharings        ::Int64                   ... Number of energy sharings that are used in the computations for each line.
    + printBefore             ::Bool                    ... True, if all energies and lines are printed before their evaluation.
    + minAugerEnergy          ::Float64                 ... Minimum energy of free (Auger) electrons to be included.
    + maxAugerEnergy          ::Float64                 ... Maximum energy of free (Auger) electrons to be included.
    + maxKappa                ::Int64                   ... Maximum kappa value of partial waves to be included.
    + operator                ::AbstractEeInteraction   ... Auger operator that is to be used for evaluating the Auger amplitudes: 
                                                            allowed values are: CoulombInteraction(), BreitInteraction(), ...
    + lineSelection           ::LineSelection           ... Specifies the selected levels, if any.
    + continuumExchange       ::Union{Nothing,Bool}     ... True/false to force exchange between the free electrons and
                                                            the bound electrons on or off; `nothing` -- the default -- lets
                                                            `Basics.perform` decide automatically from the final-ion
                                                            `AsfSettings.scField` (`Continuum.resolveExchangeDefault`, item 99).
"""
struct Settings  <:  AbstractProcessSettings
    green                     ::Array{GreenChannel,1}
    NoEnergySharings          ::Int64
    printBefore               ::Bool
    minAugerEnergy            ::Float64
    maxAugerEnergy            ::Float64
    maxKappa                  ::Int64
    operator                  ::AbstractEeInteraction
    lineSelection             ::LineSelection
    continuumExchange         ::Union{Nothing,Bool}
end


"""
`DoubleAutoIonization.Settings()`  ... constructor for the default values of DoubleAutoIonization line computations
        A `settings::DoubleAutoIonization.Settings` is returned.
"""
function Settings()
    Settings(GreenChannel[], 0, false, 0., 10e5, 100, CoulombInteraction(), LineSelection(), nothing)
end


"""
`DoubleAutoIonization.Settings(set::DoubleAutoIonization.Settings;
                        green::Union{Nothing,Array{GreenChannel,1}} = nothing,
                        NoEnergySharings::Union{Nothing,Int64} = nothing,
                        printBefore::Union{Nothing,Bool} = nothing,
                        minAugerEnergy::Union{Nothing,Float64} = nothing,
                        maxAugerEnergy::Union{Nothing,Float64} = nothing,
                        maxKappa::Union{Nothing,Int64} = nothing,
                        operator::Union{Nothing,AbstractEeInteraction} = nothing,
                        lineSelection::Union{Nothing,LineSelection} = nothing,
                        continuumExchange::Union{Nothing,Bool} = nothing )`

    ... constructor for modifying the given DoubleAutoIonization.Settings by 'overwriting' the previously selected parameters.
        A settings::DoubleAutoIonization.Settings is returned.
"""
function Settings(set::DoubleAutoIonization.Settings;
                        green::Union{Nothing,Array{GreenChannel,1}} = nothing,
                        NoEnergySharings::Union{Nothing,Int64} = nothing,
                        printBefore::Union{Nothing,Bool} = nothing,
                        minAugerEnergy::Union{Nothing,Float64} = nothing,
                        maxAugerEnergy::Union{Nothing,Float64} = nothing,
                        maxKappa::Union{Nothing,Int64} = nothing,
                        operator::Union{Nothing,AbstractEeInteraction} = nothing,
                        lineSelection::Union{Nothing,LineSelection} = nothing,
                        continuumExchange::Union{Nothing,Bool} = nothing )

    if  isnothing(green)              greenx            = set.green              else   greenx            = green              end
    if  isnothing(NoEnergySharings)   NoEnergySharingsx = set.NoEnergySharings   else   NoEnergySharingsx = NoEnergySharings   end
    if  isnothing(printBefore)        printBeforex      = set.printBefore        else   printBeforex      = printBefore        end
    if  isnothing(minAugerEnergy)     minAugerEnergyx   = set.minAugerEnergy     else   minAugerEnergyx   = minAugerEnergy     end
    if  isnothing(maxAugerEnergy)     maxAugerEnergyx   = set.maxAugerEnergy     else   maxAugerEnergyx   = maxAugerEnergy     end
    if  isnothing(maxKappa)           maxKappax         = set.maxKappa           else   maxKappax         = maxKappa           end
    if  isnothing(operator)           operatorx         = set.operator           else   operatorx         = operator           end
    if  isnothing(lineSelection)      lineSelectionx    = set.lineSelection      else   lineSelectionx    = lineSelection      end
    if  isnothing(continuumExchange)  continuumExchangex = set.continuumExchange else   continuumExchangex = continuumExchange end

    Settings( greenx, NoEnergySharingsx, printBeforex, minAugerEnergyx, maxAugerEnergyx, maxKappax, operatorx,
              lineSelectionx, continuumExchangex )
end


function Base.show(io::IO, settings::DoubleAutoIonization.Settings)
    println(io, "green:                         (settings.green)  ")
    println(io, "NoEnergySharings:             $(settings.NoEnergySharings)  ")
    println(io, "printBefore:                  $(settings.printBefore)  ")
    println(io, "minAugerEnergy:               $(settings.minAugerEnergy)  ")
    println(io, "maxAugerEnergy:               $(settings.maxAugerEnergy)  ")
    println(io, "maxKappa:                     $(settings.maxKappa)  ")
    println(io, "operator:                     $(settings.operator)  ")
    println(io, "lineSelection:                $(settings.lineSelection)  ")
    println(io, "continuumExchange:            $(settings.continuumExchange)  ")
end


"""
`struct  DoubleAutoIonization.ReducedChannel`  
    ... defines a type for a DoubleAutoIonization (reduced) channel to help characterize a scattering (continuum) state of many 
        electron-states with two free electrons.

    + energy1        ::Float64              ... energy of the partial wave_1
    + kappa1         ::Int64                ... partial-wave of the free electron_1
    + phase1         ::Float64              ... phase of the partial wave_1
    + xSymmetry      ::LevelSymmetry        ... angular momentum and parity after coupling electron1.
    + energy2        ::Float64              ... energy of the partial wave_2
    + kappa2         ::Int64                ... partial-wave of the free electron_2
    + phase2         ::Float64              ... phase of the partial wave_2
    + amplitude      ::Complex{Float64}     ... Auger amplitude associated with the given channel.
"""
struct  ReducedChannel
    energy1          ::Float64 
    kappa1           ::Int64 
    phase1           ::Float64
    xSymmetry        ::LevelSymmetry 
    energy2          ::Float64 
    kappa2           ::Int64   
    phase2           ::Float64 
    amplitude        ::Complex{Float64}
end


function Base.show(io::IO, channel::DoubleAutoIonization.ReducedChannel) 
    # sa = "reduced DA channel for J^P=(channel.tSymmetry)  with " * 
    #      "kappa1=$(channel.kappa1), energy1=$(channel.energy1), phase1=$(channel.phase1), " *
    #      "kappa2=$(channel.kappa2), energy2=$(channel.energy2), phase2=$(channel.phase2), amp=$(channel.amplitude) "
    # println(io, sa)
    println(io, "energy1:                      $(channel.energy1)  ")
    println(io, "kappa1:                       $(channel.kappa1)  ")
    println(io, "phase1:                       $(channel.phase1)  ")
    println(io, "xSymmetry:                    $(channel.xSymmetry)  ")
    println(io, "energy2:                      $(channel.energy2)  ")
    println(io, "kappa2:                       $(channel.kappa2)  ")
    println(io, "phase2:                       $(channel.phase2)  ")
    println(io, "amplitude:                    $(channel.amplitude)  ")
end


"""
`struct  DoubleAutoIonization.Sharing`  
    ... defines a type for a DoubleAutoIonization sharing to help characterize energy sharing between the two emitted electrons.

    + epsilon1         ::Float64         ... Energy of (free) electron 1.
    + epsilon2         ::Float64         ... Energy of (free) electron 2.
    + weight           ::Float64         ... Gauss-Lengendre weight of this sharing for energy-integrated quantities.
    + differentialRate ::Float64         ... differential cross section of this energy sharing.
    + channels         ::Array{DoubleAutoIonization.ReducedChannel,1}  ... List of DoubleAutoIonization (reduced) channels of this line.
"""
struct  Sharing
    epsilon1           ::Float64
    epsilon2           ::Float64
    weight             ::Float64 
    differentialRate   ::Float64
    channels           ::Array{DoubleAutoIonization.ReducedChannel,1}
end


function Base.show(io::IO, sharing::DoubleAutoIonization.Sharing) 
    println(io, "epsilon1:               $(sharing.epsilon1)  ")
    println(io, "epsilon2:               $(sharing.epsilon2)  ")
    println(io, "weight:                 $(sharing.weight)  ")
    println(io, "differentialRate:       $(sharing.differentialRate)  ")
    println(io, "channels:               $(sharing.channels)  ")
end


"""
`struct  DoubleAutoIonization.Line`  ... defines a type for a double Auger line that includes sharings and their reduced amplitudes.

    + initialLevel   ::Level            ... initial-(state) level
    + finalLevel     ::Level            ... final-(state) level
    + totalRate      ::Float64          ... Total rate of this line.
    + sharings       ::Array{DoubleAutoIonization.Sharing,1}  ... List of DoubleAutoIonization sharings of this line.
"""
struct  Line
    initialLevel     ::Level
    finalLevel       ::Level
    totalRate        ::Float64
    sharings         ::Array{DoubleAutoIonization.Sharing,1}
end 


function Base.show(io::IO, line::DoubleAutoIonization.Line) 
    println(io, "initialLevel:           $(line.initialLevel)  ")
    println(io, "finalLevel:             $(line.finalLevel)  ")
    println(io, "totalRate:              $(line.totalRate)  ")
    println(io, "sharings:               $(line.sharings)  ")
end


"""
`DoubleAutoIonization.amplitude(channel::DoubleAutoIonization.ReducedChannel, expansion1::Array{Tuple{Orbital,Float64},1},
                                expansion2::Array{Tuple{Orbital,Float64},1}, finalLevel::Level, perturbedLevels::Array{Level,1},
                                operator::AbstractEeInteraction, memo::Dict{Any,Float64}, grid::Radial.Grid)`
    ... to compute the double-Auger amplitude  <((alpha_f J_f, epsilon1 kappa1) J_x, epsilon2 kappa2) J_i || V || psi^(1)>  for the given
        channel, where psi^(1) is the first-order wave function as given by perturbedLevels. The two free electrons are expanded in the
        orbitals of the Green function; expansion1 and expansion2 contain these orbitals together with their expansion coefficients.
        All pairs of orbitals contribute to the amplitude, independent of their order. Each coefficient is multiplied to the matrix element
        and not to the orbital, since it also applies if this electron is a spectator of the interaction. The memo keeps the matrix elements
        of all pairs, which depend neither on the energy sharing nor on the phases. An amplitude::ComplexF64 is returned.
"""
function amplitude(channel::DoubleAutoIonization.ReducedChannel, expansion1::Array{Tuple{Orbital,Float64},1},
                   expansion2::Array{Tuple{Orbital,Float64},1}, finalLevel::Level, perturbedLevels::Array{Level,1},
                   operator::AbstractEeInteraction, memo::Dict{Any,Float64}, grid::Radial.Grid)
    wa = 0.
    for  (orb1, c1) in expansion1,  (orb2, c2) in expansion2
        wa = wa + c1 * c2 *
                  DoubleAutoIonization.pairAmplitude(orb1, channel.xSymmetry, orb2, finalLevel, perturbedLevels, operator, memo, grid)
    end
    l1 = Basics.subshell_l(Subshell(101, channel.kappa1));    l2 = Basics.subshell_l(Subshell(102, channel.kappa2))

    return( ComplexF64( im^(l1+l2) * exp( -im * (channel.phase1 + channel.phase2) ) * wa ) )
end


"""
`DoubleAutoIonization.computeAmplitudesProperties(line::DoubleAutoIonization.Line, nm::Nuclear.Model, grid::Radial.Grid, 
                                                    settings::DoubleAutoIonization.Settings)`  
    ... to compute all amplitudes and properties of the given line; a line::DoubleAutoIonization.Line is returned 
        for which the amplitudes and properties have now been evaluated.
"""
function  computeAmplitudesProperties(line::DoubleAutoIonization.Line, nm::Nuclear.Model, grid::Radial.Grid, 
                                        settings::DoubleAutoIonization.Settings)
    newSharings  = DoubleAutoIonization.Sharing[]
    contSettings = Continuum.Settings(isnothing(settings.continuumExchange) ? false : settings.continuumExchange, grid.NoPoints-50);    trate = 0.
    # The nuclear potential and the B-spline primitives depend only on (nm, grid) and are kept for all continuum orbitals
    nucPot       = Nuclear.nuclearPotential(nm, grid)
    primitives   = Bsplines.generatePrimitives(grid)
    newiLevel    = Basics.generateLevelWithSymmetryReducedBasis(line.initialLevel, line.initialLevel.basis.subshells)
    newfLevel    = Basics.generateLevelWithSymmetryReducedBasis(line.finalLevel, newiLevel.basis.subshells)
    perturbed    = DoubleAutoIonization.computePerturbedLevels(settings.green, newiLevel, settings.operator, grid)
    greenOrbs    = [orb  for (sh, orb) in perturbed[1].basis.orbitals  if !(sh in newfLevel.basis.subshells)]
    memo         = Dict{Any,Float64}();    minPart = 1.0

    for sharing in line.sharings
        newChannels = DoubleAutoIonization.ReducedChannel[];    drate = 0.
        # Each free electron moves in the potential of the final level; it is generated and expanded once for every partial wave
        waves = Dict{Tuple{Int64,Int64}, Tuple{Float64, Array{Tuple{Orbital,Float64},1}}}()
        for  ch  in  sharing.channels,  (ne, energy, kappa)  in  ((1, ch.energy1, ch.kappa1), (2, ch.energy2, ch.kappa2))
            if  haskey(waves, (ne, kappa))    continue    end
            cOrbital, phase = Continuum.generateOrbitalForLevel(energy, Subshell(100+ne, kappa), newfLevel, nm, grid, contSettings;
                                                                nuclearPot=nucPot, primitives=primitives)
            expansion = Tuple{Orbital,Float64}[];    part = 0.
            for  orb in greenOrbs
                if  orb.subshell.kappa != kappa    continue    end
                ovl = RadialIntegrals.overlap(orb, cOrbital, grid);    part = part + ovl^2
                if  ovl^2 >= 3.0e-5    push!(expansion, (orb, ovl))    end
            end
            minPart = min(minPart, part / RadialIntegrals.overlap(cOrbital, cOrbital, grid))
            waves[(ne, kappa)] = (phase, expansion)
        end
        for  ch  in  sharing.channels
            phase1, expansion1 = waves[(1, ch.kappa1)];    phase2, expansion2 = waves[(2, ch.kappa2)]
            newChannel = ReducedChannel(ch.energy1, ch.kappa1, phase1, ch.xSymmetry, ch.energy2, ch.kappa2, phase2, ComplexF64(0.))
            amplitude  = DoubleAutoIonization.amplitude(newChannel, expansion1, expansion2, newfLevel, perturbed, settings.operator,
                                                        memo, grid)
            push!( newChannels, ReducedChannel(ch.energy1, ch.kappa1, phase1, ch.xSymmetry, ch.energy2, ch.kappa2, phase2, amplitude) )
            drate = drate  +  2pi * abs(amplitude)^2
        end
        # Calculate the differential decay rates
        push!( newSharings, DoubleAutoIonization.Sharing( sharing.epsilon1, sharing.epsilon2, sharing.weight, drate, newChannels) )
        trate = trate + sharing.weight * drate
    end
    println(">>> Double Auger line $(line.initialLevel.index) -- $(line.finalLevel.index):  the Green function represents only " *
            @sprintf("%.1e", minPart) * " of the norm of (at least) one free electron within the box.")

    # The two emitted electrons are identical and the energy sharings run over the whole interval [0, energy]. Therefore, every final
    # state is counted twice, as (epsilon1, epsilon2) and as (epsilon2, epsilon1), and the total rate carries a factor 1/2. This factor
    # is not part of the weights from Basics.determineEnergySharings(). The differential rates are not affected.
    trate = 0.5 * trate

    # Add the total decay rate
    newLine = DoubleAutoIonization.Line( line.initialLevel, line.finalLevel, trate, newSharings)

    return( newLine )
end


"""
`DoubleAutoIonization.computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid, 
                                    settings::DoubleAutoIonization.Settings; output=true)`  
    ... to compute the double-Auger transition amplitudes and all properties as requested by the given settings. A list of 
        lines::Array{DoubleAutoIonization.Lines} is returned.
"""
function  computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid, 
                        settings::DoubleAutoIonization.Settings; output=true)
    println("")
    printstyled("DoubleAutoIonization.computeLines(): The computation of double-Auger rates starts now ... \n", color=:light_green)
    printstyled("----------------------------------------------------------------------------------------- \n", color=:light_green)
    println("")

    lines = DoubleAutoIonization.determineLines(finalMultiplet, initialMultiplet, settings)
    # Display all selected lines before the computations start
    if  settings.printBefore    DoubleAutoIonization.displayLines(stdout, lines)    end
    # Calculate all amplitudes and requested properties
    newLines = DoubleAutoIonization.Line[]
    for  line in lines
        newLine = DoubleAutoIonization.computeAmplitudesProperties(line, nm, grid, settings) 
        push!( newLines, newLine)
    end
    # Print all results to screen
    DoubleAutoIonization.displayTotalRates(stdout, newLines, settings)
    DoubleAutoIonization.displayDifferentialRates(stdout, newLines, settings)
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary   DoubleAutoIonization.displayTotalRates(iostream, newLines, settings)
                        DoubleAutoIonization.displayDifferentialRates(iostream, newLines, settings)     end

    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`DoubleAutoIonization.computePerturbedLevels(green::Array{GreenChannel,1}, initialLevel::Level, operator::AbstractEeInteraction,
                                             grid::Radial.Grid)`
    ... to compute the first-order wave function  Sum_n |n> <n| V |i> / (E_i - E_n)  of the initial level from all levels n of the Green
        function with the same symmetry. All levels with a common CSF basis are contracted into a single level, so that the second step
        needs to be calculated only once. The Green function often contains the initial level itself, calculated in a larger basis;
        this level is not part of the first-order wave function and is left out. A levels::Array{Level,1} is returned.

        For single excitations, <n| V |i> does not yet include the one-electron part of the Hamiltonian.
"""
function  computePerturbedLevels(green::Array{GreenChannel,1}, initialLevel::Level, operator::AbstractEeInteraction, grid::Radial.Grid)
    symi = LevelSymmetry(initialLevel.J, initialLevel.parity);    perturbed = Level[]
    for  greenChannel in green
        if  greenChannel.symmetry != symi    continue    end
        for  (nlev, level)  in  enumerate(greenChannel.gMultiplet.levels)
            overlap = DoubleAutoIonization.levelOverlap(level, initialLevel, grid)
            if  overlap^2 > 0.5
                println(">>> Level $nlev of the Green function is the initial level itself (overlap^2 = " * @sprintf("%.3f", overlap^2) *
                        ", E_i - E_n = " * @sprintf("%.3e", initialLevel.energy - level.energy) * " Hartree) and is left out.")
                continue
            end
            # For kappa = -1 and a zero phase, the Auger amplitude is just the matrix element of the operator
            me     = real( AutoIonization.amplitude(operator, -1, 0., level, initialLevel, grid; printout=false) )
            weight = me / (initialLevel.energy - level.energy)
            if  abs(weight) > 1.0
                @warn("DoubleAutoIonization: level $nlev of the Green function enters with the weight $(weight); " *
                      "perturbation theory is not justified for this level.")
            end
            ip = findfirst(p -> p.basis === level.basis  ||
                                (p.basis.subshells == level.basis.subshells  &&  p.basis.csfs == level.basis.csfs), perturbed)
            if  isnothing(ip)
                push!(perturbed, Level(level.J, level.M, level.parity, 0, initialLevel.energy, 0., true, level.basis, weight * level.mc) )
            else
                perturbed[ip].mc .+= weight * level.mc
            end
        end
    end
    if  length(perturbed) == 0
        error("DoubleAutoIonization: the Green function has no level with the symmetry $symi of the initial level, " *
              "except for this level itself.")
    end

    return( perturbed )
end


"""
`DoubleAutoIonization.determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::DoubleAutoIonization.Settings)` 
    ... to determine a list of DoubleAutoIonization.Line's for transitions between levels from the initial- and final-state multiplets, 
        and  by taking into account the particular selections and settings for this computation; an Array{DoubleAutoIonization.Line,1} is 
        returned. Apart from the level specification and sharing, all physical properties are set to zero during the initialization process.
"""
function  determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::DoubleAutoIonization.Settings)
    lines = DoubleAutoIonization.Line[]
    for  iLevel  in  initialMultiplet.levels
        for  fLevel  in  finalMultiplet.levels
            if  Basics.selectLevelPair(iLevel, fLevel, settings.lineSelection)
                energy     = iLevel.energy - fLevel.energy
                if  energy < settings.minAugerEnergy  ||  energy > settings.maxAugerEnergy    continue   end  
                sharings = DoubleAutoIonization.determineSharingsAndChannels(fLevel, iLevel, energy, settings) 
                push!( lines, DoubleAutoIonization.Line(iLevel, fLevel, 0., sharings) )
            end
        end
    end
    return( lines )
end


"""
`DoubleAutoIonization.determineSharingsAndChannels(finalLevel::Level, initialLevel::Level, energy::Float64,
                                            settings::DoubleAutoIonization.Settings)`
    ... to determine a list of DoubleAutoIonization Sharing's and Channel's for a transitions from the initial to final level and by taking
    into
        account the particular settings of for this computation; an Array{DoubleAutoIonization.Sharing,1} is returned.
"""
function determineSharingsAndChannels(finalLevel::Level, initialLevel::Level, energy::Float64, settings::DoubleAutoIonization.Settings)
    sharings = DoubleAutoIonization.Sharing[];    eSharings = Basics.determineEnergySharings(energy, settings.NoEnergySharings) 
    for  es in eSharings
        epsilon1  = es[1];    epsilon2 = es[2];    weight = es[3] 
        channels  = DoubleAutoIonization.ReducedChannel[];   
        symi      = LevelSymmetry(initialLevel.J, initialLevel.parity);    symf = LevelSymmetry(finalLevel.J, finalLevel.parity) 
        couplings = AngularMomentum.allowedDoubleKappaCouplingSequence(symf, symi, settings.maxKappa)
        for  coupling  in  couplings
            push!(channels, ReducedChannel(epsilon1, coupling[1], 0., coupling[2], epsilon2, coupling[3], 0., Complex(0.)) ) 
        end
        push!(sharings, DoubleAutoIonization.Sharing(epsilon1, epsilon2, weight, 0., channels) )
    end
    return( sharings )  
end


"""
`DoubleAutoIonization.displayDifferentialRates(stream::IO, lines::Array{DoubleAutoIonization.Line,1},
                                            settings::DoubleAutoIonization.Settings)`
    ... to display all differential rates, etc. of the selected lines. A neat table is printed but nothing is returned otherwise.
"""
function  displayDifferentialRates(stream::IO, lines::Array{DoubleAutoIonization.Line,1}, settings::DoubleAutoIonization.Settings)

    # First, print lines and sharings
    nx = 110
    println(stream, " ")
    println(stream, "  Energy-differential rates of selected double-Auger lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.flushleft(38, "Energies (all in " * TableStrings.inUnits("energy") * ")"; na=3);              
    sb = sb * TableStrings.flushleft(38, "  i -- f        epsilon_1     epsilon_2"; na=3)
    sa = sa * TableStrings.center(14, "Weight"; na=0);                            sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(16, "Diff. rate"; na=3)      
    sb = sb * TableStrings.center(16, TableStrings.inUnits("rate"); na=3)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", energy)) * "    "

        for  (is, sharing)  in  enumerate(line.sharings)
            if  is == 1     sb = sa     else    sb = TableStrings.hBlank( length(sa) )    end
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon1))           * "    "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon2))           * "    "
            sb = sb * @sprintf("%.4e",                                              sharing.weight)              * "     "
            # NOTE, 04-Nov-2026:  this is a rate PER UNIT ENERGY (per Hartree -- the weights of
            # Basics.determineEnergySharings are in a.u.), while the header above shows inUnits("rate") alone and so
            # omits the energy denominator.  PhotoDoubleIonization had the same defect and was fixed by switching to
            # `energy-diff. cross section`; there is no `energy-diff. rate` in Defaults yet, so fixing this properly
            # means adding one there -- a different module, deliberately not done here.
            sb = sb * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic",   sharing.differentialRate))   * "   "
            println(stream,  sb )
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`DoubleAutoIonization.displayLines(stream::IO, lines::Array{DoubleAutoIonization.Line,1})`  
    ... to display a list of lines, sharings and channels that have been selected due to the prior settings. A neat table 
        of all selected transitions and energies is printed but nothing is returned otherwise.
"""
function  displayLines(stream::IO, lines::Array{DoubleAutoIonization.Line,1})

    # First, print lines and sharings
    nx = 82
    println(stream, " ")
    println(stream, "  Selected double-Auger lines & sharings:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.flushleft(54, "Energies (all in )" * TableStrings.inUnits("energy") * ")"; na=5);              
    sb = sb * TableStrings.flushleft(54, "   i -- f       epsilon_1     epsilon_2"; na=5)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", energy)) * "    "

        for  (is, sharing)  in  enumerate(line.sharings)
            if  is == 1     sb = sa     else    sb = TableStrings.hBlank( length(sa) )    end
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon1)) * "    "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon2)) * "    "
            println(stream,  sb )
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))


    # Second, print lines and channles
    nx = 123
    println(stream, " ")
    println(stream, "  Selected photo-double ionization lines & channels:   ... channels are shown only for the first sharing")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.flushleft(77, "Channels (all energies in " * TableStrings.inUnits("energy") * ")" ; na=5);              
    sb = sb * TableStrings.flushleft(77, "(epsilon, kappa)_1   -->    J^P_x  -->   (epsilon, kappa)_2   -->  J^P_t = J^P_i"; na=5)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
        for (ic, ch) in enumerate(line.sharings[1].channels)
            if  ic == 1     sb = sa     else    sb = TableStrings.hBlank( length(sa) )    end
            skappa1 = "  " * string(ch.kappa1);    skappa2 = "  " * string(ch.kappa2);    sxsym = "      " * string(ch.xSymmetry)
            sb = sb * " (" * @sprintf("%.3e", Defaults.convertUnits("energy: from atomic", ch.energy1)) * ", " * skappa1[end-2:end] * ")    -->"
            sb = sb * sxsym[end-8:end] * "  -->   "
            sb = sb * " (" * @sprintf("%.3e", Defaults.convertUnits("energy: from atomic", ch.energy2)) * ", " * skappa2[end-2:end] * ")    -->     "
            sb = sb * string(isym) 
            println(stream,  sb )
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`DoubleAutoIonization.displayTotalRates(stream::IO, lines::Array{DoubleAutoIonization.Line,1}, settings::DoubleAutoIonization.Settings)`  
    ... to display all total rates, etc. of the selected lines. A neat table is printed but nothing is returned otherwise.
"""
function  displayTotalRates(stream::IO, lines::Array{DoubleAutoIonization.Line,1}, settings::DoubleAutoIonization.Settings)

    # First, print lines and sharings
    nx = 70
    println(stream, " ")
    println(stream, "  Total rates of selected double-Auger lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=2);                         sb = sb * TableStrings.hBlank(21)
    sa = sa * TableStrings.center(12, "i--Energy--f"; na=3)               
    sb = sb * TableStrings.center(12,TableStrings.inUnits("energy"); na=3)
    sa = sa * TableStrings.center(16, "Total rate"; na=4)      
    sb = sb * TableStrings.center(16, TableStrings.inUnits("rate"); na=3)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", energy))        * "       "
        sb = sa * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", line.totalRate))  * "     "
        println(stream,  sb )
    end
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "  The absolute rates depend on how well the Green function represents the free electrons and are not yet reliable.")

    return( nothing )
end


"""
`DoubleAutoIonization.levelWithEquivalentPair(orb::Orbital, J12::Int64, symt::LevelSymmetry, level::Level)`
    ... to generate the level  [level x (orb^2) J12] symt  with two additional equivalent electrons in the subshell of orb, which must not
        be part of the basis of level. All CSF of this basis must have the symmetry of the level. A newLevel::Level is returned.
"""
function  levelWithEquivalentPair(orb::Orbital, J12::Int64, symt::LevelSymmetry, level::Level)
    basis = level.basis;    newCsfs = CsfR[];    subshells = [basis.subshells; orb.subshell]
    Defaults.setDefaults("relativistic subshell list", subshells; printout=false)
    states = [state  for state in ManyElectron.provideSubshellStates(orb.subshell, 2)  if state.Jsub2 == 2*J12]
    if  length(states) != 1    error("Improper number of subshell states for two electrons in $(orb.subshell) with J = $J12.")    end
    for  csf in basis.csfs
        push!( newCsfs, CsfR(true, symt.J, symt.parity, [csf.occupation; 2], [csf.seniorityNr; states[1].nu],
                             [csf.subshellJ; AngularJ64(J12)], [csf.subshellX; symt.J], Subshell[] ) )
    end
    newBasis = Basis(true, basis.NoElectrons+2, subshells, newCsfs, copy(basis.coreSubshells),
                     Base.merge(basis.orbitals, Dict(orb.subshell => orb)))
    newLevel = Level(symt.J, AngularM64(symt.J), symt.parity, level.index, level.energy + 2*orb.energy, 0., true, newBasis, level.mc)

    return( newLevel )
end


"""
`DoubleAutoIonization.levelOverlap(level::Level, initialLevel::Level, grid::Radial.Grid)`
    ... to compute the (approximate) overlap  <level | initialLevel>  of two levels from the mixing coefficients of all CSF that occur in
        both bases and from the overlap of the occupied orbitals of the same subshell. A value::Float64 is returned.
"""
function  levelOverlap(level::Level, initialLevel::Level, grid::Radial.Grid)
    if  level.J != initialLevel.J  ||  level.parity != initialLevel.parity    return( 0. )    end
    subshells = Basics.merge(initialLevel.basis.subshells, level.basis.subshells)
    lLevel    = level.basis.subshells        == subshells  ?  level         :  Level(level, subshells)
    iLevel    = initialLevel.basis.subshells == subshells  ?  initialLevel  :  Level(initialLevel, subshells)
    wa        = 0.
    for  (s, csfs)  in  enumerate(iLevel.basis.csfs),  (r, csfr)  in  enumerate(lLevel.basis.csfs)
        if  csfr.occupation == csfs.occupation  &&  csfr.seniorityNr == csfs.seniorityNr  &&
            csfr.subshellJ  == csfs.subshellJ   &&  csfr.subshellX   == csfs.subshellX
            wb = lLevel.mc[r] * iLevel.mc[s]
            for  (i, sh)  in  enumerate(subshells)
                if  csfs.occupation[i] > 0
                    wb = wb * RadialIntegrals.overlap(lLevel.basis.orbitals[sh], iLevel.basis.orbitals[sh], grid)^csfs.occupation[i]
                end
            end
            wa = wa + wb
        end
    end

    return( wa )
end


"""
`DoubleAutoIonization.pairAmplitude(orb1::Orbital, symx::LevelSymmetry, orb2::Orbital, finalLevel::Level, perturbedLevels::Array{Level,1},
                                    operator::AbstractEeInteraction, memo::Dict{Any,Float64}, grid::Radial.Grid)`
    ... to compute the matrix element  <((alpha_f J_f, orb1) J_x, orb2) J_i || V || psi^(1)>  for two electrons in bound orbitals of the
        Green function. The CSF are defined for a fixed sequence of the subshells only: If orb1.subshell > orb2.subshell, the two electrons
        are recoupled, and if both electrons are in the same subshell, the CSF with two equivalent electrons are used. All matrix elements
        are kept in memo. A value::Float64 is returned.
"""
function  pairAmplitude(orb1::Orbital, symx::LevelSymmetry, orb2::Orbital, finalLevel::Level, perturbedLevels::Array{Level,1},
                        operator::AbstractEeInteraction, memo::Dict{Any,Float64}, grid::Radial.Grid)
    symi = LevelSymmetry(perturbedLevels[1].J, perturbedLevels[1].parity);    symf = LevelSymmetry(finalLevel.J, finalLevel.parity)
    key  = (orb1.subshell, symx, orb2.subshell)
    if  haskey(memo, key)    return( memo[key] )    end
    # For kappa = -1 and a zero phase, the Auger amplitude is just the matrix element of the operator
    matrixElement(cLevel) = sum( real( AutoIonization.amplitude(operator, -1, 0., cLevel, level, grid; printout=false) )
                                 for level in perturbedLevels )
    #
    J2x = Basics.twice(symx.J);    J2f = Basics.twice(symf.J);    J2i = Basics.twice(symi.J)
    j1  = Basics.subshell_j(orb1.subshell);    j2 = Basics.subshell_j(orb2.subshell);    wa = 0.
    if      orb1.subshell < orb2.subshell
        wa = matrixElement( Basics.generateLevelWithExtraTwoElectrons(orb1, symx, orb2, symi, finalLevel) )
    elseif  orb1.subshell == orb2.subshell
        # |((J_f, j) J_x, j) J_i> = Sum_J12  sqrt(2) <recoupling>  |(J_f, (j^2) J12) J_i>   with even J12 only
        j2j = Basics.twice(j1)
        for  J12 = 0:2:j2j-1
            if  !(abs(J2f - 2*J12) <= J2i <= J2f + 2*J12)    continue    end
            phase = iseven( div(J2f + J2i + 2*j2j, 2) )  ?  1.0  :  -1.0
            wa    = wa + phase * sqrt( 2.0 * (J2x+1) * (2*J12+1) ) *
                         AngularMomentum.Wigner_6j(symf.J, j1, symx.J, j1, symi.J, AngularJ64(J12)) *
                         matrixElement( DoubleAutoIonization.levelWithEquivalentPair(orb1, J12, symi, finalLevel) )
        end
    else
        # |((J_f, j_1) J_x, j_2) J_i> = - Sum_Jx'  <recoupling>  |((J_f, j_2) J_x', j_1) J_i>   for two different subshells
        for  symy  in  AngularMomentum.allowedDoubleKappaSymmetries(symf, orb2.subshell.kappa, orb1.subshell.kappa, symi)
            J2y   = Basics.twice(symy.J)
            phase = iseven( div(Basics.twice(j1) + Basics.twice(j2) + J2x + J2y, 2) )  ?  -1.0  :  1.0
            wa    = wa + phase * sqrt( (J2x+1.0) * (J2y+1) ) * AngularMomentum.Wigner_6j(j1, symf.J, symx.J, j2, symi.J, symy.J) *
                         DoubleAutoIonization.pairAmplitude(orb2, symy, orb1, finalLevel, perturbedLevels, operator, memo, grid)
        end
    end
    memo[key] = wa

    return( wa )
end


end # module
