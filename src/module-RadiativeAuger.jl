
"""
`module  JAC.RadiativeAuger`  
... a submodel of JAC that contains all methods for computing radiative Auger and autoionization amplitudes and rates.
"""
module RadiativeAuger

using Printf, ..AngularMomentum, ..AtomicState, ..AutoIonization, ..Basics, ..Bsplines, ..Continuum, ..Defaults, 
                ..ManyElectron, ..Nuclear, ..Radial, ..PhotoEmission, ..TableStrings

"""
`struct  RadiativeAuger.Settings  <:  AbstractProcessSettings`  
    ... defines a type for the settings in estimating radiative-Auger and autoionization rates.

    + multipoles              ::Array{EmMultipole}      ... Specifies the multipoles of the radiation field that are to be included.
    + gauges                  ::Array{UseGauge}         ... Specifies the gauges to be included into the computations.
    + green                   ::Array{GreenChannel,1}   ... Precalculated and user-specified Green function of the ion.
    + NoEnergySharings        ::Int64                   ... Number of energy sharings that are used in the computations for each line.
    + maxKappa                ::Int64                   ... Maximum kappa value of partial waves to be included.
    + printBefore             ::Bool                    ... True, if all energies and lines are printed before their evaluation.
    + operator                ::AbstractEeInteraction   ... Auger operator that is to be used for evaluating the Auger amplitudes: 
                                                            allowed values are: CoulombInteraction(), BreitInteraction(), ...
    + lineSelection           ::LineSelection           ... Specifies the selected levels, if any.
"""
struct Settings  <:  AbstractProcessSettings
    multipoles                ::Array{EmMultipole}
    gauges                    ::Array{UseGauge}
    green                     ::Array{GreenChannel,1}
    NoEnergySharings          ::Int64 
    maxKappa                  ::Int64  
    printBefore               ::Bool   
    operator                  ::AbstractEeInteraction 
    lineSelection             ::LineSelection 
end 


"""
`RadiativeAuger.Settings()`  ... constructor for the default values of RadiativeAuger line computations
        A `settings::RadiativeAuger.Settings` is returned.
"""
function Settings()
    Settings(EmMultipole[], UseGauge[], GreenChannel[], 0, 3, false, CoulombInteraction(), LineSelection())
end


"""
`RadiativeAuger.Settings(set::RadiativeAuger.Settings;
                        multipoles::Union{Nothing,Array{EmMultipole,1}} = nothing,
                        gauges::Union{Nothing,Array{UseGauge,1}} = nothing,
                        green::Union{Nothing,Array{GreenChannel,1}} = nothing,
                        NoEnergySharings::Union{Nothing,Int64} = nothing,
                        maxKappa::Union{Nothing,Int64} = nothing,
                        printBefore::Union{Nothing,Bool} = nothing,
                        operator::Union{Nothing,AbstractEeInteraction} = nothing,
                        lineSelection::Union{Nothing,LineSelection} = nothing )`

    ... constructor for modifying the given RadiativeAuger.Settings by 'overwriting' the previously selected parameters.
        A settings::RadiativeAuger.Settings is returned.
"""
function Settings(set::RadiativeAuger.Settings;
                        multipoles::Union{Nothing,Array{EmMultipole,1}} = nothing,
                        gauges::Union{Nothing,Array{UseGauge,1}} = nothing,
                        green::Union{Nothing,Array{GreenChannel,1}} = nothing,
                        NoEnergySharings::Union{Nothing,Int64} = nothing,
                        maxKappa::Union{Nothing,Int64} = nothing,
                        printBefore::Union{Nothing,Bool} = nothing,
                        operator::Union{Nothing,AbstractEeInteraction} = nothing,
                        lineSelection::Union{Nothing,LineSelection} = nothing )

    if  isnothing(multipoles)         multipolesx       = set.multipoles         else   multipolesx       = multipoles         end
    if  isnothing(gauges)             gaugesx           = set.gauges             else   gaugesx           = gauges             end
    if  isnothing(green)              greenx            = set.green              else   greenx            = green              end
    if  isnothing(NoEnergySharings)   NoEnergySharingsx = set.NoEnergySharings   else   NoEnergySharingsx = NoEnergySharings   end
    if  isnothing(maxKappa)           maxKappax         = set.maxKappa           else   maxKappax         = maxKappa           end
    if  isnothing(printBefore)        printBeforex      = set.printBefore        else   printBeforex      = printBefore        end
    if  isnothing(operator)           operatorx         = set.operator           else   operatorx         = operator           end
    if  isnothing(lineSelection)      lineSelectionx    = set.lineSelection      else   lineSelectionx    = lineSelection      end

    Settings( multipolesx, gaugesx, greenx, NoEnergySharingsx, maxKappax, printBeforex, operatorx,
              lineSelectionx )
end


function Base.show(io::IO, settings::RadiativeAuger.Settings) 
    println(io, "multipoles:                   $(settings.multipoles)  ")
    println(io, "gauges:                       $(settings.gauges)  ")
    println(io, "green:                         (settings.green)  ")
    println(io, "NoEnergySharings:             $(settings.NoEnergySharings)  ")
    println(io, "maxKappa:                     $(settings.maxKappa)  ")
    println(io, "printBefore:                  $(settings.printBefore)  ")
    println(io, "operator :                    $(settings.operator )  ")
    println(io, "lineSelection:                $(settings.lineSelection)  ")
end


"""
`struct  RadiativeAuger.ReducedChannel`  
    ... defines a type for a RadiativeAuger (reduced) channel to help characterize a scattering (continuum) state of many 
        electron-states with a single free electron.

    + multipole      ::EmMultipole          ... Multipole of the photon absorption.
    + gauge          ::EmGauge              ... Gauge for dealing with the (coupled) radiation field.
    + omega          ::Float64              ... photon energy
    + epsilon        ::Float64              ... (free) electron energy
    + kappa          ::Int64                ... partial-wave of the free electron
    + phase          ::Float64              ... phase of the partial wave
    + tSymmetry      ::LevelSymmetry        ... total angular momentum and parity of the scattering state
    + amplitude      ::Complex{Float64}     ... Auger amplitude associated with the given channel.
"""
struct  ReducedChannel
    multipole        ::EmMultipole  
    gauge            ::EmGauge
    omega            ::Float64 
    epsilon          ::Float64   
    kappa            ::Int64 
    phase            ::Float64   
    tSymmetry        ::LevelSymmetry
    amplitude        ::Complex{Float64}
end


"""
`struct  Sharing`  
    ... defines a type for a RadiativeAuger sharing to help characterize energy sharing between the emitted photon and
        the scattering (continuum) state with a single free electron.

    + omega            ::Float64         ... Energy of the emitted photon.
    + epsilon          ::Float64         ... Energy of the (outgoing free) electron.
    + weight           ::Float64         ... Gauss-Lengendre weight of this sharing for energy-integrated quantities.
    + differentialRate ::EmProperty      ... differential rate of this energy sharing.
    + channels         ::Array{RadiativeAuger.ReducedChannel,1}  ... List of RadiativeAuger channels of this line.
"""
struct  Sharing
    omega              ::Float64
    epsilon            ::Float64
    weight             ::Float64
    differentialRate   ::EmProperty
    channels           ::Array{RadiativeAuger.ReducedChannel,1}
end




# RadiativeAuger line between an initial and final (bound-state) level
"""
`struct  Line`  
    ... defines a type for a radiative Auger line that may include the definition of sublines and their corresponding amplitudes.

    + initialLevel   ::Level          ... initial-(state) level
    + finalLevel     ::Level          ... final-(state) level
    + totalRate      ::EmProperty     ... Total rate of this line.
    + sharings       ::Array{RadiativeAuger.Sharing,1}  ... List of RadiativeAuger sharings of this line.
"""
struct  Line
    initialLevel     ::Level
    finalLevel       ::Level
    totalRate        ::EmProperty
    sharings         ::Array{RadiativeAuger.Sharing,1}
end 


function Base.show(io::IO, line::RadiativeAuger.Line) 
    println(io, "initialLevel:           $(line.initialLevel)  ")
    println(io, "finalLevel:             $(line.finalLevel)  ")
    println(io, "totalRate:              $(line.totalRate)  ")
    println(io, "sharings:               $(line.sharings)  ")
end


"""
`RadiativeAuger.amplitude(channel::RadiativeAuger.ReducedChannel, continuumLevel::Level, green::Array{GreenChannel,1},
                          initialLevel::Level, operator::AbstractEeInteraction, grid::Radial.Grid; printout::Bool=false)`  
    ... to compute the second-order radiative-Auger amplitude

            <(alpha_f J_f, epsilon kappa) J_t || A || alpha_i J_i>,
            A  =  Sum_n  [ V^(e-e) |n> <n| O^(gamma, L)  +  O^(gamma, L) |n> <n| V^(e-e) ] / (E_i - E_carried - E_n),

        in which ONE photon of multipolarity L and ONE electron share the transition energy. The two terms are the two
        TIME ORDERINGS and both are required: in the first the photon is emitted and the remaining perturbation shakes the
        electron into the continuum, in the second the electron leaves first and the photon is emitted afterwards. They
        differ in which energy has already been carried away at the intermediate stage, so their denominators are
        `E_i - omega - E_n` and `E_i - epsilon - E_n` respectively, and in which symmetry the intermediate level must
        carry: the electron-electron interaction is a scalar, so the first ordering needs `symmetry(n) == symmetry(J_t)`
        and the second `symmetry(n) == symmetry(J_i)`. A Green expansion must therefore supply BOTH symmetries, which is
        why `examples/example-Dk.jl` asks for J = 1/2 of both parities.

        The intermediate sum runs over the levels of the given Green expansion, and `value::ComplexF64` is returned.
        With `printout=true` the two orderings are reported separately, which is the only way to see their relative size.

        NOT YET VALIDATED AGAINST ANY REFERENCE, 15-Dec-2026. The published target to aim at is Baptista's second-order
        K-MM calculation for free argon, which gives a total radiative-Auger rate of 2.68e-04 (in units of hbar eV), or
        4 % of the Kbeta_1,3 rate of 6.7e-03; see `examples/example-Dk.jl`. Until a number of that kind is reproduced,
        treat every rate from this module as an order-of-magnitude statement.
"""
function amplitude(channel::RadiativeAuger.ReducedChannel, continuumLevel::Level, green::Array{GreenChannel,1},
                   initialLevel::Level, operator::AbstractEeInteraction, grid::Radial.Grid; printout::Bool=false)
    symi = LevelSymmetry(initialLevel.J, initialLevel.parity)
    symt = LevelSymmetry(continuumLevel.J, continuumLevel.parity)
    eni  = initialLevel.energy
    photonFirst   = ComplexF64(0.);    noPhotonFirst   = 0
    electronFirst = ComplexF64(0.);    noElectronFirst = 0
    noNearPole    = 0
    # The denominator may come arbitrarily close to zero where a Green level sits at the energy left after the photon or
    # the electron has been emitted. Such a term is NOT dropped silently -- it is counted and reported, since a near-pole
    # is a statement about the Green expansion rather than about the physics of this line.
    thr = 1.0e-6

    for  greenChannel  in  green
        for  nLevel  in  greenChannel.gMultiplet.levels
            # (a) the photon is emitted first:  i --O^(gamma,L)--> n --V^(e-e)--> (f, epsilon kappa)
            if  greenChannel.symmetry == symt
                den = eni - channel.omega - nLevel.energy
                if  abs(den) < thr    noNearPole = noNearPole + 1
                else
                    amPh = PhotoEmission.amplitude(Emission(), channel.multipole, channel.gauge, channel.omega,
                                                   nLevel, initialLevel, grid)
                    amEe = AutoIonization.amplitude(operator, channel.kappa, channel.phase, continuumLevel, nLevel, grid;
                                                    printout=false)
                    photonFirst   = photonFirst + amEe * amPh / den
                    noPhotonFirst = noPhotonFirst + 1
                end
            end
            # (b) the electron is emitted first:  i --V^(e-e)--> n --O^(gamma,L)--> (f, epsilon kappa)
            if  greenChannel.symmetry == symi
                den = eni - channel.epsilon - nLevel.energy
                if  abs(den) < thr    noNearPole = noNearPole + 1
                else
                    amEe = AutoIonization.amplitude(operator, channel.kappa, channel.phase, nLevel, initialLevel, grid;
                                                    printout=false)
                    amPh = PhotoEmission.amplitude(Emission(), channel.multipole, channel.gauge, channel.omega,
                                                   continuumLevel, nLevel, grid)
                    electronFirst   = electronFirst + amPh * amEe / den
                    noElectronFirst = noElectronFirst + 1
                end
            end
        end
    end

    if  printout
        println(">>> RadiativeAuger amplitude for $(channel.multipole) $(channel.gauge), kappa = $(channel.kappa):  " *
                "photon first = $photonFirst ($noPhotonFirst terms),  electron first = $electronFirst " *
                "($noElectronFirst terms). ")
    end
    if  noPhotonFirst + noElectronFirst == 0
        println(">>> RadiativeAuger.amplitude(): the Green expansion contributes NO intermediate level to this channel; " *
                "it carries neither the symmetry $symt (photon emitted first) nor $symi (electron emitted first), " *
                "so this amplitude is zero for want of a Green channel rather than for a physical reason.")
    end
    if  noNearPole > 0
        println(">>> RadiativeAuger.amplitude(): $noNearPole intermediate level(s) lie within $thr a.u. of a pole of " *
                "this amplitude and were left out;  the Green expansion is not suited to this energy sharing.")
    end

    return( photonFirst + electronFirst )
end


"""
`RadiativeAuger.computeAmplitudesProperties(line::RadiativeAuger.Line, nm::Nuclear.Model, grid::Radial.Grid, 
                                            settings::RadiativeAuger.Settings)`  
    ... to compute all amplitudes and properties of the given line; a line::RadiativeAuger.Line is returned for which the amplitudes 
        and properties have now been evaluated. For each energy sharing and each channel, a continuum orbital of the requested
        kappa is generated in the field of the FINAL (two-hole) level, the scattering state is coupled to the channel's total
        symmetry, and the second-order amplitude is formed by `RadiativeAuger.amplitude`.

        The differential rate of a sharing is `2 pi Sum_channels |A|^2`, and the total rate is the Gauss-Legendre sum over the
        sharings, exactly as for the double-Auger case. It carries NO factor 1/2: the photon and the electron are
        DISTINGUISHABLE, so the sharing integral counts each physical final state once, where the two electrons of
        `DoubleAutoIonization` make it count each twice. `Basics.determineEnergySharings` supplies no statistics factor of its
        own -- the 1/2 in its weights is the Jacobian of [-1,1] -> [0, energy] -- so nothing is to be compensated here.
"""
function  computeAmplitudesProperties(line::RadiativeAuger.Line, nm::Nuclear.Model, grid::Radial.Grid, 
                                      settings::RadiativeAuger.Settings)
    newSharings  = RadiativeAuger.Sharing[]
    contSettings = Continuum.Settings(false, grid.NoPoints-50)
    # The nuclear potential and the B-spline primitives depend only on (nm, grid); building them once keeps that work out of
    # the loop below, which generates one continuum orbital per channel and per sharing.
    nucPot       = Nuclear.nuclearPotential(nm, grid)
    primitives   = Bsplines.generatePrimitives(grid)
    trateC       = 0.;    trateB = 0.

    for sharing in line.sharings
        newChannels = RadiativeAuger.ReducedChannel[];    drateC = 0.;    drateB = 0.
        for ch in sharing.channels
            newiLevel = Basics.generateLevelWithSymmetryReducedBasis(line.initialLevel, line.initialLevel.basis.subshells)
            newfLevel = Basics.generateLevelWithSymmetryReducedBasis(line.finalLevel, newiLevel.basis.subshells)
            # The outgoing electron moves in the potential of the final, doubly-ionized level
            cOrbital, phase = Continuum.generateOrbitalForLevel(ch.epsilon, Subshell(101, ch.kappa), newfLevel, nm, grid, 
                                                                contSettings; nuclearPot=nucPot, primitives=primitives)
            cLevel    = Basics.generateLevelWithExtraElectron(cOrbital, ch.tSymmetry, newfLevel)
            amplitude = RadiativeAuger.amplitude(RadiativeAuger.ReducedChannel(ch.multipole, ch.gauge, ch.omega, ch.epsilon, 
                                                                              ch.kappa, phase, ch.tSymmetry, ComplexF64(0.)), 
                                                 cLevel, settings.green, newiLevel, settings.operator, grid)
            push!( newChannels, ReducedChannel(ch.multipole, ch.gauge, ch.omega, ch.epsilon, ch.kappa, phase, ch.tSymmetry, 
                                               amplitude) )
            # A magnetic multipole has no gauge freedom and contributes to both columns, as everywhere else in JAC
            if       ch.gauge == Basics.Coulomb     drateC = drateC + 2pi * abs(amplitude)^2
            elseif   ch.gauge == Basics.Babushkin   drateB = drateB + 2pi * abs(amplitude)^2
            elseif   ch.gauge == Basics.Magnetic    drateC = drateC + 2pi * abs(amplitude)^2
                                                    drateB = drateB + 2pi * abs(amplitude)^2
            end
        end
        push!( newSharings, RadiativeAuger.Sharing( sharing.omega, sharing.epsilon, sharing.weight, 
                                                    EmProperty(drateC, drateB), newChannels) )
        trateC = trateC + sharing.weight * drateC
        trateB = trateB + sharing.weight * drateB
    end

    newLine = RadiativeAuger.Line( line.initialLevel, line.finalLevel, EmProperty(trateC, trateB), newSharings)
    return( newLine )
end


"""
`RadiativeAuger.computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, 
                                grid::Radial.Grid, settings::RadiativeAuger.Settings; output=true)`  
    ... to compute the radiative Auger transition amplitudes and all properties as requested by the given settings. A list of 
        lines::Array{RadiativeAuger.Lines} is returned.
"""
function  computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid, 
                        settings::RadiativeAuger.Settings; output=true)
    println("")
    printstyled("RadiativeAuger.computeLines(): The computation of radiative Auger rates starts now ... \n", color=:light_green)
    printstyled("-------------------------------------------------------------------------------------- \n", color=:light_green)
    println("")

    lines = RadiativeAuger.determineLines(finalMultiplet, initialMultiplet, settings)
    # Display all selected lines before the computations start
    if  settings.printBefore    RadiativeAuger.displayLines(lines)    end
    # Calculate all amplitudes and requested properties
    newLines = RadiativeAuger.Line[]
    for  line in lines
        newLine = RadiativeAuger.computeAmplitudesProperties(line, nm, grid, settings) 
        push!( newLines, newLine)
    end
    # Print all results to screen
    # THE EVALUATED LIST, not `lines`:  until 15-Dec-2026 all four calls below were given the list as it came from
    # determineLines, whose rates are the EmProperty(0., 0.) placed there at initialization, so every rate this module
    # printed was a zero regardless of what had been computed.
    RadiativeAuger.displayTotalRates(stdout, newLines, settings)
    RadiativeAuger.displayDifferentialRates(stdout, newLines, settings)
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary   RadiativeAuger.displayTotalRates(iostream, newLines, settings)
                        RadiativeAuger.displayDifferentialRates(iostream, newLines, settings)     end

    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`RadiativeAuger.determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::RadiativeAuger.Settings)` 
    ... to determine a list of RadiativeAuger.Line's for transitions between levels from the initial- and final-state multiplets, 
        and  by taking into account the particular selections and settings for this computation; an Array{RadiativeAuger.Line,1} is 
        returned. Apart from the level specification, all physical properties are set to zero during the initialization process.
"""
function  determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::RadiativeAuger.Settings)
    lines = RadiativeAuger.Line[]
    for  iLevel  in  initialMultiplet.levels
        for  fLevel  in  finalMultiplet.levels
            if  Basics.selectLevelPair(iLevel, fLevel, settings.lineSelection)
                energy   = iLevel.energy - fLevel.energy
                channels = RadiativeAuger.determineSharingsAndChannels(fLevel, iLevel, energy, settings) 
                push!( lines, RadiativeAuger.Line(iLevel, fLevel, EmProperty(0., 0.,), channels) )
            end
        end
    end
    return( lines )
end


"""
`RadiativeAuger.determineSharingsAndChannels(finalLevel::Level, initialLevel::Level, energy::Float64, settings::RadiativeAuger.Settings)`  
    ... to determine a list of RadiativeAuger Sharing's and Channel's for a transitions from the initial to final level and by taking into 
        account the particular settings of for this computation; an Array{RadiativeAuger.Sharing,1} is returned.
"""
function determineSharingsAndChannels(finalLevel::Level, initialLevel::Level, energy::Float64, settings::RadiativeAuger.Settings)
    sharings = RadiativeAuger.Sharing[];    eSharings = Basics.determineEnergySharings(energy, settings.NoEnergySharings) 
    for  es in eSharings
        omega     = es[1];    epsilon = es[2];    weight = es[3] 
        channels  = RadiativeAuger.ReducedChannel[];   
        symi      = LevelSymmetry(initialLevel.J, initialLevel.parity);    symf = LevelSymmetry(finalLevel.J, finalLevel.parity) 
        for  mp in settings.multipoles
            for  gauge in Basics.channelGauges(mp, settings.gauges)
                symList = AngularMomentum.allowedMultipoleSymmetries(symi, mp)
                for  symt in symList
                    kappaList = AngularMomentum.allowedKappaSymmetries(symt, symf)
                    for  kappa in kappaList
                        push!(channels, ReducedChannel(mp, gauge, omega, epsilon, kappa, 0., symt, Complex(0.)) )
                    end
                end
            end
        end
        push!(sharings, RadiativeAuger.Sharing(omega, epsilon, weight, EmProperty(0., 0.), channels) )
    end
    return( sharings )  
end


"""
`RadiativeAuger.displayDifferentialRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)`  
    ... to display all differential rates, etc. of the selected lines. A neat table is printed but nothing is returned otherwise.
"""
function  displayDifferentialRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)

    # First, print lines and sharings
    nx = 130
    println(stream, " ")
    println(stream, "  Energy-differential rates of selected radiative-Auger lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.flushleft(38, "Energies (all in " * TableStrings.inUnits("energy") * ")"; na=4);              
    sb = sb * TableStrings.flushleft(38, "  i -- f          omega        epsilon"; na=4)
    sa = sa * TableStrings.center(14, "Weight"; na=0);                            sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(34, "Cou -- diff. rate -- Bab"; na=3)      
    sb = sb * TableStrings.center(34, TableStrings.inUnits("rate") * "        " * 
                                        TableStrings.inUnits("rate"); na=3)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        # THE SIGN WAS REVERSED HERE and nowhere else:  displayTotalRates and displayLines both form the transition
        # energy as initial minus final, so the differential table printed -810.695 eV beside the total table's
        # +810.695 eV for one and the same line.  Corrected 15-Dec-2026.
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", energy)) * "    "

        for  (is, sharing)  in  enumerate(line.sharings)
            if  is == 1     sb = sa     else    sb = TableStrings.hBlank( length(sa) )    end
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.omega))                    * "    "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon))                  * "    "
            sb = sb * @sprintf("%.4e",                                              sharing.weight)                    * "       "
            sb = sb * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", sharing.differentialRate.Coulomb))   * "   "
            sb = sb * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", sharing.differentialRate.Babushkin)) * "   "
            println(stream,  sb )
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`RadiativeAuger.displayLines(lines::Array{RadiativeAuger.Line,1})`  
    ... to display a list of lines, sharings and channels that have been selected due to the prior settings. A neat table 
        of all selected transitions and energies is printed but nothing is returned otherwise.
"""
function  displayLines(lines::Array{RadiativeAuger.Line,1})
    nx = 170
    println(" ")
    println("  Selected radiative-Auger lines:")
    println(" ")
    println("  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=2);                         sb = sb * TableStrings.hBlank(20)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.center(34, "Energy  " * TableStrings.inUnits("energy"); na=5);              
    sb = sb * TableStrings.center(34, "i -- f        omega      e_Auger "; na=5)
    sa = sa * TableStrings.flushleft(57, "List of multipoles, gauges, kappas and total symmetries"; na=4)  
    sb = sb * TableStrings.flushleft(57, "partial (multipole, gauge, total J^P)                  "; na=4)
    println(sa);    println(sb);    println("  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "  ";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", energy)) * "  "

        for  sharing  in  line.sharings
            sb =      @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.omega))   * "  "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon)) * "    "
            kappaMultipoleSymmetryList = Tuple{Int64,EmMultipole,EmGauge,LevelSymmetry}[]
            for  i in 1:length(sharing.channels)
                push!( kappaMultipoleSymmetryList, (sharing.channels[i].kappa, sharing.channels[i].multipole, sharing.channels[i].gauge, 
                                                    sharing.channels[i].tSymmetry) )
            end
            wa = TableStrings.kappaMultipoleSymmetryTupels(85, kappaMultipoleSymmetryList)
            sc = sa * sb * wa[1];    println( sc )  
            for  i = 2:length(wa)
                sc = TableStrings.hBlank( length(sa*sb) ) * wa[i];    println( sc )
            end
        end
    end
    println("  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`RadiativeAuger.displayTotalRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)`  
    ... to display all total rates, etc. of the selected lines. A neat table is printed but nothing is returned otherwise.
"""
function  displayTotalRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)

    # First, print lines and sharings
    nx = 88
    println(stream, " ")
    println(stream, "  Total rates of selected radiative-Auger lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=2);                         sb = sb * TableStrings.hBlank(21)
    sa = sa * TableStrings.center(12, "i--Energy--f"; na=3)               
    sb = sb * TableStrings.center(12,TableStrings.inUnits("energy"); na=3)
    sa = sa * TableStrings.center(30, "Cou --   total rate   -- Bab"; na=4)      
    sb = sb * TableStrings.center(30, TableStrings.inUnits("rate") * "          " * 
                                        TableStrings.inUnits("rate"); na=3)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", energy))                 * "      "

        sb = sa * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", line.totalRate.Coulomb))   * "     "
        sb = sb * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", line.totalRate.Babushkin)) * "   "
        println(stream,  sb )
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end

end # module
