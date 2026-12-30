
"""
`module  JAC.DoubleAutoIonization`  
... a submodel of JAC that contains all methods for computing double Auger and autoionization amplitudes and rates.

    An atom or ion with an inner-shell vacancy decays by the simultaneous emission of two electrons, i --> f + e_1 + e_2. Three electrons
    change their orbital, and the amplitude is therefore of second order in the interaction between the electrons,

        A  =  Sum_n  <f, e_1 e_2 | H | n> <n | H | i> / (E_i - E_n),        dGamma/d epsilon_1  =  2 pi Sum |A|^2 .

    THE MODEL. All electrons move in ONE local potential, settings.potential, i.e. that of the nucleus and of the other electrons, and all
    orbitals, also those of the free electrons, are its exact solutions. H is the many-electron Dirac-Coulomb Hamiltonian; it contains also
    the difference between this potential and the true interaction. The bound electrons are described by Slater determinants, and the levels
    of the intermediate ion are obtained by a diagonalization for given numbers of electrons in the shells n. The orbitals outside of the
    active shells are included by a sum over their complete spectrum in the box. If the electron in this spectrum can itself be free, as in
    the ejection of the second electron by the Auger electron (knock-out), the sum is continued from complex energies to the real axis.

        ACTIVE SUBSHELLS are those of the initial and final configurations. The initial and final levels are mixed only with the given
        configurations, so that for 1s 2s^2 2p^2 also 1s 2p^4 should be given. The energies of all levels are those in the common potential;
        they differ somewhat from those of the self-consistent calculation, and both are printed.

    WHAT IS NOT INCLUDED. A decay in two steps via a real level of the intermediate ion; it is refused, and Cascade.Computation should be
    used for it. The Breit interaction. The interaction of the two free electrons with each other beyond the second order, which is
    important if both of them are slow.

    VERIFICATION STATUS, 30-Dec-2026:
        + Rates for a single electron agree within 0.04 % with module AutoIonization for the same orbitals (C^+ and Ne^+).
        + Rates do not depend on the substate M and the sequence of the two electrons. For neon, a larger box and a finer mesh change the
          rate by 0.02 %, |kappa| = 5 contributes 1.6 %, and 8 instead of 4 energy sharings add 1.4 %.
        + C^+ 1s 2s^2 2p^2, potential of 1s^2 2s:  4.73e12 and 2.78e12 1/s for ^2D and ^2P, compared to the measured 3.85(40)e12 and
          2.44(26)e12 1/s (arXiv:1809.08452). Other potentials give up to 50 % (^2D) and 70 % (^2P) larger rates.
        + Neon 1s^-1:  5.4 % and 4.9 % of all decays with the potentials of 1s^2 2s^2 2p^5 and 2p^4. The measured fraction of 5.7(5) %, as
          cited in arXiv:2407.07426, contains also the decay in two steps, which is not computed here.
        The choice of the potential is thus the largest uncertainty. Energy and angular distributions were not compared with experiment.

"""
module DoubleAutoIonization


using LinearAlgebra, Printf,
      ..AngularMomentum, ..Basics, ..Bsplines, ..Defaults, ..KramersHeisenberg, ..ManyElectron, ..Nuclear, ..Radial, ..TableStrings


include("module-DoubleAutoIonization-inc-determinants.jl")


"""
`struct  DoubleAutoIonization.Settings  <:  AbstractProcessSettings`
    ... defines a type for the settings in computing double-Auger rates.

    + potential               ::Radial.Potential        ... Local potential of the nucleus and the electrons together, in which all
                                                            electrons move, for instance

            Basics.add( Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, level) )

                                                            with a level of the final ion. It is required, and the rates depend on it.
    + NoEnergySharings        ::Int64                   ... Number of energy sharings that are used in the computations for each line.
    + printBefore             ::Bool                    ... True, if all energies and lines are printed before their evaluation.
    + minAugerEnergy          ::Float64                 ... Minimum energy that is shared by the two electrons [a.u.].
    + maxAugerEnergy          ::Float64                 ... Maximum energy that is shared by the two electrons [a.u.].
    + maxKappa                ::Int64                   ... Maximum |kappa| of the partial waves of the free electrons.
    + operator                ::AbstractEeInteraction   ... Interaction between the electrons; only CoulombInteraction() is supported.
    + lineSelection           ::LineSelection           ... Specifies the selected levels, if any.
"""
struct Settings  <:  AbstractProcessSettings
    potential                 ::Radial.Potential
    NoEnergySharings          ::Int64
    printBefore               ::Bool
    minAugerEnergy            ::Float64
    maxAugerEnergy            ::Float64
    maxKappa                  ::Int64
    operator                  ::AbstractEeInteraction
    lineSelection             ::LineSelection
end


"""
`DoubleAutoIonization.Settings()`  ... constructor for the default values of double-Auger computations; the potential is empty and has to be
        given. A settings::DoubleAutoIonization.Settings is returned.
"""
function Settings()
    Settings(Radial.Potential(), 4, false, 0., 10e5, 4, CoulombInteraction(), LineSelection())
end


"""
`DoubleAutoIonization.Settings(set::DoubleAutoIonization.Settings;
                        potential::Union{Nothing,Radial.Potential} = nothing,
                        NoEnergySharings::Union{Nothing,Int64} = nothing,
                        printBefore::Union{Nothing,Bool} = nothing,
                        minAugerEnergy::Union{Nothing,Float64} = nothing,
                        maxAugerEnergy::Union{Nothing,Float64} = nothing,
                        maxKappa::Union{Nothing,Int64} = nothing,
                        operator::Union{Nothing,AbstractEeInteraction} = nothing,
                        lineSelection::Union{Nothing,LineSelection} = nothing )`

    ... constructor for modifying the given DoubleAutoIonization.Settings by 'overwriting' the previously selected parameters. The former
        keywords green and continuumExchange raise an error. A settings::DoubleAutoIonization.Settings is returned.
"""
function Settings(set::DoubleAutoIonization.Settings;
                        potential::Union{Nothing,Radial.Potential} = nothing,
                        NoEnergySharings::Union{Nothing,Int64} = nothing,
                        printBefore::Union{Nothing,Bool} = nothing,
                        minAugerEnergy::Union{Nothing,Float64} = nothing,
                        maxAugerEnergy::Union{Nothing,Float64} = nothing,
                        maxKappa::Union{Nothing,Int64} = nothing,
                        operator::Union{Nothing,AbstractEeInteraction} = nothing,
                        lineSelection::Union{Nothing,LineSelection} = nothing,
                        green = nothing,  continuumExchange = nothing )

    if  !isnothing(green)
        error("DoubleAutoIonization: the setting green was removed, since the orbitals of a Green function do not represent the free " *
              "electrons and gave no reliable rates. Use potential = ..., the local potential of the nucleus and the electrons.")
    end
    if  !isnothing(continuumExchange)
        error("DoubleAutoIonization: the setting continuumExchange was removed; the free electrons move in the local settings.potential.")
    end
    if  isnothing(potential)          potentialx        = set.potential          else   potentialx        = potential          end
    if  isnothing(NoEnergySharings)   NoEnergySharingsx = set.NoEnergySharings   else   NoEnergySharingsx = NoEnergySharings   end
    if  isnothing(printBefore)        printBeforex      = set.printBefore        else   printBeforex      = printBefore        end
    if  isnothing(minAugerEnergy)     minAugerEnergyx   = set.minAugerEnergy     else   minAugerEnergyx   = minAugerEnergy     end
    if  isnothing(maxAugerEnergy)     maxAugerEnergyx   = set.maxAugerEnergy     else   maxAugerEnergyx   = maxAugerEnergy     end
    if  isnothing(maxKappa)           maxKappax         = set.maxKappa           else   maxKappax         = maxKappa           end
    if  isnothing(operator)           operatorx         = set.operator           else   operatorx         = operator           end
    if  isnothing(lineSelection)      lineSelectionx    = set.lineSelection      else   lineSelectionx    = lineSelection      end

    Settings( potentialx, NoEnergySharingsx, printBeforex, minAugerEnergyx, maxAugerEnergyx, maxKappax, operatorx, lineSelectionx )
end


# `Base.show(io::IO, settings::DoubleAutoIonization.Settings)`  ... prepares a proper printout of the settings.
function Base.show(io::IO, settings::DoubleAutoIonization.Settings)
    println(io, "potential:                    $(settings.potential.name) with $(length(settings.potential.Zr)) points  ")
    println(io, "NoEnergySharings:             $(settings.NoEnergySharings)  ")
    println(io, "printBefore:                  $(settings.printBefore)  ")
    println(io, "minAugerEnergy:               $(settings.minAugerEnergy)  ")
    println(io, "maxAugerEnergy:               $(settings.maxAugerEnergy)  ")
    println(io, "maxKappa:                     $(settings.maxKappa)  ")
    println(io, "operator:                     $(settings.operator)  ")
    println(io, "lineSelection:                $(settings.lineSelection)  ")
end


"""
`struct  DoubleAutoIonization.Channel`
    ... defines a type for the contribution of two partial waves to the double-Auger rate. Different partial waves do not interfere if only
        the energies of the electrons are observed.

    + kappa1         ::Int64                ... partial wave of the free electron 1.
    + kappa2         ::Int64                ... partial wave of the free electron 2.
    + rate           ::Float64              ... contribution to the differential rate [a.u.].
"""
struct  Channel
    kappa1           ::Int64
    kappa2           ::Int64
    rate             ::Float64
end


"""
`struct  DoubleAutoIonization.Sharing`
    ... defines a type for one sharing of the energy between the two emitted electrons.

    + epsilon1         ::Float64         ... Energy of (free) electron 1.
    + epsilon2         ::Float64         ... Energy of (free) electron 2.
    + weight           ::Float64         ... Gauss-Legendre weight of this sharing for energy-integrated quantities.
    + differentialRate ::Float64         ... energy-differential rate of this sharing.
    + channels         ::Array{DoubleAutoIonization.Channel,1}  ... contributions of all pairs of partial waves.
"""
struct  Sharing
    epsilon1           ::Float64
    epsilon2           ::Float64
    weight             ::Float64
    differentialRate   ::Float64
    channels           ::Array{DoubleAutoIonization.Channel,1}
end


# `Base.show(io::IO, sharing::DoubleAutoIonization.Sharing)`  ... prepares a proper printout of the variable sharing.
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
    + energy         ::Float64          ... Energy in the common potential that is shared by the two electrons [a.u.].
    + totalRate      ::Float64          ... Total rate of this line.
    + singleRate     ::Float64          ... Rate of the initial level for the emission of a single electron in the same model, summed over
                                            all levels of the active subshells; it gives the ratio of double to single Auger decay.
    + sharings       ::Array{DoubleAutoIonization.Sharing,1}  ... List of DoubleAutoIonization sharings of this line.
"""
struct  Line
    initialLevel     ::Level
    finalLevel       ::Level
    energy           ::Float64
    totalRate        ::Float64
    singleRate       ::Float64
    sharings         ::Array{DoubleAutoIonization.Sharing,1}
end 


function Base.show(io::IO, line::DoubleAutoIonization.Line) 
    println(io, "initialLevel:           $(line.initialLevel)  ")
    println(io, "finalLevel:             $(line.finalLevel)  ")
    println(io, "energy:                 $(line.energy)  ")
    println(io, "totalRate:              $(line.totalRate)  ")
    println(io, "singleRate:             $(line.singleRate)  ")
    println(io, "sharings:               $(line.sharings)  ")
end


"""
`DoubleAutoIonization.checkSettings(settings::DoubleAutoIonization.Settings, grid::Radial.Grid)`
    ... to check that the settings can be used; an error is raised otherwise. Nothing is returned.
"""
function checkSettings(settings::DoubleAutoIonization.Settings, grid::Radial.Grid)
    if  length(settings.potential.Zr) != grid.NoPoints
        error("DoubleAutoIonization: settings.potential is required on all points of the grid, i.e. the local potential of the " *
              "nucleus and the electrons in which all electrons move.")
    end
    if  !(settings.operator isa CoulombInteraction)
        error("DoubleAutoIonization: only the CoulombInteraction() is supported but not $(settings.operator).")
    end
    if  settings.NoEnergySharings < 1  ||  settings.maxKappa < 1
        error("DoubleAutoIonization: NoEnergySharings and maxKappa must be positive.")
    end

    return( nothing )
end


"""
`DoubleAutoIonization.checkIntermediateLevels(ws::Workspace, occupations::Dict{Symbol,Array{Dict{Int64,Int64},1}}, initial::ModelLevel,
                                              final::ModelLevel)`
    ... to check that the ion with one emitted electron has no level between the initial and final level. Such a level would decay by the
        emission of the second electron, and the amplitude has a pole if one electron takes the energy of the first step. An error is also
        raised if the mesh of the grid is too wide for the electrons. Nothing is returned.
"""
function checkIntermediateLevels(ws::Workspace, occupations::Dict{Symbol,Array{Dict{Int64,Int64},1}}, initial::ModelLevel,
                                 final::ModelLevel)
    for  (type, lowest) in ((:S, final.energy), (:D, -Inf)),  occ in occupations[type],  parity in (1, -1)
        twoM   = isodd( sum(values(occ)) )  ?  1  :  0
        states = DoubleAutoIonization.ionStates(ws, occ, twoM, parity)
        for  energy in states.energies
            if  lowest + 1.0e-6 < energy < initial.energy
                error("DoubleAutoIonization: the ion has a level at $(round(energy, digits=4)) a.u. below the initial level " *
                      "($(round(initial.energy, digits=4)) a.u.) with the electrons $occ in the shells n, via which it can decay in two " *
                      "steps. Such a decay is not described by this module; use a Cascade.Computation.")
            end
        end
    end
    phase = KramersHeisenberg.continuumResolution(initial.energy - final.energy, ws.grid)[2]
    if  phase > 2.6
        error("DoubleAutoIonization: the mesh is too wide for the energy of the electrons (phase per knot interval = " *
              "$(round(phase, digits=2)) > 2.6). Reduce hp of the grid.")
    end

    return( nothing )
end


"""
`DoubleAutoIonization.computeSharing(ws::Workspace, occupations::Dict{Symbol,Array{Dict{Int64,Int64},1}}, initial::ModelLevel,
                                     final::ModelLevel, epsilon1::Float64, epsilon2::Float64, maxKappa::Int64; twoM::Int64=initial.twoJ,
                                     types=[:B, :K, :S, :D, :Q])`
    ... to compute the energy-differential rate for two electrons with the energies epsilon1 and epsilon2, summed over all magnetic quantum
        numbers of the final ion and the free electrons and for the substate twoM/2 of the initial level; the rate is the same for all these
        substates. A channels::Array{DoubleAutoIonization.Channel,1} is returned.
"""
function computeSharing(ws::Workspace, occupations::Dict{Symbol,Array{Dict{Int64,Int64},1}}, initial::ModelLevel, final::ModelLevel,
                        epsilon1::Float64, epsilon2::Float64, maxKappa::Int64; twoM::Int64=initial.twoJ, types=[:B, :K, :S, :D, :Q])
    channels = DoubleAutoIonization.Channel[];    kappas = vcat(-maxKappa:-1, 1:maxKappa)
    free(energy, kappa) = DoubleAutoIonization.radialOrbital(
                              KramersHeisenberg.continuumLevel(energy, kappa, ws.potential, ws.grid; primitives=ws.primitives,
                                                               storage=ws.storage), ws.grid)
    wave1, wave2 = redirect_stdout(devnull) do
        Dict(kappa => free(epsilon1, kappa)  for kappa in kappas), Dict(kappa => free(epsilon2, kappa)  for kappa in kappas)
    end
    for  kappa1 in kappas,  kappa2 in kappas
        if  paritySign(kappa1) * paritySign(kappa2) * final.parity != initial.parity              continue    end
        if  initial.twoJ > final.twoJ + twoj(kappa1) + twoj(kappa2)                               continue    end
        DoubleAutoIonization.setFreeElectrons!(ws, wave1[kappa1], wave2[kappa2]);    rate = 0.
        for  twoMf = -final.twoJ:2:final.twoJ,  m1 = -twoj(kappa1):2:twoj(kappa1)
            m2 = twoM - twoMf - m1
            if  abs(m2) > twoj(kappa2)    continue    end
            rate += 2pi * abs2( DoubleAutoIonization.amplitude(ws, occupations, initial.energy, initial.states[twoM], initial.parity,
                                                               final.states[twoMf], m1, m2; types=types) )
        end
        push!( channels, DoubleAutoIonization.Channel(kappa1, kappa2, rate) )
    end

    return( channels )
end


"""
`DoubleAutoIonization.computeAmplitudesProperties(line::DoubleAutoIonization.Line, ws::Workspace,
                                                  occupations::Dict{Symbol,Array{Dict{Int64,Int64},1}}, initial::ModelLevel,
                                                  final::ModelLevel, settings::DoubleAutoIonization.Settings)`
    ... to compute the rates of the given line for all its energy sharings. Since the electrons are identical, the sharings
        (epsilon1, epsilon2) and (epsilon2, epsilon1) have the same rate, and only one of them is computed. A
        line::DoubleAutoIonization.Line is returned.
"""
function computeAmplitudesProperties(line::DoubleAutoIonization.Line, ws::Workspace, occupations::Dict{Symbol,Array{Dict{Int64,Int64},1}},
                                     initial::ModelLevel, final::ModelLevel, settings::DoubleAutoIonization.Settings)
    newSharings = DoubleAutoIonization.Sharing[]
    for  sharing in line.sharings
        position = findfirst(sh -> abs(sh.epsilon1 - sharing.epsilon2) < 1.0e-10 * line.energy, newSharings)
        if  isnothing(position)
            channels = DoubleAutoIonization.computeSharing(ws, occupations, initial, final, sharing.epsilon1, sharing.epsilon2,
                                                           settings.maxKappa)
        else
            channels = [Channel(ch.kappa2, ch.kappa1, ch.rate)  for ch in newSharings[position].channels]
        end
        rate = sum((ch.rate  for ch in channels); init=0.)
        push!( newSharings, DoubleAutoIonization.Sharing(sharing.epsilon1, sharing.epsilon2, sharing.weight, rate, channels) )
    end
    # The two emitted electrons are identical and the energy sharings run over the whole interval [0, energy]. Therefore, every final
    # state is counted twice, as (epsilon1, epsilon2) and as (epsilon2, epsilon1), and the total rate carries a factor 1/2. This factor
    # is not part of the weights from Basics.determineEnergySharings(). The differential rates are not affected.
    totalRate = 0.5 * sum(sharing.weight * sharing.differentialRate  for sharing in newSharings)

    return( DoubleAutoIonization.Line(line.initialLevel, line.finalLevel, line.energy, totalRate, line.singleRate, newSharings) )
end


"""
`DoubleAutoIonization.computeSingleRate(ws::Workspace, initial::ModelLevel)`
    ... to compute the total rate for the emission of a single electron by the given level, in first order of the interaction and with the
        same potential and the same bound electrons as for the double-Auger decay. A rate::Float64 [a.u.] is returned.
"""
function computeSingleRate(ws::Workspace, initial::ModelLevel)
    state   = initial.states[initial.twoJ];    na = length(ws.subshells);    rate = 0.
    waves   = Dict{Tuple{Float64,Int64},RadialOrbital}()
    numbers = unique( [DoubleAutoIonization.shellNumbers(ws, det)  for det in state.determinants] )
    # The emitted electron couples to three bound electrons.
    largest = 3 * maximum( orbitalL(subshell.kappa)  for subshell in ws.subshells ) + 1
    for  occ in DoubleAutoIonization.shellDistributions(ws, sum(values(numbers[1])) - 1),  kappa in vcat(-largest:-1, 1:largest)
        if  !any(sum(max(0, get(a, n, 0) - occ[n])  for n in keys(occ)) <= 2  for a in numbers)    continue    end
        for  m = -twoj(kappa):2:twoj(kappa)
            states = DoubleAutoIonization.ionStates(ws, occ, initial.twoJ - m, initial.parity * paritySign(kappa))
            for  energy in filter(<(initial.energy), unique(states.energies))
                wave = get!(waves, (energy, kappa)) do
                    redirect_stdout(devnull) do
                        level = KramersHeisenberg.continuumLevel(initial.energy - energy, kappa, ws.potential, ws.grid;
                                                                 primitives=ws.primitives, storage=ws.storage)
                        DoubleAutoIonization.radialOrbital(level, ws.grid)
                    end
                end
                DoubleAutoIonization.setFreeElectrons!(ws, wave, wave)
                first = [DoubleAutoIonization.firstStep(ws, vcat(det, [(na+1, m)]), state)  for det in states.determinants]
                rate += sum( 2pi * sum(states.vectors[:,s] .* first)^2  for s in findall(==(energy), states.energies) )
            end
        end
    end

    return( rate )
end


"""
`DoubleAutoIonization.computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid,
                                    settings::DoubleAutoIonization.Settings; output=true)`
    ... to compute the double-Auger rates as requested by the given settings. A list of lines::Array{DoubleAutoIonization.Lines} is
        returned.
"""
function  computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid,
                        settings::DoubleAutoIonization.Settings; output=true)
    println("")
    printstyled("DoubleAutoIonization.computeLines(): The computation of double-Auger rates starts now ... \n", color=:light_green)
    printstyled("----------------------------------------------------------------------------------------- \n", color=:light_green)
    println("")
    DoubleAutoIonization.checkSettings(settings, grid)
    subshells     = DoubleAutoIonization.activeSubshells(finalMultiplet, initialMultiplet)
    largestL      = maximum( orbitalL(subshell.kappa)  for subshell in subshells )
    # An electron of the spectrum couples to a free and to two bound electrons.
    ws            = Workspace(subshells, settings.potential, nm, grid, settings.maxKappa + 2*largestL + 1)
    initialLevels = DoubleAutoIonization.modelLevels(ws, initialMultiplet)
    finalLevels   = DoubleAutoIonization.modelLevels(ws, finalMultiplet)
    occupations   = DoubleAutoIonization.intermediateOccupations(ws, DoubleAutoIonization.shellNumbers(initialMultiplet),
                                                                 DoubleAutoIonization.shellNumbers(finalMultiplet))
    lines = DoubleAutoIonization.determineLines(finalMultiplet, finalLevels, initialMultiplet, initialLevels, settings)
    # Display all selected lines before the computations start
    if  settings.printBefore    DoubleAutoIonization.displayLines(stdout, lines)    end
    modelLevel(level, multiplet, levels) = levels[findfirst(lev -> lev === level, multiplet.levels)]
    pairs = [(modelLevel(line.initialLevel, initialMultiplet, initialLevels), modelLevel(line.finalLevel, finalMultiplet, finalLevels))
             for line in lines]
    for  (initial, final) in pairs    DoubleAutoIonization.checkIntermediateLevels(ws, occupations, initial, final)    end
    # Calculate all amplitudes and requested properties; the rate for a single electron is the same for all lines of an initial level
    singleRates = Dict{Int64,Float64}();    newLines = DoubleAutoIonization.Line[]
    for  (line, (initial, final)) in zip(lines, pairs)
        singleRate = get!(() -> DoubleAutoIonization.computeSingleRate(ws, initial), singleRates, line.initialLevel.index)
        newLine    = DoubleAutoIonization.Line(line.initialLevel, line.finalLevel, line.energy, 0., singleRate, line.sharings)
        push!( newLines, DoubleAutoIonization.computeAmplitudesProperties(newLine, ws, occupations, initial, final, settings) )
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
`DoubleAutoIonization.activeSubshells(finalMultiplet::Multiplet, initialMultiplet::Multiplet)`
    ... to determine all subshells that are occupied in any CSF of the two multiplets. An Array{Subshell,1} is returned.
"""
function activeSubshells(finalMultiplet::Multiplet, initialMultiplet::Multiplet)
    subshells = Subshell[]
    for  level in vcat(initialMultiplet.levels, finalMultiplet.levels),  csf in level.basis.csfs
        append!( subshells, [subshell  for (subshell, occ) in zip(level.basis.subshells, csf.occupation)  if occ > 0] )
    end
    subshells = unique(subshells)
    # Both subshells with the same n and l are needed
    for  subshell in copy(subshells)
        l = orbitalL(subshell.kappa)
        append!( subshells, [Subshell(subshell.n, kappa)  for kappa in (l == 0 ? [-1] : [l, -l-1])] )
    end

    return( sort(unique(subshells), by = subshell -> (subshell.n, orbitalL(subshell.kappa), twoj(subshell.kappa))) )
end


"""
`DoubleAutoIonization.determineLines(finalMultiplet::Multiplet, finalLevels::Array{ModelLevel,1}, initialMultiplet::Multiplet,
                                     initialLevels::Array{ModelLevel,1}, settings::DoubleAutoIonization.Settings)`
    ... to determine a list of DoubleAutoIonization.Line's for all selected pairs of levels with their energy sharings; the energies are
        those in the common potential. An Array{DoubleAutoIonization.Line,1} is returned with all rates set to zero.
"""
function determineLines(finalMultiplet::Multiplet, finalLevels::Array{ModelLevel,1}, initialMultiplet::Multiplet,
                        initialLevels::Array{ModelLevel,1}, settings::DoubleAutoIonization.Settings)
    lines = DoubleAutoIonization.Line[]
    for  (iLevel, initial) in zip(initialMultiplet.levels, initialLevels),  (fLevel, final) in zip(finalMultiplet.levels, finalLevels)
        if  Basics.selectLevelPair(iLevel, fLevel, settings.lineSelection)
            energy = initial.energy - final.energy
            if  energy <= 0.  ||  energy < settings.minAugerEnergy  ||  energy > settings.maxAugerEnergy    continue   end
            sharings = [DoubleAutoIonization.Sharing(epsilon1, epsilon2, weight, 0., DoubleAutoIonization.Channel[])
                        for (epsilon1, epsilon2, weight) in Basics.determineEnergySharings(energy, settings.NoEnergySharings)]
            push!( lines, DoubleAutoIonization.Line(iLevel, fLevel, energy, 0., 0., sharings) )
        end
    end

    return( lines )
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
        energy = line.energy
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
    sa = sa * TableStrings.flushleft(54, "Energies (all in " * TableStrings.inUnits("energy") * ")"; na=5);              
    sb = sb * TableStrings.flushleft(54, "   i -- f       epsilon_1     epsilon_2"; na=5)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        energy = line.energy
        sa = sa * @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", energy)) * "    "

        for  (is, sharing)  in  enumerate(line.sharings)
            if  is == 1     sb = sa     else    sb = TableStrings.hBlank( length(sa) )    end
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon1)) * "    "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon2)) * "    "
            println(stream,  sb )
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))


    return( nothing )
end


"""
`DoubleAutoIonization.displayTotalRates(stream::IO, lines::Array{DoubleAutoIonization.Line,1}, settings::DoubleAutoIonization.Settings)`
    ... to display the total rates of the selected lines, and for each initial level the sum over the selected final levels as well as its
        ratio to the rate for a single electron. A neat table is printed but nothing is returned otherwise.
"""
function  displayTotalRates(stream::IO, lines::Array{DoubleAutoIonization.Line,1}, settings::DoubleAutoIonization.Settings)
    nx = 108;    energy(x) = @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", x))
    rate(x) = @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", x))
    println(stream, " \n  Total rates of selected double-Auger lines:  energies in $(TableStrings.inUnits("energy")), rates in " *
                    "$(TableStrings.inUnits("rate")) \n ")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "  ", TableStrings.center(18, "i-level-f"; na=2),         TableStrings.center(18, "i--J^P--f"; na=4),
                          TableStrings.center(20, "Energy (potential)"; na=4), TableStrings.center(16, "Energy (levels)"; na=4),
                          TableStrings.center(16, "Total rate"; na=0))
    println(stream, "  ", TableStrings.hLine(nx))
    for  line in lines
        isym = LevelSymmetry(line.initialLevel.J, line.initialLevel.parity)
        fsym = LevelSymmetry(line.finalLevel.J, line.finalLevel.parity)
        println(stream, "  ", TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2),
                              TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4),
                              TableStrings.center(20, energy(line.energy); na=4),
                              TableStrings.center(16, energy(line.initialLevel.energy - line.finalLevel.energy); na=4),
                              TableStrings.center(16, rate(line.totalRate); na=0))
    end
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "  The energies (potential) are those in the common potential and are used for the rates. \n ")
    for  index in unique([line.initialLevel.index  for line in lines])
        same  = filter(line -> line.initialLevel.index == index, lines);    total = sum(line.totalRate  for line in same)
        ratio = same[1].singleRate > 0.  ?  @sprintf("%.3e", total / same[1].singleRate)  :  "-"
        println(stream, "  Level $index:  sum over the $(length(same)) selected final levels = $(rate(total)),  single Auger rate in the " *
                        "same model = $(rate(same[1].singleRate)),  ratio = $ratio")
    end

    return( nothing )
end


end # module
