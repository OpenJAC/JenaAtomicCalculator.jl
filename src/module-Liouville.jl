
"""
`module  JAC.Liouville`  
... a submodel of JAC that contains all methods to set-up and process Liouville-evolution computations 
    and simulations. In these computations, the atomic ensemble is prepared at t0 (= 0) in some initial
    density matrix and later interacts with one or several pulses until conclusion can be drawn about 
    some intermediate of final density matrix of the ensemble. Obviously, the time t0 does not occur
    explicitly in the formalism. Instead, the interaction of the atom with the pulses is controlled by
    the delayTime of each pulse, and the time evolution need to be done long enough that all the pulses
    have interacted with the atoms.
"""
module Liouville

using  Dates, JLD2, LinearAlgebra, Printf
using  ..AtomicState, ..Basics, ..Bsplines, ..Defaults, ..ManyElectron, ..Nuclear, ..PhotoEmission, ..Pulse, ..Radial,
       ..RadialIntegrals, ..SelfConsistent, ..TableStrings


"""
`abstract type Liouville.AbstractLiouvilleScheme` 
    ... defines an abstract type to distinguish different kinds of Liouville computations; see also:
    
    + struct StimulatedEmissionScheme
        ... to drive ONE near-resonant pulse against a level space that already carries an excited
            population, and ask how much of it the pulse brings down by stimulated emission before
            autoionization and spontaneous decay take it. The soft X-ray FEL case.
    + struct StimulatedRamanScheme
        ... to drive TWO pulses of different colour against a level space holding an initial and a target
            state of the same parity, and ask how much population the pair carries from one to the other
            through a common intermediate. The first scheme whose field is resolved per coupled PAIR.
    + struct TransientAbsorptionScheme
        ... to prepare the system with a PUMP and then interrogate it with a weak PROBE scanned over photon
            energy and over its delay, so that the deliverable is a SPECTRUM as a function of delay rather
            than a yield. The first scheme whose result is a map.
"""
abstract type  AbstractLiouvilleScheme       end


"""
`struct  Liouville.StimulatedRamanScheme   <:  Liouville.AbstractLiouvilleScheme`
    ... a struct for a stimulated-Raman transfer: TWO near-resonant pulses of different colour, a level space holding an
        initial and a target state of the SAME parity, and the question of how much population the pair of pulses carries
        from one to the other through a common intermediate of opposite parity.

        WHAT MAKES IT THE SECOND SCHEME AND NOT THE FIRST. A stimulated-emission run needs one pulse, and one pulse means
        one field amplitude, so the whole system can be driven by a single number. A Raman transfer cannot: the pump and
        the Stokes pulse drive DIFFERENT pairs, and handing both pairs the sum of the two envelopes would put the pump's
        intensity on the Stokes transition. So this is the first scheme that needs a field resolved per coupled PAIR, and
        `Liouville.pairEnvelopes` is what supplies it -- one envelope per pair, taken from the one pulse the rotating frame
        assigned to drive it.

        THE TWO-PHOTON DETUNING IS NOT A PARAMETER OF THIS SCHEME, AND THAT IS THE POINT. It is not given anywhere below,
        because it is not free: `Liouville.buildRotatingFrame` propagates reference energies along the coupling graph, so
        the target state's reference becomes w_pump - w_Stokes and its diagonal becomes E_target - (w_pump - w_Stokes) --
        the two-photon detuning itself, in the place where the evolution reads it. Detuning the pulses is therefore done
        by detuning the PULSES, and the Raman resonance condition is a consequence rather than an input. A pathway whose
        two legs are driven inconsistently closes a loop in that graph and is refused by name.

        THE CONTROL RUN SILENCES NAMED PULSES RATHER THAN ALL OF THEM, which is the one place this scheme asks more of the
        caller than its sibling does. For stimulated emission the informative control is the field removed altogether; for
        a Raman transfer it is the STOKES pulse removed and the pump left at full strength, because that isolates what the
        second colour did. It also carries a decidable check that no reference value can give: with the Stokes pulse
        silenced the target population must stay at what spontaneous decay puts there, and if the envelopes were ever
        summed into one field the pump would drive the Stokes leg and the target would fill up anyway.

        WHAT IT DOES NOT DO, said plainly. The level space is J-resolved, so the Raman pathway is not resolved in M: a
        real two-colour transfer selects its path by polarization, and a scheme without magnetic sublevels cannot describe
        that selection, an alignment it creates, or an interference between pathways of different M. The yield is PER ATOM
        and the field is GIVEN, as in every scheme of this module, so a conversion efficiency of a MEDIUM -- which is what
        a Raman experiment measures -- needs the propagation this code does not do. And the two pulses are the pulses that
        are given: nothing here optimizes a delay, so a STIRAP sequence is something to supply and examine, not something
        this scheme finds.

    + levelSelection      ::LevelSelection         ... the levels to be involved, BY INDEX and in the order they are to occupy.
    + levelNotations      ::Array{String,1}        ... one notation per selected level, naming its role in the scheme.
    + initialState        ::Int64                  ... position in the level space that carries the whole population at t = 0.
    + targetState         ::Int64                  ... position of the Raman-final state, whose population is the deliverable.
    + gauge               ::EmGauge                ... gauge for the Einstein A and the couplings; Coulomb or Babushkin.
    + lossRates           ::Array{Float64,1}       ... rate [1/s] out of each selected level, for autoionization, photoionization
                                                       in the same pulses and decay to levels left unselected; one per selected level.
    + dephasingRate       ::Float64                ... extra pure dephasing [1/s] added to every coherence; model input.
    + timeWindow          ::Float64                ... total window [fs] centred on the pulses; 0. derives it from them.
    + pointsPerPeriod     ::Int64                  ... points per oscillation for the time step; 0 takes the default of 40.
    + storeEvery          ::Int64                  ... keep every n-th step of the trajectory; 1 for a photon yield.
    + controlSilences     ::Array{Int64,1}         ... pulse indices to silence in the control run; empty runs no control at all.
"""
struct   StimulatedRamanScheme   <:  Liouville.AbstractLiouvilleScheme
    levelSelection          ::LevelSelection
    levelNotations          ::Array{String,1}
    initialState            ::Int64
    targetState             ::Int64
    gauge                   ::EmGauge
    lossRates               ::Array{Float64,1}
    dephasingRate           ::Float64
    timeWindow              ::Float64
    pointsPerPeriod         ::Int64
    storeEvery              ::Int64
    controlSilences         ::Array{Int64,1}
end


"""
`Liouville.StimulatedRamanScheme()`  ... constructor for an 'empty' instance of a Liouville.StimulatedRamanScheme.
        A `scheme::Liouville.StimulatedRamanScheme` is returned.
"""
function StimulatedRamanScheme()
    StimulatedRamanScheme( LevelSelection(false), String[], 1, 3, Basics.Babushkin, Float64[], 0., 0., 0, 1, Int64[] )
end


"""
`Liouville.StimulatedRamanScheme(sch::Liouville.StimulatedRamanScheme;`
                `levelSelection::Union{Nothing,LevelSelection}=nothing, levelNotations::Union{Nothing,Array{String,1}}=nothing,`
                `initialState::Union{Nothing,Int64}=nothing, targetState::Union{Nothing,Int64}=nothing,`
                `gauge::Union{Nothing,EmGauge}=nothing, lossRates::Union{Nothing,Array{Float64,1}}=nothing,`
                `dephasingRate::Union{Nothing,Float64}=nothing, timeWindow::Union{Nothing,Float64}=nothing,`
                `pointsPerPeriod::Union{Nothing,Int64}=nothing, storeEvery::Union{Nothing,Int64}=nothing,`
                `controlSilences::Union{Nothing,Array{Int64,1}}=nothing)`
    ... keyword copy-constructor: every field not named keeps the value it has in `sch`. A
        `scheme::Liouville.StimulatedRamanScheme` is returned.
"""
function StimulatedRamanScheme(sch::Liouville.StimulatedRamanScheme;
    levelSelection::Union{Nothing,LevelSelection}=nothing,          levelNotations::Union{Nothing,Array{String,1}}=nothing,
    initialState::Union{Nothing,Int64}=nothing,                     targetState::Union{Nothing,Int64}=nothing,
    gauge::Union{Nothing,EmGauge}=nothing,                          lossRates::Union{Nothing,Array{Float64,1}}=nothing,
    dephasingRate::Union{Nothing,Float64}=nothing,                  timeWindow::Union{Nothing,Float64}=nothing,
    pointsPerPeriod::Union{Nothing,Int64}=nothing,                  storeEvery::Union{Nothing,Int64}=nothing,
    controlSilences::Union{Nothing,Array{Int64,1}}=nothing)

    if  isnothing(levelSelection)   levelSelectionx  = sch.levelSelection   else   levelSelectionx  = levelSelection   end
    if  isnothing(levelNotations)   levelNotationsx  = sch.levelNotations   else   levelNotationsx  = levelNotations   end
    if  isnothing(initialState)     initialStatex    = sch.initialState     else   initialStatex    = initialState     end
    if  isnothing(targetState)      targetStatex     = sch.targetState      else   targetStatex     = targetState      end
    if  isnothing(gauge)            gaugex           = sch.gauge            else   gaugex           = gauge            end
    if  isnothing(lossRates)        lossRatesx       = sch.lossRates        else   lossRatesx       = lossRates        end
    if  isnothing(dephasingRate)    dephasingRatex   = sch.dephasingRate    else   dephasingRatex   = dephasingRate    end
    if  isnothing(timeWindow)       timeWindowx      = sch.timeWindow       else   timeWindowx      = timeWindow       end
    if  isnothing(pointsPerPeriod)  pointsPerPeriodx = sch.pointsPerPeriod  else   pointsPerPeriodx = pointsPerPeriod  end
    if  isnothing(storeEvery)       storeEveryx      = sch.storeEvery       else   storeEveryx      = storeEvery       end
    if  isnothing(controlSilences)  controlSilencesx = sch.controlSilences  else   controlSilencesx = controlSilences  end

    StimulatedRamanScheme( levelSelectionx, levelNotationsx, initialStatex, targetStatex, gaugex, lossRatesx,
                           dephasingRatex, timeWindowx, pointsPerPeriodx, storeEveryx, controlSilencesx )
end


function Base.string(scheme::StimulatedRamanScheme)
    sa = "Stimulated-Raman transfer, two colours through a common intermediate:\n"
    return( sa )
end


function Base.show(io::IO, scheme::StimulatedRamanScheme)
    sa = Base.string(scheme);                print(io, sa)
    println(io, "levelSelection:          $(scheme.levelSelection)  ")
    println(io, "levelNotations:          $(scheme.levelNotations)  ")
    println(io, "initialState:            $(scheme.initialState)  ")
    println(io, "targetState:             $(scheme.targetState)  ")
    println(io, "gauge:                   $(scheme.gauge)  ")
    println(io, "lossRates [1/s]:         $(scheme.lossRates)  ")
    println(io, "dephasingRate [1/s]:     $(scheme.dephasingRate)  ")
    println(io, "timeWindow [fs]:         $(scheme.timeWindow)  ")
    println(io, "pointsPerPeriod:         $(scheme.pointsPerPeriod)  ")
    println(io, "storeEvery:              $(scheme.storeEvery)  ")
    println(io, "controlSilences:         $(scheme.controlSilences)  ")
end


"""
`struct  Liouville.StimulatedEmissionScheme   <:  Liouville.AbstractLiouvilleScheme`
    ... a struct for the simplest honest stimulated-emission problem: a level space that already carries population in an
        EXCITED state, one near-resonant pulse, and the question of how much of that population the pulse brings down
        before autoionization and spontaneous decay take it.

        WHY THIS IS THE FIRST SCHEME AND NOT THE RAMAN ONE. It is the smallest arrangement in which stimulated emission is
        the answer rather than an ingredient, it needs one pulse and one colour, and every part of it is already built and
        separately verified: the level space, the coupling from the Einstein A, the relaxation, the rotating frame and the
        observables. So nothing here is new physics -- it is the assembly, and what it adds is the COMPARISON that makes
        the number mean something.

        THE CONTROL RUN IS THE POINT, AND IT IS WHY `compareWithoutField` DEFAULTS TO TRUE. A stimulated photon yield on
        its own is hard to read: it is per atom, and at a modest field it is small. What a collaborator actually asks is
        how much the pulse CHANGED, so the same evolution is run twice over the same window -- once with the pulse and
        once with its amplitude set to zero and everything else identical -- and the two sets of yields are printed side by
        side. The second run also carries two decidable checks for free: with no field the stimulated yield must be
        EXACTLY zero, and the fluorescence must come out at the analytic branching ratio.

        THE POPULATION STARTS WHERE THE CALLER SAYS, WHICH IS THE ONE THING AN ABSORPTION SCHEME WOULD GET WRONG.
        `Liouville.initialDensityMatrix` puts everything in the LOWEST state, which is right for absorption and wrong
        here: an inner-shell hole has already been made by something this scheme does not model -- a first pulse, an
        electron beam, a capture -- and the stimulated-emission question begins after that. `initialState` is an index
        INTO the level space, i.e. a position in `levelNotations`, not a level index of the multiplet.

        WHAT THIS SCHEME DOES NOT DO, said plainly because it is the first thing to ask of it: the yield is PER ATOM and
        the field is GIVEN. It is therefore the single-atom half of the problem. Turning it into a gain, an amplified
        pulse or a laser needs the medium to act back on the field, which is a propagation calculation and a different
        code; JAC's part in that is to supply exactly the atomic numbers this scheme produces.

    + levelSelection      ::LevelSelection         ... the levels to be involved, BY INDEX and in the order they are to occupy.
    + levelNotations      ::Array{String,1}        ... one notation per selected level, naming its role in the scheme.
    + initialState        ::Int64                  ... position in the level space that carries the whole population at t = 0.
    + gauge               ::EmGauge                ... gauge for the Einstein A and the couplings; Coulomb or Babushkin.
    + lossRates           ::Array{Float64,1}       ... rate [1/s] out of each selected level, for autoionization and anything
                                                       leaving the space; one entry per selected level, none for the loss state.
    + dephasingRate       ::Float64                ... extra pure dephasing [1/s] added to every coherence; model input.
    + timeWindow          ::Float64                ... total window [fs] centred on the pulses; 0. derives it from them.
    + pointsPerPeriod     ::Int64                  ... points per oscillation for the time step; 0 takes the default of 40.
    + storeEvery          ::Int64                  ... keep every n-th step of the trajectory; 1 for a photon yield.
    + compareWithoutField ::Bool                   ... true to repeat the run with the pulse amplitude set to zero.
"""
struct   StimulatedEmissionScheme   <:  Liouville.AbstractLiouvilleScheme
    levelSelection          ::LevelSelection
    levelNotations          ::Array{String,1}
    initialState            ::Int64
    gauge                   ::EmGauge
    lossRates               ::Array{Float64,1}
    dephasingRate           ::Float64
    timeWindow              ::Float64
    pointsPerPeriod         ::Int64
    storeEvery              ::Int64
    compareWithoutField     ::Bool
end


"""
`Liouville.StimulatedEmissionScheme()`  ... constructor for an 'empty' instance of a Liouville.StimulatedEmissionScheme.
        A `scheme::Liouville.StimulatedEmissionScheme` is returned.
"""
function StimulatedEmissionScheme()
    StimulatedEmissionScheme( LevelSelection(false), String[], 1, Basics.Babushkin, Float64[], 0., 0., 0, 1, true )
end


"""
`Liouville.StimulatedEmissionScheme(sch::Liouville.StimulatedEmissionScheme;`
                `levelSelection::Union{Nothing,LevelSelection}=nothing, levelNotations::Union{Nothing,Array{String,1}}=nothing,`
                `initialState::Union{Nothing,Int64}=nothing, gauge::Union{Nothing,EmGauge}=nothing,`
                `lossRates::Union{Nothing,Array{Float64,1}}=nothing, dephasingRate::Union{Nothing,Float64}=nothing,`
                `timeWindow::Union{Nothing,Float64}=nothing, pointsPerPeriod::Union{Nothing,Int64}=nothing,`
                `storeEvery::Union{Nothing,Int64}=nothing, compareWithoutField::Union{Nothing,Bool}=nothing)`
    ... keyword copy-constructor: every field not named keeps the value it has in `sch`. A
        `scheme::Liouville.StimulatedEmissionScheme` is returned.
"""
function StimulatedEmissionScheme(sch::Liouville.StimulatedEmissionScheme;
    levelSelection::Union{Nothing,LevelSelection}=nothing,          levelNotations::Union{Nothing,Array{String,1}}=nothing,
    initialState::Union{Nothing,Int64}=nothing,                     gauge::Union{Nothing,EmGauge}=nothing,
    lossRates::Union{Nothing,Array{Float64,1}}=nothing,             dephasingRate::Union{Nothing,Float64}=nothing,
    timeWindow::Union{Nothing,Float64}=nothing,                     pointsPerPeriod::Union{Nothing,Int64}=nothing,
    storeEvery::Union{Nothing,Int64}=nothing,                       compareWithoutField::Union{Nothing,Bool}=nothing)

    if  isnothing(levelSelection)       levelSelectionx      = sch.levelSelection      else   levelSelectionx      = levelSelection      end
    if  isnothing(levelNotations)       levelNotationsx      = sch.levelNotations      else   levelNotationsx      = levelNotations      end
    if  isnothing(initialState)         initialStatex        = sch.initialState        else   initialStatex        = initialState        end
    if  isnothing(gauge)                gaugex               = sch.gauge               else   gaugex               = gauge               end
    if  isnothing(lossRates)            lossRatesx           = sch.lossRates           else   lossRatesx           = lossRates           end
    if  isnothing(dephasingRate)        dephasingRatex       = sch.dephasingRate       else   dephasingRatex       = dephasingRate       end
    if  isnothing(timeWindow)           timeWindowx          = sch.timeWindow          else   timeWindowx          = timeWindow          end
    if  isnothing(pointsPerPeriod)      pointsPerPeriodx     = sch.pointsPerPeriod     else   pointsPerPeriodx     = pointsPerPeriod     end
    if  isnothing(storeEvery)           storeEveryx          = sch.storeEvery          else   storeEveryx          = storeEvery          end
    if  isnothing(compareWithoutField)  compareWithoutFieldx = sch.compareWithoutField else   compareWithoutFieldx = compareWithoutField end

    StimulatedEmissionScheme( levelSelectionx, levelNotationsx, initialStatex, gaugex, lossRatesx, dephasingRatex,
                              timeWindowx, pointsPerPeriodx, storeEveryx, compareWithoutFieldx )
end


function Base.string(scheme::StimulatedEmissionScheme)
    sa = "Stimulated-emission computation, one near-resonant pulse on an already-excited level space:\n"
    return( sa )
end


function Base.show(io::IO, scheme::StimulatedEmissionScheme)
    sa = Base.string(scheme);                print(io, sa)
    println(io, "levelSelection:          $(scheme.levelSelection)  ")
    println(io, "levelNotations:          $(scheme.levelNotations)  ")
    println(io, "initialState:            $(scheme.initialState)  ")
    println(io, "gauge:                   $(scheme.gauge)  ")
    println(io, "lossRates [1/s]:         $(scheme.lossRates)  ")
    println(io, "dephasingRate [1/s]:     $(scheme.dephasingRate)  ")
    println(io, "timeWindow [fs]:         $(scheme.timeWindow)  ")
    println(io, "pointsPerPeriod:         $(scheme.pointsPerPeriod)  ")
    println(io, "storeEvery:              $(scheme.storeEvery)  ")
    println(io, "compareWithoutField:     $(scheme.compareWithoutField)  ")
end


"""
`struct  Liouville.TransientAbsorptionScheme   <:  Liouville.AbstractLiouvilleScheme`
    ... a struct for a pump-probe measurement: a PUMP that prepares the system, and a weak PROBE that is scanned over
        photon energy and over its delay behind the pump, so that what comes out is a SPECTRUM as a function of delay
        rather than a yield.

        IT IS THE FIRST SCHEME WHOSE DELIVERABLE IS A MAP AND NOT A NUMBER, and that is the whole reason it comes third.
        Its two predecessors ask how much: how many photons, how much population moved. This one asks WHERE in the
        spectrum and WHEN, which is what a pump-probe experiment measures -- and the quantity it reports is the
        DIFFERENCE between the probe's absorption with the pump and without it, since that difference is the signal and
        the absolute absorption is mostly the unpumped line.

        THE PROBE IS NOT ONE OF `computation.pulses`, DELIBERATELY. The pump or pumps are given there as for any other
        scheme; the probe is built BY this scheme from `probeEnergies`, `probeIntensity`, `probeFwhm` and `probeDelays`,
        because it is not a pulse but a SCAN -- one propagation per point, and a different pulse at each. Writing it as a
        given pulse would make a two-dimensional measurement look like a single run.

        WHAT THE SCAN CAN AND CANNOT REACH, said first because it is the real constraint. A rotating frame removes ONE
        carrier per coupled pair, so this scheme describes a probe that interrogates transitions the pump does NOT drive:
        excited-state absorption on a new line, or the bleach of a second transition out of the same lower state. It
        CANNOT describe a probe on the pump's own line -- there no time-independent frame exists, and
        `Liouville.requireFrameCompleteness` refuses rather than dropping one of the two colours. Nor can it describe a
        probe broad enough to cover several transitions at once, for the same reason: `spuriousTolerance` is the bar, and
        a short probe fails it because its bandwidth reaches a neighbouring line. Both refusals are the frame's limit
        stated out loud, and the way round either is a laboratory-frame propagation, which is a different calculation.

        WHY THE WEAK-PROBE LIMIT IS WORTH STAYING IN. There the absorption on a pair is proportional to the population
        DIFFERENCE across it, so every feature of the map has a reading in terms of the diagonal of the density matrix at
        the moment the probe arrives: a bleach is a depleted lower state, an excited-state line is a populated upper one,
        and the decay of a feature with delay is the decay of that population. The scheme therefore reports the
        populations at each probe arrival beside the absorption, so that the proportionality can be CHECKED rather than
        assumed -- and `examples/example-La.jl` branch (h) checks it, together with the closed-form lineshape
        `exp(-Delta^2 fwhm^2 / (8 ln 2))` that a weak Gaussian probe must have.

    + levelSelection      ::LevelSelection         ... the levels to be involved, BY INDEX and in the order they are to occupy.
    + levelNotations      ::Array{String,1}        ... one notation per selected level, naming its role in the scheme.
    + initialState        ::Int64                  ... position in the level space that carries the whole population at t = 0.
    + gauge               ::EmGauge                ... gauge for the Einstein A and the couplings; Coulomb or Babushkin.
    + lossRates           ::Array{Float64,1}       ... rate [1/s] out of each selected level, for autoionization, photoionization
                                                       in the same pulses and decay to levels left unselected; one per selected level.
    + dephasingRate       ::Float64                ... extra pure dephasing [1/s] added to every coherence; model input.
    + probeEnergies       ::Array{Float64,1}       ... probe photon energies [eV] to scan; one propagation pair per point.
    + probeIntensity      ::Float64                ... probe peak intensity [W/cm^2]; weak enough that the map stays linear in it.
    + probeFwhm           ::Float64                ... probe duration [fs]; it also sets the spectral resolution of the scan.
    + probeDelays         ::Array{Float64,1}       ... delays [fs] of the probe peak behind the mean peak of the pumps.
    + timeWindow          ::Float64                ... total window [fs] centred on the pulses; 0. derives it from them.
    + pointsPerPeriod     ::Int64                  ... points per oscillation for the time step; 0 takes the default of 40.
    + storeEvery          ::Int64                  ... keep every n-th step of the trajectory; 1 for a photon yield.
    + spuriousTolerance   ::Float64                ... bar [rad] on the pulse area the frame drops; 0. takes the default of 1e-2.
"""
struct   TransientAbsorptionScheme   <:  Liouville.AbstractLiouvilleScheme
    levelSelection          ::LevelSelection
    levelNotations          ::Array{String,1}
    initialState            ::Int64
    gauge                   ::EmGauge
    lossRates               ::Array{Float64,1}
    dephasingRate           ::Float64
    probeEnergies           ::Array{Float64,1}
    probeIntensity          ::Float64
    probeFwhm               ::Float64
    probeDelays             ::Array{Float64,1}
    timeWindow              ::Float64
    pointsPerPeriod         ::Int64
    storeEvery              ::Int64
    spuriousTolerance       ::Float64
end


"""
`Liouville.TransientAbsorptionScheme()`  ... constructor for an 'empty' instance of a
        Liouville.TransientAbsorptionScheme. A `scheme::Liouville.TransientAbsorptionScheme` is returned.
"""
function TransientAbsorptionScheme()
    TransientAbsorptionScheme( LevelSelection(false), String[], 1, Basics.Babushkin, Float64[], 0.,
                               Float64[], 0., 0., [0.], 0., 0, 1, 0. )
end


"""
`Liouville.TransientAbsorptionScheme(sch::Liouville.TransientAbsorptionScheme;`
                `levelSelection::Union{Nothing,LevelSelection}=nothing, levelNotations::Union{Nothing,Array{String,1}}=nothing,`
                `initialState::Union{Nothing,Int64}=nothing, gauge::Union{Nothing,EmGauge}=nothing,`
                `lossRates::Union{Nothing,Array{Float64,1}}=nothing, dephasingRate::Union{Nothing,Float64}=nothing,`
                `probeEnergies::Union{Nothing,Array{Float64,1}}=nothing, probeIntensity::Union{Nothing,Float64}=nothing,`
                `probeFwhm::Union{Nothing,Float64}=nothing, probeDelays::Union{Nothing,Array{Float64,1}}=nothing,`
                `timeWindow::Union{Nothing,Float64}=nothing, pointsPerPeriod::Union{Nothing,Int64}=nothing,`
                `storeEvery::Union{Nothing,Int64}=nothing, spuriousTolerance::Union{Nothing,Float64}=nothing)`
    ... keyword copy-constructor: every field not named keeps the value it has in `sch`. A
        `scheme::Liouville.TransientAbsorptionScheme` is returned.
"""
function TransientAbsorptionScheme(sch::Liouville.TransientAbsorptionScheme;
    levelSelection::Union{Nothing,LevelSelection}=nothing,          levelNotations::Union{Nothing,Array{String,1}}=nothing,
    initialState::Union{Nothing,Int64}=nothing,                     gauge::Union{Nothing,EmGauge}=nothing,
    lossRates::Union{Nothing,Array{Float64,1}}=nothing,             dephasingRate::Union{Nothing,Float64}=nothing,
    probeEnergies::Union{Nothing,Array{Float64,1}}=nothing,         probeIntensity::Union{Nothing,Float64}=nothing,
    probeFwhm::Union{Nothing,Float64}=nothing,                      probeDelays::Union{Nothing,Array{Float64,1}}=nothing,
    timeWindow::Union{Nothing,Float64}=nothing,                     pointsPerPeriod::Union{Nothing,Int64}=nothing,
    storeEvery::Union{Nothing,Int64}=nothing,                       spuriousTolerance::Union{Nothing,Float64}=nothing)

    if  isnothing(levelSelection)     levelSelectionx    = sch.levelSelection    else  levelSelectionx    = levelSelection    end
    if  isnothing(levelNotations)     levelNotationsx    = sch.levelNotations    else  levelNotationsx    = levelNotations    end
    if  isnothing(initialState)       initialStatex      = sch.initialState      else  initialStatex      = initialState      end
    if  isnothing(gauge)              gaugex             = sch.gauge             else  gaugex             = gauge             end
    if  isnothing(lossRates)          lossRatesx         = sch.lossRates         else  lossRatesx         = lossRates         end
    if  isnothing(dephasingRate)      dephasingRatex     = sch.dephasingRate     else  dephasingRatex     = dephasingRate     end
    if  isnothing(probeEnergies)      probeEnergiesx     = sch.probeEnergies     else  probeEnergiesx     = probeEnergies     end
    if  isnothing(probeIntensity)     probeIntensityx    = sch.probeIntensity    else  probeIntensityx    = probeIntensity    end
    if  isnothing(probeFwhm)          probeFwhmx         = sch.probeFwhm         else  probeFwhmx         = probeFwhm         end
    if  isnothing(probeDelays)        probeDelaysx       = sch.probeDelays       else  probeDelaysx       = probeDelays       end
    if  isnothing(timeWindow)         timeWindowx        = sch.timeWindow        else  timeWindowx        = timeWindow        end
    if  isnothing(pointsPerPeriod)    pointsPerPeriodx   = sch.pointsPerPeriod   else  pointsPerPeriodx   = pointsPerPeriod   end
    if  isnothing(storeEvery)         storeEveryx        = sch.storeEvery        else  storeEveryx        = storeEvery        end
    if  isnothing(spuriousTolerance)  spuriousTolerancex = sch.spuriousTolerance else  spuriousTolerancex = spuriousTolerance end

    TransientAbsorptionScheme( levelSelectionx, levelNotationsx, initialStatex, gaugex, lossRatesx, dephasingRatex,
                               probeEnergiesx, probeIntensityx, probeFwhmx, probeDelaysx, timeWindowx,
                               pointsPerPeriodx, storeEveryx, spuriousTolerancex )
end


function Base.string(scheme::TransientAbsorptionScheme)
    sa = "Transient-absorption computation, a weak probe scanned over energy and delay behind a pump:\n"
    return( sa )
end


function Base.show(io::IO, scheme::TransientAbsorptionScheme)
    sa = Base.string(scheme);                print(io, sa)
    println(io, "levelSelection:          $(scheme.levelSelection)  ")
    println(io, "levelNotations:          $(scheme.levelNotations)  ")
    println(io, "initialState:            $(scheme.initialState)  ")
    println(io, "gauge:                   $(scheme.gauge)  ")
    println(io, "lossRates [1/s]:         $(scheme.lossRates)  ")
    println(io, "dephasingRate [1/s]:     $(scheme.dephasingRate)  ")
    println(io, "probeEnergies [eV]:      $(scheme.probeEnergies)  ")
    println(io, "probeIntensity [W/cm^2]: $(scheme.probeIntensity)  ")
    println(io, "probeFwhm [fs]:          $(scheme.probeFwhm)  ")
    println(io, "probeDelays [fs]:        $(scheme.probeDelays)  ")
    println(io, "timeWindow [fs]:         $(scheme.timeWindow)  ")
    println(io, "pointsPerPeriod:         $(scheme.pointsPerPeriod)  ")
    println(io, "storeEvery:              $(scheme.storeEvery)  ")
    println(io, "spuriousTolerance [rad]: $(scheme.spuriousTolerance)  ")
end


"""
`abstract type Liouville.AbstractEvolutionApproach` 
    ... defines an abstract type to distinguish different approaches of Liouville time-evolutions; see also:
    
    + struct FirstOrderTimeEvolution    
        ... to perform a simple first-order time-evolution of the density matrix; this mainly serves for tests.
"""
abstract type  AbstractEvolutionApproach       end
struct   FirstOrderTimeEvolution   <:  Liouville.AbstractEvolutionApproach   end  



"""
`struct  Liouville.Settings`  ... defines a type for the details and parameters of Liouville computation; not yet worked out.

    + printBefore               ::Bool             ... True if a list of selected levels is printed before the actual computations start. 
"""
struct Settings 
    printBefore                 ::Bool     
end 


"""
`Liouville.Settings()`  ... constructor for the default values of Liouville computations
        A `settings::Liouville.Settings` is returned.
"""
function Settings()
    Settings(false)
end


"""
`Liouville.Settings(set::Liouville.Settings;
                        printBefore::Union{Nothing,Bool} = nothing )`

    ... constructor for modifying the given Liouville.Settings by 'overwriting' the previously selected parameters.
        A settings::Liouville.Settings is returned.
"""
function Settings(set::Liouville.Settings;
                        printBefore::Union{Nothing,Bool} = nothing )

    if  isnothing(printBefore)   printBeforex = set.printBefore   else   printBeforex = printBefore   end

    Settings( printBeforex )
end


function Base.show(io::IO, settings::Liouville.Settings) 
    println(io, "printBefore:         $(settings.printBefore)  ")
end


"""
`struct  Liouville.Computation`  
    ... defines a type for defining  Liouville evolution computations for the interaction of atoms with a light field.

    + scheme                         ::Liouville.AbstractLiouvilleScheme    ... Scheme (kind) of Liouville evolution computation.
    + approach                       ::Liouville.AbstractEvolutionApproach  ... Approach used to solve the time evolution of the density
                                                                                matrix.
    + freeTime                       ::Float64                              
        ... time in [a.u.] that is chosen for free propagation before the first pulse arrives and after the last pulse has left the atoms.
            In practice, each pulse has an internally chosen final length, and the time before the first and after the last pulse are
            cosidered
            to follow a trivial time evolutions just due to the atomic Hamiltonian.
    + pulses                         ::Vector{Pulse.AbstractPulse}          ... List of pulses that act upon the atom.
    + nuclearModel                   ::Nuclear.Model                        ... Model, charge and parameters of the nucleus.
    + grid                           ::Radial.Grid                          ... The radial grid to be used for the computation.
    + refConfigs                     ::Array{Configuration,1}               ... A list of non-relativistic configurations.
    + asfSettings                    ::AsfSettings                     
        ... Provides the settings for the SCF process (under Liouville-evolution conditions) and the associated CI calculations.
    + settings                       ::Liouville.Settings              ... communicates general setting of these Liouville computations.
"""
struct  Computation
    scheme                           ::AbstractLiouvilleScheme 
    approach                         ::Liouville.AbstractEvolutionApproach
    freeTime                         ::Float64 
    pulses                           ::Vector{Pulse.AbstractPulse}
    nuclearModel                     ::Nuclear.Model
    grid                             ::Radial.Grid
    refConfigs                       ::Array{Configuration,1}
    asfSettings                      ::AsfSettings                     
    settings                         ::Liouville.Settings
end 


"""
`Liouville.Computation()`  ... constructor for an 'empty' instance::Liouville.Computation.
        A `computation::Liouville.Computation` is returned.
"""
function Computation()
    Computation(StimulatedRamanScheme(), Liouville.FirstOrderTimeEvolution(), 0., Pulse.AbstractPulse[], Nuclear.Model(1.), Radial.Grid(), 
                Configuration[], AsfSettings(), Liouville.Settings() )
end


"""
`Liouville.Computation(comp::Liouville.Computation;
    scheme::Union{Nothing,Liouville.AbstractLiouvilleScheme}=nothing, approach::Union{Nothing,Liouville.AbstractEvolutionApproach}=nothing,
    freeTime::Union{Nothing,Float64}=nothing, pulses::Union{Nothing,Vector{Pulse.AbstractPulse}}=nothing,
    nuclearModel::Union{Nothing,Nuclear.Model}=nothing,                         grid::Union{Nothing,Radial.Grid}=nothing,      
    refConfigs::Union{Nothing,Array{Configuration,1}}=nothing,                  asfSettings::Union{Nothing,AsfSettings}=nothing, 
    settings::Union{Nothing,Liouville.Settings}=nothing, 
    printout::Bool=false)`

    ... constructor for modifying the given Liouville.Computation by 'overwriting' the previously selected parameters.
        A `computation::Liouville.Computation` is returned.
"""
function Computation(comp::Liouville.Computation;
    scheme::Union{Nothing,Liouville.AbstractLiouvilleScheme}=nothing,           approach::Union{Nothing,Liouville.AbstractEvolutionApproach}=nothing, 
    freeTime::Union{Nothing,Float64}=nothing,                                   pulses::Union{Nothing,Vector{Pulse.AbstractPulse}}=nothing,           
    nuclearModel::Union{Nothing,Nuclear.Model}=nothing,                         grid::Union{Nothing,Radial.Grid}=nothing,      
    refConfigs::Union{Nothing,Array{Configuration,1}}=nothing,                  asfSettings::Union{Nothing,AsfSettings}=nothing, 
    settings::Union{Nothing,Liouville.Settings}=nothing, 
    printout::Bool=false)
    
    if  isnothing(scheme)            schemex            = comp.scheme            else  schemex                  = scheme                   end 
    if  isnothing(approach)          approachx          = comp.approach          else  approachx                = approach                 end 
    if  isnothing(freeTime)          freeTimex          = comp.freeTime          else  freeTimex                = freeTime                 end 
    if  isnothing(pulses)            pulsesx            = comp.pulses            else  pulsesx                  = pulses                   end 
    if  isnothing(nuclearModel)      nuclearModelx      = comp.nuclearModel      else  nuclearModelx            = nuclearModel             end 
    if  isnothing(grid)              gridx              = comp.grid              else  gridx                    = grid                     end 
    if  isnothing(refConfigs)        refConfigsx        = comp.refConfigs        else  refConfigsx              = refConfigs               end 
    if  isnothing(asfSettings)       asfSettingsx       = comp.asfSettings       else  asfSettingsx             = asfSettings              end 
    if  isnothing(settings)          settingsx          = comp.settings          else  settingsx                = settings                 end 
    
    
    cp = Computation(schemex, approachx, freeTimex, pulsesx, nuclearModelx, gridx, refConfigsx, asfSettingsx, settingsx) 
                        
    if printout  Base.show(cp)      end
    return( cp )
end


"""
`Liouville.Computation( wa::Bool)`  

        grid     = Radial.Grid(true)
        nuclearM = Nuclear.Model(18., FermiNucleus())
        ...
        refConfigs  = [Configuration("[Ne]", Configuration("1s 2s^2 2p^6 3p")]
        Liouville.Computation(Liouville.Computation(), grid=grid, nuclearModel=nuclearM, refConfigs=refConfigs, asfSettings=... )
    
    ... These simple examples can be further improved by overwriting the corresponding parameters.
            A `computation::Liouville.Computation` is returned.
"""
function Computation(wa::Bool)    
    Liouville.Computation()    
end


function Base.string(comp::Liouville.Computation)
    sa = "Liouville evolution computation:  for Z = $(comp.nuclearModel.Z), "
    return( sa )
end


function Base.show(io::IO, comp::Liouville.Computation)
    sa = Base.string(comp);             print(io, sa, "\n")
    println(io, "scheme:                $(comp.scheme)  ")
    println(io, "approach:              $(comp.approach)  ")
    println(io, "pulses:                $(comp.pulses)  ")
    println(io, "nuclearModel:          $(comp.nuclearModel)  ")
    println(io, "grid:                  $(comp.grid)  ")
    println(io, "refConfigs:            $(comp.refConfigs)  ")
    println(io, "asfSettings:           $(comp.asfSettings)  ")
    println(io, "settings:              $(comp.settings)  ")
end


"""
`struct  Liouville.DensityMatrixData`  
    ... defines a type to collect density matrices at different times.

    + time     ::Float64               ... time
    + dm       ::Array{Float64,2}      ... density matrix.
"""
struct DensityMatrixData 
    time       ::Float64
    dm         ::Array{Float64,2}   
end 


"""
`Liouville.DensityMatrixData()`  ... constructor for the default values of Liouville.DensityMatrixData set
        A `densityMatrixData::Liouville.DensityMatrixData` is returned.
"""
function DensityMatrixData()
    DensityMatrixData( 0., zeros(2,2) )
end


function Base.show(io::IO, data::Liouville.DensityMatrixData) 
    println(io, "time:          $(data.time)  ")
    println(io, "dm:            $(data.dm)  ")
end



include("module-Liouville-inc-levelspace.jl")
include("module-Liouville-inc-couplings.jl")
include("module-Liouville-inc-relaxation.jl")
include("module-Liouville-inc-evolution.jl")
include("module-Liouville-inc-observables.jl")
include("module-Liouville-inc-stimulated-raman.jl")
include("module-Liouville-inc-stimulated-emission.jl")
include("module-Liouville-inc-transient-absorption.jl")

#######################################################################################################################
#######################################################################################################################
#######################################################################################################################


"""
`Basics.perform(comp::Liouville.Computation; output::Bool=false)`
    ... to set-up and perform a Liouville evolution computation that starts from a given set of reference configurations and
        supports the evolution of a (time-dependent) density matrix due to the interaction with one or several pulses. The method
        only dispatches on comp.scheme and hands the work to Liouville.perform(comp.scheme, comp; output=output), so that what it
        returns is what that scheme's method returns: with output = false nothing, and with output = true a
        results::Dict{String,Any} whose keys give access to the individual steps. The results are printed to screen.
"""
function Basics.perform(comp::Liouville.Computation; output::Bool=false)
    Liouville.perform(comp.scheme, comp::Liouville.Computation, output=output)
end


end # module
