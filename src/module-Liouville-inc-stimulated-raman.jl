
"""
`Liouville.determineRamanLegs(frame::Liouville.RotatingFrame, initial::Int64, target::Int64,
                              intermediates::Array{Int64,1})`
    ... decides which pulse drives the PUMP leg (initial -> intermediate) and which the STOKES leg (intermediate -> target)
        of a Raman pathway, by reading the assignment the rotating frame already made. A
        `(pumpPulse, stokesPulse)::Tuple{Int64,Int64}` pair is returned, and an entry is 0 where the leg is not driven by
        one single pulse.

        A ZERO IS RETURNED RATHER THAN RAISED, BECAUSE A LEG DRIVEN BY TWO COLOURS IS A LEGITIMATE CALCULATION. The
        evolution itself is correct in that case -- each pair still carries the envelope of its own pulse -- and what
        becomes unavailable is only the per-leg photon BALANCE, which needs to attribute every photon to one of two legs.
        So the evolution proceeds and the balance is skipped, with the reason said out loud. The same 0 convention is used
        by `Liouville.RotatingFrame.drivenBy` for an undriven pair.

        THERE IS DELIBERATELY NO REFUSAL HERE FOR A LEG DRIVEN BY NO PULSE, AND THE REASON IS THAT IT CANNOT HAPPEN. Such
        a refusal was written and then removed: `Liouville.determineRamanPathway` selects an intermediate only where BOTH
        dipoles are non-zero, and `Liouville.buildRotatingFrame` gives every pair with a non-zero dipole the pulse whose
        carrier lies nearest -- so with any pulse at all present, a leg of the pathway is always driven by one. A guard
        that cannot fire is not a guard; it is a line that makes the next reader believe the case was considered when all
        that was considered was the wording. What a caller can get wrong is the FREQUENCY, and that shows up as a huge
        detuning in `Liouville.reportRotatingFrame` rather than as a missing assignment.
"""
function determineRamanLegs(frame::Liouville.RotatingFrame, initial::Int64, target::Int64,
                            intermediates::Array{Int64,1})
    pumps  = unique( [ frame.drivenBy[initial, m]  for m in intermediates ] )
    stokes = unique( [ frame.drivenBy[target,  m]  for m in intermediates ] )

    return( (length(pumps) == 1 ? pumps[1] : 0, length(stokes) == 1 ? stokes[1] : 0) )
end


"""
`Liouville.determineRamanPathway(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, initial::Int64,
                                 target::Int64)`
    ... finds the states that can serve as the INTERMEDIATE of a Raman pathway from `initial` to `target`, i.e. those
        atomic states of the level space which carry a non-zero E1 coupling to both of them. An
        `intermediates::Array{Int64,1}` is returned, in increasing order of index.

        THE DIRECT COUPLING IS CHECKED FIRST AND ITS PRESENCE IS REFUSED, which is worth doing even though the frame would
        catch it a moment later. If `initial` and `target` are themselves E1-connected, the transfer asked for is a
        ONE-PHOTON transition and not a Raman transfer; `Liouville.buildRotatingFrame` would then find a closed loop in
        the coupling graph and refuse with a residual photon energy, which is true but diagnoses the symptom rather than
        the mistake. Two states of the same parity -- which is what a Raman pair is -- cannot be E1-connected, so this
        test is also a check that the roles were assigned to the levels intended.

        SEVERAL INTERMEDIATES ARE RETURNED RATHER THAN ONE, because a real pathway often has them: the two fine-structure
        partners of a p level both connect two s levels, and their contributions interfere. Nothing here chooses between
        them, and the evolution needs no choice -- every coupled pair is in the Hamiltonian whether or not this method
        names it. The list is used to identify the LEGS for the photon balance and for the report.
"""
function determineRamanPathway(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, initial::Int64,
                               target::Int64)
    dim = Liouville.dimension(space)
    for  (what, idx)  in  [("initialState", initial), ("targetState", target)]
        1 <= idx <= dim  ||
            error("Liouville.determineRamanPathway(): $what = $idx is not a position in a level space of dimension "  *
                  "$dim. It indexes the SPACE -- a position in levelNotations -- not the multiplet.")
        space.states[idx].isLoss  &&
            error("Liouville.determineRamanPathway(): $what = $idx is the LOSS state, which carries no atomic level. "  *
                  "Neither end of a Raman pathway can lie outside the described system.")
    end
    initial != target  ||
        error("Liouville.determineRamanPathway(): initialState and targetState are both $initial. A Raman transfer "  *
              "moves population BETWEEN two states; with one state it is a two-photon Rayleigh process, which this "  *
              "scheme does not describe.")
    cm.dipoles[initial, target] == 0.  ||
        error("Liouville.determineRamanPathway(): $(space.states[initial].notation) and $(space.states[target].notation) "  *
              "are directly E1-coupled (d_eff = $(cm.dipoles[initial,target]) a.u.), so what is being asked for is a "      *
              "ONE-PHOTON transition and not a Raman transfer. Two states of the same parity cannot be E1-connected, so "   *
              "check that the two roles were given to the levels intended.")

    intermediates = Int64[]
    for  m = 1:dim
        (m == initial || m == target)  &&  continue
        space.states[m].isLoss         &&  continue
        cm.dipoles[initial,m] != 0.  &&  cm.dipoles[target,m] != 0.  ||  continue
        push!(intermediates, m)
    end
    isempty(intermediates)  &&
        error("Liouville.determineRamanPathway(): no state of the level space couples to BOTH "                            *
              "$(space.states[initial].notation) and $(space.states[target].notation), so there is no Raman pathway "      *
              "between them and no sequence of pulses would transfer anything. Select the intermediate level as well -- "  *
              "it has to be in the space even though no population is meant to stay in it.")

    return( intermediates )
end


"""
`Liouville.displayRamanYields(stream::IO, scheme::Liouville.StimulatedRamanScheme, space::Liouville.LevelSpace,
                              relax::Liouville.Relaxation, frame::Liouville.RotatingFrame,
                              onResult::Liouville.EvolutionResult, offResult::Union{Nothing,Liouville.EvolutionResult},
                              onPhotons::Array{Float64,1}, offPhotons::Array{Float64,1},
                              intermediates::Array{Int64,1}, pumpPulse::Int64, stokesPulse::Int64)`
    ... prints what the pair of pulses did: the pathway and which pulse drives which leg, the transfer into the target
        state, the photons each pulse gained or lost, the channel yields beside those of the control run, and the
        pathway balance. Nothing is returned.

        WHICH PULSE DRIVES WHICH LEG IS PRINTED, AND NOT ONLY THE YIELDS, BECAUSE THE CONTROL RUN CANNOT BE READ WITHOUT
        IT. `Liouville.buildRotatingFrame` assigns pulses to pairs by nearest carrier, and a control that silences "the
        Stokes pulse" tests what it is meant to test only if that assignment came out as intended. Were the two swapped,
        silencing one would silence the pump leg instead, the target would stay empty for the wrong reason, and the run
        would look exactly as clean. So the assignment is on the page next to the numbers it licenses.
"""
function displayRamanYields(stream::IO, scheme::Liouville.StimulatedRamanScheme, space::Liouville.LevelSpace,
                            relax::Liouville.Relaxation, frame::Liouville.RotatingFrame,
                            onResult::Liouville.EvolutionResult, offResult::Union{Nothing,Liouville.EvolutionResult},
                            onPhotons::Array{Float64,1}, offPhotons::Array{Float64,1},
                            intermediates::Array{Int64,1}, pumpPulse::Int64, stokesPulse::Int64)
    nx       = 108
    initial  = scheme.initialState;    target = scheme.targetState
    midNames = join( [ space.states[m].notation  for m in intermediates ], " / " )
    println(stream, " ")
    println(stream, "  The Raman pathway, as the rotating frame assigned the pulses to it:")
    println(stream, " ")
    @printf(stream, "      %s  --[pulse %s]-->  %s  --[pulse %s]-->  %s\n",
            space.states[initial].notation, pumpPulse == 0 ? "?" : string(pumpPulse), midNames,
            stokesPulse == 0 ? "?" : string(stokesPulse), space.states[target].notation)
    if  pumpPulse == 0  ||  stokesPulse == 0
        println(stream, "\n      a '?' means that leg is driven by more than one pulse;  the evolution is unaffected, but the")
        println(stream,   "      per-leg photon balance below cannot attribute a photon to one leg and is left out.")
    elseif  pumpPulse == stokesPulse
        println(stream, "\n      BOTH LEGS ARE DRIVEN BY THE SAME PULSE -- a degenerate Raman process. The evolution is right,")
        println(stream,   "      but that pulse's photon count is the NET of one absorption and one emission, so it nets to")
        println(stream,   "      nearly zero and the per-leg balance below is left out rather than printed as a small number.")
    end
    #
    transferred = isempty(onResult.matrices) ? 0. : real(onResult.matrices[end][target, target])
    controlled  = isnothing(offResult) || isempty(offResult.matrices) ? 0. :
                  real(offResult.matrices[end][target, target])
    println(stream, " ")
    @printf(stream, "  Population transferred into '%s':  %.6e per atom", space.states[target].notation, transferred)
    if  isnothing(offResult)    println(stream, "  (no control run)")
    else                        @printf(stream, ",  control %.6e,  difference %+.6e\n", controlled, transferred - controlled)
    end
    #
    onLab, onY = Liouville.channelYields(onResult, space, relax)
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(44, "channel or state"; na=2) * TableStrings.center(18, "with the pulses"; na=2) *
                TableStrings.center(18, "control run"; na=2)      * TableStrings.center(18, "difference"; na=2)
    println(stream, sa);    println(stream, "  ", TableStrings.hLine(nx))
    offLab, offY = isnothing(offResult) ? (onLab, fill(0., length(onY))) :
                                          Liouville.channelYields(offResult, space, relax)
    for  k = 1:length(onLab)
        sa = "  " * TableStrings.center(44, onLab[k]; na=2) * TableStrings.center(18, @sprintf("%.6e", onY[k]); na=2)
        if  isnothing(offResult)    sa = sa * TableStrings.center(18, "--"; na=2) * TableStrings.center(18, "--"; na=2)
        else  sa = sa * TableStrings.center(18, @sprintf("%.6e", offY[k]); na=2) *
                        TableStrings.center(18, @sprintf("%+.3e", onY[k] - offY[k]); na=2)
        end
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, " ")
    for  p = 1:length(onPhotons)
        role = (p == pumpPulse && p == stokesPulse) ? "both legs" :
               p == pumpPulse ? "pump" : p == stokesPulse ? "Stokes" : "--"
        @printf(stream, "  pulse %d (%-9s):  net photons ADDED to it = %+.6e per atom   (control %+.3e)\n",
                p, role, onPhotons[p], isnothing(offResult) ? 0. : offPhotons[p])
    end
    println(stream, "\n     + positive is net stimulated EMISSION into that pulse;  negative is net absorption from it.")
    println(stream,   "     + a Raman transfer therefore shows the pump NEGATIVE and the Stokes pulse POSITIVE, by one")
    println(stream,   "       photon each per atom transferred -- which is what the balance below checks.")
    #
    labels, lhs, rhs = Liouville.ramanPathwayBalance(onResult, space, relax, frame, onPhotons, intermediates,
                                                     initial, target, pumpPulse, stokesPulse)
    if  isempty(labels)
        println(stream, "\n  THE PATHWAY BALANCE WAS NOT FORMED. Either a leg is not driven by one pulse of its own (said")
        println(stream,   "  above the table), or some pair OUTSIDE the two legs is driven as well -- and then population")
        println(stream,   "  crosses a coupling that neither photon number accounts for, so the rows would fail to close for")
        println(stream,   "  a reason that is not a defect. `Liouville.reportRotatingFrame` lists every driven pair.")
    else
        println(stream, " ")
        println(stream, "  Pathway balance -- photons counted off the COHERENCES against population read off the DIAGONAL:")
        println(stream, " ")
        for  k = 1:length(labels)
            @printf(stream, "      %-46s  %+.9e  against  %+.9e   (%.2e)\n", labels[k], lhs[k], rhs[k],
                    abs(lhs[k] - rhs[k]))
        end
        println(stream, "\n     + the two sides share no arithmetic:  the left is a time integral of Im(H_ij rho_ji) plus")
        println(stream,   "       rate-times-population yields, the right is the final diagonal of the density matrix.")
    end
    #
    @printf(stream, "\n  invariants, driven run:  worst |Tr rho - 1| = %.2e,  non-hermiticity %.2e,  min eigenvalue %.2e\n",
            onResult.worstTrace, onResult.worstHermitian, onResult.worstNegative)
    if  onResult.worstNegative < -1.0e-6  ||  onResult.worstTrace > 1.0e-6
        println(stream, "\n  >>> THESE NUMBERS ARE NOT TRUSTWORTHY. A negative eigenvalue is a NEGATIVE PROBABILITY and a")
        println(stream, "  >>> drifting trace is accumulated step error;  neither is a physical result. The cause is almost")
        println(stream, "  >>> always the time step, so reduce it -- raise the scheme's pointsPerPeriod -- and run again")
        println(stream, "  >>> until both figures sit at round-off. Do not quote a transfer from a run that prints this.")
    end
    println(stream, "\n     + the transfer is PER ATOM and the fields are GIVEN:  this is the single-atom half of the")
    println(stream,   "       problem, and the conversion efficiency of a MEDIUM needs the propagation this code omits.")
    println(stream,   "     + the level space is J-resolved, so the pathway is NOT resolved in M:  the polarization")
    println(stream,   "       selection of a real two-colour transfer, and any alignment it creates, are outside this.")

    return( nothing )
end


"""
`Liouville.perform(scheme::Liouville.StimulatedRamanScheme, computation::Liouville.Computation; output::Bool=true)`
    ... carries out a stimulated-Raman computation: it builds the level space, the couplings, the relaxation and the
        rotating frame, identifies the pathway from the initial to the target state, propagates the density matrix through
        the pulse sequence and -- unless the scheme names no pulse to silence -- repeats the run with the named pulses
        silenced as a control. For `output = true` a `results::Dict{String,Any}` is returned whose keys reach every
        intermediate; otherwise nothing.

        IT ADDS NO PHYSICS TO WHAT WAS ALREADY BUILT AND VERIFIED, with ONE exception that is the reason this scheme comes
        second. Everything about the single-colour case carries over unchanged: the coupling from the Einstein A through
        `Liouville.lineStrength`, the M-average that `examples/example-La.jl` branch (f) pinned against the oscillator
        strength, the relaxation, the frame, the step, and the photon counting. What is new is that the field is resolved
        PER COUPLED PAIR rather than being one number for the whole system -- `Liouville.pairEnvelopes` -- without which
        the pump's intensity would appear on the Stokes transition.

        THE PATHWAY IS IDENTIFIED BEFORE THE FRAME IS BUILT, and the order is deliberate. A pair of states that are
        directly E1-coupled closes a loop in the coupling graph, so `Liouville.buildRotatingFrame` would refuse with a
        residual photon energy -- which is correct but reports the symptom. `Liouville.determineRamanPathway` runs first so
        that the message names the mistake instead: two states of the same parity cannot be E1-connected, so a direct
        coupling means the roles were given to the wrong levels.

        WHAT THE CALLER MUST SUPPLY AND JAC CANNOT COMPUTE HERE is the same as for its sibling: the loss out of the level
        space -- autoionization, photoionization in the same pulses, decay to levels left unselected. For a Raman transfer
        the relevant one is usually photoionization of the INTERMEDIATE by the pump, which is the process a real experiment
        works to avoid, so a run with `lossRates` empty is modelling that away on purpose and should say so.
"""
function  perform(scheme::Liouville.StimulatedRamanScheme, computation::Liouville.Computation; output::Bool=true)
    if  output    results = Dict{String, Any}()    else    results = nothing    end

    println("")
    printstyled("Liouville.perform(): a stimulated-Raman computation starts now ... \n", color=:light_green)
    printstyled("----------------------------------------------------------------- \n", color=:light_green)

    pulses = Pulse.AbstractPulse[]
    for  pulse  in  computation.pulses
        if      typeof(pulse) == Pulse.GaussianSimplified     push!(pulses, pulse)
        elseif  typeof(pulse) == Pulse.FelPulse               push!(pulses, Pulse.convertPulse(pulse))
        else    error("Liouville.perform(): the pulse $pulse is of no type this scheme can use. Give a "  *
                      "Pulse.FelPulse in experimental units or a Pulse.GaussianSimplified in atomic ones.")
        end
    end
    isempty(pulses)  &&  error("Liouville.perform(): a StimulatedRamanScheme needs at least one pulse, and in all but "  *
                               "the degenerate case two of different colour: one for each leg of the pathway.")
    for  p  in  scheme.controlSilences
        1 <= p <= length(pulses)  ||
            error("Liouville.perform(): controlSilences names pulse $p, but $(length(pulses)) pulse(s) were given.")
    end

    multiplet = SelfConsistent.performSCF(computation.refConfigs, computation.nuclearModel, computation.grid,
                                          computation.asfSettings)
    space = Liouville.buildLevelSpace(multiplet, scheme.levelSelection, scheme.levelNotations)
    cm    = Liouville.buildCouplingMatrix(space, computation.grid, scheme.gauge)
    dim   = Liouville.dimension(space)

    intermediates = Liouville.determineRamanPathway(space, cm, scheme.initialState, scheme.targetState)

    # The loss rates arrive in 1/s and name only the ATOMIC states; the loss state's own entry is appended as zero,
    # since Liouville.buildRelaxation wants one per row of the density matrix and ignores that last one.
    nAtomic = count(st -> !st.isLoss, space.states)
    isempty(scheme.lossRates)  ||  length(scheme.lossRates) == nAtomic  ||
        error("Liouville.perform(): lossRates has $(length(scheme.lossRates)) entries for $nAtomic selected level(s). "  *
              "Give one rate in 1/s per selected level, or none at all to model them as long-lived.")
    lossAu = zeros(dim)
    if  !isempty(scheme.lossRates)
        lossAu[1:nAtomic] = Liouville.convertRatesToAtomic(scheme.lossRates)
    end
    dephAu = zeros(dim, dim)
    if  scheme.dephasingRate != 0.
        wa = Liouville.convertRatesToAtomic([scheme.dephasingRate])[1]
        for  i = 1:dim,  j = 1:dim    i == j  ||  (dephAu[i,j] = wa)    end
    end
    relax = Liouville.buildRelaxation(space, computation.grid, scheme.gauge;
                                      lossRates=lossAu, dephasingRates=dephAu)
    frame = Liouville.buildRotatingFrame(space, cm, pulses)
    pumpPulse, stokesPulse = Liouville.determineRamanLegs(frame, scheme.initialState, scheme.targetState,
                                                          intermediates)

    rho0 = zeros(ComplexF64, dim, dim);    rho0[scheme.initialState, scheme.initialState] = 1.0 + 0.0im

    tStart, tStop = Liouville.determineTimeWindow(scheme, pulses)
    peakField     = maximum( Liouville.determineLightField(pulses, getproperty(p, :timeDelay))  for p in pulses )
    ppp           = scheme.pointsPerPeriod > 0 ? scheme.pointsPerPeriod : 40
    dtPhase       = Liouville.suggestTimeStep(space, cm, frame, peakField; pointsPerPeriod=ppp)
    dtEnvelope    = Liouville.envelopeTimeStep(pulses, ppp)
    dt            = min(dtPhase, dtEnvelope)
    boundBy       = dtPhase <= dtEnvelope ? "the fastest phase" : "the pulse envelope"
    nSteps        = ceil(Int64, (tStop - tStart)/dt)

    Liouville.displayLevelSpace(stdout, space)
    Liouville.reportRotatingFrame(stdout, space, frame)
    Liouville.reportRelaxation(stdout, space, relax)
    Liouville.reportFieldRegime(stdout, space, cm, relax, frame, peakField)
    println(" ")
    @printf("  Window %+.4e ... %+.4e a.u. (%.3f fs), peak field %.6e a.u.\n",
            tStart, tStop, (tStop - tStart) * Defaults.convertUnits("time: from atomic to sec", 1.0) * 1.0e15, peakField)
    @printf("  Step %.4e a.u. in %d steps, bound by %s  (phase %.4e, envelope %.4e)\n",
            dt, nSteps, boundBy, dtPhase, dtEnvelope)
    @printf("  Population starts entirely in '%s' and is to be carried to '%s'.\n",
            space.states[scheme.initialState].notation, space.states[scheme.targetState].notation)

    onResult  = Liouville.propagate(space, cm, relax, pulses, Liouville.RungeKutta4();
                                    tStart=tStart, tStop=tStop, dt=dt, storeEvery=scheme.storeEvery,
                                    rho0=rho0, frame=frame)
    onPhotons = Liouville.photonYield(onResult, space, cm, frame, pulses)

    offResult = nothing;    offPhotons = zeros(length(pulses))
    if  !isempty(scheme.controlSilences)
        # Liouville.silencePulses is applied ELEMENT BY ELEMENT rather than to the whole sequence, because the control
        # of a Raman run silences only the named pulses and the list must keep its length and order: frame.drivenBy
        # indexes into it, and a control run in a different frame is not a control.
        quiet = Pulse.AbstractPulse[]
        for  (p, pulse)  in  enumerate(pulses)
            push!( quiet, p in scheme.controlSilences ?
                          Liouville.silencePulses(Pulse.AbstractPulse[pulse])[1] : pulse )
        end
        offResult  = Liouville.propagate(space, cm, relax, quiet, Liouville.RungeKutta4();
                                         tStart=tStart, tStop=tStop, dt=dt, storeEvery=scheme.storeEvery,
                                         rho0=rho0, frame=frame)
        offPhotons = Liouville.photonYield(offResult, space, cm, frame, quiet)
    end
    Liouville.displayRamanYields(stdout, scheme, space, relax, frame, onResult, offResult, onPhotons, offPhotons,
                                 intermediates, pumpPulse, stokesPulse)
    if  isempty(scheme.controlSilences)
        println("\n  NO CONTROL RUN WAS MADE (controlSilences is empty), so the transfer above stands alone. The check it")
        println("  carries is worth having: with the Stokes pulse silenced the target must stay at what spontaneous decay")
        println("  puts there, and it would NOT if the two colours were ever summed into one field.")
    end

    if  output
        results["level space"]          = space
        results["coupling matrix"]      = cm
        results["relaxation"]           = relax
        results["rotating frame"]       = frame
        results["evolution"]            = onResult
        results["photon yields"]        = onPhotons
        results["pathway"]              = (scheme.initialState, intermediates, scheme.targetState)
        results["pathway legs"]         = (pumpPulse, stokesPulse)
        results["pathway balance"]      = Liouville.ramanPathwayBalance(onResult, space, relax, frame, onPhotons,
                                                                        intermediates, scheme.initialState,
                                                                        scheme.targetState, pumpPulse, stokesPulse)
        results["transfer"]             = isempty(onResult.matrices) ? 0. :
                                          real(onResult.matrices[end][scheme.targetState, scheme.targetState])
        results["control run"]          = offResult
        results["control photons"]      = isnothing(offResult) ? nothing : offPhotons
        results["pulses"]               = pulses
    end

    println("\n> Stimulated-Raman computation complete ...")
    Defaults.warn(PrintWarnings())
    Defaults.warn(ResetWarnings())

    return( results )
end


"""
`Liouville.ramanPathwayBalance(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                               relax::Liouville.Relaxation, frame::Liouville.RotatingFrame, photons::Array{Float64,1},
                               intermediates::Array{Int64,1}, initial::Int64, target::Int64, pumpPulse::Int64,
                               stokesPulse::Int64)`
    ... forms the population balance of a Raman pathway, one row for each of the three roles, as
        `(labels, lhs, rhs)::Tuple{Array{String,1},Array{Float64,1},Array{Float64,1}}`: `lhs` is the final population each
        role SHOULD hold given the photons counted and the incoherent yields, `rhs` is the population it actually holds.
        Three empty arrays are returned where the balance cannot be attributed to legs (see below).

        IT IS A CHECK WITH NO REFERENCE VALUE IN IT, AND THAT IS WHY IT IS WORTH THE CODE. The two sides share no
        arithmetic: the left is built from photon numbers, which come out of the OFF-DIAGONAL elements as the time integral
        of 2 Im(H_ij rho_ji), plus rate-times-population yields; the right is read straight off the DIAGONAL at the last
        stored time. Nothing forces them to agree, so agreement tests the whole chain at once -- the per-pair envelopes,
        the rotating-frame factor of 1/2, the photon-counting sign convention and the Lindblad terms. The three rows are

            initial:       rho_ii(0)  -  N_pump    + (A into it)  - (A and loss out of it)
            intermediate:  rho_mm(0)  +  N_pump - N_Stokes  + (A into it)  - (A and loss out of it)
            target:        rho_tt(0)  +  N_Stokes  + (A into it)  - (A and loss out of it)

        with N_pump the photons ABSORBED from the pump pulse and N_Stokes those ADDED to the Stokes pulse.

        WHAT IT WOULD NOT SEE, which is the question to ask of any check of this kind. It is a balance over the three
        ROLES, so a driven pair that is not one of the two legs would put population across a coupling no photon number
        here accounts for, and the rows would fail to close for a reason that is not a defect. Rather than report that as
        one, the method returns empty arrays whenever such a pair exists, or whenever a leg is not driven by exactly one
        pulse of its own. It is also blind to anything that preserves this bookkeeping while being wrong in both halves at
        once: a d_eff too large by a factor moves the photons and the populations together, and only branch (f)'s
        comparison against the oscillator strength catches that.
"""
function ramanPathwayBalance(result::Liouville.EvolutionResult, space::Liouville.LevelSpace,
                             relax::Liouville.Relaxation, frame::Liouville.RotatingFrame, photons::Array{Float64,1},
                             intermediates::Array{Int64,1}, initial::Int64, target::Int64, pumpPulse::Int64,
                             stokesPulse::Int64)
    none = (String[], Float64[], Float64[])
    (pumpPulse == 0 || stokesPulse == 0 || pumpPulse == stokesPulse)  &&  return( none )
    isempty(result.matrices)  &&  return( none )
    dim  = Liouville.dimension(space)
    legs = falses(dim, dim)
    for  m  in  intermediates
        legs[initial,m] = true;    legs[m,initial] = true;    legs[target,m] = true;    legs[m,target] = true
    end
    # A DRIVEN pair outside the two legs would carry population across a coupling that neither photon number accounts
    # for, so the rows would fail to close for a reason that is not a defect. No balance is offered in that case.
    for  i = 1:dim,  j = 1:dim
        i < j  &&  frame.drivenBy[i,j] != 0  ||  continue
        legs[i,j]  ||  return( none )
    end

    yieldIn(i)  = sum( Liouville.fluorescenceYield(result, space, relax, j, i)  for j = 1:dim )
    yieldOut(i) = sum( Liouville.fluorescenceYield(result, space, relax, i, j)  for j = 1:dim ) +
                  relax.loss[i] * Liouville.trapezoid(result.times, [ real(m[i,i])  for m in result.matrices ])
    nPump   = -photons[pumpPulse];    nStokes = photons[stokesPulse]
    rhoEnd  = result.matrices[end];   rho0    = result.matrices[1]
    labels  = String[];    lhs = Float64[];    rhs = Float64[]

    push!( labels, "initial       '" * space.states[initial].notation * "'" )
    push!( lhs, real(rho0[initial,initial]) - nPump + yieldIn(initial) - yieldOut(initial) )
    push!( rhs, real(rhoEnd[initial,initial]) )

    push!( labels, "intermediate  '" * join([space.states[m].notation for m in intermediates], " / ") * "'" )
    push!( lhs, sum( real(rho0[m,m]) + yieldIn(m) - yieldOut(m)  for m in intermediates ) + nPump - nStokes )
    push!( rhs, sum( real(rhoEnd[m,m])  for m in intermediates ) )

    push!( labels, "target        '" * space.states[target].notation * "'" )
    push!( lhs, real(rho0[target,target]) + nStokes + yieldIn(target) - yieldOut(target) )
    push!( rhs, real(rhoEnd[target,target]) )

    return( (labels, lhs, rhs) )
end
