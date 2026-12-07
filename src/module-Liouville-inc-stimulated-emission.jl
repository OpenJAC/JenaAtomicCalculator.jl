
"""
`Liouville.convertRatesToAtomic(rates::Array{Float64,1})`
    ... converts a vector of rates given in 1/s into atomic units of inverse time. A `rates::Array{Float64,1}` is
        returned.

        THE SCHEME TAKES ITS RATES IN 1/s AND THE MACHINERY WORKS IN ATOMIC UNITS, and this is the one place the two
        meet. An Auger rate is quoted as 1e14 /s and a lifetime in femtoseconds, so asking a collaborator for atomic
        units of inverse time would be asking them to convert a number they already have -- which is where a factor gets
        lost. `Pulse.FelPulse` makes the same choice for eV, W/cm^2 and fs, and `Pulse.convertPulse` is its counterpart.

        THE INVERSE IS FORMED FROM THE FORWARD CONVERSION ON PURPOSE, AND NOT THROUGH `"rate: to atomic"`. There is no
        `"rate: from 1/s to atomic"` in `Defaults`, and the key that looks like its inverse, `"rate: to atomic"`, means
        "from the PREDEFINED rate unit" -- whichever unit `Defaults.setDefaults` was last told to use. Reaching for it
        here would make the meaning of a number in this scheme depend on a global setting made somewhere else in the
        session, which is the kind of dependence that produces a wrong answer with nothing to show for it. Dividing by
        `convertUnits("rate: from atomic to 1/s", 1.0)` names the unit explicitly and cannot drift; it is the same idiom
        `Pulse.convertPulse` uses for femtoseconds.
"""
function convertRatesToAtomic(rates::Array{Float64,1})
    perSec = Defaults.convertUnits("rate: from atomic to 1/s", 1.0)

    return( [ r / perSec  for r in rates ] )
end


"""
`Liouville.determineTimeWindow(scheme::Liouville.AbstractLiouvilleScheme, pulses::Vector{Pulse.AbstractPulse})`
    ... gives the interval over which the evolution is to be carried out, as a `(tStart, tStop)::Tuple{Float64,Float64}`
        in atomic units. With `scheme.timeWindow > 0` it is that window in femtoseconds, centred on the mean peak of the
        pulses; otherwise it is derived from the pulses themselves, running from 5 fwhm before the earliest peak to
        5 fwhm after the latest.

        IT IS TYPED ON THE ABSTRACT SCHEME AND READS ONE FIELD, `timeWindow`, which every scheme of this module carries
        and which a new one must therefore carry too -- the alternative was one identical copy of this body per scheme,
        which Rule 15 rightly calls a defect. A scheme without that field is refused by name rather than by a
        `FieldError` from somewhere inside.

        THE DERIVED WINDOW IS THE PULSE AND NOT THE LIFETIME, DELIBERATELY. A stimulated-emission run asks what the
        PULSE did, and `Liouville.pulseEnvelope` is already truncated at 5 fwhm where the Gaussian has fallen to 8e-31,
        so nothing of the field is lost. Running on to let the spontaneous decay finish would answer a different
        question and would cost orders of magnitude more steps, since an Auger lifetime is femtoseconds while a
        radiative one is nanoseconds. The control run of `scheme.compareWithoutField` uses the SAME window, which is
        what makes the two comparable.
"""
function determineTimeWindow(scheme::Liouville.AbstractLiouvilleScheme, pulses::Vector{Pulse.AbstractPulse})
    isempty(pulses)  &&  error("Liouville.determineTimeWindow(): no pulse was given, so there is no window to derive "  *
                               "and nothing to drive the evolution.")
    hasproperty(scheme, :timeWindow)  ||
        error("Liouville.determineTimeWindow(): the scheme $(typeof(scheme)) carries no `timeWindow` field, so no "  *
              "window can be read from it. Every scheme of this module is expected to have one, in fs, with 0. "    *
              "meaning that the window is to be derived from the pulses.")
    peaks = Float64[];    widths = Float64[]
    for  pulse  in  pulses
        hasproperty(pulse, :timeDelay) && hasproperty(pulse, :fwhm)  ||
            error("Liouville.determineTimeWindow(): the pulse $pulse carries no timeDelay or fwhm, so no window can be "  *
                  "derived from it. Pulse.convertPulse turns an experimental Pulse.FelPulse into a computational one.")
        push!(peaks, getproperty(pulse, :timeDelay));    push!(widths, getproperty(pulse, :fwhm))
    end
    if  scheme.timeWindow > 0.
        halfWindow = 0.5 * scheme.timeWindow * 1.0e-15 / Defaults.convertUnits("time: from atomic to sec", 1.0)
        centre     = sum(peaks) / length(peaks)
        return( (centre - halfWindow, centre + halfWindow) )
    end

    return( (minimum(peaks .- 5 .* widths), maximum(peaks .+ 5 .* widths)) )
end


"""
`Liouville.envelopeTimeStep(pulses::Vector{Pulse.AbstractPulse}, pointsPerFwhm::Int64)`
    ... gives the largest time step that still places `pointsPerFwhm` points across the NARROWEST pulse envelope in the
        sequence. A `dt::Float64` is returned, in atomic units.

        THIS IS THE CONSTRAINT `Liouville.suggestTimeStep` ADMITS IT DOES NOT CARRY, AND IT IS NOT A THEORETICAL GAP.
        That method resolves the fastest PHASE -- the detuning and the Rabi frequency -- and its own docstring says it
        does not look at the pulse's rise time. In the rotating frame, on resonance, with one pair, the diagonal spread
        is exactly zero and only the Rabi frequency is left: at a weak field that is a very slow scale, so the suggested
        step can be longer than the entire pulse.

        MEASURED, AND IT PRODUCED A NEGATIVE PROBABILITY. Driving Li 2s-2p at 1e-4 of a pi-area over a 5 fs pulse, the
        phase-based step came out at 1.0335e+03 a.u. against a 2.067e+03 a.u. window -- TWO Runge-Kutta steps across the
        whole Gaussian -- and the density matrix came back with a smallest eigenvalue of -3.41e-04. A negative
        eigenvalue is a negative probability, so this is a decidable defect rather than a matter of taste, and
        `Liouville.checkDensityMatrix` saw it at once. The scheme therefore takes the SMALLER of the two steps, and
        reports which of them bound it.
"""
function envelopeTimeStep(pulses::Vector{Pulse.AbstractPulse}, pointsPerFwhm::Int64)
    pointsPerFwhm >= 1  ||  error("Liouville.envelopeTimeStep(): pointsPerFwhm = $pointsPerFwhm must be at least 1.")
    fwhms = [ getproperty(p, :fwhm)  for p in pulses  if hasproperty(p, :fwhm) ]
    isempty(fwhms)  &&  error("Liouville.envelopeTimeStep(): no pulse in the sequence carries an fwhm, so the envelope "  *
                              "sets no constraint on the step. Pulse.convertPulse turns an experimental pulse into a "   *
                              "computational one.")
    all(fwhms .> 0.)  ||  error("Liouville.envelopeTimeStep(): a pulse has fwhm = $(minimum(fwhms)) <= 0, which is not "  *
                                "an envelope the evolution can be stepped across.")

    return( minimum(fwhms) / pointsPerFwhm )
end


"""
`Liouville.silencePulses(pulses::Vector{Pulse.AbstractPulse})`
    ... gives the same pulse sequence with every amplitude set to zero and every other property untouched. A
        `pulses::Vector{Pulse.AbstractPulse}` is returned.

        THE CARRIER IS KEPT, WHICH IS THE WHOLE POINT OF DOING IT THIS WAY. The control run of a
        `Liouville.StimulatedEmissionScheme` has to be the same problem with the light removed, and that means the same
        rotating frame, the same level space, the same window and the same step -- only A0 = 0. Dropping the pulses
        instead would leave no carrier for `Liouville.buildRotatingFrame`, so the control would run in a different frame
        from the thing it is controlling, and the two sets of numbers would not be comparable.
"""
function silencePulses(pulses::Vector{Pulse.AbstractPulse})
    quiet = Pulse.AbstractPulse[]
    for  pulse  in  pulses
        if    typeof(pulse) == Pulse.GaussianSimplified
              push!( quiet, Pulse.GaussianSimplified(pulse.omega, 0., pulse.fwhm, pulse.timeDelay, pulse.energySpread) )
        else  error("Liouville.silencePulses(): the pulse $pulse is not of a computational type this method knows. "  *
                    "Pulse.GaussianSimplified is the only shape implemented.")
        end
    end

    return( quiet )
end


"""
`Liouville.displayStimulatedYields(stream::IO, space::Liouville.LevelSpace, relax::Liouville.Relaxation,
                                   onResult::Liouville.EvolutionResult, offResult::Liouville.EvolutionResult,
                                   onPhotons::Array{Float64,1}, offPhotons::Array{Float64,1})`
    ... prints the yields of the driven run beside those of the field-free control, channel by channel, so that what the
        pulse changed can be read off directly. Nothing is returned.

        THE THIRD COLUMN IS THE RESULT AND THE FIRST TWO ARE ONLY ITS INGREDIENTS. A stimulated photon yield per atom is
        hard to judge in isolation; the DIFFERENCE between driven and undriven over the same window, with the same level
        space and the same rates, is the quantity a collaborator asked for. The control also carries two checks that
        cannot be argued with: its stimulated photon yield must be EXACTLY zero, since a vanishing field builds no
        coherence to interfere with, and its fluorescence must sit at the analytic branching ratio.
"""
function displayStimulatedYields(stream::IO, space::Liouville.LevelSpace, relax::Liouville.Relaxation,
                                 onResult::Liouville.EvolutionResult, offResult::Liouville.EvolutionResult,
                                 onPhotons::Array{Float64,1}, offPhotons::Array{Float64,1})
    nx = 108
    onLab,  onY  = Liouville.channelYields(onResult,  space, relax)
    offLab, offY = Liouville.channelYields(offResult, space, relax)
    println(stream, " ")
    println(stream, "  What the pulse changed -- the driven run beside the field-free control, same window and same rates:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(44, "channel or state"; na=2) * TableStrings.center(18, "with the pulse"; na=2) *
                TableStrings.center(18, "field-free"; na=2)       * TableStrings.center(18, "difference"; na=2)
    println(stream, sa);    println(stream, "  ", TableStrings.hLine(nx))
    for  k = 1:length(onLab)
        println(stream, "  " * TableStrings.center(44, onLab[k]; na=2) *
                               TableStrings.center(18, @sprintf("%.6e", onY[k]); na=2) *
                               TableStrings.center(18, @sprintf("%.6e", offY[k]); na=2) *
                               TableStrings.center(18, @sprintf("%+.3e", onY[k] - offY[k]); na=2))
    end
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, " ")
    for  p = 1:length(onPhotons)
        @printf(stream, "  pulse %d:  net photons ADDED to it = %+.6e per atom   (field-free control %+.3e)\n",
                p, onPhotons[p], offPhotons[p])
    end
    println(stream, "\n     + positive is net stimulated EMISSION into that pulse, i.e. gain;  negative is net absorption.")
    println(stream,   "     + the control MUST read exactly 0, since a vanishing field builds no coherence to interfere with.")
    println(stream,   "     + the yield is PER ATOM and the field is GIVEN:  this is the single-atom half of the problem.")
    println(stream,   "       A gain length, an amplified pulse or a laser needs the medium to act back on the field, which")
    println(stream,   "       is a propagation calculation and a different code.  What JAC supplies is these numbers.")
    @printf(stream, "\n  invariants, driven run:  worst |Tr rho - 1| = %.2e,  non-hermiticity %.2e,  min eigenvalue %.2e\n",
            onResult.worstTrace, onResult.worstHermitian, onResult.worstNegative)
    if  onResult.worstNegative < -1.0e-6  ||  onResult.worstTrace > 1.0e-6
        println(stream, "\n  >>> THESE NUMBERS ARE NOT TRUSTWORTHY. A negative eigenvalue is a NEGATIVE PROBABILITY and a")
        println(stream, "  >>> drifting trace is accumulated step error;  neither is a physical result. The cause is almost")
        println(stream, "  >>> always the time step, so reduce it -- raise the scheme's pointsPerPeriod -- and run again")
        println(stream, "  >>> until both figures sit at round-off. Do not quote a yield from a run that prints this.")
    end

    return( nothing )
end


"""
`Liouville.perform(scheme::Liouville.StimulatedEmissionScheme, computation::Liouville.Computation; output::Bool=true)`
    ... carries out a stimulated-emission computation: it builds the level space, the couplings, the relaxation and the
        rotating frame, propagates the density matrix from an already-excited initial state through the pulse, and -- unless
        the scheme says otherwise -- repeats the whole thing with the pulse silenced as a control. For `output = true` a
        `results::Dict{String,Any}` is returned whose keys reach every intermediate; otherwise nothing.

        IT ASSEMBLES PARTS THAT WERE EACH VERIFIED SEPARATELY AND ADDS NO PHYSICS OF ITS OWN, which is deliberate: the
        coupling comes from the Einstein A through `Liouville.lineStrength` and the M-average that
        `examples/example-La.jl` branch (f) pinned against the oscillator strength; the frame from
        `Liouville.buildRotatingFrame`, whose references are fixed rather than chosen; the step from the frame-aware
        `Liouville.suggestTimeStep`, without which an X-ray carrier would make the run as expensive as no frame at all;
        and the observables from `Liouville.photonYield`, which counts photons per pulse rather than an energy.

        WHAT THE CALLER MUST SUPPLY AND JAC CANNOT COMPUTE HERE is the loss out of the level space -- autoionization,
        photoionization in the same pulse, decay to levels left unselected. For an inner-shell excited level at an FEL
        that is usually the DOMINANT term, since Auger decay runs at femtosecond rates against nanosecond radiative
        ones, so a scheme left with `lossRates` empty is modelling a long-lived state and should say so on purpose.
        `Liouville.reportRelaxation` prints the computed and the supplied rates apart for exactly this reason.
"""
function  perform(scheme::Liouville.StimulatedEmissionScheme, computation::Liouville.Computation; output::Bool=true)
    if  output    results = Dict{String, Any}()    else    results = nothing    end

    println("")
    printstyled("Liouville.perform(): a stimulated-emission computation starts now ... \n", color=:light_green)
    printstyled("------------------------------------------------------------------- \n", color=:light_green)

    pulses = Pulse.AbstractPulse[]
    for  pulse  in  computation.pulses
        if      typeof(pulse) == Pulse.GaussianSimplified     push!(pulses, pulse)
        elseif  typeof(pulse) == Pulse.FelPulse               push!(pulses, Pulse.convertPulse(pulse))
        else    error("Liouville.perform(): the pulse $pulse is of no type this scheme can use. Give a "  *
                      "Pulse.FelPulse in experimental units or a Pulse.GaussianSimplified in atomic ones.")
        end
    end
    isempty(pulses)  &&  error("Liouville.perform(): a StimulatedEmissionScheme needs at least one pulse; with none "  *
                               "there is nothing to stimulate the emission and the run would be a decay calculation.")

    multiplet = SelfConsistent.performSCF(computation.refConfigs, computation.nuclearModel, computation.grid,
                                          computation.asfSettings)
    space = Liouville.buildLevelSpace(multiplet, scheme.levelSelection, scheme.levelNotations)
    cm    = Liouville.buildCouplingMatrix(space, computation.grid, scheme.gauge)
    dim   = Liouville.dimension(space)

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

    1 <= scheme.initialState <= dim  ||
        error("Liouville.perform(): initialState = $(scheme.initialState) is not a position in a level space of "  *
              "dimension $dim. It indexes the SPACE -- a position in levelNotations -- not the multiplet.")
    space.states[scheme.initialState].isLoss  &&
        error("Liouville.perform(): initialState = $(scheme.initialState) is the LOSS state, which carries no atomic "  *
              "level. Population cannot start outside the described system.")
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
    @printf("  Population starts entirely in '%s'.\n", space.states[scheme.initialState].notation)

    onResult  = Liouville.propagate(space, cm, relax, pulses, Liouville.RungeKutta4();
                                    tStart=tStart, tStop=tStop, dt=dt, storeEvery=scheme.storeEvery,
                                    rho0=rho0, frame=frame)
    onPhotons = Liouville.photonYield(onResult, space, cm, frame, pulses)

    if  scheme.compareWithoutField
        quiet      = Liouville.silencePulses(pulses)
        offResult  = Liouville.propagate(space, cm, relax, quiet, Liouville.RungeKutta4();
                                         tStart=tStart, tStop=tStop, dt=dt, storeEvery=scheme.storeEvery,
                                         rho0=rho0, frame=frame)
        offPhotons = Liouville.photonYield(offResult, space, cm, frame, quiet)
        Liouville.displayStimulatedYields(stdout, space, relax, onResult, offResult, onPhotons, offPhotons)
    else
        offResult = onResult;    offPhotons = zeros(length(pulses))
        Liouville.reportObservables(stdout, onResult, space, cm, relax, pulses, frame.frequencies[1,2])
        println("\n  NO FIELD-FREE CONTROL WAS RUN (compareWithoutField = false), so the yields above stand alone and")
        println("  the two checks the control carries -- a vanishing stimulated yield and the analytic branching -- were")
        println("  not made. The difference the pulse makes cannot be read off a single run.")
    end

    if  output
        results["level space"]        = space
        results["coupling matrix"]    = cm
        results["relaxation"]         = relax
        results["rotating frame"]     = frame
        results["evolution"]          = onResult
        results["photon yields"]      = onPhotons
        results["field-free control"] = scheme.compareWithoutField ? offResult  : nothing
        results["field-free photons"] = scheme.compareWithoutField ? offPhotons : nothing
        results["pulses"]             = pulses
    end

    println("\n> Stimulated-emission computation complete ...")
    Defaults.warn(PrintWarnings())
    Defaults.warn(ResetWarnings())

    return( results )
end
