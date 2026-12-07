
"""
`Liouville.buildProbePulse(scheme::Liouville.TransientAbsorptionScheme, omegaEv::Float64, delayFs::Float64,
                           pumpPeak::Float64)`
    ... builds the one probe pulse of a single scan point, at the given photon energy in eV and the given delay in fs
        behind `pumpPeak` (in atomic units of time). A `probe::Pulse.GaussianSimplified` is returned.

        IT GOES THROUGH `Pulse.FelPulse` AND `Pulse.convertPulse` RATHER THAN BEING ASSEMBLED HERE, so that the probe's
        amplitude is formed by the ONE relation between an intensity and a field that the package now carries, and so
        that a scan point is built by exactly the route a user's own pulse would take. Assembling a
        `Pulse.GaussianSimplified` directly would mean writing `sqrt(I)/omega` out again in a third place.
"""
function buildProbePulse(scheme::Liouville.TransientAbsorptionScheme, omegaEv::Float64, delayFs::Float64,
                         pumpPeak::Float64)
    omegaEv > 0.  ||  error("Liouville.buildProbePulse(): a probe energy of $omegaEv eV is not a photon energy.")
    scheme.probeFwhm > 0.  ||
        error("Liouville.buildProbePulse(): probeFwhm = $(scheme.probeFwhm) fs must be positive; it sets both the "  *
              "duration of the probe and the spectral resolution of the whole scan.")
    scheme.probeIntensity > 0.  ||
        error("Liouville.buildProbePulse(): probeIntensity = $(scheme.probeIntensity) W/cm^2 must be positive. A "  *
              "probe of zero intensity absorbs nothing and the map would be identically zero.")
    perAu  = Defaults.convertUnits("time: from atomic to sec", 1.0)
    delay  = pumpPeak + delayFs * 1.0e-15 / perAu
    delayF = delay * perAu * 1.0e15

    return( Pulse.convertPulse( Pulse.FelPulse("GaussianSimplified", omegaEv, scheme.probeIntensity,
                                               scheme.probeFwhm, delayF, 0.) ) )
end


"""
`Liouville.displayTransientMap(stream::IO, scheme::Liouville.TransientAbsorptionScheme, space::Liouville.LevelSpace,
                               absorbed::Array{Float64,2}, reference::Array{Float64,2},
                               populations::Array{Float64,3})`
    ... prints the transient-absorption map: for every delay, one row per probe energy giving the probe absorption with
        the pump, without it, and the difference, together with the populations at the moment the probe arrives.
        Nothing is returned.

        THE POPULATIONS ARE PRINTED BESIDE THE SIGNAL BECAUSE THAT IS HOW THE MAP IS READ. In the weak-probe limit the
        absorption on a pair is proportional to the population DIFFERENCE across it, so a feature in the difference
        column has a reading on the diagonal: a negative difference where the lower state was depleted, a positive one
        where an upper state was filled. Printing only the signal would leave a reader with a number and no way to say
        which of the two it is.
"""
function displayTransientMap(stream::IO, scheme::Liouville.TransientAbsorptionScheme, space::Liouville.LevelSpace,
                             absorbed::Array{Float64,2}, reference::Array{Float64,2},
                             populations::Array{Float64,3})
    atomic = [ st  for st in space.states  if !st.isLoss ]
    nx     = 76 + 14 * length(atomic)
    println(stream, " ")
    println(stream, "  Transient-absorption map:  probe photons ABSORBED per atom, pumped against unpumped.")
    for  (d, delay)  in  enumerate(scheme.probeDelays)
        println(stream, " ")
        @printf(stream, "  probe delayed by %+.1f fs behind the pump:\n", delay)
        println(stream, "  ", TableStrings.hLine(nx))
        sa = "  " * TableStrings.center(16, "probe [eV]"; na=2) * TableStrings.center(18, "with pump"; na=2) *
                    TableStrings.center(18, "no pump"; na=2)    * TableStrings.center(18, "difference"; na=2)
        for  st  in  atomic    sa = sa * TableStrings.center(12, st.notation; na=2)    end
        println(stream, sa);    println(stream, "  ", TableStrings.hLine(nx))
        for  (k, energy)  in  enumerate(scheme.probeEnergies)
            sa = "  " * TableStrings.center(16, @sprintf("%.5f", energy); na=2) *
                        TableStrings.center(18, @sprintf("%+.6e", absorbed[d,k]); na=2) *
                        TableStrings.center(18, @sprintf("%+.6e", reference[d,k]); na=2) *
                        TableStrings.center(18, @sprintf("%+.3e", absorbed[d,k] - reference[d,k]); na=2)
            for  st  in  atomic
                sa = sa * TableStrings.center(12, @sprintf("%.4f", populations[d,k,st.index]); na=2)
            end
            println(stream, sa)
        end
        println(stream, "  ", TableStrings.hLine(nx))
    end
    println(stream, "\n     + ABSORBED is positive;  a negative entry is net stimulated emission into the probe.")
    println(stream,   "     + the populations are those of the PUMPED run at the probe's own peak, which is the")
    println(stream,   "       unperturbed state only because the probe is weak -- that is the limit this scheme is for.")
    println(stream,   "     + the difference column is the SIGNAL. It is identically zero when the pump is silent, and")
    println(stream,   "       with it the map is a statement about the diagonal at one instant, nothing more.")

    return( nothing )
end


"""
`Liouville.perform(scheme::Liouville.TransientAbsorptionScheme, computation::Liouville.Computation; output::Bool=true)`
    ... carries out a transient-absorption computation: it builds the level space, the couplings and the relaxation once,
        then for every delay and every probe energy propagates the density matrix twice -- with the pump and with the
        pump silenced -- and reads the probe's absorption off each. For `output = true` a `results::Dict{String,Any}` is
        returned carrying the three maps and the populations; otherwise nothing.

        THE COST IS TWO PROPAGATIONS PER SCAN POINT AND THAT IS NOT AN IMPLEMENTATION CHOICE. A transient-absorption
        signal IS a difference: the absolute absorption is dominated by the unpumped line, and what an experiment
        records is what the pump changed. The unpumped run cannot be done once for the whole map either, since it shares
        the window, the step and the frame of the point it belongs to -- a reference computed on a different grid is not
        a reference.

        AND THE SPECTRUM IS BUILT BY SCANNING, NOT BY TRANSFORMING. The honest alternative would be one run with a
        broadband probe and a Fourier transform of the induced dipole, which is what `Liouville.dipoleSpectrum` exists
        for -- but a broadband pulse has no single carrier, so it cannot be carried in a rotating frame, and without the
        frame an optical carrier has to be stepped through cycle by cycle. One narrowband propagation per energy is the
        price of keeping the frame, and `Liouville.requireFrameCompleteness` is what stops the frame from being kept
        where it does not apply.
"""
function  perform(scheme::Liouville.TransientAbsorptionScheme, computation::Liouville.Computation; output::Bool=true)
    if  output    results = Dict{String, Any}()    else    results = nothing    end

    println("")
    printstyled("Liouville.perform(): a transient-absorption computation starts now ... \n", color=:light_green)
    printstyled("-------------------------------------------------------------------- \n", color=:light_green)

    pumps = Pulse.AbstractPulse[]
    for  pulse  in  computation.pulses
        if      typeof(pulse) == Pulse.GaussianSimplified     push!(pumps, pulse)
        elseif  typeof(pulse) == Pulse.FelPulse               push!(pumps, Pulse.convertPulse(pulse))
        else    error("Liouville.perform(): the pulse $pulse is of no type this scheme can use. Give a "  *
                      "Pulse.FelPulse in experimental units or a Pulse.GaussianSimplified in atomic ones.")
        end
    end
    isempty(pumps)  &&  error("Liouville.perform(): a TransientAbsorptionScheme needs at least one PUMP pulse in "   *
                              "computation.pulses. The probe is not given there -- it is built from the scheme's "   *
                              "own probeEnergies, probeIntensity, probeFwhm and probeDelays, because it is a scan "  *
                              "and not a pulse.")
    isempty(scheme.probeEnergies)  &&  error("Liouville.perform(): probeEnergies is empty, so there is no spectrum "  *
                                             "to scan and nothing for the probe to measure.")
    isempty(scheme.probeDelays)    &&  error("Liouville.perform(): probeDelays is empty. Give at least one delay, "  *
                                             "0.0 for a probe coincident with the pump.")

    multiplet = SelfConsistent.performSCF(computation.refConfigs, computation.nuclearModel, computation.grid,
                                          computation.asfSettings)
    space = Liouville.buildLevelSpace(multiplet, scheme.levelSelection, scheme.levelNotations)
    cm    = Liouville.buildCouplingMatrix(space, computation.grid, scheme.gauge)
    dim   = Liouville.dimension(space)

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

    1 <= scheme.initialState <= dim  ||
        error("Liouville.perform(): initialState = $(scheme.initialState) is not a position in a level space of "  *
              "dimension $dim. It indexes the SPACE -- a position in levelNotations -- not the multiplet.")
    space.states[scheme.initialState].isLoss  &&
        error("Liouville.perform(): initialState = $(scheme.initialState) is the LOSS state, which carries no atomic "  *
              "level. Population cannot start outside the described system.")
    rho0 = zeros(ComplexF64, dim, dim);    rho0[scheme.initialState, scheme.initialState] = 1.0 + 0.0im

    Liouville.displayLevelSpace(stdout, space)
    Liouville.reportRelaxation(stdout, space, relax)
    pumpPeak = sum( getproperty(p, :timeDelay)  for p in pumps ) / length(pumps)
    nd       = length(scheme.probeDelays);    nk = length(scheme.probeEnergies)
    absorbed  = zeros(nd, nk);    reference = zeros(nd, nk);    populations = zeros(nd, nk, dim)
    println(" ")
    @printf("  %d delay(s) x %d probe energ(ies) = %d scan points, two propagations each.\n", nd, nk, nd*nk)
    @printf("  Probe:  %.4e W/cm^2, %.2f fs fwhm, i.e. a spectral width near %.5f eV.\n",
            scheme.probeIntensity, scheme.probeFwhm, 0.4413 * 4.135667e-15 * 1.0e15 / scheme.probeFwhm)

    for  (d, delay)  in  enumerate(scheme.probeDelays),  (k, energy)  in  enumerate(scheme.probeEnergies)
        probe = Liouville.buildProbePulse(scheme, energy, delay, pumpPeak)
        aOn, aOff, pops = Liouville.transientPoint(scheme, space, cm, relax, pumps, probe, rho0, d == 1 && k == 1)
        absorbed[d,k] = aOn;    reference[d,k] = aOff;    populations[d,k,:] = pops
    end

    Liouville.displayTransientMap(stdout, scheme, space, absorbed, reference, populations)

    if  output
        results["level space"]      = space
        results["coupling matrix"]  = cm
        results["relaxation"]       = relax
        results["absorbed"]         = absorbed
        results["reference"]        = reference
        results["signal"]           = absorbed .- reference
        results["populations"]      = populations
        results["probe energies"]   = scheme.probeEnergies
        results["probe delays"]     = scheme.probeDelays
        results["pumps"]            = pumps
    end

    println("\n> Transient-absorption computation complete ...")
    Defaults.warn(PrintWarnings())
    Defaults.warn(ResetWarnings())

    return( results )
end


"""
`Liouville.transientPoint(scheme::Liouville.TransientAbsorptionScheme, space::Liouville.LevelSpace,
                          cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                          pumps::Vector{Pulse.AbstractPulse}, probe::Pulse.GaussianSimplified,
                          rho0::Array{ComplexF64,2}, report::Bool)`
    ... carries out the two propagations of ONE scan point -- with the pump and with the pump silenced -- and reads the
        probe's absorption off each. An `(absorbed, reference, populations)::Tuple{Float64,Float64,Array{Float64,1}}` is
        returned: the probe photons absorbed per atom in the two runs, and the diagonal of the pumped density matrix at
        the probe's own peak. With `report = true` the frame, the field regime and the completeness check are printed,
        which is meant for the first point of a scan only.

        THE PROBE IS THE LAST PULSE OF THE SEQUENCE, AND ITS INDEX IS USED TO READ THE ABSORPTION, so the order matters
        and is fixed here rather than left to the caller. `Liouville.photonYield` returns photons ADDED to each pulse, so
        the absorption is its negative -- a positive absorption means the probe lost photons to the atom.

        THE POPULATIONS ARE TAKEN AT THE STORED TIME NEAREST THE PROBE'S PEAK, not at the end of the window. What the
        probe measures is the state of the system while it is there, and by the end of a long window that state has
        decayed further; reading the final diagonal would compare a signal with a population it never saw.
"""
function transientPoint(scheme::Liouville.TransientAbsorptionScheme, space::Liouville.LevelSpace,
                        cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                        pumps::Vector{Pulse.AbstractPulse}, probe::Pulse.GaussianSimplified,
                        rho0::Array{ComplexF64,2}, report::Bool)
    pulses = Pulse.AbstractPulse[];    append!(pulses, pumps);    push!(pulses, probe)
    probeIdx = length(pulses)
    frame    = Liouville.buildRotatingFrame(space, cm, pulses)
    tol      = scheme.spuriousTolerance > 0. ? scheme.spuriousTolerance : 1.0e-2
    quiet    = Pulse.AbstractPulse[]
    for  (p, pulse)  in  enumerate(pulses)
        push!( quiet, p == probeIdx ? pulse : Liouville.silencePulses(Pulse.AbstractPulse[pulse])[1] )
    end

    tStart, tStop = Liouville.determineTimeWindow(scheme, pulses)
    ppp           = scheme.pointsPerPeriod > 0 ? scheme.pointsPerPeriod : 40
    peakField     = maximum( Liouville.determineLightField(pulses, getproperty(p, :timeDelay))  for p in pulses )
    dt            = min( Liouville.suggestTimeStep(space, cm, frame, peakField; pointsPerPeriod=ppp),
                         Liouville.envelopeTimeStep(pulses, ppp) )
    if  report
        Liouville.reportRotatingFrame(stdout, space, frame)
        Liouville.reportFieldRegime(stdout, space, cm, relax, frame, peakField)
        println(" ")
        @printf("  Window %+.4e ... %+.4e a.u., step %.4e a.u. in %d steps (first scan point).\n",
                tStart, tStop, dt, ceil(Int64, (tStop-tStart)/dt))
    end
    # The completeness check runs at EVERY point, not only the reported one: the frame is rebuilt per point because the
    # probe's carrier moves, so what the frame drops moves with it -- a scan can be safe at one energy and not at the next.
    Liouville.requireFrameCompleteness(report ? stdout : devnull, space, cm, frame, pulses; tolerance=tol)

    onResult  = Liouville.propagate(space, cm, relax, pulses, Liouville.RungeKutta4();
                                    tStart=tStart, tStop=tStop, dt=dt, storeEvery=scheme.storeEvery,
                                    rho0=rho0, frame=frame)
    offResult = Liouville.propagate(space, cm, relax, quiet, Liouville.RungeKutta4();
                                    tStart=tStart, tStop=tStop, dt=dt, storeEvery=scheme.storeEvery,
                                    rho0=rho0, frame=frame)
    aOn  = -Liouville.photonYield(onResult,  space, cm, frame, pulses)[probeIdx]
    aOff = -Liouville.photonYield(offResult, space, cm, frame, quiet)[probeIdx]

    at   = argmin( abs.(onResult.times .- probe.timeDelay) )
    pops = [ real(onResult.matrices[at][i,i])  for i = 1:Liouville.dimension(space) ]

    return( (aOn, aOff, pops) )
end
