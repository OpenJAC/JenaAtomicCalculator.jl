
"""
`struct  Liouville.RungeKutta4   <:  Liouville.AbstractEvolutionApproach`
    ... to integrate the Lindblad equation by the classical fourth-order Runge-Kutta rule on a fixed time step. It is chosen
        as the default here for a specific reason rather than for its order: it needs no matrix exponential and no
        factorisation, so the right-hand side stays readable, and its error shows up as a drift of the trace -- which
        Liouville.checkDensityMatrix measures, so the integrator is checked by the physics rather than by an error estimate
        of its own.
"""
struct   RungeKutta4   <:  Liouville.AbstractEvolutionApproach   end


"""
`struct  Liouville.EvolutionResult`
    ... collects what one evolution produced: the density matrix at every stored time, and the worst violation of each
        invariant seen along the way.

    + times            ::Array{Float64,1}                   ... the stored times in a.u.
    + matrices         ::Array{Array{ComplexF64,2},1}       ... the density matrix at each stored time.
    + worstTrace       ::Float64                            ... largest |Tr rho - 1| over the whole evolution.
    + worstHermitian   ::Float64                            ... largest |rho - rho^dagger| element over the whole evolution.
    + worstNegative    ::Float64                            ... most negative eigenvalue of rho seen; 0 if none was negative.
"""
struct  EvolutionResult
    times              ::Array{Float64,1}
    matrices           ::Array{Array{ComplexF64,2},1}
    worstTrace         ::Float64
    worstHermitian     ::Float64
    worstNegative      ::Float64
end


function Base.show(io::IO, r::Liouville.EvolutionResult)
    println(io, "EvolutionResult over $(length(r.times)) stored time(s), t = $(isempty(r.times) ? "--" : r.times[1]) ... "  *
                "$(isempty(r.times) ? "--" : r.times[end]) a.u.")
    println(io, "   worst |Tr rho - 1|      = $(r.worstTrace)")
    println(io, "   worst non-hermiticity   = $(r.worstHermitian)")
    println(io, "   most negative eigenvalue= $(r.worstNegative)")
end


"""
`struct  Liouville.RotatingFrame`
    ... defines the rotating frame in which a near-resonant evolution is carried out: for each state of the level space,
        the reference energy that is subtracted from its diagonal, and for each coupled pair, which pulse drives it.

        WHAT A ROTATING FRAME IS FOR, in one sentence: it removes the optical carrier from the problem. In the laboratory
        frame the field oscillates at omega and the coherences at the transition energy, so an integrator has to resolve
        2pi/omega -- for a soft X-ray at 890 eV that is 0.19 a.u. of time against a pulse of 351, some 1800 optical cycles,
        every one of which must be stepped through for a result that depends only on their DIFFERENCE. Transforming by
        U(t) = exp(i W t) with W diagonal leaves the slowly varying part: each state's diagonal becomes its energy MINUS
        its reference, so a resonant pair sits at zero, and the counter-rotating term of the coupling averages away.

    + references        ::Array{Float64,1}   ... reference energy w_i subtracted from state i, in Hartree.
    + drivenBy          ::Array{Int64,2}     ... drivenBy[i,j] = index of the pulse driving the pair, 0 if undriven.
    + frequencies       ::Array{Float64,2}   ... frequencies[i,j] = carrier of that pulse in Hartree, 0 if undriven.
    + worstLoopResidual ::Float64            ... largest |w_u - w_l - omega| over the couplings NOT used to build the tree.
"""
struct  RotatingFrame
    references          ::Array{Float64,1}
    drivenBy            ::Array{Int64,2}
    frequencies         ::Array{Float64,2}
    worstLoopResidual   ::Float64
end


"""
`Liouville.RotatingFrame()`  ... constructor for an 'empty' instance of Liouville.RotatingFrame. A
        `frame::Liouville.RotatingFrame` is returned.
"""
function RotatingFrame()
    RotatingFrame( Float64[], zeros(Int64,0,0), zeros(0,0), 0. )
end


function Base.show(io::IO, frame::Liouville.RotatingFrame)
    println(io, "RotatingFrame over $(length(frame.references)) state(s), $(count(!iszero, frame.drivenBy) >> 1) driven "  *
                "pair(s), worst loop residual $(frame.worstLoopResidual) Ha")
end


"""
`Liouville.initialDensityMatrix(space::Liouville.LevelSpace)`
    ... gives the density matrix at t = 0, with the whole population in the lowest-lying atomic state of the space and no
        coherence anywhere. A `rho::Array{ComplexF64,2}` is returned.

        THE LOSS STATE IS NEVER THE STARTING STATE even if it happens to sort lowest, since it carries no level and its
        energy field is meaningless; only atomic states are considered here.
"""
function initialDensityMatrix(space::Liouville.LevelSpace)
    dim = Liouville.dimension(space);    rho = zeros(ComplexF64, dim, dim)
    atomic = filter(st -> !st.isLoss, space.states)
    isempty(atomic)  &&  error("Liouville.initialDensityMatrix(): the level space holds no atomic state at all.")
    lowest = atomic[ argmin( [st.level.energy  for st in atomic] ) ]
    rho[lowest.index, lowest.index] = 1.0 + 0.0im

    return( rho )
end


"""
`Liouville.relativeEnergies(space::Liouville.LevelSpace)`
    ... gives the level energies measured from the lowest atomic state of the space, in Hartree, which is what the
        Hamiltonian's diagonal has to carry. An `energies::Array{Float64,1}` is returned, with 0 in the loss state's entry.

        THIS IS A NUMERICAL NECESSITY AND NOT A COSMETIC CHOICE. The absolute total energy of a level is large and common to
        every state -- around -7.4 Ha even for lithium, and hundreds of Hartree for a heavy ion -- so putting it on the
        diagonal makes every coherence rotate at that absolute rate. The physics depends only on DIFFERENCES, so the common
        part is pure overhead: it would force a step small enough to resolve a phase that cancels out of every observable,
        and the integrator would spend all its accuracy there. Subtracting the lowest energy removes it exactly.
"""
function relativeEnergies(space::Liouville.LevelSpace)
    dim    = Liouville.dimension(space);    energies = zeros(dim)
    atomic = filter(st -> !st.isLoss, space.states)
    eMin   = minimum( st.level.energy  for st in atomic )
    for  st  in  space.states
        energies[st.index] = st.isLoss ? 0. : st.level.energy - eMin
    end

    return( energies )
end


"""
`Liouville.suggestTimeStep(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, fieldAmplitude::Float64;
                           pointsPerPeriod::Int64=40)`
    ... suggests a time step in a.u. that resolves the fastest phase the evolution contains, i.e. the larger of the biggest
        level splitting and the biggest Rabi frequency at the given peak field. A `dt::Float64` is returned.

        IT IS A SUGGESTION AND NOT A GUARANTEE, and the honest statement of what it misses belongs here: it looks at the
        splittings and the Rabi frequency, and it does NOT look at the pulse's own rise time. A pulse much shorter than the
        inverse splitting is sampled too coarsely by this estimate, so a caller with a very short pulse should also demand
        several points across the envelope. Run the evolution twice at dt and dt/2 and compare; if the two disagree the step
        was too large, whatever this method said.
"""
function suggestTimeStep(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, fieldAmplitude::Float64;
                         pointsPerPeriod::Int64=40)
    energies = Liouville.relativeEnergies(space)
    maxSplit = maximum(energies) - minimum(energies)
    maxRabi  = maximum(abs, cm.dipoles) * abs(fieldAmplitude)
    fastest  = max(maxSplit, maxRabi)
    fastest > 0.  ||  error("Liouville.suggestTimeStep(): neither a level splitting nor a coupling is non-zero, so there is "  *
                            "no time scale to resolve and nothing evolves.")

    return( 2pi / (fastest * pointsPerPeriod) )
end


"""
`Liouville.suggestTimeStep(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                           fieldAmplitude::Float64; pointsPerPeriod::Int64=40)`
    ... suggests a time step in a.u. for an evolution carried out in the GIVEN ROTATING FRAME, i.e. the larger of the
        biggest spread of the frame's own diagonal and the biggest Rabi frequency at the given peak field. A
        `dt::Float64` is returned.

        THIS OVERLOAD IS NOT A CONVENIENCE -- WITHOUT IT THE ROTATING FRAME BUYS NOTHING. The lab-frame method of the
        same name takes the biggest LEVEL SPLITTING as the fastest phase, which is right there and catastrophically wrong
        here: the frame's whole purpose is that the splitting has been removed from the diagonal and replaced by a
        detuning. For an inner-shell transition at 890 eV the two differ by the full carrier, so the lab-frame estimate
        asks for a step some 1800 times smaller than the physics needs, and a scheme built on it would be exactly as
        expensive as the frame was introduced to avoid.

        WHAT IT WOULD MISS is what the lab-frame method misses, and one thing more. It still does not look at the pulse's
        RISE TIME, so a pulse short against the inverse detuning is sampled too coarsely by this estimate. And it reads
        the frame's diagonal as it stands, so an atomic state that NO pulse drives keeps its bare energy there and
        contributes its full splitting -- correctly, since such a state really does oscillate that fast, but it means a
        level space carrying one undriven high-lying level costs the same step as no frame at all. Run at dt and dt/2 and
        compare; if the two disagree the step was too large, whatever this method said.
"""
function suggestTimeStep(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                         fieldAmplitude::Float64; pointsPerPeriod::Int64=40)
    dim = Liouville.dimension(space)
    length(frame.references) == dim  ||
        error("Liouville.suggestTimeStep(): the frame carries $(length(frame.references)) reference(s) for a level space "  *
              "of dimension $dim; it was built over a different space.")
    diagonal = Liouville.relativeEnergies(space) .- frame.references
    maxSplit = maximum(diagonal) - minimum(diagonal)
    maxRabi  = maximum(abs, cm.dipoles) * abs(fieldAmplitude)
    fastest  = max(maxSplit, maxRabi)
    fastest > 0.  ||  error("Liouville.suggestTimeStep(): in this frame neither a detuning nor a coupling is non-zero, so "  *
                            "there is no time scale to resolve and nothing evolves. A single pair driven exactly on "       *
                            "resonance at zero field is the case that reaches this.")

    return( 2pi / (fastest * pointsPerPeriod) )
end


"""
`Liouville.suggestTimeStep(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                           pulses::Vector{Pulse.AbstractPulse}; pointsPerPeriod::Int64=40)`
    ... suggests a time step in a.u. for an evolution in the given rotating frame driven by the given PULSES, i.e. the
        step of the field-amplitude method of the same name, further restricted so that the fastest structure any
        pulse carries IN ITS OWN ENVELOPE is resolved as well. A `dt::Float64` is returned.

        IT EXISTS BECAUSE `Pulse.PartiallyCoherent` PUTS A FAST TIMESCALE WHERE THE OTHER METHODS DO NOT LOOK, and that
        is the one shape for which the omission is not small. The field-amplitude methods see detunings and Rabi
        frequencies; both are properties of the ATOM in the field, and for a transform-limited pulse the envelope is
        slower than either, so nothing is missed. A partially coherent envelope is not: it varies on 1/energySpread,
        which at an FEL spread of 8.5 eV against a detuning spread near 0.3 eV is some thirty times faster than
        anything the atom does. A step chosen without it integrates a pulse it is not resolving, and the result is
        wrong smoothly -- no warning, no instability, just an amplitude that has averaged away the very coherence the
        shape was introduced to carry.

        THE RESTRICTION IS READ FROM THE STORED MODES RATHER THAN FROM `energySpread`, which is deliberate: the modes
        are what the envelope is actually built from, so this bounds the realization in hand instead of the
        distribution it was drawn from. A pulse carrying no modes -- every other shape -- restricts nothing, and the
        step is then exactly what the field-amplitude method returned.

        WHAT IT STILL DOES NOT CARRY is the rise time of the Gaussian itself, as the field-amplitude overload admits.
        Run at dt and dt/2 and compare; if the two disagree the step was too large, whatever this method said.
"""
function suggestTimeStep(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                         pulses::Vector{Pulse.AbstractPulse}; pointsPerPeriod::Int64=40)
    isempty(pulses)  &&  error("Liouville.suggestTimeStep(): no pulse was given, so there is no field and no envelope "  *
                               "to resolve. Use the field-amplitude method of the same name for a constant field.")
    peak    = maximum( Liouville.peakField(pulse)  for pulse in pulses )
    dt      = Liouville.suggestTimeStep(space, cm, frame, peak; pointsPerPeriod=pointsPerPeriod)
    fastest = 0.
    for  pulse  in  pulses
        hasproperty(pulse, :modeOffsets)  &&  !isempty(pulse.modeOffsets)  &&
            (fastest = max(fastest, maximum(abs, pulse.modeOffsets)))
    end
    fastest > 0.  &&  (dt = min(dt, 2pi / (fastest * pointsPerPeriod)))

    return( dt )
end


"""
`Liouville.reportFieldRegime(stream::IO, space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix,
                             relax::Liouville.Relaxation, frame::Liouville.RotatingFrame, fieldAmplitude::Float64)`
    ... as the lab-frame method of the same name, but with the DETUNING column taken from the given rotating frame rather
        than from the transition energy. Nothing is returned.

        AND THAT COLUMN IS THE WHOLE DIFFERENCE, which is worth saying because the two tables can disagree by orders of
        magnitude for the same field. The lab-frame table compares the Rabi frequency against the full transition energy,
        which for a near-resonant pulse is not the quantity that decides anything: a pair driven ON resonance has a
        detuning of ZERO there, so the Rabi frequency has only the DAMPING left to beat before the population oscillates
        instead of relaxing. That is why a near-resonant FEL pulse leaves the rate regime at an intensity far below what
        the lab-frame comparison suggests, and reading the wrong table is a way to conclude that a rate description is
        safe when it is not.
"""
function reportFieldRegime(stream::IO, space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix,
                           relax::Liouville.Relaxation, frame::Liouville.RotatingFrame, fieldAmplitude::Float64)
    nx = 118
    println(stream, " ")
    println(stream, "  Which description of stimulated absorption/emission is admissible at a field amplitude of "  *
                    "$(fieldAmplitude) a.u., IN THE ROTATING FRAME:")
    println(stream, "\n     + a RATE (Einstein B, a cross section) is admissible only while Omega << detuning AND Omega << damping.")
    println(stream,   "     + the detuning here is omega - (E_u - E_l), NOT the transition energy:  on resonance it is ZERO,")
    println(stream,   "       so the Rabi frequency has only the DAMPING left to beat.")
    println(stream,   "     + this compares RATES at one field amplitude;  it does NOT look at the pulse DURATION.")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(26, "pair"; na=2)            * TableStrings.center(18, "Omega [a.u.]"; na=2) *
                TableStrings.center(18, "detuning [a.u.]"; na=2) * TableStrings.center(18, "damping [a.u.]"; na=2) *
                TableStrings.center(26, "verdict"; na=2)
    println(stream, sa);    println(stream, "  ", TableStrings.hLine(nx))

    dim = Liouville.dimension(space)
    for  i = 1:dim,  j = 1:dim
        i < j  &&  cm.dipoles[i,j] != 0.  ||  continue
        omegaR  = Liouville.rabiFrequency(cm, i, j, fieldAmplitude)
        detune  = frame.drivenBy[i,j] == 0 ? abs(Liouville.transitionEnergy(space, j, i)) :
                  abs( frame.frequencies[i,j] - abs(Liouville.transitionEnergy(space, j, i)) )
        damping = Liouville.coherenceDamping(relax, i, j)
        scale   = max(detune, damping)
        verdict = scale == 0.            ?  "no scale to compare to"  :
                  abs(omegaR) < 0.1scale ?  "rate regime"             :
                  abs(omegaR) < scale    ?  "MARGINAL -- use the dm"  :  "STRONG -- dm required"
        sa = "  " * TableStrings.center(26, space.states[i].notation * " - " * space.states[j].notation; na=2) *
                    TableStrings.center(18, @sprintf("%.4e", abs(omegaR)); na=2)  *
                    TableStrings.center(18, @sprintf("%.4e", detune); na=2)       *
                    TableStrings.center(18, @sprintf("%.4e", damping); na=2)      *
                    TableStrings.center(26, verdict; na=2)
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`Liouville.hamiltonian(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, fieldAmplitude::Float64)`
    ... gives the total Hamiltonian at one instant: the relative level energies on the diagonal and the dipole interaction
        -d E off it. A `hm::Array{ComplexF64,2}` is returned.

        THE SIGN AND THE SHAPE ARE THE WHOLE CONTENT OF 'STIMULATED ABSORPTION AND EMISSION'. There is ONE off-diagonal
        element per pair, and it drives the pair in both directions: upward from the lower state and downward from the
        upper. Absorption and stimulated emission are not two processes with two matrix elements here -- they are the two
        directions of one coupling, which is why they share a line strength and why detailed balance holds by construction
        rather than by arrangement.
"""
function hamiltonian(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, fieldAmplitude::Float64)
    dim = Liouville.dimension(space);    hm = zeros(ComplexF64, dim, dim)
    energies = Liouville.relativeEnergies(space)
    for  i = 1:dim   hm[i,i] = energies[i]   end
    for  i = 1:dim,  j = 1:dim
        i == j  &&  continue
        hm[i,j] = -cm.dipoles[i,j] * fieldAmplitude
    end

    return( hm )
end


"""
`Liouville.buildRotatingFrame(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix,
                              pulses::Vector{Pulse.AbstractPulse}; loopTolerance::Float64=1.0e-10)`
    ... builds the rotating frame for the given level space and coupling, assigning to each coupled pair the pulse whose
        carrier lies nearest to that pair's transition energy, and then the reference energies that follow from it. A
        `frame::Liouville.RotatingFrame` is returned.

        THE REFERENCES ARE NOT FREE AND THERE IS NOTHING TO CHOOSE. Fixing one state at zero fixes every state reachable
        from it: a pair driven at omega must have its two references differ by exactly omega, or the carrier does not
        cancel from that coupling and the transformed Hamiltonian stays time-dependent. So the references are propagated
        along a spanning tree of the coupling graph from the lowest atomic state, with w = 0 there, and every state the
        tree reaches gets the sum of the photon energies absorbed on the way.

        A COUPLING THAT CLOSES A LOOP IS A CONSTRAINT AND NOT A FREE EDGE, AND IT IS REFUSED WHEN IT DISAGREES. Once a
        spanning tree is laid down, any further coupling between two states already in it has its frequency ALREADY
        determined by their two references. If the pulse driving it has a different carrier, the two statements cannot
        both hold: no time-independent rotating frame exists for that system, and the residual photon energy is a real
        two-photon detuning that only a time-dependent treatment carries. This is the Lambda-system case, and it is
        exactly where a silently averaged frame would produce a plausible and wrong population transfer -- so the loop is
        measured and, beyond `loopTolerance`, refused by name.

        A STATE THE TREE DOES NOT REACH KEEPS w = 0, which is correct rather than a fallback: a state coupled to nothing
        has no carrier to remove, and the loss state carries no level at all. Its diagonal is then its bare relative
        energy, which is what an undriven state should have.
"""
function buildRotatingFrame(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix,
                            pulses::Vector{Pulse.AbstractPulse}; loopTolerance::Float64=1.0e-10)
    dim = Liouville.dimension(space)
    isempty(pulses)  &&  error("Liouville.buildRotatingFrame(): no pulse was given, so there is no carrier to rotate "  *
                               "away and no frame to build. For a quasi-static or constant field, use the lab-frame "   *
                               "method Liouville.hamiltonian(space, cm, fieldAmplitude) instead.")
    omegas = Float64[]
    for  pulse  in  pulses
        hasproperty(pulse, :omega)  ||
            error("Liouville.buildRotatingFrame(): the pulse $pulse carries no central frequency, so it cannot define a "  *
                  "rotating frame. Pulse.convertPulse turns an experimental Pulse.FelPulse into a computational one.")
        push!(omegas, getproperty(pulse, :omega))
    end

    drivenBy = zeros(Int64, dim, dim);    frequencies = zeros(dim, dim)
    for  i = 1:dim,  j = 1:dim
        i < j  &&  cm.dipoles[i,j] != 0.  ||  continue
        (space.states[i].isLoss || space.states[j].isLoss)  &&  continue
        omega    = abs(Liouville.transitionEnergy(space, j, i))
        best     = argmin( [abs(w - omega)  for w in omegas] )
        drivenBy[i,j] = best;         drivenBy[j,i] = best
        frequencies[i,j] = omegas[best];    frequencies[j,i] = omegas[best]
    end

    energies = Liouville.relativeEnergies(space)
    refs     = zeros(dim);    seen = falses(dim);    tree = falses(dim, dim)
    atomic   = [st.index  for st in space.states  if !st.isLoss]
    isempty(atomic)  &&  error("Liouville.buildRotatingFrame(): the level space holds no atomic state at all.")
    root = atomic[ argmin( [energies[i]  for i in atomic] ) ]
    queue = [root];    seen[root] = true
    while  !isempty(queue)
        cur = popfirst!(queue)
        for  nb = 1:dim
            drivenBy[cur,nb] == 0  &&  continue
            seen[nb]  &&  continue
            refs[nb]  = energies[nb] > energies[cur] ? refs[cur] + frequencies[cur,nb] :
                                                       refs[cur] - frequencies[cur,nb]
            seen[nb]  = true;    tree[cur,nb] = true;    tree[nb,cur] = true
            push!(queue, nb)
        end
    end

    worst = 0.
    for  i = 1:dim,  j = 1:dim
        i < j  &&  drivenBy[i,j] != 0  &&  !tree[i,j]  ||  continue
        up, lo   = energies[i] > energies[j] ? (i, j) : (j, i)
        residual = abs( (refs[up] - refs[lo]) - frequencies[i,j] )
        worst    = max(worst, residual)
        residual <= loopTolerance  ||
            error("Liouville.buildRotatingFrame(): the coupling $(space.states[lo].notation) - "                        *
                  "$(space.states[up].notation) CLOSES A LOOP and its carrier disagrees with the frame by $residual "   *
                  "Ha, above the tolerance $loopTolerance. The two references already differ by "                       *
                  "$(refs[up] - refs[lo]) Ha along the spanning tree, while this pulse supplies "                       *
                  "$(frequencies[i,j]) Ha, so NO time-independent rotating frame exists for this system. That residual " *
                  "is a genuine two-photon detuning, not a numerical defect, and carrying it needs a time-dependent "   *
                  "treatment rather than a frame. Raise loopTolerance only if you have satisfied yourself that the "    *
                  "residual is negligible against every rate in the problem.")
    end

    return( Liouville.RotatingFrame(refs, drivenBy, frequencies, worst) )
end


"""
`Liouville.peakField(pulse::Pulse.AbstractPulse)`
    ... gives the peak ELECTRIC field amplitude E0 = omega * A0 of one computational pulse. A `field::Float64` is
        returned, in atomic units.

        IT EXISTS SO THAT THERE IS EXACTLY ONE PLACE IN THE MODULE WHERE A PULSE AMPLITUDE BECOMES AN ELECTRIC FIELD.
        `Pulse` stores `A0`, a VECTOR POTENTIAL amplitude, while a `-d.E` coupling needs the field, and the factor omega
        between them was applied nowhere at all until 07-Dec-2026. Two envelope methods and the dropped-area measure of
        `Liouville.spuriousDrive` all need it, and three copies of `omega * A0` is how such a factor goes missing from one
        of them again.
"""
function peakField(pulse::Pulse.AbstractPulse)
    hasproperty(pulse, :omega) && hasproperty(pulse, :A0)  ||
        error("Liouville.peakField(): the pulse $pulse carries no omega or A0, so no electric field amplitude can be "  *
              "formed from it. Pulse.convertPulse turns an experimental Pulse.FelPulse into a computational one.")

    return( getproperty(pulse, :omega) * getproperty(pulse, :A0) )
end


"""
`Liouville.pulseEnvelope(pulse::Pulse.GaussianSimplified, t::Float64)`
    ... gives the peak ELECTRIC field envelope E0(t) of one computational pulse at the given time t, at the (central)
        position of the atom or atomic cloud. An `envelope::ComplexF64` is returned, in atomic units, and it is the SLOWLY
        VARYING amplitude: the carrier cos(omega t) is not in it, because the rotating frame removes it (see
        `Liouville.buildRotatingFrame`). The pulse is truncated beyond 5 fwhm, where the Gaussian has fallen to 8e-31.

        THE VALUE OF THIS SHAPE IS REAL AND THE TYPE IS COMPLEX ANYWAY, so that one signature covers every computational
        pulse. A transform-limited Gaussian has no envelope phase; `Pulse.PartiallyCoherent` is nothing but envelope
        phase, and the two must be interchangeable wherever an envelope is used -- which is what lets a scheme be written
        once and run with either.

        IT IS THE ELECTRIC FIELD AND NOT THE VECTOR POTENTIAL, which is the first of three things corrected here on
        07-Dec-2026. `Pulse.GaussianSimplified.A0` is a vector-potential amplitude, so the field a -d*E coupling needs is
        E0 = omega * A0, and that factor was applied nowhere between the pulse and the Hamiltonian.

        THE ENVELOPE PEAKS AT E0 AND CARRIES THE FWHM IT WAS GIVEN, which are the other two. The expression here used to
        divide by sigma*sqrt(2pi) -- the normalisation of a probability density, which is not what a pulse envelope is --
        so the peak field came out A0/(sigma*sqrt(2pi)), a factor of 440 low at the fwhm of 351 a.u. that
        `examples/example-La.jl` uses. And its exponent was t^2/(2 sigma)^2 with sigma = fwhm/2, which is a Gaussian of
        FWHM 4 sigma sqrt(ln 2) = 1.665 fwhm rather than fwhm. Both are now exp(-4 ln2 (t/fwhm)^2), which is 1 at the peak
        and 1/2 at t = fwhm/2 by construction.
"""
function pulseEnvelope(pulse::Pulse.GaussianSimplified, t::Float64)
    abs(t - pulse.timeDelay) < 5 * pulse.fwhm  ||  return( ComplexF64(0.) )

    return( ComplexF64( Liouville.peakField(pulse) * exp( -4 * log(2.) * ((t - pulse.timeDelay) / pulse.fwhm)^2 ) ) )
end


"""
`Liouville.pulseEnvelope(pulse::Pulse.PartiallyCoherent, t::Float64)`
    ... gives the COMPLEX electric field envelope E0(t) of one partially coherent pulse at the given time t, for the one
        realization the pulse carries. An `envelope::ComplexF64` is returned, in atomic units; its modulus is the
        instantaneous field strength and its phase is the colour that is arriving at that instant. The pulse is truncated
        beyond 5 fwhm, as the Gaussian shape is.

        THE PHASE IS THE WHOLE POINT, AND IT IS WHY THIS METHOD'S VALUE IS COMPLEX WHILE THE GAUSSIAN'S IS NOT. The
        envelope is `E0 g(t) sum_k c_k exp(-i d_k (t-t0))`, a sum over the stored modes: `g(t)` carries the duration,
        the mode sum carries the bandwidth, and the two are independent -- which is the property a transform-limited
        envelope does not have and the reason this type exists. An FEL delivers far more bandwidth than its duration
        allows, and a process that needs two colours AT ONCE sees that bandwidth only through this phase.

        WHAT IS COMPUTED IS ONE SHOT AND NOT AN AVERAGE, which matters for how a result is read. The mode amplitudes are
        drawn once, in `Pulse.buildPartiallyCoherent`, and stored in the pulse, so this method is deterministic and the
        evolution it drives is one shot of the experiment. An expectation value is an average over pulses built from
        DIFFERENT seeds, and a single shot may sit far from it: the mode sum is a random walk whose modulus fluctuates by
        order unity, by construction and not by numerical accident.
"""
function pulseEnvelope(pulse::Pulse.PartiallyCoherent, t::Float64)
    abs(t - pulse.timeDelay) < 5 * pulse.fwhm  ||  return( ComplexF64(0.) )
    dt = t - pulse.timeDelay;    wa = ComplexF64(0.)
    for  k = 1:length(pulse.modeOffsets)
        wa = wa + pulse.modeAmplitudes[k] * exp( -im * pulse.modeOffsets[k] * dt )
    end

    return( Liouville.peakField(pulse) * exp( -4 * log(2.) * (dt / pulse.fwhm)^2 ) * wa )
end


"""
`Liouville.determineLightField(pulses::Vector{Pulse.AbstractPulse}, t::Float64)`  
    ... determines the total ELECTRIC field envelope E0(t) at the given time t at the (central) position of the atom or
        atomic cloud, as the sum of `Liouville.pulseEnvelope` over the given pulses. All pulses must be of computational
        type. A `fieldAmplitude::Float64` is returned, in atomic units.

        IT IS THE MODULUS OF EACH ENVELOPE THAT IS SUMMED, which is a decision and not a detail. A partially coherent
        envelope is complex, and its phase is meaningful only against the carrier of the pair it drives; stripped of
        that pair it is not a field anybody can add to another. So what this method reports for such a pulse is the
        instantaneous field STRENGTH, which is the quantity a field-regime table, a Rabi frequency or a quasi-static
        estimate actually wants -- and the quantity whose envelope-phase information the rotating-frame Hamiltonian gets
        instead from `Liouville.pairEnvelopes`.

        SUMMING THE ENVELOPES IS RIGHT ONLY FOR PULSES OF THE SAME COLOUR, and that is why the rotating-frame
        Hamiltonian does not use this method. Two pulses at different frequencies drive DIFFERENT pairs of states, each
        in its own rotating frame, so their envelopes may not be added into one number: `Liouville.pairEnvelopes` keeps
        them apart, one envelope per coupled pair. What remains here is the lab-frame quantity -- the field an atom
        actually sees -- which is what a field-regime table or a quasi-static run wants.
"""
function determineLightField(pulses::Vector{Pulse.AbstractPulse}, t::Float64)
    fieldA = 0.
    for  pulse  in  pulses
        if    typeof(pulse) == Pulse.GaussianSimplified  ||  typeof(pulse) == Pulse.PartiallyCoherent
              fieldA = fieldA + abs( Liouville.pulseEnvelope(pulse, t) )
        else  error("Liouville.determineLightField(): the pulse $pulse is not of a computational type this method "     *
                    "knows. Pulse.GaussianSimplified and Pulse.PartiallyCoherent are the shapes implemented; "         *
                    "Pulse.convertPulse turns an experimental Pulse.FelPulse into one of them.")
        end
    end

    return( fieldA )
end


"""
`Liouville.pairEnvelopes(space::Liouville.LevelSpace, frame::Liouville.RotatingFrame,
                         pulses::Vector{Pulse.AbstractPulse}, t::Float64)`
    ... gives the electric field envelope seen by each coupled pair at time t, i.e. the envelope of the one pulse that
        the frame assigned to drive it. An `envelopes::Array{ComplexF64,2}` is returned, HERMITIAN, with zeros where no
        pulse drives the pair.

        HERMITIAN AND NOT SYMMETRIC, which is the one line of this method that a complex envelope changes. The envelope
        multiplies a coupling that a Hamiltonian must keep Hermitian, so the (j,i) entry is the CONJUGATE of the (i,j)
        one rather than a copy of it. Storing a copy instead costs nothing at a real envelope and destroys the
        Hermiticity of the Hamiltonian at a complex one -- and the symptom is not an error but a trace of the density
        matrix that drifts away from one, which reads as an integrator that needs a smaller step.

        ONE ENVELOPE PER PAIR, NOT ONE FIELD FOR THE WHOLE SYSTEM, and that is the difference between this and
        `Liouville.determineLightField`. In a rotating frame each pair has had ITS driving carrier removed, so what
        multiplies its coupling is the envelope of that pulse alone. Adding two colours into a single amplitude and
        handing it to every pair would put the pump's intensity on the probe's transition, which is the mistake a
        two-colour scheme makes first and sees last.
"""
function pairEnvelopes(space::Liouville.LevelSpace, frame::Liouville.RotatingFrame,
                       pulses::Vector{Pulse.AbstractPulse}, t::Float64)
    dim = Liouville.dimension(space);    envelopes = zeros(ComplexF64, dim, dim)
    for  i = 1:dim,  j = 1:dim
        i < j  &&  frame.drivenBy[i,j] != 0  ||  continue
        wa = Liouville.pulseEnvelope(pulses[frame.drivenBy[i,j]], t)
        envelopes[i,j] = wa;    envelopes[j,i] = conj(wa)
    end

    return( envelopes )
end


"""
`Liouville.hamiltonian(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                       envelopes::Array{ComplexF64,2})`
    ... gives the rotating-frame Hamiltonian at one instant: the DETUNINGS on the diagonal and half the dipole
        interaction off it. An `hm::Array{ComplexF64,2}` is returned.

        TWO THINGS DIFFER FROM THE LAB-FRAME METHOD OF THE SAME NAME, AND BOTH MATTER. The diagonal carries
        E_i - w_i rather than E_i, so a state driven exactly on resonance sits at zero and only DETUNINGS remain -- which
        is what makes the problem slow enough to integrate. And the coupling carries a factor 1/2, because a real field
        E0 cos(omega t) is the sum of two counter-rotating halves and the rotating frame keeps one of them; the other
        oscillates at 2 omega in this frame and averages away. That factor is the rotating-wave approximation, and
        forgetting it is the classic way to get a Rabi frequency exactly twice too large.

        WHAT THE APPROXIMATION COSTS, MEASURED RATHER THAN ASSERTED, since it is the only uncontrolled step in this
        module. Dropping the counter-rotating term shifts the resonance by the Bloch-Siegert term Omega^2/(4 omega), and
        the resulting error in the POPULATION goes as the SQUARE of Omega/omega, not as its first power: on resonance the
        population is at a maximum and therefore stationary in the detuning, so a detuning error enters quadratically.
        Measured on Li 2s-2p against a laboratory-frame propagation that carries the full cos(omega t), over one Rabi
        period sampled at whole optical cycles -- 7.998e-04, 1.993e-04, 4.977e-05 and 1.246e-05 at Omega/omega = 0.1,
        0.05, 0.025 and 0.0125, an exponent of 2.00 at every step, and 1.28 times the closed-form Bloch-Siegert deficit
        (Omega/4omega)^2 at all four points. That constant ratio over a 64-fold range of the error is what identifies the
        mechanism. So the approximation is excellent at an FEL, where Omega is a small fraction of a hard X-ray carrier,
        and it fails for a strongly driven low-frequency field. The test is `examples/example-La.jl` branch (e).

        THE ENVELOPE MATRIX IS COMPLEX AND THE HAMILTONIAN IS HERMITIAN ONLY IF IT IS HERMITIAN, which is worth saying
        where the product is formed. The dipoles are real and symmetric, so `hm[j,i] = conj(hm[i,j])` holds exactly when
        `envelopes[j,i] = conj(envelopes[i,j])` does -- the condition `Liouville.pairEnvelopes` guarantees. A complex
        envelope arises whenever the field carries phase of its own on the envelope timescale, which for a transform-
        limited pulse is never and for `Pulse.PartiallyCoherent` is always.
"""
function hamiltonian(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                     envelopes::Array{ComplexF64,2})
    dim = Liouville.dimension(space);    hm = zeros(ComplexF64, dim, dim)
    size(envelopes) == (dim, dim)  ||
        error("Liouville.hamiltonian(): the envelope matrix is $(size(envelopes)) for a level space of dimension $dim. "  *
              "Liouville.pairEnvelopes builds one of the right shape from a pulse sequence.")
    length(frame.references) == dim  ||
        error("Liouville.hamiltonian(): the frame carries $(length(frame.references)) reference(s) for a level space of "  *
              "dimension $dim; it was built over a different space.")
    energies = Liouville.relativeEnergies(space)
    for  i = 1:dim   hm[i,i] = energies[i] - frame.references[i]   end
    for  i = 1:dim,  j = 1:dim
        i == j  &&  continue
        hm[i,j] = -cm.dipoles[i,j] * envelopes[i,j] / 2
    end

    return( hm )
end


"""
`Liouville.hamiltonian(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                       envelope::Float64)`
    ... as the matrix-envelope method of the same name, for the single-colour case where every coupled pair sees the same
        envelope. An `hm::Array{ComplexF64,2}` is returned.

        IT IS A CONVENIENCE FOR ONE COLOUR AND IT DOES NOT CHECK THAT THERE IS ONLY ONE, because a legitimate use is a
        CONSTANT envelope -- which is how the analytic tests of branch (e) drive it, and which has no pulse behind it at
        all. Where two carriers are present, use `Liouville.pairEnvelopes`.
"""
function hamiltonian(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                     envelope::Float64)
    dim = Liouville.dimension(space)

    return( Liouville.hamiltonian(space, cm, frame, fill(ComplexF64(envelope), dim, dim)) )
end


"""
`Liouville.reportRotatingFrame(stream::IO, space::Liouville.LevelSpace, frame::Liouville.RotatingFrame)`
    ... prints the frame: each state's reference energy, and for every driven pair its carrier, its transition energy and
        the detuning that survives in the frame. Nothing is returned.

        THE DETUNING COLUMN IS THE ONE TO READ, because it is what the rotating frame leaves on the diagonal and it
        replaces the full transition energy that a lab-frame field-regime table compares against. A pair driven on
        resonance shows zero there, and then the Rabi frequency has only the DAMPING to beat for the population to
        oscillate -- which is why a near-resonant FEL pulse leaves the rate regime at an intensity orders of magnitude
        below what the lab-frame comparison suggests.
"""
function reportRotatingFrame(stream::IO, space::Liouville.LevelSpace, frame::Liouville.RotatingFrame)
    nx = 104
    println(stream, " ")
    println(stream, "  Rotating frame of the Liouville evolution:")
    println(stream, "\n     + the diagonal carries E_i - w_i, so a resonantly driven pair sits at zero.")
    println(stream,   "     + the coupling carries a factor 1/2:  the counter-rotating half averages away (RWA).")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(16, "State"; na=2) * TableStrings.center(24, "reference w_i [Ha]"; na=2)
    println(stream, sa);    println(stream, "  ", TableStrings.hLine(nx))
    for  st  in  space.states
        println(stream, "  " * TableStrings.center(16, st.notation; na=2) *
                               TableStrings.center(24, @sprintf("%+.8e", frame.references[st.index]); na=2))
    end
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(26, "driven pair"; na=2)     * TableStrings.center(18, "carrier [Ha]"; na=2) *
                TableStrings.center(20, "transition [Ha]"; na=2) * TableStrings.center(20, "detuning [Ha]"; na=2) *
                TableStrings.center(10, "pulse"; na=2)
    println(stream, sa);    println(stream, "  ", TableStrings.hLine(nx))
    dim = Liouville.dimension(space)
    for  i = 1:dim,  j = 1:dim
        i < j  &&  frame.drivenBy[i,j] != 0  ||  continue
        trans = abs(Liouville.transitionEnergy(space, j, i))
        println(stream, "  " * TableStrings.center(26, space.states[i].notation * " - " * space.states[j].notation; na=2) *
                               TableStrings.center(18, @sprintf("%.8f", frame.frequencies[i,j]); na=2) *
                               TableStrings.center(20, @sprintf("%.8f", trans); na=2) *
                               TableStrings.center(20, @sprintf("%+.4e", frame.frequencies[i,j] - trans); na=2) *
                               TableStrings.center(10, string(frame.drivenBy[i,j]); na=2))
    end
    println(stream, "  ", TableStrings.hLine(nx))
    @printf(stream, "\n  worst loop residual = %.2e Ha  (0 when the coupling graph carries no loop)\n",
            frame.worstLoopResidual)

    return( nothing )
end


"""
`Liouville.spuriousDrive(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                         pulses::Vector{Pulse.AbstractPulse})`
    ... measures what the rotating frame THROWS AWAY: for every coupled pair, the largest pulse area that a pulse OTHER
        than the one assigned to that pair would have contributed to it. A `(area, i, j, p)::Tuple{Float64,Int64,Int64,Int64}`
        is returned, giving the worst area in radians and the pair and pulse it belongs to, or `(0., 0, 0, 0)` when
        nothing is dropped.

        THIS IS THE ONE APPROXIMATION IN THE FRAME THAT NOTHING ELSE MEASURES, AND IT IS NOT THE ROTATING-WAVE ONE.
        `Liouville.pairEnvelopes` hands each pair the envelope of exactly ONE pulse -- the one
        `Liouville.buildRotatingFrame` assigned by nearest carrier -- so every OTHER pulse is dropped from that coupling
        entirely, at every time. With one colour, or with colours far apart, that is right to many digits. With a pump
        and a probe near the same transition it is not right at all, and nothing in the evolution complains: the result
        is a plausible number computed from a Hamiltonian that is missing a term.

        THE MEASURE IS A PULSE AREA BECAUSE THAT IS WHAT THE DROPPED TERM WOULD DO. In the frame the dropped pulse p
        appears on pair (i,j) as a coupling of strength `d_ij E_p(t)/2` oscillating at `Delta = w_p - w_assigned`, so its
        first-order contribution is `(Omega_p/2) * integral g(t) exp(i Delta t) dt`, and for a Gaussian envelope that
        integral is known in closed form:

            area  =  (d_ij E_p^peak / 2) * fwhm * sqrt(pi/(4 ln 2)) * exp( -Delta^2 fwhm^2 / (16 ln 2) )

        So the criterion is not a guessed detuning threshold but the number of radians of rotation that were discarded,
        and the Gaussian factor IS the pulse's own spectrum: a pulse whose bandwidth does not reach the transition
        contributes nothing, however strong it is, and a short pulse contributes even when far detuned. That is the
        physics a bare detuning test would miss in both directions.

        AT `Delta = 0` NOTHING IS SUPPRESSED, which is the case worth naming: two pulses of the SAME carrier on one
        pair must be ADDED, not assigned one-or-the-other, and this measure says so loudly rather than quietly halving
        the field.

        A PARTIALLY COHERENT PULSE NEEDS THE SUM OVER ITS MODES AND NOT THE GAUSSIAN FACTOR, because for that shape the
        Gaussian factor is the spectrum of the ENVELOPE and the pulse's real spectrum is very much wider. The dropped
        term is `sum_k c_k g~(Delta - d_k)` over the stored modes, which is EXACT for the realization the pulse carries
        rather than an estimate, and which collapses to the Gaussian factor itself at a single mode on zero offset. The
        difference is not cosmetic: at an FEL spread of 8.5 eV against a transform limit near 0.3 eV, the envelope
        formula understates a dropped area at 10 eV detuning by hundreds of orders of magnitude, and this measure would
        then certify a frame that drops a term it should refuse.
"""
function spuriousDrive(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, frame::Liouville.RotatingFrame,
                       pulses::Vector{Pulse.AbstractPulse})
    dim = Liouville.dimension(space);    worst = 0.;    wi = 0;    wj = 0;    wp = 0
    for  i = 1:dim,  j = 1:dim
        i < j  &&  frame.drivenBy[i,j] != 0  ||  continue
        for  p = 1:length(pulses)
            p == frame.drivenBy[i,j]  &&  continue
            hasproperty(pulses[p], :omega) && hasproperty(pulses[p], :fwhm) && hasproperty(pulses[p], :timeDelay)  ||
                error("Liouville.spuriousDrive(): the pulse $(pulses[p]) carries no omega, fwhm or timeDelay, so what "  *
                      "it would contribute to a pair it does not drive cannot be measured. Pulse.convertPulse turns "   *
                      "an experimental Pulse.FelPulse into a computational one.")
            delta = getproperty(pulses[p], :omega) - frame.frequencies[i,j]
            tau   = getproperty(pulses[p], :fwhm)
            # The peak field comes from Liouville.peakField rather than from omega*A0 written out again here, so that
            # there is one place in the module where a pulse's amplitude becomes an electric field. The modulus is
            # taken because a reduced dipole may be negative, and a negative area never beat the running worst.
            rabi  = abs( cm.dipoles[i,j] * Liouville.peakField(pulses[p]) )
            if    typeof(pulses[p]) == Pulse.PartiallyCoherent
                  wa = ComplexF64(0.)
                  for  k = 1:length(pulses[p].modeOffsets)
                      wa = wa + pulses[p].modeAmplitudes[k] *
                                exp( -(delta - pulses[p].modeOffsets[k])^2 * tau^2 / (16*log(2.)) )
                  end
                  overlap = abs(wa)
            else  overlap = exp( -delta^2 * tau^2 / (16*log(2.)) )
            end
            area  = 0.5 * rabi * tau * sqrt(pi/(4*log(2.))) * overlap
            if  area > worst    worst = area;    wi = i;    wj = j;    wp = p    end
        end
    end

    return( (worst, wi, wj, wp) )
end


"""
`Liouville.requireFrameCompleteness(stream::IO, space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix,
                                    frame::Liouville.RotatingFrame, pulses::Vector{Pulse.AbstractPulse};
                                    tolerance::Float64=1.0e-2)`
    ... prints what `Liouville.spuriousDrive` measured and REFUSES when it exceeds `tolerance` radians, so that a
        multi-colour evolution cannot be carried out in a frame that silently omits one of its couplings. Nothing is
        returned.

        IT REFUSES RATHER THAN WARNS, WHICH IS THE STANDING RULING ON A SILENTLY IGNORED INPUT. A pulse given to a
        computation and then dropped from a coupling is an input that did nothing, and the output looks exactly like a
        correct one -- there is no spike, no NaN, no failure to converge. The caller has asked a question this frame
        cannot answer, and the honest reply is to say which pair and which pulse rather than to answer a different
        question.

        THE REMEDY IS USUALLY TO LENGTHEN OR RETUNE THE PULSE, NOT TO RAISE THE TOLERANCE. The area scales with the
        pulse's spectral overlap with the transition, so a longer pulse at the same intensity drops a smaller term; and
        a probe placed on a transition that the pump does not drive avoids the question altogether. Where the physics
        genuinely demands two colours on ONE pair -- a bleach measured on the pump's own line is the standard case --
        no time-independent rotating frame exists and a laboratory-frame propagation carrying the full cos(omega t) is
        required instead.

        A TOLERANCE OF 1e-2 RADIANS IS NOT ARBITRARY: the population error a dropped area `a` can cause is of order
        `a^2/4`, so 1e-2 rad bounds it near 2.5e-05, which sits below every other error in these evolutions.
"""
function requireFrameCompleteness(stream::IO, space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix,
                                  frame::Liouville.RotatingFrame, pulses::Vector{Pulse.AbstractPulse};
                                  tolerance::Float64=1.0e-2)
    area, i, j, p = Liouville.spuriousDrive(space, cm, frame, pulses)
    if  area == 0.
        @printf(stream, "  Frame completeness:  nothing is dropped -- every coupled pair has at most one pulse near it.\n")
        return( nothing )
    end
    # One literal format string: @printf checks it at macro-expansion time, so a concatenation raises there and
    # breaks the whole file rather than this line.
    @printf(stream, "  Frame completeness:  worst DROPPED area %.3e rad, pulse %d on '%s' - '%s' (tolerance %.1e)\n",
            area, p, space.states[i].notation, space.states[j].notation, tolerance)
    area <= tolerance  ||
        error("Liouville.requireFrameCompleteness(): pulse $p would contribute $area rad of area to the pair "          *
              "'$(space.states[i].notation)' - '$(space.states[j].notation)', which this frame assigns to pulse "      *
              "$(frame.drivenBy[i,j]) and therefore DROPS entirely -- above the tolerance $tolerance rad. The "        *
              "evolution would return a plausible number from a Hamiltonian missing that term, with nothing to show "  *
              "for it. Lengthen or retune the pulse so that its spectrum does not reach this transition, or move the "  *
              "probe onto a transition the other pulse does not drive. If two colours really must act on ONE pair, no " *
              "time-independent rotating frame exists and a laboratory-frame propagation is needed instead.")

    return( nothing )
end


"""
`Liouville.lindbladRhs(rho::Array{ComplexF64,2}, hm::Array{ComplexF64,2}, space::Liouville.LevelSpace,
                       relax::Liouville.Relaxation)`
    ... gives the right-hand side drho/dt of the Lindblad equation, i.e. the coherent commutator plus the incoherent
        population transfer and coherence damping. A `drho::Array{ComplexF64,2}` is returned.

        THE TRACE IS CONSERVED BY CONSTRUCTION HERE, AND THAT IS DELIBERATE, because it turns the trace into a test of the
        INTEGRATOR rather than of the algebra. Each state loses its total width Gamma_i, and exactly that amount is handed
        on: the spontaneous part to the lower states inside the space, the loss part to the loss state. The two are the two
        terms of Liouville.totalWidth, so the bookkeeping closes identically and any drift of Tr rho that the evolution
        reports afterwards is accumulated step error and nothing else.
"""
function lindbladRhs(rho::Array{ComplexF64,2}, hm::Array{ComplexF64,2}, space::Liouville.LevelSpace,
                     relax::Liouville.Relaxation)
    dim  = size(rho, 1)
    drho = -im * (hm * rho - rho * hm)

    for  i = 1:dim
        gamma = Liouville.totalWidth(relax, i)
        gamma == 0.  &&  continue
        drho[i,i] -= gamma * rho[i,i]
        for  j = 1:dim
            relax.spontaneous[i,j] == 0.  &&  continue
            drho[j,j] += relax.spontaneous[i,j] * rho[i,i]
        end
        if  space.lossIndex > 0  &&  relax.loss[i] > 0.
            drho[space.lossIndex, space.lossIndex] += relax.loss[i] * rho[i,i]
        end
    end

    for  i = 1:dim,  j = 1:dim
        i == j  &&  continue
        drho[i,j] -= Liouville.coherenceDamping(relax, i, j) * rho[i,j]
    end

    return( drho )
end


"""
`Liouville.checkDensityMatrix(rho::Array{ComplexF64,2})`
    ... measures the three properties every density matrix must have, and returns them as numbers rather than as a verdict:
        a `(traceDeviation, hermiticity, minEigenvalue)` tuple, where the first is |Tr rho - 1|, the second the largest
        element of |rho - rho^dagger|, and the third the smallest eigenvalue of the hermitian part.

        POSITIVITY IS THE ONE THAT CATCHES A WRONG RATE, and it is here because of what it caught elsewhere in this code
        base: a photon polarization density matrix with the wrong Stokes parameter in its off-diagonal element passed every
        trace and hermiticity test and still had a negative eigenvalue for ordinary linearly polarized light. A negative
        eigenvalue means a negative probability, so it is a decidable fact and needs no reference value -- which makes it
        the most useful check in this module.
"""
function checkDensityMatrix(rho::Array{ComplexF64,2})
    dim   = size(rho, 1)
    trDev = abs(real(sum(rho[i,i] for i = 1:dim)) - 1.0)
    herm  = maximum( abs(rho[i,j] - conj(rho[j,i]))  for i = 1:dim, j = 1:dim )
    minEv = minimum( real.(eigvals(Hermitian(0.5*(rho + rho')))) )

    return( (trDev, herm, minEv) )
end


"""
`Liouville.propagate(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                     pulses::Vector{Pulse.AbstractPulse}, approach::Liouville.RungeKutta4;
                     tStart::Float64=0., tStop::Float64=0., dt::Float64=0., storeEvery::Int64=1,
                     rho0::Union{Nothing,Array{ComplexF64,2}}=nothing,
                     frame::Union{Nothing,Liouville.RotatingFrame}=nothing)`
    ... propagates the density matrix from tStart to tStop under the given coupling and relaxation, driven by the field of
        the given pulses, and monitors the three invariants at every step. A `result::Liouville.EvolutionResult` is returned.

        THE FIELD THIS METHOD RECEIVES FROM `Liouville.determineLightField` IS NOT YET A TRUSTWORTHY ELECTRIC FIELD, AND
        THE ABSOLUTE TIME SCALE OF A RUN DRIVEN FROM A `Pulse.FelPulse` IS THEREFORE NOT TO BE QUOTED. One of the three
        things that stood in the way is now fixed and two remain; the list is kept current here because every absolute
        magnitude downstream depends on it.

        FIXED 07-Dec-2026 (`d573e125`): `Pulse.convertPulse` used to assign the peak INTENSITY, converted to atomic units,
        to the `A0` field of the computational pulse -- a factor of 76.3 at 3.5e16 W/cm^2 and 890 eV. It now calls
        `Pulse.computeFieldAmplitude`, so `A0` really is an amplitude.

        STILL OPEN, the factor: `A0` is the VECTOR POTENTIAL amplitude, so the electric field a -d*E coupling needs is
        E0 = omega * A0, and the factor omega is applied nowhere between here and `Liouville.hamiltonian`. Open besides is
        the atomic unit of intensity that `Pulse.computeFieldAmplitude` presupposes, which is priority item 33: its
        Gaussian-cgs form wants the intensity in true flux units of 6.4364e15 W/cm^2 while `Defaults` hands it an intensity
        normalised to 3.50944758e16, which costs a further sqrt(8 pi alpha) = 0.4283 in the field.

        FIXED 07-Dec-2026, and it was the largest of the three: THE EVOLUTION NOW HAS A CARRIER FREQUENCY, through the
        `frame` keyword. Until then `determineLightField` returned an envelope, this method put it straight into the
        off-diagonal element and left the BARE relative level energies on the diagonal -- a quasi-static field, in which
        the detuning of every pair was its full transition energy and a pulse's own `omega` was never read. Passing a
        `Liouville.RotatingFrame` puts the DETUNINGS on the diagonal and HALF the coupling off it, which is the
        near-resonant problem. See `Liouville.buildRotatingFrame` for why the frame's reference energies are not free,
        and `Liouville.hamiltonian` for what the rotating-wave approximation costs.

        WITH NO FRAME THIS METHOD STILL RUNS, BUT ONLY FOR A FIELD THAT HAS NO CARRIER TO IGNORE. A pulse carrying a
        non-zero `omega` with no frame is REFUSED rather than quietly evolved at a quasi-static field: that is the one
        case where the old behaviour silently discarded a setting the caller had supplied, and a silently ignored setting
        is a defect. A constant or envelope-only field, which is what the analytic tests supply, needs no frame and is
        unaffected.

        STILL OPEN: `Pulse.GaussianSimplified.A0` is a vector potential, and the factor omega that turns it into a field
        now lives in `Liouville.pulseEnvelope` rather than nowhere -- so an absolute magnitude driven from an experimental
        pulse is reachable, but it has not been checked against a measurement, and the M-average that fixes `d_eff` is
        still a convention pinned only by a named future test.

        The three analytic checks this machinery passed (the exact two-level solution, exponential decay, and the
        branching ratio through the loss state) all supply the field and the Hamiltonian directly and are unaffected by
        every point above.

        THE INVARIANTS ARE MEASURED DURING THE RUN AND NOT AFTERWARDS, because the useful information is WHEN they first
        break: a trace that drifts from the first step means the step is too large, while one that breaks only at the peak of
        the pulse means the Rabi frequency is unresolved there. Only the worst value of each is kept in the result, but it is
        kept over every step and not only over the stored ones.
"""
function propagate(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                   pulses::Vector{Pulse.AbstractPulse}, approach::Liouville.RungeKutta4;
                   tStart::Float64=0., tStop::Float64=0., dt::Float64=0., storeEvery::Int64=1,
                   rho0::Union{Nothing,Array{ComplexF64,2}}=nothing,
                   frame::Union{Nothing,Liouville.RotatingFrame}=nothing)
    tStop > tStart  ||  error("Liouville.propagate(): tStop = $tStop must lie after tStart = $tStart.")
    dt > 0.         ||  error("Liouville.propagate(): a positive time step is required; Liouville.suggestTimeStep gives one.")
    ok, worst = Liouville.checkHermitian(cm)
    ok  ||  error("Liouville.propagate(): the coupling matrix is not symmetric (worst asymmetry $worst). A non-hermitian "  *
                  "coupling does not raise during the evolution -- it quietly fails to conserve the trace, which then "    *
                  "reads as a physics result about loss. Fixed before propagating.")

    if  isnothing(frame)
        carriers = [ getproperty(p, :omega)  for p in pulses  if hasproperty(p, :omega) ]
        isempty(carriers) || all(isapprox.(carriers, 0.))  ||
            error("Liouville.propagate(): a pulse carries a central frequency of $(maximum(abs, carriers)) Ha and no "    *
                  "rotating frame was given, so that frequency would be DISCARDED -- the evolution would put the bare "   *
                  "level energies on the diagonal and treat the field as quasi-static, making the detuning of every "     *
                  "pair its full transition energy. Build a frame with Liouville.buildRotatingFrame(space, cm, pulses) "  *
                  "and pass it as `frame`. A constant or envelope-only field, with no carrier to ignore, needs no frame " *
                  "and is accepted here.")
    end

    rho   = isnothing(rho0) ? Liouville.initialDensityMatrix(space) : copy(rho0)
    times = Float64[];    matrices = Array{ComplexF64,2}[]
    wTr   = 0.;   wHerm = 0.;   wNeg = 0.
    f(t, r) = isnothing(frame) ?
              Liouville.lindbladRhs(r, Liouville.hamiltonian(space, cm, Liouville.determineLightField(pulses, t)),
                                    space, relax) :
              Liouville.lindbladRhs(r, Liouville.hamiltonian(space, cm, frame,
                                                             Liouville.pairEnvelopes(space, frame, pulses, t)),
                                    space, relax)

    t = tStart;    step = 0
    push!(times, t);    push!(matrices, copy(rho))
    while  t < tStop
        h  = min(dt, tStop - t)
        k1 = f(t,         rho)
        k2 = f(t + h/2,   rho + (h/2) * k1)
        k3 = f(t + h/2,   rho + (h/2) * k2)
        k4 = f(t + h,     rho +  h    * k3)
        rho = rho + (h/6) * (k1 + 2k2 + 2k3 + k4)
        t   = t + h;    step = step + 1

        trDev, herm, minEv = Liouville.checkDensityMatrix(rho)
        wTr = max(wTr, trDev);    wHerm = max(wHerm, herm);    wNeg = min(wNeg, minEv)
        if  step % storeEvery == 0
            push!(times, t);    push!(matrices, copy(rho))
        end
    end

    return( Liouville.EvolutionResult(times, matrices, wTr, wHerm, wNeg) )
end


"""
`Liouville.populations(result::Liouville.EvolutionResult)`
    ... gives the diagonal of every stored density matrix as a matrix whose rows are times and whose columns are states, i.e.
        the populations as a function of time. A `pops::Array{Float64,2}` is returned.
"""
function populations(result::Liouville.EvolutionResult)
    nt  = length(result.times);    nd = isempty(result.matrices) ? 0 : size(result.matrices[1], 1)
    pops = zeros(nt, nd)
    for  i = 1:nt,  j = 1:nd
        pops[i,j] = real(result.matrices[i][j,j])
    end

    return( pops )
end


"""
`Liouville.reportFieldRegime(stream::IO, space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix,
                             relax::Liouville.Relaxation, fieldAmplitude::Float64)`
    ... prints, for each coupled pair of states, the three rates whose ORDER decides which description of stimulated
        absorption and emission is admissible: the Rabi frequency at the given field, the level splitting that detunes it,
        and the damping of the pair's coherence. Nothing is returned.

        THIS EXISTS SO THAT THE QUESTION IS ANSWERED BY A NUMBER AND NOT BY A HABIT. Stimulated emission is an Einstein-B
        RATE only while the Rabi frequency stays small against both the detuning and the damping; then the coherences follow
        the populations adiabatically, they can be eliminated, and a cross section describes everything. At an FEL that
        ordering routinely fails -- the Rabi frequency reaches and passes the detuning -- and then the population OSCILLATES
        instead of relaxing, no rate coefficient exists, and only the density matrix describes the result. A collaborator
        asking "what is the stimulated emission rate?" is asking a question whose answer depends on their intensity, and
        this table is how to show them which side of the boundary they are on.

        WHAT IT WOULD MISS, stated because a quiet diagnostic is the dangerous kind: it compares RATES at ONE field
        amplitude and says nothing about the pulse's DURATION. A pulse too short to complete a Rabi cycle leaves the
        population mid-oscillation whatever this table says, and a pulse far longer than the coherence damping time ends up
        in the rate regime even where the instantaneous Rabi frequency is large. So read it together with the pulse length,
        and treat a verdict of 'rate regime' as necessary rather than sufficient.
"""
function reportFieldRegime(stream::IO, space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix,
                           relax::Liouville.Relaxation, fieldAmplitude::Float64)
    nx = 118
    println(stream, " ")
    println(stream, "  Which description of stimulated absorption/emission is admissible at a field amplitude of "  *
                    "$(fieldAmplitude) a.u.:")
    println(stream, "\n     + a RATE (Einstein B, a cross section) is admissible only while Omega << detuning AND Omega << damping.")
    println(stream,   "     + otherwise the population oscillates rather than relaxes and only the density matrix describes it.")
    println(stream,   "     + this compares RATES at one field amplitude;  it does NOT look at the pulse DURATION.")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(26, "pair"; na=2)            * TableStrings.center(18, "Omega [a.u.]"; na=2) *
                TableStrings.center(18, "detuning [a.u.]"; na=2) * TableStrings.center(18, "damping [a.u.]"; na=2) *
                TableStrings.center(26, "verdict"; na=2)
    println(stream, sa);    println(stream, "  ", TableStrings.hLine(nx))

    dim = Liouville.dimension(space)
    for  i = 1:dim,  j = 1:dim
        i < j  &&  cm.dipoles[i,j] != 0.  ||  continue
        omegaR  = Liouville.rabiFrequency(cm, i, j, fieldAmplitude)
        detune  = abs(Liouville.transitionEnergy(space, i, j))
        damping = Liouville.coherenceDamping(relax, i, j)
        scale   = max(detune, damping)
        verdict = scale == 0.           ?  "no scale to compare to"  :
                  abs(omegaR) < 0.1scale ?  "rate regime"             :
                  abs(omegaR) < scale    ?  "MARGINAL -- use the dm"  :  "STRONG -- dm required"
        sa = "  " * TableStrings.center(26, space.states[i].notation * " - " * space.states[j].notation; na=2) *
                    TableStrings.center(18, @sprintf("%.4e", abs(omegaR)); na=2)  *
                    TableStrings.center(18, @sprintf("%.4e", detune); na=2)       *
                    TableStrings.center(18, @sprintf("%.4e", damping); na=2)      *
                    TableStrings.center(26, verdict; na=2)
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end
