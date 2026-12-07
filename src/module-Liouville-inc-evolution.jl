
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
                     rho0::Union{Nothing,Array{ComplexF64,2}}=nothing)`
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

        STILL OPEN, and larger than either factor: THERE IS NO CARRIER FREQUENCY IN THIS EVOLUTION. `determineLightField`
        returns a slowly varying ENVELOPE, `Liouville.hamiltonian` puts it straight into the off-diagonal element, and the
        diagonal carries the BARE relative level energies -- so the field is treated as quasi-static and the detuning of
        every pair is its full transition energy. That is a self-consistent model, and it is not the near-resonant driven
        problem: a pulse's own `omega` is never read. Making it one is a design decision between keeping the carrier
        explicitly, with a step that resolves 1/omega, and moving to a rotating frame, where the diagonal carries detunings
        and the coupling carries E0/2. Both are standard; they are not interchangeable, and the choice belongs to the
        maintainer. `Liouville.reportFieldRegime`'s 'detuning' column means the former today.

        SO DRIVE THIS METHOD WITH A FIELD AMPLITUDE YOU HAVE FORMED YOURSELF while that stands. The three analytic checks
        this machinery passed (the exact two-level solution, exponential decay, and the branching ratio through the loss
        state) all supply the field and the Hamiltonian directly and are unaffected by every point above: what is in doubt
        is the MAGNITUDE and the RESONANCE STRUCTURE that an experimental pulse maps to, not the evolution it drives.

        THE INVARIANTS ARE MEASURED DURING THE RUN AND NOT AFTERWARDS, because the useful information is WHEN they first
        break: a trace that drifts from the first step means the step is too large, while one that breaks only at the peak of
        the pulse means the Rabi frequency is unresolved there. Only the worst value of each is kept in the result, but it is
        kept over every step and not only over the stored ones.
"""
function propagate(space::Liouville.LevelSpace, cm::Liouville.CouplingMatrix, relax::Liouville.Relaxation,
                   pulses::Vector{Pulse.AbstractPulse}, approach::Liouville.RungeKutta4;
                   tStart::Float64=0., tStop::Float64=0., dt::Float64=0., storeEvery::Int64=1,
                   rho0::Union{Nothing,Array{ComplexF64,2}}=nothing)
    tStop > tStart  ||  error("Liouville.propagate(): tStop = $tStop must lie after tStart = $tStart.")
    dt > 0.         ||  error("Liouville.propagate(): a positive time step is required; Liouville.suggestTimeStep gives one.")
    ok, worst = Liouville.checkHermitian(cm)
    ok  ||  error("Liouville.propagate(): the coupling matrix is not symmetric (worst asymmetry $worst). A non-hermitian "  *
                  "coupling does not raise during the evolution -- it quietly fails to conserve the trace, which then "    *
                  "reads as a physics result about loss. Fixed before propagating.")

    rho   = isnothing(rho0) ? Liouville.initialDensityMatrix(space) : copy(rho0)
    times = Float64[];    matrices = Array{ComplexF64,2}[]
    wTr   = 0.;   wHerm = 0.;   wNeg = 0.
    f(t, r) = Liouville.lindbladRhs(r, Liouville.hamiltonian(space, cm, Liouville.determineLightField(pulses, t)), space, relax)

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
