
"""
`struct  Liouville.Relaxation`
    ... defines the incoherent side of the evolution over a given level space: the spontaneous rates WITHIN the space, the
        rates OUT of it into the loss state, and the pure dephasing. All rates are in atomic units of inverse time.

        WHY THE THREE ARE KEPT APART RATHER THAN SUMMED. They have different status and a reader must be able to tell which
        is which: `spontaneous` is computed by JAC from its own amplitudes, `loss` is supplied by the user because this
        module cannot compute it (see Liouville.buildRelaxation), and `dephasing` is a model parameter with no JAC source at
        all. Summing them into one Gamma would hide exactly the distinction a collaborator needs in order to know which
        number is ours and which is theirs.

    + gauge            ::EmGauge              ... the gauge the spontaneous rates were taken in.
    + spontaneous      ::Array{Float64,2}     ... spontaneous[i,j] = rate from state i DOWN to state j, both inside the space.
    + loss             ::Array{Float64,1}     ... loss[i] = total rate from state i into the loss state; user-supplied.
    + dephasing        ::Array{Float64,2}     ... dephasing[i,j] = extra pure dephasing of the coherence rho_ij; model input.
"""
struct  Relaxation
    gauge              ::EmGauge
    spontaneous        ::Array{Float64,2}
    loss               ::Array{Float64,1}
    dephasing          ::Array{Float64,2}
end


function Base.show(io::IO, r::Liouville.Relaxation)
    println(io, "Relaxation in the $(r.gauge) gauge:  $(count(!iszero, r.spontaneous)) spontaneous channel(s), "  *
                "$(count(!iszero, r.loss)) state(s) with loss, $(count(!iszero, r.dephasing)) extra dephasing term(s) [a.u.]")
end


"""
`Liouville.buildRelaxation(space::Liouville.LevelSpace, grid::Radial.Grid, gauge::EmGauge;
                           lossRates::Union{Nothing,Array{Float64,1}}=nothing,
                           dephasingRates::Union{Nothing,Array{Float64,2}}=nothing)`
    ... builds the incoherent part of the evolution for the given level space. The spontaneous E1 rates between every ordered
        pair of atomic states are COMPUTED from JAC's own amplitudes through Liouville.einsteinA; the loss and dephasing rates
        are taken from the keywords and default to zero. A `relax::Liouville.Relaxation` is returned.

        THE LOSS RATES CANNOT BE COMPUTED HERE, AND THE REASON IS WORTH STATING RATHER THAN HIDING BEHIND A DEFAULT OF ZERO.
        Population leaves the working level space by three routes: autoionization, photoionization in the same pulse, and
        spontaneous decay to levels that the user did not select. The first needs an (N-1)-electron multiplet and an
        `AutoIonization` computation; the second needs a continuum orbital at the pulse frequency; the third needs the levels
        that were deliberately left out. None of the three is available from the level space alone, so this method does not
        guess. A loss rate of zero is therefore a MODELLING CHOICE the caller has made, not a computed result -- and for an
        inner-shell excited level at an FEL it is usually the dominant term, since Auger decay there runs at femtosecond
        rates. `Liouville.reportRelaxation` prints the three groups separately so that a zero cannot be mistaken for a
        calculation.

        SPONTANEOUS EMISSION OUT OF THE SPACE IS LOSS, NOT SPONTANEOUS EMISSION. What `spontaneous` holds is only the decay
        between two SELECTED states. A level that also decays to something unselected loses population at a rate this method
        knows nothing about, and that rate belongs in `lossRates`.
"""
function buildRelaxation(space::Liouville.LevelSpace, grid::Radial.Grid, gauge::EmGauge;
                         lossRates::Union{Nothing,Array{Float64,1}}=nothing,
                         dephasingRates::Union{Nothing,Array{Float64,2}}=nothing)
    dim         = Liouville.dimension(space)
    spontaneous = zeros(dim, dim)
    for  i = 1:dim,  j = 1:dim
        space.states[i].isLoss  &&  continue
        space.states[j].isLoss  &&  continue
        space.states[i].level.energy > space.states[j].level.energy  ||  continue
        a = Liouville.einsteinA(space, i, j, grid)
        spontaneous[i,j] = (gauge == Basics.Coulomb) ? a.Coulomb : a.Babushkin
    end

    loss = isnothing(lossRates) ? zeros(dim) : lossRates
    length(loss) == dim  ||
        error("Liouville.buildRelaxation(): lossRates has $(length(loss)) entries for a level space of dimension $dim. "  *
              "One rate per state is expected, the loss state included (its own entry is ignored).")
    deph = isnothing(dephasingRates) ? zeros(dim, dim) : dephasingRates
    size(deph) == (dim, dim)  ||
        error("Liouville.buildRelaxation(): dephasingRates is $(size(deph)) for a level space of dimension $dim.")
    all(loss .>= 0.)  ||  error("Liouville.buildRelaxation(): a NEGATIVE loss rate was given; a rate out of a state cannot "  *
                                "be negative, and a negative one would grow the population without bound.")

    return( Liouville.Relaxation(gauge, spontaneous, loss, deph) )
end


"""
`Liouville.totalWidth(relax::Liouville.Relaxation, i::Int64)`
    ... gives the total rate at which state i loses population, i.e. the sum of its spontaneous channels inside the space and
        its loss rate out of it. This is the Gamma_i that damps every coherence the state takes part in. A `gamma::Float64` is
        returned.
"""
function totalWidth(relax::Liouville.Relaxation, i::Int64)

    return( sum(relax.spontaneous[i, :]) + relax.loss[i] )
end


"""
`Liouville.coherenceDamping(relax::Liouville.Relaxation, i::Int64, j::Int64)`
    ... gives the damping rate of the coherence rho_ij, which for purely radiative decay is (Gamma_i + Gamma_j)/2 plus any
        extra pure dephasing supplied by the caller. A `rate::Float64` is returned.

        THE FACTOR 1/2 IS THE POINT OF HAVING THIS AS ITS OWN METHOD. A coherence decays at HALF the sum of the two
        population widths, not at their sum, and writing it inline at each use is how that factor gets lost. Any extra
        dephasing -- collisions, the pulse's own finite coherence time, an FEL's energy spread treated as a dephasing rather
        than as a detuning -- is added on top and is the caller's model, not JAC's.
"""
function coherenceDamping(relax::Liouville.Relaxation, i::Int64, j::Int64)

    return( 0.5 * (Liouville.totalWidth(relax, i) + Liouville.totalWidth(relax, j)) + relax.dephasing[i,j] )
end


"""
`Liouville.reportRelaxation(stream::IO, space::Liouville.LevelSpace, relax::Liouville.Relaxation)`
    ... prints the three groups of rates separately -- computed spontaneous, user-supplied loss, user-supplied dephasing --
        together with each state's total width and the lifetime that follows from it, so that a reader can see at a glance
        which numbers came from JAC and which were put in by hand. Nothing is returned.
"""
function reportRelaxation(stream::IO, space::Liouville.LevelSpace, relax::Liouville.Relaxation)
    nx = 108
    println(stream, " ")
    println(stream, "  Incoherent rates of the Liouville evolution, in the $(relax.gauge) gauge:")
    println(stream, "\n     + 'spontaneous' is COMPUTED by JAC from its own E1 amplitudes, between SELECTED states only.")
    println(stream,   "     + 'loss' and 'dephasing' are MODEL INPUT supplied by the caller; a zero there is a choice, not a result.")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(16, "State"; na=2)       * TableStrings.center(20, "sum A(down) [1/s]"; na=2) *
                TableStrings.center(18, "loss [1/s]"; na=2)  * TableStrings.center(20, "total width [1/s]"; na=2) *
                TableStrings.center(18, "lifetime [s]"; na=2)
    println(stream, sa);    println(stream, "  ", TableStrings.hLine(nx))

    for  st  in  space.states
        st.isLoss  &&  continue
        aSum  = sum(relax.spontaneous[st.index, :])
        gamma = Liouville.totalWidth(relax, st.index)
        cnv(x) = Defaults.convertUnits("rate: from atomic to 1/s", x)
        sa = "  " * TableStrings.center(16, st.notation; na=2) *
                    TableStrings.center(20, @sprintf("%.4e", cnv(aSum)); na=2) *
                    TableStrings.center(18, @sprintf("%.4e", cnv(relax.loss[st.index])); na=2) *
                    TableStrings.center(20, @sprintf("%.4e", cnv(gamma)); na=2) *
                    TableStrings.center(18, gamma > 0. ? @sprintf("%.4e", 1.0/cnv(gamma)) : "stable"; na=2)
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end
