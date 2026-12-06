
"""
`struct  Liouville.BasisState`
    ... defines one state of the working level space of a Liouville time evolution. In a J-RESOLVED level space, one
        BasisState is one atomic level: the magnetic sublevels are not resolved, so no alignment, no polarization
        transfer and no interference between Raman pathways of different M can be described. See the module docstring
        of module-Liouville.jl for what that excludes, and Liouville.AbstractLevelResolution for the intended
        extension.

    + index            ::Int64            ... position of this state in the density matrix, 1 ... dimension.
    + notation         ::String           ... short name of the state, as the user wishes to see it in a table.
    + level            ::Level            ... the atomic level itself, as computed self-consistently; carries J, parity and energy.
    + isLoss           ::Bool             ... true for the artificial state that collects everything which leaves the level space.
"""
struct  BasisState
    index              ::Int64
    notation           ::String
    level              ::Level
    isLoss             ::Bool
end


"""
`Liouville.BasisState()`  ... constructor for an 'empty' instance of Liouville.BasisState. A `state::Liouville.BasisState` is returned.
"""
function BasisState()
    BasisState( 0, "none", Level(), false )
end


function Base.show(io::IO, state::Liouville.BasisState)
    println(io, "index:       $(state.index)  ")
    println(io, "notation:    $(state.notation)  ")
    println(io, "level:       $(state.level)  ")
    println(io, "isLoss:      $(state.isLoss)  ")
end


"""
`struct  Liouville.LevelSpace`
    ... defines the working level space of a Liouville time evolution, i.e. the ordered set of states that the density matrix
        is built over, together with the one state that collects the loss. It is built once per computation and is then fixed:
        every coupling matrix, every relaxation rate and every density matrix in the computation is indexed by it, so nothing
        downstream has to agree separately about which row means which level.

    + states           ::Array{Liouville.BasisState,1}   ... the states, in the order they occupy in the density matrix.
    + lossIndex        ::Int64                           ... index of the loss state, or 0 if the space carries none.
    + isJResolved      ::Bool                            ... true if one state is one atomic level (M not resolved).
"""
struct  LevelSpace
    states             ::Array{Liouville.BasisState,1}
    lossIndex          ::Int64
    isJResolved        ::Bool
end


"""
`Liouville.LevelSpace()`  ... constructor for an 'empty' instance of Liouville.LevelSpace. A `space::Liouville.LevelSpace` is returned.
"""
function LevelSpace()
    LevelSpace( Liouville.BasisState[], 0, true )
end


function Base.show(io::IO, space::Liouville.LevelSpace)
    println(io, "LevelSpace of dimension $(length(space.states)), J-resolved = $(space.isJResolved), "  *
                "loss state at index $(space.lossIndex) (0 = none)")
end


"""
`Liouville.dimension(space::Liouville.LevelSpace)`
    ... gives the dimension of the level space, i.e. the number of rows of every density matrix, coupling matrix and
        relaxation matrix built over it. The loss state, if present, is counted. A `dim::Int64` is returned.
"""
function dimension(space::Liouville.LevelSpace)

    return( length(space.states) )
end


"""
`Liouville.buildLevelSpace(multiplet::Multiplet, levelSelection::LevelSelection, notations::Array{String,1};
                           addLossChannel::Bool=true)`
    ... builds the J-resolved working level space from the levels of the given multiplet that `levelSelection` selects, in the
        order in which the selection names them, so that the user controls which row of the density matrix is which. One
        notation string is required per selected level; the loss state appends its own. A
        `space::Liouville.LevelSpace` is returned.

        THE SELECTION IS BY INDEX AND THE ORDER IS THE USER'S, DELIBERATELY. A Liouville computation is set up around a
        named role for each level -- ground, inner-shell excited, the stimulated and the spontaneous decay level -- and that
        role is not recoverable from J, parity or energy. So this method does not sort, and it does not silently drop a level
        it cannot find: a selected index that the multiplet does not hold is an error, because a level space quietly one
        state short produces a plausible evolution for the wrong system.

        THE LOSS STATE IS NOT AN ATOMIC LEVEL. With `addLossChannel = true` a last state is appended which carries no level
        of its own and collects every population that leaves the selected space -- autoionization, photoionization, decay to
        levels outside the selection. It exists so that the trace of the density matrix is conserved and can be used as a
        check (see Liouville.checkDensityMatrix); without it, loss makes the trace decay and the most useful invariant of the
        whole evolution is lost.
"""
function buildLevelSpace(multiplet::Multiplet, levelSelection::LevelSelection, notations::Array{String,1};
                         addLossChannel::Bool=true)
    levelSelection.active  ||  error("Liouville.buildLevelSpace(): a LevelSelection with active = false selects nothing, so no "  *
                                     "level space can be built. Name the levels explicitly, in the order they are to occupy "    *
                                     "in the density matrix.")
    isempty(levelSelection.indices)  &&  error("Liouville.buildLevelSpace(): levelSelection carries no indices. Selection by "   *
                                               "symmetry is not supported here, since a Liouville level space needs an ORDER "   *
                                               "and a symmetry pair does not give one.")
    indices = levelSelection.indices
    length(notations) == length(indices)  ||
        error("Liouville.buildLevelSpace(): one notation is needed per selected level -- got $(length(notations)) notation(s) "  *
              "for $(length(indices)) selected level(s). The notations name the ROLE of each level in the scheme and cannot "   *
              "be inferred from the level itself.")

    states = Liouville.BasisState[]
    for  (i, idx)  in  enumerate(indices)
        found = findfirst(lev -> lev.index == idx, multiplet.levels)
        isnothing(found)  &&
            error("Liouville.buildLevelSpace(): level index $idx was selected but is not in the multiplet, whose indices are "  *
                  "$( [lev.index for lev in multiplet.levels] ). A level space one state short would evolve a different "      *
                  "system and look perfectly healthy, so this is an error rather than a warning.")
        push!( states, Liouville.BasisState(i, notations[i], multiplet.levels[found], false) )
    end

    lossIndex = 0
    if  addLossChannel
        lossIndex = length(states) + 1
        push!( states, Liouville.BasisState(lossIndex, "loss", Level(), true) )
    end

    return( Liouville.LevelSpace(states, lossIndex, true) )
end


"""
`Liouville.transitionEnergy(space::Liouville.LevelSpace, upper::Int64, lower::Int64)`
    ... gives the transition energy E(upper) - E(lower) in Hartree between two states of the level space, as the resonance
        frequency that a pulse has to be detuned from. It is POSITIVE when `upper` really is the higher level, and the sign is
        left as it comes out rather than taken absolute, since a detuning needs it. The loss state has no energy, so a call
        naming it is an error. An `omega::Float64` is returned.
"""
function transitionEnergy(space::Liouville.LevelSpace, upper::Int64, lower::Int64)
    su = space.states[upper];    sl = space.states[lower]
    (su.isLoss || sl.isLoss)  &&
        error("Liouville.transitionEnergy(): state $upper or $lower is the LOSS state, which carries no atomic level and "  *
              "therefore no transition energy. Loss is described by a rate into it, not by a frequency.")

    return( su.level.energy - sl.level.energy )
end


"""
`Liouville.displayLevelSpace(stream::IO, space::Liouville.LevelSpace)`
    ... displays the level space as a table: index, notation, symmetry and energy relative to the lowest state, so that a
        reader can check that the roles were assigned to the levels intended before any evolution is started. Nothing is
        returned.
"""
function displayLevelSpace(stream::IO, space::Liouville.LevelSpace)
    nx = 88
    println(stream, " ")
    println(stream, "  Working level space of the Liouville evolution, J-resolved (magnetic sublevels NOT resolved):")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(10, "Index"; na=2) * TableStrings.center(18, "Notation"; na=2) *
                TableStrings.center(14, "J^P"; na=2)   * TableStrings.center(22, "Energy - E_min [eV]"; na=2)
    println(stream, sa);    println(stream, "  ", TableStrings.hLine(nx))

    atomic = filter(st -> !st.isLoss, space.states)
    eMin   = isempty(atomic) ? 0. : minimum( st.level.energy  for st in atomic )
    for  st  in  space.states
        sa = "  " * TableStrings.center(10, string(st.index); na=2) * TableStrings.center(18, st.notation; na=2)
        if  st.isLoss
            sa = sa * TableStrings.center(14, "--"; na=2) * TableStrings.center(22, "(loss channel)"; na=2)
        else
            sym = LevelSymmetry(st.level.J, st.level.parity)
            sa  = sa * TableStrings.center(14, string(sym); na=2) *
                       TableStrings.center(22, @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", st.level.energy - eMin)); na=2)
        end
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end
