
#####################################################################################################################
#####  The per-(channel,basis-state) continuum CSF ladder  #########################################################
#####################################################################################################################

"""
`Rmatrix.generateContinuumLadder(channels::Array{Rmatrix.Channel,1}, continuumBasis::Dict{Int64,Basics.Eigen},
                                  symmetry::Basics.LevelSymmetry, primitives::Bsplines.Primitives)`
    ... expands `Rmatrix.determineChannels`'s SINGLE placeholder continuum subshell per channel into one
        DISTINCT subshell per RETAINED basis state of `continuumBasis` (as returned by
        `Rmatrix.generateContinuumBasis`), following the same `Subshell(2000+k, kappa)` convention
        `Rmatrix.determineChannels`'s own `Subshell(1000+k, kappa)` placeholders already use, kept clear of
        that earlier range so the two never collide. For every channel, EVERY retained state of
        `continuumBasis[channel.kappa]` is converted into a real, normalized `Radial.Orbital` via
        `Bsplines.generateOrbitalFromVector` and given its own subshell; EVERY unique configuration of the
        channel's own target (`Rmatrix.uniqueTargetConfigurations`, not only its dominant CSF) is then
        extended by that subshell and expanded with `Basics.generateCsfRs`, keeping only the CSFs that reach
        `symmetry` -- exactly `Rmatrix.generateChannelCsfs`'s own Stage R-2b recipe, just repeated once per
        kept state rather than once per channel. A channel's CSF count per state does not depend on WHICH
        state (coupling to a definite-kappa subshell depends only on its kappa and occupation, never on the
        placeholder's own principal-number label), so if one state of a channel reaches `symmetry` for a
        given target configuration, every other state of that same channel does too.

        `canonicalize=false` is passed to `Bsplines.generateOrbitalFromVector` DELIBERATELY -- a real defect,
        found and fixed 22-Dec-2026, not a style choice. Its default `canonicalize=true` flips an orbital's
        overall sign to make its largest B-spline coefficient positive, and `Bsplines.canonicalSign` picks
        that sign INDEPENDENTLY per state (confirmed: the first few retained states of one channel came out
        `+1, -1, -1, -1, -1`). Stage R-6's Bloch surface correction is built from `primitiveVectors`, the RAW,
        pre-flip eigenvectors; with `canonicalize=true` a one-particle coefficient connecting two DIFFERENT
        continuum states of opposite canonical sign would add that correction with the WRONG RELATIVE SIGN
        against the volume term (built from the flipped `orbitals`) -- invisible on the DIAGONAL (`a==b`,
        where the sign always squares away), which is exactly why Stage R-6's own test did not catch it.
        `canonicalize=false` keeps every orbital's sign identical to its own `primitiveVectors` entry, so the
        two terms stay consistent for every pair, not only the diagonal one.

        BOUND-TYPE (N+1)-electron correlation CSFs -- configurations with no continuum-channel structure at
        all -- are NOT generated here, exactly as `Rmatrix.generateChannelCsfs` already states; see `b26.11`
        for where such a correlation layer would enter if it is ever added. Building the (N+1)-electron
        Hamiltonian matrix itself over the returned ladder, its diagonalization, and surface-amplitude
        extraction are Stage R-6, NOT part of this function.

        Returns `(subshells::Array{Subshell,1}, orbitals::Dict{Subshell,Orbital}, csfs::Array{CsfR,1},
        csfRanges::Dict{Int64,UnitRange{Int64}}, channelSubshells::Dict{Int64,Array{Subshell,1}},
        primitiveVectors::Dict{Subshell,Vector{Float64}})`:
        `subshells` is every target and placeholder-continuum subshell across all channels and all their
        retained states, canonically sorted; `orbitals` holds the generated continuum orbital for every new
        placeholder subshell (not the target orbitals, which already live in each channel's own
        `targetLevel.basis.orbitals`); `csfs` is the combined CSF list; `csfRanges[i]` is the range of `csfs`
        channel `channels[i]` contributed, across ALL of its retained states; `channelSubshells[i]` is
        channel `channels[i]`'s own list of placeholder subshells, in `continuumBasis`'s own (ascending-
        energy) state order -- the bookkeeping a later Hamiltonian build needs to find, for a given CSF,
        which one-electron energy and boundary amplitude its own continuum subshell carries. `primitiveVectors`
        is, for every new placeholder subshell, the SAME B-spline-primitive eigenvector `continuumBasis` itself
        carried for that state (`eig.vectors[j]`, before `Bsplines.generateOrbitalFromVector` turned it into a
        tabulated `Radial.Orbital`) -- kept so that Stage R-6's Hamiltonian build can form the many-electron
        Bloch surface correction directly as a quadratic form against `Bsplines.setupBlochSurfaceMatrix`,
        rather than re-deriving it from the tabulated orbital.
"""
function generateContinuumLadder(channels::Array{Rmatrix.Channel,1}, continuumBasis::Dict{Int64,Basics.Eigen},
                                  symmetry::Basics.LevelSymmetry, primitives::Bsplines.Primitives)
    length(channels) == 0   &&   return( Subshell[], Dict{Subshell,Orbital}(), CsfR[], Dict{Int64,UnitRange{Int64}}(),
                                          Dict{Int64,Array{Subshell,1}}(), Dict{Subshell,Vector{Float64}}() )

    for  ch  in  channels
        haskey(continuumBasis, ch.kappa)   ||   error("Rmatrix.generateContinuumLadder(): continuumBasis has no " *
                                                        "entry for kappa = $(ch.kappa), needed by a channel " *
                                                        "targeting $(LevelSymmetry(ch.targetLevel.J, ch.targetLevel.parity)).")
    end

    # (1) One distinct placeholder subshell per (channel, retained state), each carrying its own real orbital.
    targetSubshells = Subshell[]
    for  ch  in  channels
        for  sh  in  ch.targetLevel.basis.subshells    sh in targetSubshells   ||   push!(targetSubshells, sh)    end
    end

    orbitals         = Dict{Subshell,Orbital}()
    primitiveVectors = Dict{Subshell,Vector{Float64}}()
    channelSubshells = Dict{Int64,Array{Subshell,1}}()
    nextIndex        = 1
    for  (idx, ch)  in  enumerate(channels)
        eig    = continuumBasis[ch.kappa]
        shList = Subshell[]
        for  j = 1:length(eig.values)
            sh                   = Subshell(2000 + nextIndex, ch.kappa);   nextIndex = nextIndex + 1
            orbitals[sh]         = Bsplines.generateOrbitalFromVector(sh, eig.values[j], eig.vectors[j], primitives;
                                                                       canonicalize=false)
            primitiveVectors[sh] = eig.vectors[j]
            push!(shList, sh)
        end
        channelSubshells[idx] = shList
    end

    continuumSubshells = vcat( [channelSubshells[idx] for idx = 1:length(channels)]... )
    subshells           = Base.sort( vcat(targetSubshells, continuumSubshells), lt=Base.isless )

    # (2) Regenerate the channel-type CSFs over this expanded subshell set -- every unique target configuration
    #     crossed with every retained state of that channel's own kappa.
    csfs      = CsfR[];    csfRanges = Dict{Int64,UnitRange{Int64}}()
    for  (idx, ch)  in  enumerate(channels)
        startIdx = length(csfs) + 1
        for  sh  in  channelSubshells[idx]
            for  relconf  in  Rmatrix.uniqueTargetConfigurations(ch.targetLevel)
                extendedOccupation = merge( relconf.subshells, Dict(sh => 1) )
                extendedConf       = ConfigurationR( extendedOccupation, relconf.NoElectrons + 1 )
                for  csf  in  Basics.generateCsfRs(extendedConf, subshells)
                    LevelSymmetry(csf.J, csf.parity) == symmetry   &&   push!(csfs, csf)
                end
            end
        end
        startIdx > length(csfs)   &&   error("Rmatrix.generateContinuumLadder(): channel $idx (kappa = $(ch.kappa), " *
                                              "target $(LevelSymmetry(ch.targetLevel.J, ch.targetLevel.parity))) " *
                                              "produced no CSF of symmetry $symmetry across any of its " *
                                              "$(length(channelSubshells[idx])) retained basis states, although " *
                                              "determineChannels said it should.")
        csfRanges[idx] = startIdx:length(csfs)
    end

    return( subshells, orbitals, csfs, csfRanges, channelSubshells, primitiveVectors )
end
