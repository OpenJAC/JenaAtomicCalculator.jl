
#####################################################################################################################
#####  The per-(channel,basis-state) continuum CSF ladder  #########################################################
#####################################################################################################################

"""
`Rmatrix.generateContinuumLadder(channels::Array{Rmatrix.Channel,1}, continuumBasis::Dict{Int64,Basics.Eigen},
                                  symmetry::Basics.LevelSymmetry, primitives::Bsplines.Primitives)`
    ... expands the SINGLE placeholder continuum subshell of each channel into one subshell `Subshell(2000+k, kappa)` per
        RETAINED state of `continuumBasis[kappa]` (`Rmatrix.generateContinuumBasis`), each with its own `Radial.Orbital`. EVERY
        unique configuration of a channel's target (`Rmatrix.uniqueTargetConfigurations`, not only its dominant CSF) is extended
        by each of these subshells and expanded with `Basics.generateCsfRs`, keeping the CSFs that reach `symmetry`.

        All channels of the same kappa share the subshells of the ladder, so that equal functions are recognized as equal. The index k
        counts the retained states of this kappa only. For the same targets, two symmetries therefore label the same function in the same
        way, and a level of one inner region can serve as the initial level of a transition into another.

        MIXED TARGET LEVELS.  Several target levels may share the same CSF, such as the levels of 2p^5 + 2p^4 3p. The ladder is built from
        the individual target CSF, each of which enters only once for each kappa, in the range of the first channel that contains it. The
        mixing of the target levels then follows from the Hamiltonian itself, and `Rmatrix.extractSurfaceAmplitudes` projects the surface
        amplitudes on the levels. This requires that all levels built from these CSF are given (`Rmatrix.checkMixedTargetLevels`).

        WHAT IS REFUSED, because the channels would be incomplete or the orbitals not orthogonal: a part of the target levels that mix with
        each other, and a ladder state that overlaps with an occupied target orbital (`Rmatrix.findTargetTwins`). One such case is harmless
        and is handled: for one-electron targets with orbitals of the bare nucleus, the same two-electron configuration can arise in two
        channels, such as 1s + (2p) and 2p + (1s); it is kept in the first of them only.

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

        BOUND-TYPE CSF.  If the basis is orthogonal to the target orbitals (`orthogonalTo` in `Rmatrix.generateContinuumBasis`), the
        ladder cannot describe a free electron that penetrates into an open target shell. Every target configuration is therefore
        also extended by the target orbitals of the channel's kappa as far as these can take another electron, such as 1s^2 2s + 2s
        = 1s^2 2s^2. These CSF stand at the end of the list, belong to no channel and have no surface amplitude. Further
        correlation CSF are not generated here.

        Returns `(subshells::Array{Subshell,1}, orbitals::Dict{Subshell,Orbital}, csfs::Array{CsfR,1},
        csfRanges::Dict{Int64,UnitRange{Int64}}, channelSubshells::Dict{Int64,Array{Subshell,1}},
        primitiveVectors::Dict{Subshell,Vector{Float64}})`:
        `subshells` is every target and placeholder-continuum subshell across all channels and all their
        retained states, canonically sorted; `orbitals` holds the generated continuum orbital for every new
        placeholder subshell (not the target orbitals, which already live in each channel's own
        `targetLevel.basis.orbitals`); `csfs` is the combined CSF list; `csfRanges[i]` is the range of `csfs`
        channel `channels[i]` contributed, across ALL of its retained states, and is empty if earlier channels contain all of its target
        CSF, while bound-type CSF follow after the last range; `channelSubshells[i]` lists the ladder subshells that occur in the CSF of
        channel `channels[i]`, in `continuumBasis`'s own (ascending-energy) state order -- the bookkeeping a later Hamiltonian build needs
        to find, for a given CSF, which one-electron energy and boundary amplitude its own continuum subshell carries. `primitiveVectors`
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

    targetSubshells = Subshell[];    targetOrbitals = Dict{Subshell,Orbital}()
    for  ch  in  channels
        for  sh  in  ch.targetLevel.basis.subshells    sh in targetSubshells   ||   push!(targetSubshells, sh)    end
        merge!(targetOrbitals, ch.targetLevel.basis.orbitals)
    end
    Rmatrix.checkMixedTargetLevels(channels)

    # (1) One subshell and orbital per (kappa, retained state). All channels of one kappa SHARE them: if each channel had its own
    #     label for the same function, the Hamiltonian would treat equal functions as orthogonal and miss the interaction within
    #     the target between two channels.
    orbitals         = Dict{Subshell,Orbital}()
    primitiveVectors = Dict{Subshell,Vector{Float64}}()
    ladderOf         = Dict{Int64,Array{Subshell,1}}()
    for  kappa  in  unique( [ch.kappa for ch in channels] )
        eig    = continuumBasis[kappa]
        shList = Subshell[]
        for  j = 1:length(eig.values)
            sh                   = Subshell(2000 + j, kappa)
            orbitals[sh]         = Bsplines.generateOrbitalFromVector(sh, eig.values[j], eig.vectors[j], primitives;
                                                                       canonicalize=false)
            primitiveVectors[sh] = eig.vectors[j]
            push!(shList, sh)
        end
        ladderOf[kappa] = shList
    end

    subshells = Base.sort( vcat(targetSubshells, collect(keys(orbitals))), lt=Base.isless )
    twins     = Rmatrix.findTargetTwins(channels, targetOrbitals, ladderOf, orbitals, primitives.grid)

    # (2) Extend every target CSF by every ladder state of the channel's kappa, unless an earlier channel has done so already.
    csfs             = CsfR[];    csfRanges = Dict{Int64,UnitRange{Int64}}()
    channelSubshells = Dict{Int64,Array{Subshell,1}}()
    ladderSubshells  = Set{Subshell}( keys(orbitals) )
    partners         = Dict{Any,Set{Subshell}}()                     # (target CSF, kappa) => ladder subshells
    pairs            = Set{Set{Subshell}}()                          # two-electron configurations made of target orbitals only
    for  (idx, ch)  in  enumerate(channels)
        startIdx = length(csfs) + 1
        targets  = collect( keys( Rmatrix.extractTargetCsfs(ch.targetLevel) ) )
        newOnes  = Set( filter( key -> !haskey(partners, (key, ch.kappa)), targets ) )
        for  key in newOnes    partners[(key, ch.kappa)] = Set{Subshell}()    end
        confs    = length(newOnes) == 0   ?   ConfigurationR[]   :   Rmatrix.uniqueTargetConfigurations(ch.targetLevel)
        for  sh  in  ladderOf[ch.kappa]
            for  relconf  in  confs
                if  haskey(twins, sh)
                    twin = twins[sh]
                    haskey(relconf.subshells, twin)   &&
                        error("Rmatrix.generateContinuumLadder(): a ladder state of kappa = $(ch.kappa) is identical to the " *
                              "occupied target orbital $twin of the same channel; such a pair of equivalent electrons cannot " *
                              "be represented by the ladder.")
                    # A one-electron target: e.g. 2p + (1s) is the same configuration as 1s + (2p) of another channel.
                    pair = Set( [ first(keys(relconf.subshells)), twin ] )
                    pair in pairs   &&   continue
                    push!( pairs, pair )
                end
                extendedConf = ConfigurationR( merge( relconf.subshells, Dict(sh => 1) ), relconf.NoElectrons + 1 )
                for  csf  in  Basics.generateCsfRs(extendedConf, subshells)
                    LevelSymmetry(csf.J, csf.parity) == symmetry   ||   continue
                    key = Rmatrix.extractCsfKey(csf, subshells, ladderSubshells)
                    if  key in newOnes    push!(csfs, csf);    push!(partners[(key, ch.kappa)], sh)    end
                end
            end
        end
        used = filter( sh -> any( key -> sh in partners[(key, ch.kappa)], targets ), ladderOf[ch.kappa] )
        length(used) == 0   &&   error("Rmatrix.generateContinuumLadder(): channel $idx (kappa = $(ch.kappa), " *
                                              "target $(LevelSymmetry(ch.targetLevel.J, ch.targetLevel.parity))) " *
                                              "produced no CSF of symmetry $symmetry across any of its " *
                                              "$(length(ladderOf[ch.kappa])) retained basis states, although " *
                                              "determineChannels said it should.")
        csfRanges[idx]        = startIdx:length(csfs)
        channelSubshells[idx] = used
    end

    # (3) The free electron in the target orbitals themselves, unless they are part of the ladder already.
    boundConfs = Set{Dict{Subshell,Int64}}()
    occupied   = [ orb.subshell   for  orb in occupiedTargetOrbitals(channels) ]
    for  ch in channels,  relconf in Rmatrix.uniqueTargetConfigurations(ch.targetLevel),  shT in occupied
        (shT.kappa == ch.kappa   &&   !(shT in values(twins)))                                 ||   continue
        get(relconf.subshells, shT, 0) < Basics.subshell_2j(shT) + 1                           ||   continue
        occupation = merge( +, relconf.subshells, Dict(shT => 1) )
        occupation in boundConfs   &&   continue
        push!( boundConfs, occupation )
        for  csf  in  Basics.generateCsfRs( ConfigurationR(occupation, relconf.NoElectrons + 1), subshells )
            LevelSymmetry(csf.J, csf.parity) == symmetry   &&   push!(csfs, csf)
        end
    end

    return( subshells, orbitals, csfs, csfRanges, channelSubshells, primitiveVectors )
end


"""
`Rmatrix.findTargetTwins(channels::Array{Rmatrix.Channel,1}, targetOrbitals::Dict{Subshell,Orbital},
                          ladderOf::Dict{Int64,Array{Subshell,1}}, orbitals::Dict{Subshell,Orbital}, grid::Radial.Grid)`
    ... compares every occupied target orbital with the ladder states of the same kappa. The Hamiltonian assumes them to be
        orthogonal, which is true automatically only for different kappa. A ladder state that IS a target orbital can be treated
        for one-electron targets and is reported as its twin; every other overlap raises an error, since the matrix elements
        would be wrong without any sign of it. It is avoided by a basis that is orthogonal to the target orbitals (`orthogonalTo` in
        `Rmatrix.generateContinuumBasis`), which has no twins. A
        twins::Dict{Subshell,Subshell} is returned that gives the target subshell for each such ladder subshell.
"""
function findTargetTwins(channels::Array{Rmatrix.Channel,1}, targetOrbitals::Dict{Subshell,Orbital},
                          ladderOf::Dict{Int64,Array{Subshell,1}}, orbitals::Dict{Subshell,Orbital}, grid::Radial.Grid)
    occupied = Subshell[];    oneElectron = true
    for  ch in channels,  relconf in Rmatrix.uniqueTargetConfigurations(ch.targetLevel)
        relconf.NoElectrons == 1   ||   (oneElectron = false)
        for  sh in keys(relconf.subshells)    sh in occupied   ||   push!(occupied, sh)    end
    end

    twins = Dict{Subshell,Subshell}()
    for  shT in occupied,  shL in get(ladderOf, shT.kappa, Subshell[])
        ov = abs( RadialIntegrals.overlap(targetOrbitals[shT], orbitals[shL], grid) )
        if      ov < 1.0e-4                            continue
        elseif  oneElectron   &&   ov > 1.0 - 1.0e-4   twins[shL] = shT
        else    error("Rmatrix.findTargetTwins(): the target orbital $shT has an overlap of $ov with a ladder state of the " *
                      "same kappa, but the Hamiltonian assumes them to be orthogonal. Generate the basis with orthogonalTo = " *
                      "Rmatrix.occupiedTargetOrbitals(channels).")
        end
    end

    return( twins )
end
