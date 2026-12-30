
#####################################################################################################################
#####  Channel determination and channel-CSF generation for the inner-region basis  ################################
#####################################################################################################################

"""
`Rmatrix.checkMixedTargetLevels(channels::Array{Rmatrix.Channel,1})`
    ... checks that the target levels of the given channels span the same space as their CSF. The CSF of the inner region are built from
        the individual CSF of the target, so that ALL levels of a symmetry that share these CSF must be given; if some were missing, a free
        electron could leave the inner region in a channel that does not exist. An error is raised if this is not the case; otherwise,
        nothing is returned.
"""
function checkMixedTargetLevels(channels::Array{Rmatrix.Channel,1})
    for  (kappa, symmetry) in unique( [ (ch.kappa, LevelSymmetry(ch.targetLevel.J, ch.targetLevel.parity))   for  ch in channels ] )
        levels = [ ch.targetLevel   for  ch in channels
                                    if  (ch.kappa, LevelSymmetry(ch.targetLevel.J, ch.targetLevel.parity)) == (kappa, symmetry) ]
        mixing = [ Rmatrix.extractTargetCsfs(level)   for  level in levels ]
        keyset = unique( reduce(vcat, [ collect(keys(mix))   for  mix in mixing ]) )
        C      = [ get(mix, key, 0.)   for  key in keyset, mix in mixing ]
        length(keyset) == length(levels)   &&   maximum(abs.(C' * C - LinearAlgebra.I)) < 1.0e-5   &&   continue
        error("Rmatrix.checkMixedTargetLevels(): the $(length(levels)) target levels of symmetry $symmetry are built from " *
              "$(length(keyset)) CSF. Mixed target levels must be orthonormal, and all levels that these CSF give rise to must be " *
              "included.")
    end

    return( nothing )
end


"""
`Rmatrix.determineChannels(targetLevels::Array{Level,1}, symmetry::Basics.LevelSymmetry, settings::Rmatrix.Settings)`
    ... determines, for every pair of a target level in `targetLevels` and a partial wave in `settings.kappaList`,
        whether coupling that partial wave to the target reaches the requested total `symmetry`, by applying
        `AngularMomentum.allowedTotalSymmetries` to the target's own (J,parity). Each surviving pair becomes one
        `Rmatrix.Channel`, carrying a freshly assigned placeholder `continuumSubshell` (the same `Subshell(1000+k,
        kappa)` convention `PhotoIonizationPseudostates` uses for its own pseudostate ladder) and a threshold energy
        taken from the target level itself. A channels::Array{Rmatrix.Channel,1} is returned, in the order the
        (targetLevel, kappa) pairs were tried -- target levels in the order given, partial waves in
        `settings.kappaList`'s own order.
"""
function determineChannels(targetLevels::Array{Level,1}, symmetry::Basics.LevelSymmetry, settings::Rmatrix.Settings)
    channels = Channel[]
    nextIndex = 1
    for  targetLevel  in  targetLevels
        symt = LevelSymmetry(targetLevel.J, targetLevel.parity)
        for  kappa  in  settings.kappaList
            symmetry in AngularMomentum.allowedTotalSymmetries(symt, kappa)   ||   continue
            continuumSubshell = Subshell(1000 + nextIndex, kappa)
            push!( channels, Channel(targetLevel, kappa, continuumSubshell, targetLevel.energy) )
            nextIndex = nextIndex + 1
        end
    end

    return( channels )
end


"""
`Rmatrix.extractCsfKey(csf::CsfR, subshells::Array{Subshell,1}, omitted::Set{Subshell})`
    ... extracts the occupied subshells of csf with their occupation and coupling, apart from the omitted ones. Two CSF with the same key
        describe the same state, even if their lists of subshells differ. The subshells of the free electron always stand last; if they are
        omitted, the key is therefore that of the target CSF to which the free electron is coupled. A
        key::Array{Tuple{Subshell,Int64,Int64,AngularJ64,AngularJ64},1} is returned with the subshell, occupation, seniority, J and X.
"""
function extractCsfKey(csf::CsfR, subshells::Array{Subshell,1}, omitted::Set{Subshell})
    return( Tuple{Subshell,Int64,Int64,AngularJ64,AngularJ64}[
                (sh, csf.occupation[i], csf.seniorityNr[i], csf.subshellJ[i], csf.subshellX[i])
                for  (i, sh) in enumerate(subshells)   if  csf.occupation[i] > 0   &&   !(sh in omitted) ] )
end


"""
`Rmatrix.extractTargetCsfs(targetLevel::Level)`
    ... extracts the mixing coefficients of all CSF that have the symmetry of the target level; the CSF of other symmetries, which the
        basis of a multiplet also contains, cannot contribute. A Dict{Array{Tuple{Subshell,Int64,Int64,AngularJ64,AngularJ64},1},Float64}
        is returned, whose keys are those of `Rmatrix.extractCsfKey`.
"""
function extractTargetCsfs(targetLevel::Level)
    basis = targetLevel.basis

    return( Dict( Rmatrix.extractCsfKey(csf, basis.subshells, Set{Subshell}()) => targetLevel.mc[t]
                  for  (t, csf) in enumerate(basis.csfs)   if  csf.J == targetLevel.J   &&   csf.parity == targetLevel.parity ) )
end


"""
`Rmatrix.uniqueTargetConfigurations(targetLevel::Level)`
    ... extracts the DISTINCT occupation patterns found among `targetLevel.basis.csfs` -- several CSFs of a
        correlated target commonly share one configuration while differing only in subshell coupling, and each
        such configuration must be extended by the channel's continuum electron only ONCE, not once per CSF
        built on it. CSF of another symmetry than that of the level are left out, since they cannot contribute. A
        confs::Array{ConfigurationR,1} is returned, in the order the patterns first appear among `targetLevel.basis.csfs`.
"""
function uniqueTargetConfigurations(targetLevel::Level)
    subshells = targetLevel.basis.subshells
    confs     = ConfigurationR[];    seen = Set{Dict{Subshell,Int64}}()
    for  csf  in  targetLevel.basis.csfs
        csf.J == targetLevel.J   &&   csf.parity == targetLevel.parity   ||   continue
        occupation = Dict{Subshell,Int64}( subshells[i] => csf.occupation[i]  for i = 1:length(subshells)  if csf.occupation[i] > 0 )
        if  !(occupation in seen)
            push!( seen, occupation );    push!( confs, ConfigurationR(occupation, targetLevel.basis.NoElectrons) )
        end
    end

    return( confs )
end


"""
`Rmatrix.generateChannelCsfs(channels::Array{Rmatrix.Channel,1}, symmetry::Basics.LevelSymmetry)`
    ... builds the (N+1)-electron channel-type (continuum) CSFs for a channel list as returned by
        `Rmatrix.determineChannels` for ONE total `symmetry`. For every channel, EVERY distinct configuration of
        its own `targetLevel` (via `Rmatrix.uniqueTargetConfigurations`, not just the dominant CSF -- a
        correlated target is the normal case for a real inner region) is extended by one electron in that
        channel's placeholder `continuumSubshell` and expanded with `Basics.generateCsfRs`, keeping only the
        CSFs that reach `symmetry`. BOUND-TYPE (N+1)-electron correlation CSFs -- configurations with no
        continuum-channel structure at all -- are NOT generated here and are no part of this function's scope;
        see `b26.11` for where such a correlation layer would enter if it is ever added.
        Returns `(subshells::Array{Subshell,1}, csfs::Array{CsfR,1}, csfRanges::Dict{Int64,UnitRange{Int64}})`:
        `subshells` is every target and placeholder-continuum subshell across all channels, canonically sorted;
        `csfs` is the combined CSF list; `csfRanges[i]` is the range of `csfs` channel `channels[i]` contributed.
"""
function generateChannelCsfs(channels::Array{Rmatrix.Channel,1}, symmetry::Basics.LevelSymmetry)
    length(channels) == 0   &&   return( Subshell[], CsfR[], Dict{Int64,UnitRange{Int64}}() )

    targetSubshells = Subshell[]
    for  ch  in  channels
        for  sh  in  ch.targetLevel.basis.subshells    sh in targetSubshells   ||   push!(targetSubshells, sh)    end
    end
    continuumSubshells = unique( [ch.continuumSubshell for ch in channels] )
    subshells           = Base.sort( vcat(targetSubshells, continuumSubshells), lt=Base.isless )

    csfs      = CsfR[];    csfRanges = Dict{Int64,UnitRange{Int64}}()
    for  (idx, ch)  in  enumerate(channels)
        startIdx = length(csfs) + 1
        for  relconf  in  Rmatrix.uniqueTargetConfigurations(ch.targetLevel)
            extendedOccupation = merge( relconf.subshells, Dict(ch.continuumSubshell => 1) )
            extendedConf       = ConfigurationR( extendedOccupation, relconf.NoElectrons + 1 )
            for  csf  in  Basics.generateCsfRs(extendedConf, subshells)
                LevelSymmetry(csf.J, csf.parity) == symmetry   &&   push!(csfs, csf)
            end
        end
        startIdx > length(csfs)   &&   error("Rmatrix.generateChannelCsfs(): channel $idx (kappa = $(ch.kappa), " *
                                              "target $(LevelSymmetry(ch.targetLevel.J, ch.targetLevel.parity))) " *
                                              "produced no CSF of symmetry $symmetry, although determineChannels " *
                                              "said it should.")
        csfRanges[idx] = startIdx:length(csfs)
    end

    return( subshells, csfs, csfRanges )
end
