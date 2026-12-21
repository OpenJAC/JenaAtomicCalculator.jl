
#####################################################################################################################
#####  Channel determination for the inner-region basis (Stage R-2a; channel-CSF generation follows in R-2b)  #####
#####################################################################################################################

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
