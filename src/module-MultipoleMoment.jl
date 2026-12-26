
"""
`module  JAC.MultipoleMoment`  
... a submodel of JAC that contains all methods for computing (electric) dipole D_z amplitudes 
    between two bound-state levels.

    STATUS, 11-Dec-2026: THE PARKING IS LIFTED BY RETIREMENT -- the transitionAmplitude routine of this module IS DELETED, on the
    maintainer's decision, and the rest of this module is unaffected and in service. It is recorded here rather than only in
    a commit because somebody will come looking for the function.

    IT NEVER RETURNED A NUMBER, and it is worth knowing why before anyone writes it again. It asked for its angular
    coefficients through the Ratip2013 route, whose include is commented out of `JenaAtomicCalculator.jl`, so a call raised
    `UndefVarError: AngularCoefficientsRatip2013` -- which is why nothing ever validated the routine. ROUTING IT THROUGH
    `SpinAngular` WAS TRIED AND WITHDRAWN: it then ran and obeyed the E1 selection rule, but its two gauges disagreed in SIGN
    (length/velocity ratio -0.57 and -1.45 at the true transition energy) and against `PhotoEmission.amplitude` for the SAME
    transition of Be-like C it came out too large by a factor of 1974 in length and 9309 in velocity. So the angular algebra
    was not at fault and the NORMALIZATION was; a revival needs that derived against `PhotoEmission`, not guessed.

    AND ONE METHOD WENT WITH IT, FOR THE SAME REASON AND NOT AS COLLATERAL: `amplitude(mp::EmMultipole, gauge, omega,
    fLevel, iLevel, grid)` did nothing but DELEGATE to `transitionAmplitude`, so it had never been callable either -- it
    raised the parking error from its own first statement. This was found by RUNNING `examples/example-Ba.jl` after the
    deletion, not by reading: a caller count had put it among the live functions. Nothing in `src/` ever called it.

    WHAT REMAINS IS IN SERVICE AND UNTOUCHED: `amplitude(K::Integer, level, grid)` (called by `StarkShift`),
    `dipoleAmplitude` and `emmStaticAmplitude`, which reach their coefficients through `SpinAngular` directly and never
    through the retired routine. For a multipole TRANSITION amplitude use `PhotoEmission.amplitude(Basics.Absorption(), mp,
    gauge, omega, fLevel, iLevel, grid)`, which the test suite and several examples exercise.
"""
module MultipoleMoment


using Printf, ..AngularMomentum, ..Basics, ..Defaults, ..InteractionStrength, ..ManyElectron, ..Radial, ..RadialIntegrals, ..SpinAngular


"""
`MultipoleMoment.amplitude(K::Integer, level::Level, grid::Radial.Grid; display::Bool=false)`  
    ... to compute the K-th order (static) electric multipole-moment < alpha J J | Θ^(K) | alpha J J >  
        for the given level. A value::Float64 is returned.
        This functon has been contributed by Jan Gilles (2024) but is rather different and mixes 
        normal and reduced ME; it should become obsolete in a later version.
"""
function amplitude(K::Integer, level::Level, grid::Radial.Grid; display::Bool=false)


    radialParts = Dict()
    angularParts = Dict()
    for (sub1, orb1) in level.basis.orbitals, (sub2, orb2) in level.basis.orbitals
        radialParts[sub1, sub2] = RadialIntegrals.rkDiagonal(K, orb1, orb2, grid)
        # the former CL_reduced_me_rb convention: Grant's reduced matrix element divided by
        # sqrt(2 j_a + 1), with j_a from the FIRST argument as passed (10-Aug-2026).
        angularParts[sub1, sub2] = AngularMomentum.CL_reduced_me(sub1, K, sub2) /
                                       sqrt( Basics.subshell_2j(sub1) + 1 )
    end

    moment = 0.0
    for i=1:length(level.mc), j=1:length(level.mc)
        if (level.mc[i] == 0 || level.mc[j] == 0)
            continue
        end

        if Defaults.saGG()
            operator = SpinAngular.OneParticleOperator(K, Basics.multipoleParity(EmMultipole(K, true)))
            spinAngularCoeffs = SpinAngular.computeCoefficients(operator, level.basis.csfs[i], level.basis.csfs[j], level.basis.subshells)
        end

        csfME = 0.0
        for coeff in spinAngularCoeffs
            csfME += coeff.T * radialParts[coeff.a, coeff.b] * angularParts[coeff.a, coeff.b]
        end

        moment += csfME * level.mc[i] * level.mc[j]
    end

    j = level.J.num/level.J.den
    wigner3jvalue = AngularMomentum.Wigner_3j(j, K, j, j, 0, -j)
    moment = moment * (-1)^(2*j - K + 1) * wigner3jvalue * sqrt(2*j+1)


    if display
        sa = @sprintf("%.5e", moment)
        println("   <level=$(level.index) [J=$(level.J)$(string(level.parity)), M=J] | Θ^($(K)) | " *
                    "level=$(level.index) [J=$(level.J)$(string(level.parity)), M=J] > = " * sa)
    end

    return( moment )
end


"""
`MultipoleMoment.dipoleAmplitude(finalLevel::Level, initialLevel::Level, grid::Radial.Grid; display::Bool=false)`
        ... to compute the dipole amplitude   <(alpha_f J_f, kappa) J_i || D || alpha_i J_i>  for the given final
        and initial level. A value::ComplexF64 is returned.

        THE sqrt(2J_f+1) IS APPLIED HERE, AND UNTIL 13-Dec-2026 IT WAS NOT -- the same factor, for the same
        reason, that `emmStaticAmplitude` gained on 15-Sep-2026 (see that docstring): `SpinAngular.
        computeCoefficients` returns the rank-k coefficients, k=1 here, up to this factor. The gap was found
        three times independently before being fixed -- a hydrogen rank-0..4 calibration against the exact
        analytic reduced matrix element (22-Aug-2026), a `SuperConfigurations` one-electron test showing
        `|amplitude|^2` short of the correct line strength by exactly `(2J_f+1)` (17-Oct-2026), and
        `examples/example-Pb.jl` branch d calibrating against `PhotoEmission`'s independently validated Einstein
        A (20-Oct-2026) -- and left unrepaired each time because the fix belonged to a `MultipoleMoment` task,
        not to the one that found it.
"""
function dipoleAmplitude(finalLevel::Level, initialLevel::Level, grid::Radial.Grid; display::Bool=false)

    if     finalLevel.parity == initialLevel.parity
        amplitude = 0.0 + 0.0 * im
    else
        nf = length(finalLevel.basis.csfs);    ni = length(initialLevel.basis.csfs)
        printstyled("Compute dipole matrix of dimension $nf x $ni in the final- and initial-state bases " *
                    "for the transition [$(initialLevel.index)- $(finalLevel.index)] ... ", color=:light_green)
        matrix = zeros(ComplexF64, nf, ni)

        for  r = 1:nf
            for  s = 1:ni
                # Calculate the spin-angular coefficients
                if  Defaults.saGG()
                    subshellList = initialLevel.basis.subshells
                    opa = SpinAngular.OneParticleOperator(1, Basics.multipoleParity(EmMultipole(1, true)))
                    waG = SpinAngular.computeCoefficients(opa, finalLevel.basis.csfs[r], initialLevel.basis.csfs[s], subshellList)
                    wa  = waG
                end

                for  coeff in wa
                    # eMultipole at k = 1, not InteractionStrength.dipole: the two compute the same electric-dipole reduced
                    # matrix element and differ by exactly sqrt(2 j_a + 1), which eMultipole divides out and dipole does not.
                    # coeff.T arrives GRASP-dressed, so only the eMultipole form pairs correctly with it -- the same pairing
                    # the rank-k branch below already uses.
                    tamp  = InteractionStrength.eMultipole(1, finalLevel.basis.orbitals[coeff.a], initialLevel.basis.orbitals[coeff.b], grid)
                    matrix[r,s] = matrix[r,s] + coeff.T * tamp
                end
            end
        end
        printstyled("done. \n", color=:light_green)
        # sqrt(2J_f+1): see the docstring.  SpinAngular's rank-k coefficients give the reduced matrix element up
        # to this factor, and it belongs here rather than at a call site (Rule 18).
        amplitude::ComplexF64 = sqrt( Basics.twice(finalLevel.J) + 1.0 ) * transpose(finalLevel.mc) * matrix * initialLevel.mc
    end

    if  display
        sa = @sprintf("%.5e", amplitude.re) * "  " * @sprintf("%.5e", amplitude.im)
        println("    < level=$(finalLevel.index) [J=$(finalLevel.J)$(string(finalLevel.parity))] || D ||" *
                " $(initialLevel.index) [$(initialLevel.J)$(string(initialLevel.parity))] >  = " * sa)
        printSummary, iostream = Defaults.getDefaults("summary flag/stream")
        if  printSummary
            println(iostream, "    Dipole amplitude:  < level=$(finalLevel.index) [J=$(finalLevel.J)$(string(finalLevel.parity))] || D ||" *
                                " $(initialLevel.index) [$(initialLevel.J)$(string(initialLevel.parity))] >  = " * sa)
        end
    end
    
    return( amplitude )
end


"""
`MultipoleMoment.emmStaticAmplitude(k::Int64, finalLevel::Level, initialLevel::Level, grid::Radial.Grid; display::Bool=false)`  
        ... to compute the (reduced static) electric-multipole-moment (EMM) amplitude   
            <alpha_f J_f || T^(Ek) || alpha_i J_i>  for the given final and initial level. A value::ComplexF64 is returned.

        THE sqrt(2J_f+1) IS APPLIED HERE, AND UNTIL 15-Sep-2026 IT WAS NOT.  `SpinAngular.computeCoefficients` returns
        the rank-k coefficients in a normalization that yields the reduced matrix element up to that factor -- the same
        convention `WeakInteractionMoment.oneParticleAmplitude` absorbs, where both factors were MEASURED against exact
        one-electron reduced matrix elements rather than assumed.  This routine contracted them without it and so
        returned an amplitude too small by sqrt(2J_f+1).

        WHICH SIDE WAS RIGHT WAS DECIDED BY PUBLISHED DATA, not by inspection -- that the two routines differed had been
        known since `examples/example-Cn.jl` branch a printed them side by side.  Against Cserveny & Roberts,
        PRA 112, 032816 (2025), Table II for Ba+ (all-order, Breit + QED, ~1 %), the ratios of the UNNORMALIZED
        amplitudes to the published values are 0.813 / 0.571 / 0.558 / 0.458 for <6s||d||6p_1/2>, <6s||d||6p_3/2>,
        <6s||Q2||5d_3/2>, <6s||Q2||5d_5/2> -- NOT constant, so not a convention difference at all -- while divided by
        sqrt(2J_f+1) they become 1.150 / 1.142 / 1.116 / 1.122, i.e. ONE 12-15 % mean-field error common to all four.
        Rule 18: the factor belongs here, not at a call site;  the hand-compensation that branch g of that example
        carried is exactly the drift the rule exists to stop.

        AND THE TWO SUBSHELL LISTS ARE MERGED, as `oneParticleAmplitude` merges them.  Passing
        `initialLevel.basis.subshells` alone raised a `BoundsError` whenever the two levels came from separately
        computed multiplets, which is the ordinary way a polarizibility or Stark calculation obtains them.
"""
function emmStaticAmplitude(k::Int64, finalLevel::Level, initialLevel::Level, grid::Radial.Grid; display::Bool=false)
    # An electric multipole operator of rank k has parity (-1)^k: for even k, the reduced matrix
    # element vanishes unless finalLevel/initialLevel share the SAME parity; for odd k (e.g. the E1
    # dipole), it vanishes unless they have OPPOSITE parity. A blind "parity must differ" guard is
    # only correct for even k; for odd k it lets a diagonal (finalLevel===initialLevel, trivially
    # same-parity) call silently "pass through" and compute a spurious nonzero value instead of the
    # true zero required by the parity selection rule.
    if     iseven(k)  &&  finalLevel.parity != initialLevel.parity     amplitude = 0.
    elseif isodd(k)   &&  finalLevel.parity == initialLevel.parity     amplitude = 0.
    else
        # THE TWO LEVELS MAY COME FROM SEPARATELY COMPUTED MULTIPLETS, and then their subshell lists differ; using
        # the initial level's list alone indexes the final level's CSFs against the wrong subshells and raises a
        # BoundsError.  Merged here exactly as WeakInteractionMoment.oneParticleAmplitude merges them.
        if  initialLevel.basis.subshells == finalLevel.basis.subshells
            iLevel = initialLevel;    fLevel = finalLevel
        else
            subshells = Basics.merge(initialLevel.basis.subshells, finalLevel.basis.subshells)
            iLevel    = Level(initialLevel, subshells);     fLevel = Level(finalLevel, subshells)
        end
        nf = length(fLevel.basis.csfs);    ni = length(iLevel.basis.csfs)
        if display   printstyled("Compute (static) EMM matrix of dimension $nf x $ni in the final- and initial-state bases " *
                                 "for the transition [$(initialLevel.index)- $(finalLevel.index)] ... ", color=:light_green)     end
        matrix = zeros(Float64, nf, ni)

        for  r = 1:nf
            for  s = 1:ni
                if  fLevel.mc[r] == 0  ||  iLevel.mc[s] == 0    continue    end
                    
                subshellList = iLevel.basis.subshells
                opa = SpinAngular.OneParticleOperator(k, Basics.multipoleParity(EmMultipole(k, true)))
                wa  = SpinAngular.computeCoefficients(opa, fLevel.basis.csfs[r], iLevel.basis.csfs[s], subshellList) 

                for  coeff in wa
                    tamp = InteractionStrength.eMultipole(k, fLevel.basis.orbitals[coeff.a], iLevel.basis.orbitals[coeff.b], grid)
                    matrix[r,s] = matrix[r,s] + coeff.T * tamp  
                end
            end
        end
        if display   printstyled("done. \n", color=:light_green)   end
        # sqrt(2J_f+1): see the docstring.  SpinAngular's rank-k coefficients give the reduced matrix element up to
        # this factor, and it belongs here rather than at a call site (Rule 18).
        amplitude = sqrt( Basics.twice(fLevel.J) + 1.0 ) * transpose(fLevel.mc) * matrix * iLevel.mc 
    end

    if  display
        sa = @sprintf("%.5e", amplitude.re) * "  " * @sprintf("%.5e", amplitude.im)
        println("    < level=$(finalLevel.index) [J=$(finalLevel.J)$(string(finalLevel.parity))] || T^(E$k) ||" *
                " $(initialLevel.index) [$(initialLevel.J)$(string(initialLevel.parity))] >  = " * sa)
        printSummary, iostream = Defaults.getDefaults("summary flag/stream")
        if  printSummary
            println(iostream,  "    EMM amplitude:  < level=$(finalLevel.index) [J=$(finalLevel.J)$(string(finalLevel.parity))] || T^(E$k) ||" *
                               " $(initialLevel.index) [$(initialLevel.J)$(string(initialLevel.parity))] >  = " * sa)
        end
    end
    
    return( amplitude )
end


end # module
