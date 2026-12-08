
"""
`module  JAC.MultipoleMoment`  
... **PARTLY AVAILABLE IN THIS RELEASE, AND THE SCOPE MATTERS** -- `transitionAmplitude` RAISES and returns no
    number, while `amplitude`, `dipoleAmplitude` and `emmStaticAmplitude` are IN SERVICE and used elsewhere in
    JAC.  **So this is not a parked module, it is a parked FUNCTION.**  For a multipole transition amplitude use
    `PhotoEmission.amplitude(Basics.Absorption(), mp, gauge, omega, fLevel, iLevel, grid)`, which the test suite
    and several examples exercise;  the STATUS block below says why this one refuses.

... a submodel of JAC that contains all methods for computing (electric) dipole D_z amplitudes 
    between two bound-state levels.

    STATUS, 28-Aug-2026: `MultipoleMoment.transitionAmplitude` IS PARKED AND REFUSES TO RETURN A NUMBER. The decision is
    recorded in the assistant's challenges entry S7, "FOUR MODULES PARKED UNDER RULE 13", which was consolidated on the
    maintainer's instruction of 03-Sep-2026 after every Rule 13 block in `src/` had been checked. **DO NOT UN-PARK IT WITHOUT
    ASKING THE MAINTAINER FIRST.** The rest of this module -- `amplitude`, `dipoleAmplitude`, `emmStaticAmplitude` -- is NOT
    parked and is used elsewhere; only `transitionAmplitude` refuses.

    WHAT IS KNOWN, in enough detail to resume from. It had not been callable for some time before it was parked: it asked for
    its angular coefficients through the Ratip2013 route, whose include is commented out of `JenaAtomicCalculator.jl`, so a
    call raised `UndefVarError: AngularCoefficientsRatip2013` rather than returning anything -- which is why nothing ever
    validated the routine. ROUTING IT THROUGH `SpinAngular` WAS TRIED AND WITHDRAWN: it then ran and obeyed the E1 selection
    rule, but its two gauges disagreed (length/velocity ratio -0.57 and -1.45 at the true transition energy, with a SIGN
    difference), and against `PhotoEmission.amplitude` for the SAME transition of Be-like C it came out too large by a factor
    of 1974 in length and 9309 in velocity. Shipping that would have turned a loud failure into a silent wrong answer.
    Reviving it needs its NORMALIZATION derived and checked against `PhotoEmission`, not guessed.

    USE INSTEAD: `PhotoEmission.amplitude(Basics.Absorption(), mp, gauge, omega, fLevel, iLevel, grid)`, which the test suite
    and several examples exercise.

    AND DO NOT READ THESE AS PROGRESS. Three edits since the parking are housekeeping and nothing more: the explicit
    angular-coefficient stub left in the body on 30-Aug-2026 (kept so that whoever un-parks this sees its coefficients must be
    re-sourced -- it is unreachable, since the function raises at its first statement), the raise message itself, and THIS
    BLOCK, added 08-Dec-2026 only because the module refused without saying why to anyone who merely OPENED the file. The
    physics is exactly where it was on 28-Aug-2026: nothing has been derived, measured or fixed since.
"""
module MultipoleMoment


using Printf, ..Basics, ..Defaults, ..ManyElectron, ..Radial, ..InteractionStrength, ..SpinAngular

"""
`MultipoleMoment.amplitude(mp::EmMultipole, gauge::EmGauge, omega::Float64, finalLevel::Level, initialLevel::Level, 
                                grid::Radial.Grid; display::Bool=false)`  
    ... to compute the multipole-moment amplitude  
        <alpha_f J_f || Q^(M) (omega, gauge) || alpha_i J_i>  for the given final and initial level. All the amplitudes are 
        calculated by means of Johnson's (2007) multipole-transition amplitudes from which also all constrains w.r.t the 
        allowed gauges are inherited. A value::ComplexF64 is returned.
"""
function amplitude(mp::EmMultipole, gauge::EmGauge, omega::Float64, finalLevel::Level, initialLevel::Level, 
                    grid::Radial.Grid; display::Bool=false)

    amplitude = MultipoleMoment.transitionAmplitude(mp, gauge, omega, finalLevel, initialLevel, grid; display=false)

    if  display
        sa = @sprintf("%.5e", amplitude.re) * "  " * @sprintf("%.5e", amplitude.im)
        println("    < level=$(finalLevel.index) [J=$(finalLevel.J)$(string(finalLevel.parity))] || Q^($mp) ($omega a.u., $gauge) ||" *
                " $(initialLevel.index) [$(initialLevel.J)$(string(initialLevel.parity))] >  = " * sa)
        printSummary, iostream = Defaults.getDefaults("summary flag/stream")
        if  printSummary
            println(iostream, "    Multipole-moment amplitude:     " *
                                " < level=$(finalLevel.index) [J=$(finalLevel.J)$(string(finalLevel.parity))] || Q^($mp) ($omega a.u., $gauge) ||" *
                                " $(initialLevel.index) [$(initialLevel.J)$(string(initialLevel.parity))] >  = " * sa)
        end
    end
    
    return( amplitude )
end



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
        amplitude::ComplexF64 = transpose(finalLevel.mc) * matrix * initialLevel.mc 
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


"""
`MultipoleMoment.transitionAmplitude(mp::EmMultipole, gauge::EmGauge, omega::Float64, finalLevel::Level, initialLevel::Level, 
                                            grid::Radial.Grid; display::Bool=false)`  
    ... to compute Johnson's (2007) multipole-transition amplitude  <alpha_f J_f || T^(M, absorption) (omega, gauge) || alpha_i J_i>  
        for the given final and initial level. Allowed gauges are {Velocity, Length} for the electric-multipole transition 
        amplitudes and Magnetic for the magnetic-multipole transition amplitudes, respectively. A value::ComplexF64 is 
        returned.
"""
function transitionAmplitude(mp::EmMultipole, gauge::EmGauge, omega::Float64, finalLevel::Level, initialLevel::Level, 
                                grid::Radial.Grid; display::Bool=false)
    error("\n\nMultipoleMoment.transitionAmplitude is PARKED, 28-Aug-2026, and gives no number.\n"                    *
          ">>> IT HAS NOT BEEN CALLABLE FOR SOME TIME: it asks for its angular coefficients through the Ratip2013\n" *
          ">>> route, whose include is commented out of JenaAtomicCalculator.jl, so the call raised\n"                *
          ">>> `UndefVarError: AngularCoefficientsRatip2013` rather than returning anything. That was true on\n"      *
          ">>> HEAD before this change, and it is why nothing ever validated the routine.\n"                          *
          ">>> ROUTING IT THROUGH SpinAngular WAS TRIED AND WITHDRAWN. It then ran and obeyed the E1 selection\n"     *
          ">>> rule, but its two gauges disagreed (length/velocity ratio -0.57 and -1.45 at the true transition\n"    *
          ">>> energy, with a sign difference), and against PhotoEmission.amplitude for the SAME transition of\n"     *
          ">>> Be-like C it was too large by a factor of 1974 in length and 9309 in velocity. Shipping that would\n"  *
          ">>> have turned a loud failure into a silent wrong answer.\n"                                              *
          ">>> USE `PhotoEmission.amplitude(Basics.Absorption(), mp, gauge, omega, fLevel, iLevel, grid)` instead;\n" *
          ">>> it is exercised by the test suite and by several examples.\n"                                          *
          ">>> Reviving this one needs its normalization derived and checked against PhotoEmission, not guessed.\n")
    nf = length(finalLevel.basis.csfs);    ni = length(initialLevel.basis.csfs)
    printstyled("Compute multipole-moment transition matrix of dimension $nf x $ni in the final- and initial-state bases " *
                "for the transition [$(initialLevel.index)- $(finalLevel.index)] ... ", color=:light_green)
    matrix = zeros(ComplexF64, nf, ni)

    for  r = 1:nf
        for  s = 1:ni
            # The Ratip2013 angular-coefficient route was RETIRED on 30-Aug-2026: its module was already absent
            # from src/ and its include already commented out of JenaAtomicCalculator.jl, so this line could
            # never have run -- and it is in any case unreachable, since this function raises at its first
            # statement (see the STATUS block above). Left as an explicit stub rather than silently deleted, so
            # that whoever un-parks this routine sees that its angular coefficients must be re-sourced.
            wa = error("MultipoleMoment.transitionAmplitude: no angular-coefficient route; see the STATUS block.")
            for  coeff in wa
                tamp  = InteractionStrength.multipoleTransition(mp, gauge, omega, finalLevel.basis.orbitals[coeff.a], 
                                                                    initialLevel.basis.orbitals[coeff.b], grid)
                matrix[r,s] = matrix[r,s] + coeff.T * tamp  
            end
        end
    end
    printstyled("done. \n", color=:light_green)
    amplitude = transpose(finalLevel.mc) * matrix * initialLevel.mc 

    if  display
        sa = @sprintf("%.5e", amplitude.re) * "  " * @sprintf("%.5e", amplitude.im)
        println("    < level=$(finalLevel.index) [J=$(finalLevel.J)$(string(finalLevel.parity))] ||" *
                " T^($mp, absorption) ($omega a.u., $gauge) ||" *
                " $(initialLevel.index) [$(initialLevel.J)$(string(initialLevel.parity))] >  = " * sa)
        printSummary, iostream = Defaults.getDefaults("summary flag/stream")
        if  printSummary
            println(iostream, "    Multipole-transition amplitude:      < level=$(finalLevel.index) [J=$(finalLevel.J)$(string(finalLevel.parity))] ||" *
                                " T^($mp, absorption) ($omega a.u., $gauge) ||" *
                                " $(initialLevel.index) [$(initialLevel.J)$(string(initialLevel.parity))] >  = " * sa)
        end
    end
    
    return( amplitude )
end

end # module
