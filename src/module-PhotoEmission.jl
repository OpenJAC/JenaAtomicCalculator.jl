
"""
`module  JAC.PhotoEmission`  
... a submodel of JAC that contains all methods for computing Einstein coefficients, oscillator strength, etc. between some initial and
    final-state multiplets.    ***done***
"""
module PhotoEmission


using Printf, ..AngularMomentum, ..Basics, ..BiOrthogonal, ..Defaults, ..InteractionStrength, ..ManyElectron, ..Radial,
                ..SpinAngular, ..TableStrings


"""
`struct  PhotoEmission.Settings  <:  AbstractProcessSettings`  
    ... defines a type for the details and parameters of computing radiative lines.

    + multipoles              ::Array{EmMultipoles}     ... Specifies the (radiat. field) multipoles to be included.
    + gauges                  ::Array{UseGauge}         ... Gauges to be included into the computations.
    + calcAnisotropy          ::Bool                    ... True, if the anisotropy (structure) functions are to be calculated and false
                                                            otherwise
    + printBefore             ::Bool                    ... True, if all energies and lines are printed before comput.
    + corePolarization        ::CorePolarization        ... Dipole moment that the valence electrons induce in the core, added to the E1
                                                            amplitudes in both gauges; cf. InteractionStrength.MabCorePolarization. The
                                                            levels must be generated with the same AsfSettings.corePolarization, which
                                                            affects only the energies and orbitals but not these amplitudes.
    + lineSelection           ::LineSelection           ... Specifies the selected levels, if any.
    + photonEnergyShift       ::Float64                 ... An overall energy shift for all photon energies.
    + mimimumPhotonEnergy     ::Float64                 ... minimum transition energy for which (photon) transitions are included into the
                                                            computation.
    + maximumPhotonEnergy     ::Float64                 ... maximum transition energy for which (photon) transitions are included.
    + calcBiorthogonal        ::Bool                    ... True, if the initial- and final-state multiplets are first brought into a
                                                            bi-orthogonal representation (`BiOrthogonal.computeTransformation`) before the
                                                            transition amplitudes are evaluated, and false (the default) if the two
                                                            multiplets are used as they are.
"""
struct Settings  <:  AbstractProcessSettings
    multipoles                ::Array{EmMultipole,1}
    gauges                    ::Array{UseGauge}
    calcAnisotropy            ::Bool
    printBefore               ::Bool
    corePolarization          ::CorePolarization
    lineSelection             ::LineSelection
    photonEnergyShift         ::Float64
    mimimumPhotonEnergy       ::Float64
    maximumPhotonEnergy       ::Float64
    calcBiorthogonal          ::Bool
end


"""
`PhotoEmission.Settings()`  ... constructor for the default values of radiative line computations
        A `settings::PhotoEmission.Settings` is returned.
"""
function Settings()
    Settings(EmMultipole[E1], UseGauge[Basics.UseCoulomb], false, false, CorePolarization(), LineSelection(), 0., 0., 10000., false)
end


"""
`PhotoEmission.Settings(set::PhotoEmission.Settings;
    multipoles::Union{Nothing,Array{EmMultipole,1}}=nothing,    gauges::Union{Nothing,Array{UseGauge}}=nothing,
    calcAnisotropy::Union{Nothing,Bool}=nothing,                printBefore::Union{Nothing,Bool}=nothing,
    corePolarization::Union{Nothing,CorePolarization}=nothing,  lineSelection::Union{Nothing,LineSelection}=nothing,
    photonEnergyShift::Union{Nothing,Float64}=nothing,          mimimumPhotonEnergy::Union{Nothing,Float64}=nothing,
    maximumPhotonEnergy::Union{Nothing,Float64}=nothing,        calcBiorthogonal::Union{Nothing,Bool}=nothing)`

    ... constructor for modifying the given PhotoEmission.Settings by 'overwriting' the previously selected parameters.
        A `settings::PhotoEmission.Settings` is returned.
"""
function Settings(set::PhotoEmission.Settings;
    multipoles::Union{Nothing,Array{EmMultipole,1}}=nothing,    gauges::Union{Nothing,Array{UseGauge}}=nothing,
    calcAnisotropy::Union{Nothing,Bool}=nothing,                printBefore::Union{Nothing,Bool}=nothing,
    corePolarization::Union{Nothing,CorePolarization}=nothing,  lineSelection::Union{Nothing,LineSelection}=nothing,
    photonEnergyShift::Union{Nothing,Float64}=nothing,          mimimumPhotonEnergy::Union{Nothing,Float64}=nothing,
    maximumPhotonEnergy::Union{Nothing,Float64}=nothing,        calcBiorthogonal::Union{Nothing,Bool}=nothing)

    if  isnothing(multipoles)            multipolesx          = set.multipoles              else  multipolesx          = multipoles            end
    if  isnothing(gauges)                gaugesx              = set.gauges                  else  gaugesx              = gauges                end
    if  isnothing(calcAnisotropy)        calcAnisotropyx      = set.calcAnisotropy          else  calcAnisotropyx      = calcAnisotropy        end
    if  isnothing(printBefore)           printBeforex         = set.printBefore             else  printBeforex         = printBefore           end
    if  isnothing(corePolarization)      corePolarizationx    = set.corePolarization        else  corePolarizationx    = corePolarization      end
    if  isnothing(lineSelection)         lineSelectionx       = set.lineSelection           else  lineSelectionx       = lineSelection         end
    if  isnothing(photonEnergyShift)     photonEnergyShiftx   = set.photonEnergyShift       else  photonEnergyShiftx   = photonEnergyShift     end
    if  isnothing(mimimumPhotonEnergy)   mimimumPhotonEnergyx = set.mimimumPhotonEnergy     else  mimimumPhotonEnergyx = mimimumPhotonEnergy   end
    if  isnothing(maximumPhotonEnergy)   maximumPhotonEnergyx = set.maximumPhotonEnergy     else  maximumPhotonEnergyx = maximumPhotonEnergy   end
    if  isnothing(calcBiorthogonal)      calcBiorthogonalx    = set.calcBiorthogonal        else  calcBiorthogonalx    = calcBiorthogonal      end

    Settings( multipolesx, gaugesx, calcAnisotropyx, printBeforex, corePolarizationx, lineSelectionx,
              photonEnergyShiftx, mimimumPhotonEnergyx, maximumPhotonEnergyx, calcBiorthogonalx)
end


function Base.show(io::IO, settings::PhotoEmission.Settings)
    println(io, "multipoles:             $(settings.multipoles)  ")
    println(io, "gauges:                 $(settings.gauges)  ")
    println(io, "calcAnisotropy:         $(settings.calcAnisotropy)  ")
    println(io, "printBefore:            $(settings.printBefore)  ")
    println(io, "corePolarization:       $(settings.corePolarization)  ")
    println(io, "lineSelection:          $(settings.lineSelection)  ")
    println(io, "photonEnergyShift:      $(settings.photonEnergyShift)  ")
    println(io, "mimimumPhotonEnergy:    $(settings.mimimumPhotonEnergy)  ")
    println(io, "maximumPhotonEnergy:    $(settings.maximumPhotonEnergy)  ")
    println(io, "calcBiorthogonal:       $(settings.calcBiorthogonal)  ")
end


"""
`struct  PhotoEmission.LineQuality`
    ... carries the two cheap quality indicators of ONE multipole contribution to a line. Neither is a physical
        observable: both say how far the computed amplitude may be trusted, and both are free -- the cancellation
        factor falls out of the sum that already forms the amplitude, and the gauge ratio out of two rates that are
        already computed.

    + multipole      ::EmMultipole   ... the multipole this refers to.
    + cancellation   ::EmProperty
        ... Cowan's cancellation factor CF, one value per gauge,

                CF  =  | SUM_rs  c_f(r) M(r,s) c_i(s) |  /  SUM_rs | c_f(r) M(r,s) c_i(s) |

            i.e. the coherent sum that IS the amplitude, divided by the sum of the magnitudes of its terms. CF = 1
            means every CSF pair contributes with the same sign and nothing cancels; CF near 0 means the amplitude
            is a small residue of large opposing contributions, so that a small error in any mixing coefficient
            moves the result by a large factor. Cowan's rule of thumb: a transition with CF < 0.10 should be
            treated as unreliable, and below 0.05 the value carries essentially no information.

            A magnetic multipole has no second gauge, so both components hold the same number.
"""
struct  LineQuality
    multipole        ::EmMultipole
    cancellation     ::EmProperty
end


function Base.show(io::IO, lq::PhotoEmission.LineQuality)
    println(io, "$(lq.multipole):  cancellation factor = $(lq.cancellation)")
end


"""
`struct  PhotoEmission.Line`
    ... defines a type for a radiative transition between two fine-structure levels, and carries one amplitude entry per contributing
        MULTIPOLE; since every amplitude holds both gauges, no separate entry per gauge is needed.

    + initialLevel   ::Level                            ... initial-(state) level
    + finalLevel     ::Level                            ... final-(state) level
    + omega          ::Float64                          ... Transition frequency of this line.
    + photonRate     ::EmProperty                       ... Total rate of this line.
    + angularBeta    ::EmProperty                       ... Angular beta_2 coefficient.
    + amplitudes     ::Array{MultipoleAmplitude,1}      ... one entry per contributing multipole.

        The cancellation factors are deliberately NOT a field here. A `Line` records the TRANSITION, whereas the cancellation factor
        records how well-conditioned the particular CSF expansion was that produced it: the same line computed in a larger basis has a
        different factor and the same rate. It is a diagnostic of a calculation, not a property of a line, and so it travels beside the
        lines rather than inside them -- see PhotoEmission.computeAmplitudesProperties, which returns the two together. Keeping `Line`
        at six fields also leaves the stored-cascade contract untouched; see the note on .jld files in Cascade.

        A photo emission is bound-bound, so there is no free electron and hence no partial wave: a line simply carries one amplitude per
        multipole, and each amplitude holds both gauges.
"""
struct  Line
    initialLevel     ::Level
    finalLevel       ::Level
    omega            ::Float64
    photonRate       ::EmProperty
    angularBeta      ::EmProperty
    amplitudes       ::Array{MultipoleAmplitude,1}
end


#################################################################################################################################
#################################################################################################################################

"""
`PhotoEmission.amplitude(kind::Emission, Mp::EmMultipole, gauge::EmGauge, omega::Float64, finalLevel::Level,
                         initialLevel::Level, grid::Radial.Grid; display::Bool=false, printout::Bool=false,
                         corePolarization::CorePolarization=CorePolarization())`
    ... to compute the photon emission amplitude alone, discarding the cancellation factor that
        PhotoEmission.amplitudeAndCancellation returns beside it. Kept so that every caller which wants only the
        amplitude reads as it always did. A value::ComplexF64 is returned.

        **WHAT THE SIGN OF THIS VALUE MEANS, measured rather than argued (priority item 63, 13-Oct-2026).** A
        level's own eigenvector carries an arbitrary overall sign -- a diagonalization convention, not physics --
        fixed within one run but not guaranteed across a different CSF/configuration-list order, a different
        basis size, or an independent re-diagonalization of the same CI matrix. So in principle the sign of a
        SINGLE call to this function, or the sign of a RATIO of two calls sharing only one level, is not something
        a caller may assume is invariant -- only a CLOSED LOOP (a product of amplitudes around a cycle, where each
        level's arbitrary sign appears exactly twice and cancels, e.g. `<P1/2||E1||S> * <P3/2||M1||P1/2> *
        <S||E1||P3/2>` for an S-P1/2-P3/2 triangle) is convention-free BY CONSTRUCTION, independently of anything
        measured below.

        **MEASURED, on a representative Li-like S/P1/2/P3/2 case with genuine 2-3 CSF mixing in each symmetry
        block:** the sign of a single amplitude, the sign of a ratio of two amplitudes sharing one level, AND the
        closed-loop product all stayed stable under four different perturbations -- reordering a 2- and a 3-
        configuration list, enlarging the basis, and an independent `Hamiltonian.performCI` re-diagonalization of
        the identical matrix. This is NOT a proof that a single sign or ratio is safe in general -- the
        convention argument above still stands, and a more strongly mixed or near-degenerate case could behave
        differently -- but no instability was found in this realistic, genuinely-mixing test. A caller who needs
        a GUARANTEE, not an empirical observation, should use a closed-loop product; a caller who only needs what
        was actually tested here can trust a single sign or ratio with that caveat attached.
"""
function amplitude(kind::Emission, Mp::EmMultipole, gauge::EmGauge, omega::Float64, finalLevel::Level,
                   initialLevel::Level, grid::Radial.Grid; display::Bool=false, printout::Bool=false,
                   corePolarization::CorePolarization=CorePolarization())
    return( PhotoEmission.amplitudeAndCancellation(kind, Mp, gauge, omega, finalLevel, initialLevel, grid;
                                                   display=display, printout=printout, corePolarization=corePolarization)[1] )
end


"""
`PhotoEmission.amplitude(::Absorption, Mp::EmMultipole, gauge::EmGauge, omega::Float64, finalLevel::Level, initialLevel::Level,
                grid::Radial.Grid; display::Bool=false, printout::Bool=false, corePolarization::CorePolarization=CorePolarization())`
    ... to compute the photon absorption amplitude as the conjugate of the emission amplitude with swapped levels, i.e. conj( <initialLevel
        || O^(Mp) || finalLevel> ).  A value::ComplexF64 is returned.
"""
function amplitude(::Absorption, Mp::EmMultipole, gauge::EmGauge, omega::Float64, finalLevel::Level, initialLevel::Level,
                    grid::Radial.Grid; display::Bool=false, printout::Bool=false, corePolarization::CorePolarization=CorePolarization())
    amplitude = conj( PhotoEmission.amplitude(Emission(), Mp, gauge, omega, initialLevel, finalLevel, grid; printout=printout,
                                              corePolarization=corePolarization) )
    if  display
        println("    < level=$(finalLevel.index) [J=$(finalLevel.J)$(string(finalLevel.parity))] ||" *
                " O^($Mp, absorption) ($omega a.u., $gauge) ||" *
                " $(initialLevel.index) [$(initialLevel.J)$(string(initialLevel.parity))] >  = $amplitude  ")
    end
    return( amplitude )
end


"""
`PhotoEmission.amplitudeAndCancellation(::Emission, Mp::EmMultipole, gauge::EmGauge, omega::Float64, finalLevel::Level,
                                        initialLevel::Level, grid::Radial.Grid; display::Bool=false, printout::Bool=false,
                                        corePolarization::CorePolarization=CorePolarization())`
    ... to compute the photon emission amplitude  <alpha_f J_f || O^(Mp) || alpha_i J_i> for the interaction with a photon of multipolarity
        Mp and for the given transition energy and gauge, TOGETHER with Cowan's cancellation factor of that same sum.
        With corePolarization.doApply = true, the dipole moment that the valence electrons induce in the closed core is added to the E1
        amplitudes. A tuple (amplitude::ComplexF64, cancellation::Float64) is returned. The amplitude value is printed to screen if
        display=true.
"""
function amplitudeAndCancellation(::Emission, Mp::EmMultipole, gauge::EmGauge, omega::Float64, finalLevel::Level,
                                  initialLevel::Level, grid::Radial.Grid; display::Bool=false, printout::Bool=false,
                                  corePolarization::CorePolarization=CorePolarization())
    if  initialLevel.basis.subshells == finalLevel.basis.subshells
        iLevel = initialLevel;   fLevel = finalLevel
    else
        subshells = Basics.merge(initialLevel.basis.subshells, finalLevel.basis.subshells)
        iLevel    = Level(initialLevel, subshells)
        fLevel    = Level(finalLevel, subshells)
    end

    nf = length(fLevel.basis.csfs);    ni = length(iLevel.basis.csfs)
    if  printout   printstyled("Compute radiative $(Mp) matrix of dimension $nf x $ni in the initial- and final-state bases " *
                                "for the transition [$(iLevel.index)-$(fLevel.index)] ... ", color=:light_green)    end
    matrix = zeros(ComplexF64, nf, ni)

    for  r = 1:nf
        if  fLevel.basis.csfs[r].J != fLevel.J      ||  fLevel.basis.csfs[r].parity  != fLevel.parity    continue    end
        for  s = 1:ni
            if  iLevel.basis.csfs[s].J != iLevel.J  ||  iLevel.basis.csfs[s].parity  != iLevel.parity    continue    end
            subshellList = fLevel.basis.subshells
            opa = SpinAngular.OneParticleOperator(Mp.L, Basics.multipoleParity(Mp))
            wa  = SpinAngular.computeCoefficients(opa, fLevel.basis.csfs[r], iLevel.basis.csfs[s], subshellList)
            me = 0.
            for  coeff in wa
                # coeff.a is always the final-state orbital here, coeff.b the initial-state one; see MabEmission.
                MabEm = InteractionStrength.MabEmission(Mp, gauge, omega, iLevel.basis.orbitals[coeff.b],
                                                        fLevel.basis.orbitals[coeff.a], grid; orientation=-1.0)
                if  corePolarization.doApply
                    MabEm = MabEm + InteractionStrength.MabCorePolarization(Mp, gauge, omega, iLevel.basis.orbitals[coeff.b],
                                                            fLevel.basis.orbitals[coeff.a], grid, corePolarization; orientation=-1.0)
                end
                ja = Basics.subshell_2j(fLevel.basis.orbitals[coeff.a].subshell)
                # jb = Basics.subshell_2j(iLevel.basis.orbitals[coeff.b].subshell)
                me = me + coeff.T * MabEm / sqrt( ja + 1) * sqrt( (Basics.twice(fLevel.J) + 1))      # * sqrt( jb + 1)
            end
            matrix[r,s] = me
        end
    end
    if  printout   printstyled("done. \n", color=:light_green)    end
    amplitude = transpose(fLevel.mc) * matrix * iLevel.mc
    # Cowan's cancellation factor, from the very sum that just produced the amplitude: the coherent sum divided by
    # the sum of the magnitudes of its terms. It costs one more pass over a matrix already in hand.
    coherent = abs(amplitude);    incoherent = 0.
    for  r = 1:nf,  s = 1:ni
        incoherent = incoherent + abs( fLevel.mc[r] * matrix[r,s] * iLevel.mc[s] )
    end
    cancellation = incoherent > 0. ? coherent / incoherent : 0.
    # Multiply with the multipolarity factors to keep different multipoles on the same footings; this factor need to be better understood
    # amplitude = amplitude * sqrt( (2Mp.L+1)*(Mp.L+1)/Mp.L )

    if  display
        println("    < level=$(finalLevel.index) [J=$(finalLevel.J)$(string(finalLevel.parity))] ||" *
                " O^($Mp, emission) ($omega a.u., $gauge) ||" *
                " $(initialLevel.index) [$(initialLevel.J)$(string(initialLevel.parity))] >  = $amplitude  ")
    end

    return( (amplitude, cancellation) )
end


"""
`PhotoEmission.computeAmplitudesProperties(line::PhotoEmission.Line, grid::Radial.Grid,
                                                 settings::PhotoEmission.Settings; printout::Bool=true)`
    ... computes all amplitudes of the given line, one per contributing multipole and each in both gauges, and from them the total photon
        rate and the angular beta_2 coefficient. A newLine::PhotoEmission.Line with all amplitudes and properties evaluated is returned.

        An electric multipole is evaluated twice, once per gauge, into one EmPropertyC; a magnetic multipole once, into an EmPropertyC with
        equal components. `abs2` of an EmPropertyC is an EmProperty, so the rate accumulates in both gauges at once and a magnetic
        amplitude, having equal components, enters both.

        The rate is summed INCOHERENTLY over the multipoles. With settings.corePolarization, the E1 amplitudes include the dipole moment
        that is induced in the core.
"""
function computeAmplitudesProperties(line::PhotoEmission.Line, grid::Radial.Grid,
                                           settings::PhotoEmission.Settings; printout::Bool=true)
    newAmplitudes = MultipoleAmplitude[];    newQualities = PhotoEmission.LineQuality[];    rate = EmProperty(0., 0.)
    for  ma in line.amplitudes
        mp = ma.multipole
        if  string(mp)[1] == 'E'
            ampC, cfC = PhotoEmission.amplitudeAndCancellation(Emission(), mp, Basics.Coulomb,   line.omega,
                                            line.finalLevel, line.initialLevel, grid; printout=printout,
                                            corePolarization=settings.corePolarization)
            ampB, cfB = PhotoEmission.amplitudeAndCancellation(Emission(), mp, Basics.Babushkin, line.omega,
                                            line.finalLevel, line.initialLevel, grid; printout=printout,
                                            corePolarization=settings.corePolarization)
            amp  = EmPropertyC(ampC, ampB);     cancellation = EmProperty(cfC, cfB)
        else
            ampM, cfM = PhotoEmission.amplitudeAndCancellation(Emission(), mp, Basics.Magnetic,  line.omega,
                                            line.finalLevel, line.initialLevel, grid; printout=printout,
                                            corePolarization=settings.corePolarization)
            # A magnetic multipole has no second gauge, so both components carry the same number.
            amp  = EmPropertyC(ampM);           cancellation = EmProperty(cfM, cfM)
        end
        rate = rate + abs2(amp)
        push!(newAmplitudes, MultipoleAmplitude(mp, amp))
        push!(newQualities,  PhotoEmission.LineQuality(mp, cancellation))
    end
    wa          = 8pi * Defaults.getDefaults("alpha") * line.omega / (Basics.twice(line.initialLevel.J) + 1)
    photonrate  = wa * rate
    angularBeta = EmProperty(-9., -9.)      # a sentinel: the beta_2 coefficient is not computed here

    newLine = PhotoEmission.Line(line.initialLevel, line.finalLevel, line.omega, photonrate, angularBeta, newAmplitudes)

    return( (newLine, newQualities) )
end


"""
`PhotoEmission.computeAnisotropyFunctions(line::PhotoEmission.Line)`
    ... computes the anisotropy (structure) functions f_2 and f_4 of the given line; a tuple (f2, f4)::Tuple{EmPropertyC,EmPropertyC} is
        returned, each holding BOTH gauges.

        The two gauges need no separate sums: the product conj(ampa) * ampb of two EmPropertyC is componentwise, so Coulomb meets Coulomb
        and Babushkin meets Babushkin, while a magnetic amplitude has equal components and therefore enters both. The pair of multipoles is
        destructured into (mpa, ampa) and (mpb, ampb), which keeps the outer and the inner partner visibly apart in the angular factors.

        This function is the single place where f_2 and f_4 are evaluated; displayAnisotropies prints what it returns.
"""
function computeAnisotropyFunctions(line::PhotoEmission.Line)
    f2 = EmPropertyC(0.0im);   f4 = EmPropertyC(0.0im);   norm = EmProperty(0., 0.)
    angJi = line.initialLevel.J;    angJf = line.finalLevel.J
    for  ma in line.amplitudes    norm = norm + abs2(ma.amplitude)    end

    for  ma in line.amplitudes
        mpa = ma.multipole;    angL  = AngularJ64(mpa.L);   p  = Basics.multipole_p(mpa)
        for  mb in line.amplitudes
            mpb = mb.multipole;    angLp = AngularJ64(mpb.L);   pp = Basics.multipole_p(mpb)

            wa = (1.0im)^(mpb.L + pp - mpa.L - p)                                                    *
                 sqrt( (2mpa.L+1) * (2mpb.L+1) )                                                     *
                 (1. + (-1.)^(mpa.L + p + mpb.L + pp - 2) )                                          *
                 (conj(ma.amplitude) * mb.amplitude)
            f2 = f2 + wa * AngularMomentum.phaseFactor([angJf, +1, angJi, +1, AngularJ64(3)])        *
                 AngularMomentum.ClebschGordan(angL, AngularM64(1), angLp, AngularM64(-1), AngularJ64(2), AngularM64(0)) *
                 AngularMomentum.Wigner_6j(angL, angLp, AngularJ64(2), angJi, angJi, angJf)
            f4 = f4 + wa * AngularMomentum.phaseFactor([angJf, +1, angJi, +1, AngularJ64(5)])        *
                 AngularMomentum.ClebschGordan(angL, AngularM64(1), angLp, AngularM64(-1), AngularJ64(4), AngularM64(0)) *
                 AngularMomentum.Wigner_6j(angL, angLp, AngularJ64(4), angJi, angJi, angJf)
        end
    end
    wn = sqrt(Basics.twice(line.initialLevel.J) + 1) / 2.
    f2 = EmPropertyC(f2.Coulomb / norm.Coulomb * wn, f2.Babushkin / norm.Babushkin * wn)
    f4 = EmPropertyC(f4.Coulomb / norm.Coulomb * wn, f4.Babushkin / norm.Babushkin * wn)

    return( f2, f4 )
end


"""
`PhotoEmission.computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, grid::Radial.Grid,
                                  settings::PhotoEmission.Settings; output=true)`
    ... computes the radiative transition amplitudes and all requested properties for the lines between the levels of the two given
        multiplets; this is the standard entry point of this module. A list of lines::Array{PhotoEmission.Line,1} is returned if
        output=true, and nothing otherwise.
"""
function computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, grid::Radial.Grid,
                            settings::PhotoEmission.Settings; output=true)
    if  settings.calcBiorthogonal
        initialMultiplet, finalMultiplet = BiOrthogonal.computeTransformation(BiOrthogonal.BoundStatePair(),
                                                                                initialMultiplet, finalMultiplet, grid)
    end
    subshellList = Basics.generate(OrderedSubshellList(), finalMultiplet.levels[1].basis, initialMultiplet.levels[1].basis)
    Defaults.setDefaults("relativistic subshell list", subshellList; printout=true)
    println("")
    printstyled("PhotoEmission.computeLines(): The computation of the transition amplitudes and properties starts now ... \n", color=:light_green)
    printstyled("-------------------------------------------------------------------------------------------------------------- \n", color=:light_green)
    println("")
    lines = PhotoEmission.determineLines(finalMultiplet, initialMultiplet, settings)
    if  settings.printBefore    PhotoEmission.displayLines(stdout, lines)    end
    newLines = PhotoEmission.Line[];    newQualities = Array{PhotoEmission.LineQuality,1}[]
    for  line in lines
        newLine, qualities = PhotoEmission.computeAmplitudesProperties(line, grid, settings)
        push!( newLines, newLine);    push!( newQualities, qualities)
    end
    GBL_PHOTOEMISSION_QUALITY[] = Any[ PhotoEmission.lineQualitySummary(newLines[i], newQualities[i])
                                       for i = 1:length(newLines) ]
    PhotoEmission.displayRates(stdout, newLines, settings)
    PhotoEmission.displayQualityFlags(stdout, newLines, newQualities, settings)
    if  settings.calcAnisotropy    PhotoEmission.displayAnisotropies(stdout, newLines, settings)    end
    PhotoEmission.displayLifetimes(stdout, newLines, settings)

    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary   PhotoEmission.displayRates(iostream, newLines, settings)
                       PhotoEmission.displayQualityFlags(iostream, newLines, newQualities, settings)
        if  settings.calcAnisotropy    PhotoEmission.displayAnisotropies(iostream, newLines, settings)    end
                       PhotoEmission.displayLifetimes(iostream, newLines, settings)
    end

    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`PhotoEmission.computeLinesCascade(finalMultiplet::Multiplet, initialMultiplet::Multiplet, grid::Radial.Grid,
                                         settings::PhotoEmission.Settings; output=true, printout::Bool=true)`
    ... computes the radiative transition amplitudes for a set of lines that has been selected beforehand, as needed within a cascade
        computation; no line selection and no printout of the selected lines is made here. A list of
        lines::Array{PhotoEmission.Line,1} is returned.

        The "drop a line that does not contribute" test loses its explicit loop: abs2 of an EmPropertyC is an EmProperty, so summing it
        gives both gauges at once and either component answers the question.
"""
function computeLinesCascade(finalMultiplet::Multiplet, initialMultiplet::Multiplet, grid::Radial.Grid,
                                   settings::PhotoEmission.Settings; output=true, printout::Bool=true)
    subshellList = Basics.generate(OrderedSubshellList(), finalMultiplet.levels[1].basis, initialMultiplet.levels[1].basis)
    Defaults.setDefaults("relativistic subshell list", subshellList; printout=false)
    lines = PhotoEmission.determineLines(finalMultiplet, initialMultiplet, settings)
    newLines = PhotoEmission.Line[]
    for  (i,line)  in  enumerate(lines)
        if  rem(i,500) == 0    println("> Radiative line $i:")   end
        newLine, _ = PhotoEmission.computeAmplitudesProperties(line, grid, settings, printout=printout)

        wa = EmProperty(0., 0.);    for  ma in newLine.amplitudes    wa = wa + abs2(ma.amplitude)    end
        if   wa.Coulomb == 0.  &&  wa.Babushkin == 0.    continue    end
        push!( newLines, newLine)
    end
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary   PhotoEmission.displayRates(iostream, newLines, settings)    end

    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`PhotoEmission.determineChannels(finalLevel::Level, initialLevel::Level, settings::PhotoEmission.Settings)`
    ... determines which multipoles contribute to the transition between the two given levels, by applying
    ... determines which multipoles contribute to the transition between the two given levels, by applying
        AngularMomentum.isAllowedMultipole to every multipole that is requested in the settings. One entry per multipole is created, and
        each of them carries both gauges, so that the requested gauges need not be iterated over here. An Array{MultipoleAmplitude,1} is
        returned, with all amplitudes still zero.
"""
function determineChannels(finalLevel::Level, initialLevel::Level, settings::PhotoEmission.Settings)
    amplitudes = MultipoleAmplitude[]
    symi = LevelSymmetry(initialLevel.J, initialLevel.parity);    symf = LevelSymmetry(finalLevel.J, finalLevel.parity)
    for  mp in settings.multipoles
        if   AngularMomentum.isAllowedMultipole(symi, mp, symf)
            push!(amplitudes, MultipoleAmplitude(mp, EmPropertyC(Complex(0.), Complex(0.))))
        end
    end
    return( amplitudes )
end


"""
`PhotoEmission.determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::PhotoEmission.Settings)`
    ... selects the radiative lines to be computed by forming all pairs of an initial and a final level that pass the line selection, and
        whose transition energy -- shifted by settings.photonEnergyShift -- lies within the requested energy window. An
        Array{PhotoEmission.Line,1} is returned, with all rates and amplitudes still zero.
"""
function determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::PhotoEmission.Settings)
    lines = PhotoEmission.Line[]
    for  iLevel  in  initialMultiplet.levels
        for  fLevel  in  finalMultiplet.levels
            if  Basics.selectLevelPair(iLevel, fLevel, settings.lineSelection)
                omega = iLevel.energy - fLevel.energy   + settings.photonEnergyShift
                # `mimimumPhotonEnergy` is spelled so in the Settings struct; kept verbatim.
                if  omega <= settings.mimimumPhotonEnergy  ||  omega > settings.maximumPhotonEnergy    continue   end
                amplitudes = PhotoEmission.determineChannels(fLevel, iLevel, settings)
                if   length(amplitudes) == 0   continue   end
                push!( lines, PhotoEmission.Line(iLevel, fLevel, omega, EmProperty(0., 0.), EmProperty(0., 0.), amplitudes) )
            end
        end
    end

    return( lines )
end


#################################################################################################################################
#################################################################################################################################

"""
`PhotoEmission.displayAnisotropies(stream::IO, lines::Array{PhotoEmission.Line,1}, settings::PhotoEmission.Settings)`
    ... lists the anisotropy (structure) functions f_2 and f_4 of every line in both gauges; these describe the angular distribution of the
        emitted photons. The values are obtained from PhotoEmission.computeAnisotropyFunctions, which this table only prints. A neat table
        is printed to stream; nothing::Nothing is returned.
"""
function  displayAnisotropies(stream::IO, lines::Array{PhotoEmission.Line,1}, settings::PhotoEmission.Settings)
    nx = 153
    println(stream, " ")
    println(stream, "  Anisotropy (structure) functions:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=2);                         sb = sb * TableStrings.hBlank(20)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.center(14, "Energy"   ; na=4);               
    sb = sb * TableStrings.center(14,TableStrings.inUnits("energy"); na=4)
    sa = sa * TableStrings.flushleft(20, "Multipoles";   na=0);              
    sa = sa * TableStrings.center(14, "f_2 (Coulomb)";   na=3);       
    sa = sa * TableStrings.center(14, "f_2 (Babushkin)"; na=3);       
    sa = sa * TableStrings.center(14, "f_4 (Coulomb)";   na=3);       
    sa = sa * TableStrings.center(14, "f_4 (Babushkin)"; na=3);       
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        # The anisotropy functions are evaluated by computeAnisotropyFunctions; this table only prints them.
        f2, f4 = PhotoEmission.computeAnisotropyFunctions(line)
        f2Coulomb = f2.Coulomb;   f2Babushkin = f2.Babushkin
        f4Coulomb = f4.Coulomb;   f4Babushkin = f4.Babushkin
        mpList    = EmMultipole[]
        for  ma in line.amplitudes    if  !(ma.multipole in mpList)    push!(mpList, ma.multipole)    end    end
        sa  = "  ";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                       fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
        sa = sa * @sprintf("%.8e", Defaults.convertUnits("energy: from atomic", line.omega)) * "    "

        sa = sa * TableStrings.flushleft( 17, TableStrings.multipoleList(mpList);  na=3)
        sa = sa * TableStrings.flushright(15, @sprintf("%.8e", f2Coulomb.re);    na=3) 
        sa = sa * TableStrings.flushright(15, @sprintf("%.8e", f2Babushkin.re);  na=3)
        sa = sa * TableStrings.flushright(15, @sprintf("%.8e", f4Coulomb.re);    na=3)
        sa = sa * TableStrings.flushright(15, @sprintf("%.8e", f4Babushkin.re);  na=3)
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotoEmission.displayLifetimes(stream::IO, lines::Array{PhotoEmission.Line,1}, settings::PhotoEmission.Settings)`
    ... derives the lifetime of every initial level from the total decay rate of all lines that start from it, and lists it together with
        the corresponding decay width, separately for the Coulomb and the Babushkin gauge. A neat table is printed to stream;
        nothing::Nothing is returned.
"""
function  displayLifetimes(stream::IO, lines::Array{PhotoEmission.Line,1}, settings::PhotoEmission.Settings)
    # Determine all initial levels (and their level information) for printing the lifetimes
    ilevels = Int64[];   istr = String[]
    for  i = 1:length(lines)
        ii = lines[i].initialLevel.index;   
        if  !(ii in ilevels)   
            sa  = "  ";    sym = LevelSymmetry( lines[i].initialLevel.J, lines[i].initialLevel.parity )
            sa = sa * TableStrings.center(10, TableStrings.level(lines[i].initialLevel.index); na=2)
            sa = sa * TableStrings.center(10, string(sym); na=4)
            sa = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", lines[i].initialLevel.energy)) * "    "
            push!( ilevels, ii);    push!( istr, sa )   
        end
    end
    # Determine the lifetime (in a.u.) of the selected initial levels
    irates = Basics.EmProperty[]
    for  ii in  ilevels
        waCoulomb = waBabushkin = 0.
        for  i = 1:length(lines)
            if   lines[i].initialLevel.index == ii    
                waCoulomb   = waCoulomb   + lines[i].photonRate.Coulomb
                waBabushkin = waBabushkin + lines[i].photonRate.Babushkin
            end
        end
        push!(irates, EmProperty( waCoulomb, waBabushkin) )
    end
    
    nx = 105
    println(stream, " ")
    println(stream, "  PhotoEmission lifetimes (as derived from these computations):")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(10, "Level"; na=2);                              sb = sb * TableStrings.hBlank(12)
    sa = sa * TableStrings.center(10, "J^P";   na=4);                              sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(12, "Level energy"   ; na=3);               
    sb = sb * TableStrings.center(12,TableStrings.inUnits("energy"); na=3)
    sa = sa * TableStrings.center(12, "Used Gauge"    ; na=6);                     sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(26, "Lifetime"; na=3);       
    sb = sb * TableStrings.center(26, "[a.u.]"*"          "*TableStrings.inUnits("time"); na=5)
    sa = sa * TableStrings.center(12, "Decay widths"; na=4);       
    sb = sb * TableStrings.center(12, TableStrings.inUnits("energy"); na=4)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  ii = 1:length(ilevels)
        sa = istr[ii]
        sa = sa * "Coulomb          " * @sprintf("%.6e",              1.0/irates[ii].Coulomb)     * "  "
        sa = sa * @sprintf("%.6e", Defaults.convertUnits("time: from atomic",   1.0/irates[ii].Coulomb) )   * "    "
        sa = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic",     irates[ii].Coulomb) )
        println(stream, sa)
        sa = repeat(" ", length(istr[ii]) )
        sa = sa * "Babushkin        " * @sprintf("%.6e",              1.0/irates[ii].Babushkin)   * "  "
        sa = sa * @sprintf("%.6e", Defaults.convertUnits("time: from atomic",   1.0/irates[ii].Babushkin) ) * "    "
        sa = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic",     irates[ii].Babushkin) )
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotoEmission.displayLines(stream::IO, lines::Array{PhotoEmission.Line,1})`
    ... lists the radiative lines that have been selected, together with the multipoles and gauges that will be computed for each of them.
        One row is printed per (multipole, gauge): an amplitude carries both gauges, so that expansion is made here, where the gauge is a
        property of the table rather than of the amplitude. A neat table is printed to stream; nothing::Nothing is returned.
"""
function  displayLines(stream::IO, lines::Array{PhotoEmission.Line,1})
    nx = 95
    println(stream, " ")
    println(stream, "  Selected radiative lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=2);                         sb = sb * TableStrings.hBlank(20)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.center(14, "Energy"; na=4);              
    sb = sb * TableStrings.center(14, TableStrings.inUnits("energy"); na=4)
    sa = sa * TableStrings.flushleft(30, "List of multipoles"; na=4);             sb = sb * TableStrings.hBlank(34)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "  ";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
        sa = sa * @sprintf("%.8e", Defaults.convertUnits("energy: from atomic", line.omega)) * "    "
        mpGaugeList = Tuple{EmMultipole,EmGauge}[]
        # One row per (multipole, GAUGE).  An electric multipole is one amplitude holding two gauges, a magnetic one has no gauge freedom;
        # the gauge is a property of this TABLE, not of the amplitude.
        for  ma in line.amplitudes
            if  string(ma.multipole)[1] == 'E'
                push!( mpGaugeList, (ma.multipole, Basics.Coulomb) )
                push!( mpGaugeList, (ma.multipole, Basics.Babushkin) )
            else
                push!( mpGaugeList, (ma.multipole, Basics.Magnetic) )
            end
        end
        sa = sa * TableStrings.multipoleGaugeTupels(50, mpGaugeList)
        println(stream,  sa )
    end
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, " ")

    return( nothing )
end


"""
`PhotoEmission.lineQualitySummary(line::PhotoEmission.Line, qualities::Array{PhotoEmission.LineQuality,1})`
    ... condenses one line's quality indicators into the measured quantities a caller can assert on; a NamedTuple
        `(initialLevel, finalLevel, omega, worstCancellation, worstMultipole, gaugeRatio, gaugeDeviation, verdict,
        cancellations, gaugeRatios, totalRateRatio)` is returned.  `cancellations` keeps the per-multipole detail as (multipole, Coulomb,
        Babushkin) triples, and `worstCancellation` is the smallest of them over both gauges.

        **THE FIELD TO ASSERT ON IS `worstCancellation`, AND `gaugeDeviation` MUST NOT BE USED ALONE.**  Below 0.10
        a transition is unreliable and below 0.05 it carries no information -- Cowan's own thresholds -- and that
        test is local to the amplitude, so it works wherever the amplitude does.  **The gauge ratio does not:
        measured, it exposed a 6.7 % grid error on neutral hydrogen and was BLIND to a SEVEN-ORDER error on H-like
        Bi, where the two gauges agreed to 2 % throughout.**  So gauge agreement is evidence on a near-neutral
        system and no evidence at all on a highly charged one, and the two indicators fail INDEPENDENTLY: a line
        can be sound in one and not the other, and CF = 1 is not an endorsement.

        **`gaugeRatio` IS PER ELECTRIC MULTIPOLE SINCE 09-Nov-2026, AND IT IS THE WORST ONE THAT EXISTS.**  It used to
        be the ratio of the line's TOTAL rates, which on a mixed multipole list is not a gauge ratio at all;
        `gaugeRatios` now carries one entry per multipole, `NaN` where the question does not apply, and
        `PhotoEmission.multipoleGaugeRatio` holds the measurement that made this necessary.  A line all of whose
        multipoles are magnetic, or whose electric ones have a structurally zero velocity form, therefore reports
        `gaugeRatio = NaN` and the verdict `gauge n/a` -- which is the honest reading and was previously a loud
        alarm pointing at a defect that does not exist.

        **AND THE TOTAL-RATE RATIO IS KEPT BESIDE IT AS `totalRateRatio`, BECAUSE THE TWO ANSWER DIFFERENT QUESTIONS
        AND NEITHER REPLACES THE OTHER.**  The total says how far apart the two gauges put THIS LINE'S RATE, which is
        what a user quoting the rate needs;  the per-multipole number says WHICH multipole is responsible, which the
        total cannot.  Measured on the suite's own Kr case, `15 -> 1`: the total ratio is 1.82 and the E2 ratio is
        **3.76e+04**, and that is not a subdominant multipole being ignored -- E2 carries 7.21e+03 /s of the
        Babushkin rate against M1's 8.76e+03 /s and essentially nothing of the Coulomb rate (1.92e-01 /s).  The old
        single number was therefore not merely mis-attributed but BLIND: on that one test case 28 electric rows read
        `ok` on a total pinned near 1 by a dominant partner, while their own multipole stood at 2x, 8x, 15x, 30x and
        once 3.8e+04.  **That is the reverse of this project's usual detector failure, and the more dangerous
        direction.**
"""
function  lineQualitySummary(line::PhotoEmission.Line, qualities::Array{PhotoEmission.LineQuality,1})
    worst = Inf;   worstMp = nothing;   worstCf = EmProperty(NaN);   ratio = NaN;   worstDev = -1.0
    totalRatio = line.photonRate.Coulomb != 0. ? line.photonRate.Babushkin / line.photonRate.Coulomb : NaN
    cancellations = Tuple{EmMultipole,Float64,Float64}[]
    gaugeRatios   = Tuple{EmMultipole,Float64}[]
    for  lq  in  qualities
        push!(cancellations, (lq.multipole, lq.cancellation.Coulomb, lq.cancellation.Babushkin))
        cf = min(lq.cancellation.Coulomb, lq.cancellation.Babushkin)
        if  cf < worst    worst = cf;    worstMp = lq.multipole;    worstCf = lq.cancellation    end
        # The line's gauge ratio is the worst of those its multipoles individually define; a magnetic multipole and
        # a structurally zero velocity form each define none, and must not be allowed to stand in for one.
        mpRatio = PhotoEmission.multipoleGaugeRatio(line, lq.multipole)
        push!(gaugeRatios, (lq.multipole, mpRatio))
        if  !isnan(mpRatio)  &&  abs(mpRatio - 1.0) > worstDev    worstDev = abs(mpRatio - 1.0);   ratio = mpRatio    end
    end
    isempty(qualities)  &&  (worst = NaN)

    return( (initialLevel = line.initialLevel.index, finalLevel = line.finalLevel.index, omega = line.omega,
             worstCancellation = worst, worstMultipole = worstMp, gaugeRatio = ratio,
             gaugeDeviation = isnan(ratio) ? NaN : abs(ratio - 1.0),
             verdict = PhotoEmission.qualityVerdict(worstCf, ratio), cancellations = cancellations,
             gaugeRatios = gaugeRatios, totalRateRatio = totalRatio) )
end


"""
`PhotoEmission.multipoleGaugeRatio(line::PhotoEmission.Line, mp::EmMultipole)`
    ... the Babushkin/Coulomb RATE ratio carried by the single multipole `mp` of `line`, i.e. |A_Bab|^2 / |A_Cou|^2 formed from that
        multipole's OWN amplitude rather than from the line's total rate.  A `ratio::Float64` is returned, and it is `NaN` wherever no
        gauge ratio exists -- which is the point of the function.

        **A GAUGE RATIO BELONGS TO ONE ELECTRIC MULTIPOLE, AND UNTIL 09-Nov-2026 THIS QUANTITY WAS TAKEN FROM THE LINE'S TOTAL RATE.**
        That is wrong in two ways at once and both were visible in the approved reference: of its 78 MAGNETIC-multipole rows, **52
        carried a ratio other than 1.0000** -- a magnetic multipole has a single form and cannot have a gauge ratio at all -- and on a
        mixed M1+E2 line the "ratio" mixed a gauge-INVARIANT contribution into both of its own terms, so it measured neither gauge
        agreement nor anything else.

        **IT IS `NaN` WHERE THE VELOCITY FORM IS EXACTLY ZERO.** For two orbitals of the SAME subshell the Coulomb branch of an electric
        multipole vanishes identically -- see `InteractionStrength.MabEmission`, which derives it -- while the length form stays finite.

        **AND IT CAN BE VERY LARGE WITHOUT A DEFECT FOR A SPIN-ALLOWED LINE WITHIN ONE CONFIGURATION.** Besides the diagonal pairs, such a
        line contains only pairs of spin-orbit partners, whose velocity form follows the difference of the orbital energies and not the
        energy of the line. Measured on C I 1s^2 2s^2 2p^2, 1S_0 - 1D_2 (28-Dec-2026): E2 Babushkin 6.60 /s with a cancellation factor of
        1.0000 against E2 Coulomb 1.8e-11 /s. The length form carries the rate, and there is nothing to compare.

        **A LARGE RATIO IS NOT HARMLESS IN GENERAL, HOWEVER.** Until 28-Dec-2026 this text explained the ratio 4.4e+04 of the line
        1D_2 - 3P_2 of the same configuration in this way, and that was wrong. The line is spin-forbidden, so that E2 must nearly cancel in
        BOTH gauges; the large Babushkin rate came from a wrong relative sign of the pairs 2p_1/2-2p_3/2 and 2p_3/2-2p_1/2, which was
        repaired on 01-Dec-2026 (see `orientation` in `InteractionStrength.MabEmission`). Today the two rates are 3.2e-06 and 6.0e-07 /s,
        with a Babushkin cancellation factor of 0.0034. So ask first whether the line is allowed, before a large ratio is set aside.
"""
function  multipoleGaugeRatio(line::PhotoEmission.Line, mp::EmMultipole)
    !mp.electric  &&  return( NaN )
    for  ma  in  line.amplitudes
        if  ma.multipole == mp
            aC = abs2(ma.amplitude.Coulomb);    aB = abs2(ma.amplitude.Babushkin)
            return( aC == 0.0  ?  NaN  :  aB / aC )
        end
    end

    return( NaN )
end


"""
`PhotoEmission.qualityVerdict(cancellation::EmProperty, ratio::Float64)`
    ... turns the cancellation factors of the two gauges and a Babushkin/Coulomb rate ratio into the short verdict used in the quality
        table; a `verdict::String` is returned.  It exists so that the printed table and the value handed back by
        `PhotoEmission.lastQualityFlags()` cannot drift apart -- the thresholds live here and nowhere else.

        **THE TIERS ABOVE A FACTOR OF TWO ARE SEPARATE, added 09-Nov-2026, because a single top class made the indicator
        useless exactly where it matters most.** Until then every deviation above 1.0 read `gauges x2+`, so a ratio of 2
        and a ratio of 138 -- both present in the approved reference, 16 rows of it -- were reported in the same words,
        on a near-neutral system where this module's own `lineQualitySummary` records that the gauge ratio IS evidence.
        A `NaN` ratio now reads `gauge n/a` rather than `no rate`: it means the question does not apply to this row, which
        is the case for every magnetic multipole and for an electric one whose velocity form is structurally zero
        (`PhotoEmission.multipoleGaugeRatio`).

        **THE SMALLER CANCELLATION FACTOR DECIDES, AND `(Cou)` IS ADDED IF ONLY THE COULOMB GAUGE IS POOR** (28-Dec-2026). The Babushkin
        rate is then not affected by the cancellation, as for 1S_0 - 1D_2 of C I 2p^2, whose E2 rate has the factors 0.002 (Coulomb) and
        1.000 (Babushkin). The opposite case is NOT marked, since a Coulomb factor of 1 can mislead: for the spin-forbidden line
        1D_2 - 3P_0 of the same configuration, it is 1.000 only because a single pair of orbitals contributes, while the Babushkin factor
        of 0.0005 shows the cancellation. There, the plain verdict says that neither rate should be used.
"""
function  qualityVerdict(cancellation::EmProperty, ratio::Float64)
    cf  = min(cancellation.Coulomb, cancellation.Babushkin)
    sa  = cancellation.Babushkin >= 0.10  ?  " (Cou)"  :  ""
    dev = isnan(ratio) ? NaN : abs(ratio - 1.0)
    if      cf < 0.05        return( "CF critical" * sa )
    elseif  cf < 0.10        return( "CF low" * sa )
    elseif  isnan(ratio)     return( "gauge n/a" )
    elseif  dev > 1.0e3      return( "gauges x1000+" )
    elseif  dev > 1.0e2      return( "gauges x100+" )
    elseif  dev > 1.0e1      return( "gauges x10+" )
    elseif  dev > 1.0        return( "gauges x2+" )
    elseif  dev > 0.5        return( "gauges 50%+" )
    elseif  dev > 0.2        return( "gauges 20-50%" )
    else                     return( "ok" )
    end
end


# The quality summaries of the most recent PhotoEmission.computeLines, in the order of the lines it returned.
# A module-level record keeps computeLines' own return value unchanged -- it still gives back the lines, and all
# five of its call sites are untouched -- which is what priority item 40 asks for: the diagnostic becomes
# ASSERTABLE without the public interface moving.  See PhotoEmission.lastQualityFlags().
const GBL_PHOTOEMISSION_QUALITY = Ref{Union{Nothing, Vector{Any}}}(nothing)


"""
`PhotoEmission.displayQualityFlags(stream::IO, lines::Array{PhotoEmission.Line,1}, qualities::Array{Array{PhotoEmission.LineQuality,1},1},
                                   settings::PhotoEmission.Settings)`
    ... to display, for every line and every contributing multipole, the two cheap indicators of how far the computed
        rate may be trusted: Cowan's cancellation factor in each gauge, and the Babushkin/Coulomb rate ratio. Neither
        is an observable, and neither costs anything -- the cancellation factor comes from the sum that already forms
        the amplitude, and the ratio from two rates that are already computed. A neat table is printed but nothing is
        returned otherwise.

        HOW TO READ THE TWO COLUMNS, since they fail in different ways and a line can be bad in one and fine in the
        other:

        + CF is about the AMPLITUDE OF ONE GAUGE. It is the coherent sum divided by the sum of the magnitudes of its
          terms, so CF = 1 means nothing cancels and CF near 0 means the amplitude is a small residue of large
          opposing contributions. Cowan's rule of thumb: below 0.10 treat the transition as unreliable, below 0.05 as
          carrying no information. A SMALL CF does not mean the number is wrong -- it means a small error in any
          mixing coefficient moves it by a large factor.

        + The GAUGE RATIO is about the ORBITALS AND THE CORRELATION. Length and velocity forms agree exactly only for
          exact wave functions, so a ratio far from 1 says the description is incomplete. It says nothing about
          cancellation: a transition can have CF = 1 in both gauges and still disagree by a factor of two. It is
          shown PER MULTIPOLE and reads `n/a` where no such ratio exists -- for every magnetic multipole, which has
          a single form, and for an electric one whose velocity form is exactly zero. For a spin-allowed line WITHIN one
          configuration, the velocity form is not zero but tiny, and the length form carries the rate: an enormous ratio
          is then no defect, and the cancellation factor of the BABUSHKIN gauge alone is to be read. For any other line,
          an enormous ratio needs an explanation (see `PhotoEmission.multipoleGaugeRatio` for a case of each kind).

        The verdict column flags whichever is worse, and `(Cou)` says that only the Coulomb gauge suffers from cancellation (see
        `PhotoEmission.qualityVerdict`). Neither test can prove a number right; both can show one that
        should not be quoted without saying so.
"""
function  displayQualityFlags(stream::IO, lines::Array{PhotoEmission.Line,1}, qualities::Array{Array{PhotoEmission.LineQuality,1},1},
                              settings::PhotoEmission.Settings)
    nx = 134
    println(stream, " ")
    println(stream, "  Quality indicators:  Cowan cancellation factor per gauge, and the Babushkin/Coulomb rate ratio")
    println(stream, "  of THAT multipole;  n/a where no gauge ratio exists (a magnetic multipole, or a velocity form")
    println(stream, "  that is structurally zero -- see PhotoEmission.multipoleGaugeRatio).")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=2);                        sb = sb * TableStrings.hBlank(20)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                        sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.center(12, "Energy"; na=3)
    sb = sb * TableStrings.center(12, TableStrings.inUnits("energy"); na=3)
    sa = sa * TableStrings.center( 8, "Multipole"; na=2);                        sb = sb * TableStrings.hBlank(10)
    sa = sa * TableStrings.center(12, "CF Coulomb"; na=2);                       sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(12, "CF Babushkin"; na=2);                     sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(12, "B/C ratio"; na=2);                        sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(14, "Verdict"; na=2);                          sb = sb * TableStrings.hBlank(16)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx))

    for  (i, line)  in  enumerate(lines)
        for  lq in qualities[i]
            # ONE ROW, ONE MULTIPOLE, so the ratio is that multipole's own and not the line's total -- a magnetic
            # multipole has a single form and gets no ratio at all.  See PhotoEmission.multipoleGaugeRatio.
            ratio   = PhotoEmission.multipoleGaugeRatio(line, lq.multipole)
            # The verdict names whichever indicator is worse; a line can be sound in one and not the other.
            verdict = PhotoEmission.qualityVerdict(lq.cancellation, ratio)
            sa = "  "
            sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
            sa = sa * TableStrings.center(18, TableStrings.symmetries_if(LevelSymmetry(line.initialLevel.J, line.initialLevel.parity),
                                                LevelSymmetry(line.finalLevel.J, line.finalLevel.parity)); na=3)
            sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", line.omega)) * "   "
            sa = sa * TableStrings.center(8, string(lq.multipole); na=3)
            sa = sa * @sprintf("%10.4f", lq.cancellation.Coulomb)   * "    "
            sa = sa * @sprintf("%10.4f", lq.cancellation.Babushkin) * "    "
            sa = sa * (isnan(ratio) ? TableStrings.center(10, "n/a"; na=0) : @sprintf("%10.4f", ratio)) * "    "
            sa = sa * TableStrings.center(14, verdict; na=2)
            println(stream, sa)
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotoEmission.displayRates(stream::IO, lines::Array{PhotoEmission.Line,1}, settings::PhotoEmission.Settings)`
    ... lists, for every line, the Einstein A and B coefficients, the WEIGHTED oscillator strength gf = g_lower * f, the decay width and --
    for E1 -- the line
        strength. One row is printed per (multipole, gauge), so an electric multipole contributes two rows and a magnetic one a single row.
        A neat table is printed to stream; nothing::Nothing is returned.
"""
function  displayRates(stream::IO, lines::Array{PhotoEmission.Line,1}, settings::PhotoEmission.Settings)
    nx = 161
    println(stream, " ")
    println(stream, "  Einstein coefficients, transition rates and oscillator strengths:")
    println(stream, " ")
    if  settings.corePolarization.doApply
        println(stream, "  + Calculate E1 amplitude with core-polarization corrections.")
        println(stream, "  + alpha_c = $(settings.corePolarization.coreAlpha) a.u.")
        println(stream, "  + r_c     = $(settings.corePolarization.coreRadius) a.u.")
        if  length(settings.corePolarization.coreRadii) > 0
            println(stream, "  + r_c     = $(settings.corePolarization.coreRadii) a.u. for l = 0, 1, ...")
        end
        println(stream, " ")
    end
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=2);                         sb = sb * TableStrings.hBlank(20)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.center(12, "Energy"   ; na=4);               
    sb = sb * TableStrings.center(12,TableStrings.inUnits("energy"); na=4)
    sa = sa * TableStrings.center( 9, "Multipole"; na=0);                         sb = sb * TableStrings.hBlank(10)
    sa = sa * TableStrings.center(11, "Gauge"    ; na=4);                         sb = sb * TableStrings.hBlank(17)
    sa = sa * TableStrings.center(26, "A--Einstein--B"; na=3);       
    sb = sb * TableStrings.center(26, TableStrings.inUnits("rate")*"          "*TableStrings.inUnits("rate"); na=2)
    sa = sa * TableStrings.center(11, "gf"               ; na=3);                 sb = sb * TableStrings.hBlank(17)
    sa = sa * TableStrings.center(12, "Decay widths"; na=3);       
    sb = sb * TableStrings.center(12, TableStrings.inUnits("energy"); na=4)
    sa = sa * TableStrings.center(13, "Line strength"; na=4);       
    sb = sb * TableStrings.center(12, "[a.u.]"       ; na=4)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        # This table has a GAUGE column, so one amplitude prints as two rows for an electric multipole and one for a magnetic one.  The
        # gauge belongs to the presentation here; the amplitude carries both.
        for  ma in line.amplitudes
            if  string(ma.multipole)[1] == 'E'
                gaugeValues = [(Basics.Coulomb, ma.amplitude.Coulomb), (Basics.Babushkin, ma.amplitude.Babushkin)]
            else
                gaugeValues = [(Basics.Magnetic, ma.amplitude.Coulomb)]
            end
            for  (gauge, amplitude) in gaugeValues
                sa  = "  ";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                               fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
                sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
                sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
                sa = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", line.omega)) * "    "
                sa = sa * TableStrings.center(9,  string(ma.multipole); na=4)
                sa = sa * TableStrings.flushleft(11, string(gauge);  na=2)
                chRate =  8pi * Defaults.getDefaults("alpha") * line.omega / (Basics.twice(line.initialLevel.J) + 1) * (abs(amplitude)^2)
                sa = sa * @sprintf("%.6e", Basics.recast(RecastRateToEinsteinA(),    line, chRate)) * "  "
                sa = sa * @sprintf("%.6e", Basics.recast(RecastRateToEinsteinB(),    line, chRate)) * "    "
                sa = sa * @sprintf("%.6e", Basics.recast(RecastRateToOscillatorGf(),           line, chRate)) * "    "
                sa = sa * @sprintf("%.6e", Basics.recast(RecastRateToDecayWidth(),   line, chRate)) * "    "
                if  ma.multipole == E1
                        sa = sa * @sprintf("%.6e", Basics.recast(RecastRateToLineStrengthS(),     line, chRate)) * "    "
                else    sa = sa * "  --  "
                end
                println(stream, sa)
            end
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotoEmission.lastQualityFlags()`
    ... returns the quality summaries of the most recent `PhotoEmission.computeLines`, in the order of the lines it
        returned, so that a script can ASK how far a rate may be trusted instead of reading a printed table.  A
        `Vector` of the NamedTuples described under `PhotoEmission.lineQualitySummary` is returned, or `nothing`
        if that routine has not run in this session.

        ADVISORY, NEVER GATING: nothing in JAC reads this and no computation is blocked by it.  Read
        `worstCancellation` rather than `verdict` wherever a number will do, and read `lineQualitySummary`'s own
        documentation for where the gauge indicator is evidence and where it is blind.
"""
function  lastQualityFlags()
    return( GBL_PHOTOEMISSION_QUALITY[] )
end

end # module
