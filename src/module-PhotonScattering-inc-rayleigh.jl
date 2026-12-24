
"""
`PhotonScattering.checkIntermediateBasis(lines::Array{PhotonScattering.Line,1}, settings::PhotonScattering.Settings)`
    ... to check, BEFORE any amplitude is evaluated, that settings.gMultiplet spans every intermediate symmetry the channels of the
        given lines will ask for, and to warn if it does not. A second warning is given if an intermediate level is nearly degenerate with
        the initial or final level, since the Coulomb-gauge results are then unreliable. Nothing is returned.

        This exists because of how the old module failed: RayleighCompton raised `error("stop a: Green channel not found for
        symmetry ...")` from inside computeChannelAmplitude, after all the setup and the entire channel table had been printed, so
        the user learned of an incomplete intermediate basis at the latest possible moment and in the least informative place. A
        missing symmetry is a property of the INPUT and is knowable before a single radial integral is done.
"""
function checkIntermediateBasis(lines::Array{PhotonScattering.Line,1}, settings::PhotonScattering.Settings)
    channels = KramersHeisenberg.Channel[]
    for  line in lines
        append!( channels, KramersHeisenberg.determineChannels(line.finalLevel, line.initialLevel, settings.multipoles, settings.gauges) )
    end
    wanted      = unique( [channel.symmetry  for channel in channels] )
    missingSyms = KramersHeisenberg.missingSymmetries(channels, settings.gMultiplet)
    if  length(missingSyms) > 0
        @warn "PhotonScattering: settings.gMultiplet spans no level of the intermediate symmetries $missingSyms, which the " *
              "channels of this computation require. Those channels contribute exactly zero, which is an artefact of the " *
              "intermediate basis and NOT a selection rule. Extend gMultiplet, or read the result as a partial sum."
    else
        println(">> PhotonScattering: the intermediate basis spans all $(length(wanted)) required symmetries.")
    end
    # The velocity form is brought to the length form by a factor omega / (transition energy), which amplifies every error of the
    # amplitude if an intermediate level is nearly degenerate with the initial or final level.
    velocitySyms = unique( [channel.symmetry  for channel in channels  if channel.gauge == Basics.Coulomb] )
    if  length(velocitySyms) > 0
        nearby = any( any( min(abs(level.energy - line.initialLevel.energy), abs(level.energy - line.finalLevel.energy)) <
                           0.02 * max(line.inPhotonEnergy, line.outPhotonEnergy)
                           for symt in velocitySyms  for level in KramersHeisenberg.intermediateLevels(settings.gMultiplet, symt) )
                      for line in lines )
        if  nearby
            @warn "PhotonScattering: some intermediate level lies closer to the initial or final level than 2 % of the photon energy. " *
                  "The Coulomb-gauge cross sections are then unreliable; use those in Babushkin gauge."
        end
    end

    return( nothing )
end


# Rayleigh and Raman scattering:   gamma(omega_in) + |i>  -->  |f> + gamma(omega_out) ,   omega_out fixed by energy conservation.

# A FRESH IMPLEMENTATION, not the older JAC.RayleighCompton moved here. That module was found on 21-Aug-2026 not to compute: its
# sum over intermediate states runs for the first level only -- `if ig != 1 continue end` at module-RayleighCompton.jl:338, under
# a comment reading "Sum over all terms of the Green function channel" -- so a second-order amplitude is reduced to its first term,
# and its pole branch throws a MethodError besides. examples/example-Dg.jl branch a carries the full diagnosis. The maintainer's
# decision was that getting this right is a new implementation rather than a repair.

# THE PATTERN FOLLOWED IS MultiPhotonTransition's two-photon amplitude, which does the same kind of sum, is validated across eight
# dated example branches, and differs from RayleighCompton in the one respect that matters: a RESONANT intermediate level, where
# the energy denominator vanishes, is SKIPPED by tolerance rather than integrated over as a pole. That is the honest boundary
# between non-resonant and resonant scattering -- the perturbative expression is simply not defined there -- and it removes the
# machinery that broke.

# THE TWO TIME-ORDERINGS are kept apart, because they carry different denominators and cannot be folded into one term:

#     AbsorbThenEmit :   |i> --absorb omega_in-->  |nu> --emit omega_out--> |f>     denominator  E_i + omega_in  - E_nu
#     EmitThenAbsorb :   |i> --emit omega_out-->   |nu> --absorb omega_in--> |f>    denominator  E_i - omega_out - E_nu

# The sign is worth care rather than confidence: MultiPhotonTransition carries a long note on a sign bug of exactly this kind,
# found 07-Aug-2026, where an absorption denominator had been used in the emission file. It produced SPURIOUS POLES, a spike where
# the true spectrum has a smooth maximum, and a gauge ratio that was Z-independent -- the signature of a structural error rather
# than a relativistic one. Both orderings appear here, so both signs must be right, and the symptom to watch for is the same.

# ENERGY CONSERVATION fixes the outgoing photon, so nothing is free:  omega_out = omega_in - (E_f - E_i).  For RAYLEIGH the final
# level is the initial one and omega_out = omega_in exactly; for RAMAN the final level is another discrete level of the same ion.
# The CONTINUUM Compton profile is a different calculation and is not implemented; see the module docstring.


"""
`PhotonScattering.computeRayleighAmplitudesProperties(line::PhotonScattering.Line, nm::Nuclear.Model, grid::Radial.Grid,
                                                      settings::PhotonScattering.Settings; printout::Bool=true)`
    ... to compute all channel amplitudes of one Rayleigh/Raman line and, from them, its total cross section. Each channel is one
        combination of incoming multipole, outgoing multipole, intermediate symmetry, gauge and time ordering, and is evaluated by
        PhotonScattering.rayleighAmplitude. A newLine::PhotonScattering.Line is returned with its channels and cross section
        evaluated.
"""
function computeRayleighAmplitudesProperties(line::PhotonScattering.Line, nm::Nuclear.Model, grid::Radial.Grid,
                                             settings::PhotonScattering.Settings; printout::Bool=true)
    newChannels = PhotonScattering.Channel[]
    for  channel in PhotonScattering.determineSecondOrderChannels(line.finalLevel, line.initialLevel, settings)
        amplitude = PhotonScattering.rayleighAmplitude(channel, line.finalLevel, line.initialLevel, line.inPhotonEnergy,
                                                        line.outPhotonEnergy, grid, settings; printout=printout)
        push!( newChannels, PhotonScattering.Channel(channel.kappa, channel.inMultipole, channel.outMultipole, channel.gauge,
                                                      channel.timeOrdering, channel.totalSymmetry, amplitude) )
    end

    crossSection = PhotonScattering.rayleighCrossSection(newChannels, line.finalLevel, line.initialLevel, line.inPhotonEnergy,
                                                         line.outPhotonEnergy)
    newLine      = PhotonScattering.Line( line.initialLevel, line.finalLevel, line.inPhotonEnergy, line.outPhotonEnergy,
                                          0., crossSection, newChannels, PhotonScattering.Observables[] )

    return( newLine )
end


"""
`PhotonScattering.computeRayleighLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model,
                                       grid::Radial.Grid, settings::PhotonScattering.Settings; output=true)`
    ... to compute all selected Rayleigh/Raman lines, together with their channel amplitudes and cross sections, and to display
        them. Before any amplitude is evaluated the intermediate basis is checked against the symmetries the channels will demand,
        so that a basis which does not span them is reported at once rather than discovered deep inside a sum. An
        Array{PhotonScattering.Line,1} is returned if output=true, and nothing otherwise.
"""
function computeRayleighLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid,
                              settings::PhotonScattering.Settings; output=true)
    println("")
    printstyled("PhotonScattering.computeRayleighLines(): The computation of Rayleigh/Raman amplitudes starts now ... \n",
                color=:light_green)
    printstyled("--------------------------------------------------------------------------------------------------- \n",
                color=:light_green)

    lines = PhotonScattering.determineRayleighLines(finalMultiplet, initialMultiplet, settings)
    if  settings.printBefore    PhotonScattering.displayRayleighLines(stdout, lines)    end
    PhotonScattering.checkIntermediateBasis(lines, settings)
    newLines = PhotonScattering.Line[]
    for  line in lines
        push!( newLines, PhotonScattering.computeRayleighAmplitudesProperties(line, nm, grid, settings; printout=false) )
    end
    PhotonScattering.displayRayleighResults(stdout, newLines)
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary   PhotonScattering.displayRayleighResults(iostream, newLines)     end

    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`PhotonScattering.determineRayleighLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet,
                                         settings::PhotonScattering.Settings)`
    ... to determine the list of Rayleigh/Raman lines to be computed, i.e. one line per selected pair of levels and per incoming
        photon energy of settings.photonEnergies. The OUTGOING energy is not free: it follows from energy conservation as
        omega_out = omega_in - (E_f - E_i), and a line whose outgoing energy comes out non-positive is dropped, that channel being
        closed. An Array{PhotonScattering.Line,1} is returned with the amplitudes not yet evaluated.
"""
function determineRayleighLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::PhotonScattering.Settings)
    lines = PhotonScattering.Line[]
    for  iLevel in initialMultiplet.levels
        for  fLevel in finalMultiplet.levels
            if  !Basics.selectLevelPair(iLevel, fLevel, settings.lineSelection)    continue    end
            for  omega in settings.photonEnergies
                inOmega  = Defaults.convertUnits("energy: to atomic", omega)
                outOmega = inOmega - (fLevel.energy - iLevel.energy)
                if  outOmega <= 0.    continue    end
                push!( lines, PhotonScattering.Line(iLevel, fLevel, inOmega, outOmega, 0., EmProperty(0., 0.),
                                                     PhotonScattering.Channel[], PhotonScattering.Observables[]) )
            end
        end
    end

    return( lines )
end


"""
`PhotonScattering.determineSecondOrderChannels(finalLevel::Level, initialLevel::Level, settings::PhotonScattering.Settings)`
    ... to determine the channels of one second-order line for the multipoles and gauges of the given settings, as provided by
        KramersHeisenberg.determineChannels(). They are shared by Rayleigh, Raman and resonant inelastic scattering. An
        Array{PhotonScattering.Channel,1} is returned with the amplitudes not yet evaluated.
"""
function determineSecondOrderChannels(finalLevel::Level, initialLevel::Level, settings::PhotonScattering.Settings)
    channels = PhotonScattering.Channel[]
    for  ch in KramersHeisenberg.determineChannels(finalLevel, initialLevel, settings.multipoles, settings.gauges)
        push!( channels, PhotonScattering.Channel(0, ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.symmetry,
                                                  ch.amplitude) )
    end

    return( channels )
end


"""
`PhotonScattering.displayRayleighLines(stream::IO, lines::Array{PhotonScattering.Line,1})`
    ... to list the selected Rayleigh/Raman lines before their amplitudes are computed, so that a long run can be checked against
        what was intended. A neat table is printed but nothing is returned otherwise.
"""
function displayRayleighLines(stream::IO, lines::Array{PhotonScattering.Line,1})
    nx = 104
    println(stream, " ")
    println(stream, "  Selected Rayleigh/Raman scattering lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(18, "i-level-f"; na=2) * TableStrings.center(18, "i--J^P--f"; na=4) *
                TableStrings.center(16, "Energy in"; na=4) * TableStrings.center(16, "Energy out"; na=4)
    println(stream, sa)
    println(stream, "  ", TableStrings.hLine(nx))
    for  line in lines
        sa  = "  " * TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index) * "    "
        sa  = sa * TableStrings.symmetries_if(LevelSymmetry(line.initialLevel.J, line.initialLevel.parity),
                                              LevelSymmetry(line.finalLevel.J,   line.finalLevel.parity)) * "    "
        sa  = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", line.inPhotonEnergy))  * "    "
        sa  = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", line.outPhotonEnergy))
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotonScattering.displayRayleighResults(stream::IO, lines::Array{PhotonScattering.Line,1})`
    ... to print the computed Rayleigh/Raman cross sections, one row per line and with both gauges beside each other so that their
        agreement can be read off directly. A neat table is printed but nothing is returned otherwise.
"""
function displayRayleighResults(stream::IO, lines::Array{PhotonScattering.Line,1})
    nx = 130
    println(stream, " ")
    println(stream, "  Rayleigh/Raman scattering cross sections [a.u.]:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(18, "i-level-f"; na=2) * TableStrings.center(18, "i--J^P--f"; na=4) *
                TableStrings.center(16, "Energy in"; na=4) * TableStrings.center(16, "Energy out"; na=4) *
                TableStrings.center(30, "Cross section  (Coulomb, Babushkin)"; na=0)
    println(stream, sa)
    println(stream, "  ", TableStrings.hLine(nx))
    for  line in lines
        sa  = "  " * TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index) * "    "
        sa  = sa * TableStrings.symmetries_if(LevelSymmetry(line.initialLevel.J, line.initialLevel.parity),
                                              LevelSymmetry(line.finalLevel.J,   line.finalLevel.parity)) * "    "
        sa  = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", line.inPhotonEnergy))  * "    "
        sa  = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", line.outPhotonEnergy)) * "    "
        sa  = sa * @sprintf("%.6e", line.crossSection.Coulomb) * "  " * @sprintf("%.6e", line.crossSection.Babushkin)
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotonScattering.rayleighAmplitude(channel::PhotonScattering.Channel, finalLevel::Level, initialLevel::Level,
                                    inOmega::Float64, outOmega::Float64, grid::Radial.Grid,
                                    settings::PhotonScattering.Settings; printout::Bool=true)`
    ... to compute the second-order amplitude of one Rayleigh/Raman channel by means of KramersHeisenberg.amplitude(), summed over the
        levels of settings.gMultiplet with the channel's symmetry. No width is applied, and a resonant level, for which the denominator
        falls below settings.selfTolerance, is SKIPPED. The velocity-form vertices are brought to the length form
        (velocityAsLength = true), as PhotonScattering.rayleighCrossSection() expects. An amplitude::ComplexF64 is returned.
"""
function rayleighAmplitude(channel::PhotonScattering.Channel, finalLevel::Level, initialLevel::Level,
                           inOmega::Float64, outOmega::Float64, grid::Radial.Grid,
                           settings::PhotonScattering.Settings; printout::Bool=true)
    khChannel = KramersHeisenberg.Channel(channel.inMultipole, channel.outMultipole, channel.gauge, channel.timeOrdering,
                                          channel.totalSymmetry, ComplexF64(0.))

    return( KramersHeisenberg.amplitude(khChannel, finalLevel, initialLevel, inOmega, outOmega, settings.gMultiplet, grid;
                                        velocityAsLength=true, selfTolerance=settings.selfTolerance, printout=printout) )
end


"""
`PhotonScattering.rayleighCrossSection(channels::Array{PhotonScattering.Channel,1}, finalLevel::Level, initialLevel::Level,
                                       inOmega::Float64, outOmega::Float64)`
    ... to compute the total cross section of a Rayleigh, Raman or resonant inelastic line for unpolarized light and an unpolarized target,
        summed over all directions and polarizations of the outgoing photon,

            sigma  =  32 pi^3  (omega_out / omega_in)  /  (2 J_i + 1)   SUM_{mp_in, mp_out}  SUM_K  (2K+1)  | U^(K)(mp_in, mp_out) |^2 .

        The U^(K) are the rank-K amplitudes of KramersHeisenberg.reducedAmplitudes(), in which all intermediate symmetries and both time
        orderings interfere; different pairs of multipoles do not interfere in the total cross section.

        The prefactor follows from the emission rate 8 pi alpha omega |A|^2 / (2J+1) of PhotoEmission: a single vertex for photon states
        normalized per unit energy is 2 sqrt(alpha omega) A, the second-order T-matrix is 4 alpha sqrt(omega_in omega_out) times the sum
        over the products of amplitudes, and sigma = pi / k_in^2 * |2 pi T|^2, summed over all final and averaged over all initial substates
        including the two polarizations. For J_i = J_f = 0 and small frequencies, it becomes (8 pi/3) alpha^4 omega^4 alpha_d^2 with the
        static dipole polarizability alpha_d; near an isolated resonance, it becomes the Breit-Wigner formula with the partial widths of
        PhotoEmission. No factor omega^4 occurs explicitly since the length-form amplitudes are already proportional to the photon energies.

        Magnetic amplitudes contribute alike to both gauges. A crossSection::EmProperty [a.u.] is returned.
"""
function rayleighCrossSection(channels::Array{PhotonScattering.Channel,1}, finalLevel::Level, initialLevel::Level,
                              inOmega::Float64, outOmega::Float64)
    khChannels = [KramersHeisenberg.Channel(ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.totalSymmetry, ch.amplitude)
                  for ch in channels]
    wCo = 0.;   wBa = 0.
    for  reduced in KramersHeisenberg.reducedAmplitudes(khChannels, finalLevel, initialLevel)
        wa = (Basics.twice(reduced.K) + 1) * abs2(reduced.amplitude)
        if  reduced.gauge in [Basics.Coulomb,   Basics.Magnetic]    wCo = wCo + wa    end
        if  reduced.gauge in [Basics.Babushkin, Basics.Magnetic]    wBa = wBa + wa    end
    end
    factor = 32 * pi^3 * outOmega / inOmega / (Basics.twice(initialLevel.J) + 1)

    return( EmProperty(factor * wCo, factor * wBa) )
end
