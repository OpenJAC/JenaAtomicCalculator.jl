"""
`PhotonScattering.checkCompleteSpectrum(lines::Array{PhotonScattering.Line,1}, nm::Nuclear.Model, grid::Radial.Grid,
                                        settings::PhotonScattering.Settings)`
    ... to check, BEFORE any amplitude is evaluated, the complete one-electron spectrum in settings.gMultiplet for the given lines. It is
        supported for ions with one electron as well as for the Rayleigh and Raman scattering on atoms and ions with several electrons. For
        the latter, all checks apply to each occupied orbital of the spectrum, whose energies determine the ionization thresholds.

        An error is raised for the resonant scattering on several electrons, if the spectrum has no negative-energy states, if a symmetry is
        missing, and for photon energies that suffice for pair creation. Warnings are given if the orbitals of the initial
        level do not belong to this spectrum, if E = E_orbital + omega_in lies so close to the ionization threshold that the box cannot hold
        the Rydberg states nearby, and if box or mesh do not represent the continuum at the energy E. Nothing is returned.
"""
function checkCompleteSpectrum(lines::Array{PhotonScattering.Line,1}, nm::Nuclear.Model, grid::Radial.Grid,
                               settings::PhotonScattering.Settings)
    inEV(energy) = round(Defaults.convertUnits("energy: from atomic to eV", energy), sigdigits=6)
    for  line in lines
        level     = line.initialLevel
        electrons = PhotonScattering.occupiedOrbitalLevels(line, settings)
        if  !KramersHeisenberg.hasNegativeEnergyStates(settings.gMultiplet, level)
            error("PhotonScattering: the one-electron levels in settings.gMultiplet do not form a complete spectrum, since the " *
                  "negative-energy states are missing; use KramersHeisenberg.oneElectronSpectrum().")
        end
        finals    = level.basis.NoElectrons == 1  ?  [line.finalLevel]  :  electrons
        channels  = vcat( [KramersHeisenberg.determineChannels(final, electron, settings.multipoles, settings.gauges)
                           for (final, electron) in zip(finals, electrons)]... )
        missingSyms = KramersHeisenberg.missingSymmetries(channels, settings.gMultiplet)
        if  length(missingSyms) > 0
            error("PhotonScattering: settings.gMultiplet has no levels of the symmetries $missingSyms; use maxJ = j + L in " *
                  "KramersHeisenberg.oneElectronSpectrum(), with j the largest angular momentum of the occupied orbitals and L the " *
                  "highest multipole.")
        end
        if  max(line.inPhotonEnergy, line.outPhotonEnergy) >
            2 * Defaults.getDefaults("speed of light: c")^2 + minimum(electron.energy  for electron in electrons)
            error("PhotonScattering: the photon energy suffices to create an electron-positron pair, which is not supported.")
        end

        for  electron in electrons
            subshell = electron.basis.subshells[1];    energy = electron.energy + line.inPhotonEnergy
            # A subshell that is occupied only in the final level cannot absorb the incoming photon.
            if  level.basis.NoElectrons > 1  &&  !(subshell in PhotonScattering.occupiedSubshells(level))    continue    end
            if  level.basis.NoElectrons == 1    reference = level.energy
            else                                reference = level.basis.orbitals[subshell].energy
            end
            deviation = abs(electron.energy - reference) / abs(electron.energy)
            if  deviation > (level.basis.NoElectrons == 1  ?  1.0e-6  :  1.0e-2)
                @warn "PhotonScattering: the orbital $subshell of the initial level $(level.index) has an energy of " *
                      "$(inEV(reference)) eV but $(inEV(electron.energy)) eV in the one-electron spectrum in settings.gMultiplet, which " *
                      "is used. Use the same nuclear model, grid and potential for both."    maxlog=5
            end
            if      energy <= 0.
                # The outer turning point of a Rydberg state is Z_eff / |E|; the box should be at least twice as large.
                if  2 * (nm.Z - level.basis.NoElectrons + 1) > abs(energy) * grid.r[end]
                    @warn "PhotonScattering: for $subshell electrons, the energy E + omega = $(inEV(energy)) eV lies just below the " *
                          "ionization threshold, where the box cannot hold the Rydberg states. Enlarge rbox, or stay away from the " *
                          "threshold."
                end
            else
                damping, phase = KramersHeisenberg.continuumResolution(energy, grid)
                if  damping > 2.5
                    @warn "PhotonScattering: for $subshell electrons, the box is too small for the continuum at E + omega = " *
                          "$(inEV(energy)) eV (damping = $(round(damping, digits=2)) > 2.5). Enlarge rbox, or stay away from the threshold."
                end
                if  phase > 3.
                    @warn "PhotonScattering: for $subshell electrons, the mesh is too wide for the continuum at E + omega = " *
                          "$(inEV(energy)) eV (phase per knot interval = $(round(phase, digits=2)) > 3). Reduce hp of the grid; the " *
                          "agreement of the gauges does not reveal this error."
                end
            end
        end
    end
    println(">> PhotonScattering: the complete one-electron spectrum spans all required symmetries.")

    return( nothing )
end



"""
`PhotonScattering.checkIntermediateBasis(lines::Array{PhotonScattering.Line,1}, nm::Nuclear.Model, grid::Radial.Grid,
                                         settings::PhotonScattering.Settings)`
    ... to check, BEFORE any amplitude is evaluated, that settings.gMultiplet spans every intermediate symmetry the channels of the
        given lines will ask for, and to warn if it does not. A second warning is given if an intermediate level is nearly degenerate with
        the initial or final level, since the Coulomb-gauge results are then unreliable.

        If the intermediate levels are the complete spectrum of KramersHeisenberg.oneElectronSpectrum(), they are checked by
        PhotonScattering.checkCompleteSpectrum() instead. Nothing is returned.

        A missing symmetry is a property of the INPUT and is known before a single radial integral is computed.
"""
function checkIntermediateBasis(lines::Array{PhotonScattering.Line,1}, nm::Nuclear.Model, grid::Radial.Grid,
                                settings::PhotonScattering.Settings)
    if  any( KramersHeisenberg.isOneElectronSpectrum(settings.gMultiplet)  &&
             ( line.initialLevel.basis.NoElectrons > 1  ||
               KramersHeisenberg.hasNegativeEnergyStates(settings.gMultiplet, line.initialLevel) )  for line in lines )
        return( PhotonScattering.checkCompleteSpectrum(lines, nm, grid, settings) )
    end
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

# A RESONANT intermediate level, where the energy denominator vanishes, is SKIPPED by tolerance rather than integrated over as a pole.
# This is the boundary between non-resonant and resonant scattering, since the perturbative expression is not defined there.

# THE TWO TIME-ORDERINGS are kept apart, because they carry different denominators and cannot be folded into one term:

#     AbsorbThenEmit :   |i> --absorb omega_in-->  |nu> --emit omega_out--> |f>     denominator  E_i + omega_in  - E_nu
#     EmitThenAbsorb :   |i> --emit omega_out-->   |nu> --absorb omega_in--> |f>    denominator  E_i - omega_out - E_nu

# The sign is worth care rather than confidence: MultiPhotonTransition carries a long note on a sign bug of exactly this kind,
# found 07-Aug-2026, where an absorption denominator had been used in the emission file. It produced SPURIOUS POLES, a spike where
# the true spectrum has a smooth maximum, and a gauge ratio that was Z-independent -- the signature of a structural error rather
# than a relativistic one. Both orderings appear here, so both signs must be right, and the symptom to watch for is the same.

# ENERGY CONSERVATION fixes the outgoing photon, so nothing is free:  omega_out = omega_in - (E_f - E_i).  For RAYLEIGH the final
# level is the initial one and omega_out = omega_in exactly; for RAMAN the final level is another discrete level of the same ion.
# For Compton scattering with an ejected electron, see module-PhotonScattering-inc-compton.jl.


"""
`PhotonScattering.computeRayleighAmplitudesProperties(line::PhotonScattering.Line, nm::Nuclear.Model, grid::Radial.Grid,
                                                      settings::PhotonScattering.Settings; printout::Bool=true)`
    ... to compute all amplitudes of one Rayleigh/Raman line and, from them, its total and angle-differential cross sections. Each channel
        is one combination of incoming multipole, outgoing multipole, intermediate symmetry, gauge and time ordering, and is evaluated by
        PhotonScattering.rayleighAmplitude.

        For several electrons and the complete spectrum of a single one in settings.gMultiplet, the rank-K amplitudes are obtained directly
        from KramersHeisenberg.independentElectronAmplitudes(), for open and closed shells, and there are no channels. A
        newLine::PhotonScattering.Line is returned with its amplitudes and cross sections evaluated.
"""
function computeRayleighAmplitudesProperties(line::PhotonScattering.Line, nm::Nuclear.Model, grid::Radial.Grid,
                                             settings::PhotonScattering.Settings; printout::Bool=true)
    newChannels = PhotonScattering.Channel[]
    if  line.initialLevel.basis.NoElectrons > 1  &&  KramersHeisenberg.isOneElectronSpectrum(settings.gMultiplet)
        reduced = KramersHeisenberg.independentElectronAmplitudes(line.finalLevel, line.initialLevel, line.inPhotonEnergy,
                                                                  settings.multipoles, settings.gauges, settings.gMultiplet, grid;
                                                                  selfTolerance=settings.selfTolerance, printout=printout)
    else
        for  channel in PhotonScattering.determineSecondOrderChannels(line.finalLevel, line.initialLevel, settings)
            amplitude = PhotonScattering.rayleighAmplitude(channel, line.finalLevel, line.initialLevel, line.inPhotonEnergy,
                                                            line.outPhotonEnergy, grid, settings; printout=printout)
            push!( newChannels, PhotonScattering.Channel(channel.kappa, channel.inMultipole, channel.outMultipole, channel.gauge,
                                                          channel.timeOrdering, channel.totalSymmetry, amplitude) )
        end
        reduced = PhotonScattering.reducedAmplitudes(newChannels, line.finalLevel, line.initialLevel)
    end

    crossSection = PhotonScattering.rayleighCrossSection(reduced, line.initialLevel, line.inPhotonEnergy, line.outPhotonEnergy)
    observables  = PhotonScattering.secondOrderObservables(reduced, line.initialLevel, line.inPhotonEnergy, line.outPhotonEnergy, settings)
    newLine      = PhotonScattering.Line( line.initialLevel, line.finalLevel, line.inPhotonEnergy, line.outPhotonEnergy,
                                          0., crossSection, newChannels, observables, reduced )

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
    PhotonScattering.checkIntermediateBasis(lines, nm, grid, settings)
    newLines = PhotonScattering.Line[]
    for  line in lines
        push!( newLines, PhotonScattering.computeRayleighAmplitudesProperties(line, nm, grid, settings; printout=false) )
    end
    PhotonScattering.displayRayleighResults(stdout, newLines)
    PhotonScattering.displayDifferentialCrossSections(stdout, newLines)
    PhotonScattering.displayStokesParameters(stdout, newLines)
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary
        PhotonScattering.displayRayleighResults(iostream, newLines)
        PhotonScattering.displayDifferentialCrossSections(iostream, newLines)
        PhotonScattering.displayStokesParameters(iostream, newLines)
    end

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
`PhotonScattering.differentialCrossSection(allReduced::Array{KramersHeisenberg.ReducedAmplitude,1}, initialLevel::Level,
                                           inOmega::Float64, outOmega::Float64, theta::Float64; phi::Float64=0.,
                                           incidentStokes::ExpStokes=ExpStokes(0., 0., 0.))`
    ... to compute the angle-differential cross section d sigma / d Omega of a Rayleigh, Raman or resonant inelastic line, with theta the
        angle between the incoming and outgoing photon, for unpolarized light and an unpolarized target and summed over the polarizations
        of the outgoing photon,

            d sigma             2 pi^2   omega_out
            -------  =  -------------- --------  SUM_{lambda, lambda' = +-1}  SUM_{K, q}  (2K+1)  | T^(K)_q (lambda, lambda') |^2 ,
            d Omega       (2 J_i + 1)  omega_in

            T^(K)_q  =  SUM_{mp, mp'}  i^(L + p - L' - p')  lambda^p  lambda'^p'  sqrt( (2L+1) (2L'+1) )
                                       ( L  L'  K ; lambda  -m  -q )   d^L'_{m lambda'} (theta)   U^(K)(mp, mp') ,      m = lambda - q .

        Here, mp = (L, p) and mp' = (L', p') denote the multipoles of the incoming and outgoing photon with p = 1 for the electric and
        p = 0 for the magnetic ones, and lambda, lambda' are the two helicities. In contrast to the total cross section, all pairs of
        multipoles INTERFERE. The integral over all directions returns PhotonScattering.rayleighCrossSection(). The phases of the
        multipoles are those of the plane wave  alpha . e_lambda exp(i k z)  for the amplitudes of PhotoEmission.

        For polarized incident light, described by its Stokes parameters, the cross section also depends on the azimuth phi. It is the trace
        of the density matrix of the scattered photon; see PhotonScattering.photonDensityMatrix(). A dcs::EmProperty [a.u.] is returned.
"""
function differentialCrossSection(allReduced::Array{KramersHeisenberg.ReducedAmplitude,1}, initialLevel::Level,
                                  inOmega::Float64, outOmega::Float64, theta::Float64; phi::Float64=0.,
                                  incidentStokes::ExpStokes=ExpStokes(0., 0., 0.))
    dcs = [real( sum( PhotonScattering.photonDensityMatrix(allReduced, gauge, initialLevel, inOmega, outOmega, theta, phi,
                                                           incidentStokes)[i,i]  for i = 1:2 ) )
           for gauge in [Basics.Coulomb, Basics.Babushkin]]

    return( EmProperty(dcs[1], dcs[2]) )
end


"""
`PhotonScattering.differentialCrossSection(channels::Array{PhotonScattering.Channel,1}, finalLevel::Level, initialLevel::Level,
                                           inOmega::Float64, outOmega::Float64, theta::Float64)`
    ... to compute the same for the given channel amplitudes, which are first recoupled to the rank-K amplitudes. A dcs::EmProperty [a.u.]
        is returned.
"""
function differentialCrossSection(channels::Array{PhotonScattering.Channel,1}, finalLevel::Level, initialLevel::Level,
                                  inOmega::Float64, outOmega::Float64, theta::Float64)
    reduced = PhotonScattering.reducedAmplitudes(channels, finalLevel, initialLevel)

    return( PhotonScattering.differentialCrossSection(reduced, initialLevel, inOmega, outOmega, theta) )
end


"""
`PhotonScattering.displayDifferentialCrossSections(stream::IO, lines::Array{PhotonScattering.Line,1})`
    ... to print the angle-differential cross sections of the given second-order lines, one row per line and direction, together with the
        ratio to the mean value sigma / (4 pi), which shows the shape of the angular distribution. Nothing is printed if no angles were
        requested. A neat table is printed but nothing is returned otherwise.
"""
function displayDifferentialCrossSections(stream::IO, lines::Array{PhotonScattering.Line,1})
    if  all( isempty(line.observables)  for line in lines )    return( nothing )    end
    nx = 150
    println(stream, " ")
    println(stream, "  Angle-differential cross sections  d sigma / d Omega  [a.u.]:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(18, "i-level-f"; na=2) * TableStrings.center(18, "i--J^P--f"; na=4) *
                TableStrings.center(16, "Energy in"; na=2) * TableStrings.center(20, "theta     phi [deg]"; na=4) *
                TableStrings.center(30, "Cou--d sigma/d Omega--Bab"; na=4) * TableStrings.center(26, "Cou--4pi/sigma * dcs--Bab"; na=0)
    println(stream, sa)
    println(stream, "  ", TableStrings.hLine(nx))
    ratio(dcs, sigma) = sigma == 0.  ?  0.  :  4pi * dcs / sigma
    for  line in lines,  obs in line.observables
        sa = "  " * TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index) * "    "
        sa = sa * TableStrings.symmetries_if(LevelSymmetry(line.initialLevel.J, line.initialLevel.parity),
                                             LevelSymmetry(line.finalLevel.J,   line.finalLevel.parity)) * "    "
        sa = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", line.inPhotonEnergy)) * "    "
        sa = sa * @sprintf("%8.3f  %8.3f", obs.theta * 180 / pi, obs.phi * 180 / pi) * "       "
        sa = sa * @sprintf("%.6e", obs.dcs.Coulomb) * "  " * @sprintf("%.6e", obs.dcs.Babushkin) * "        "
        sa = sa * @sprintf("%8.5f", ratio(obs.dcs.Coulomb,   line.crossSection.Coulomb)) * "    "
        sa = sa * @sprintf("%8.5f", ratio(obs.dcs.Babushkin, line.crossSection.Babushkin))
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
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
`PhotonScattering.displayStokesParameters(stream::IO, lines::Array{PhotonScattering.Line,1})`
    ... to print the Stokes parameters of the scattered photon for the given second-order lines, one row per line and direction. Nothing is
        printed if no angles were requested. A neat table is printed but nothing is returned otherwise.
"""
function displayStokesParameters(stream::IO, lines::Array{PhotonScattering.Line,1})
    if  all( isempty(line.observables)  for line in lines )    return( nothing )    end
    nx = 146
    println(stream, " ")
    println(stream, "  Stokes parameters of the scattered photon, with P1 and P2 with respect to the scattering plane:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(18, "i-level-f"; na=2) * TableStrings.center(18, "i--J^P--f"; na=4) *
                TableStrings.center(16, "Energy in"; na=2) * TableStrings.center(20, "theta     phi [deg]"; na=4) *
                TableStrings.center(18, "Cou---P1---Bab"; na=3) * TableStrings.center(18, "Cou---P2---Bab"; na=3) *
                TableStrings.center(18, "Cou---P3---Bab"; na=0)
    println(stream, sa)
    println(stream, "  ", TableStrings.hLine(nx))
    for  line in lines,  obs in line.observables
        sa = "  " * TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index) * "    "
        sa = sa * TableStrings.symmetries_if(LevelSymmetry(line.initialLevel.J, line.initialLevel.parity),
                                             LevelSymmetry(line.finalLevel.J,   line.finalLevel.parity)) * "    "
        sa = sa * @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", line.inPhotonEnergy)) * "    "
        sa = sa * @sprintf("%8.3f  %8.3f", obs.theta * 180 / pi, obs.phi * 180 / pi) * "     "
        for  P in [obs.P1, obs.P2, obs.P3]
            # Rounding avoids that a tiny negative value is printed as -0.00000.
            sa = sa * @sprintf("%8.5f  %8.5f", round(P.Coulomb, digits=5) + 0., round(P.Babushkin, digits=5) + 0.) * "   "
        end
        println(stream, sa)
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotonScattering.occupiedOrbitalLevels(line::PhotonScattering.Line, settings::PhotonScattering.Settings)`
    ... to determine the occupied orbitals of the initial and final level, each as the level of a single electron in the complete
        one-electron spectrum settings.gMultiplet. An error is raised if an occupied orbital is not bound in this spectrum, and for the
        resonant scattering on several electrons, whose widths and detunings refer to levels of the whole ion. A levels::Array{Level,1} is
        returned.
"""
function occupiedOrbitalLevels(line::PhotonScattering.Line, settings::PhotonScattering.Settings)
    level  = line.initialLevel
    if  level.basis.NoElectrons == 1
        nuLevels = KramersHeisenberg.intermediateLevels(settings.gMultiplet, LevelSymmetry(level.J, level.parity))
        if  isempty(nuLevels)
            error("PhotonScattering: the initial level $(level.index) is not part of the one-electron spectrum in settings.gMultiplet.")
        end
        return( [nuLevels[ argmin([abs(nuLevel.energy - level.energy)  for nuLevel in nuLevels]) ]] )
    end
    if  settings.process == PhotonScattering.ResonantScattering()
        error("PhotonScattering: for several electrons, the complete one-electron spectrum in settings.gMultiplet supports only " *
              "RayleighScattering() and RamanScattering(). Provide many-electron levels for ResonantScattering().")
    end
    levels = Level[]
    for  subshell in union( PhotonScattering.occupiedSubshells(level), PhotonScattering.occupiedSubshells(line.finalLevel) )
        position = findfirst(nuLevel -> nuLevel.basis.subshells[1] == subshell, settings.gMultiplet.levels)
        if  isnothing(position)  ||  settings.gMultiplet.levels[position].energy >= 0.
            error("PhotonScattering: the occupied subshell $subshell is not bound in the one-electron spectrum in settings.gMultiplet.")
        end
        push!( levels, settings.gMultiplet.levels[position] )
    end

    return( levels )
end


"""
`PhotonScattering.occupiedSubshells(level::Level)`
    ... to determine all subshells that are occupied in at least one CSF of the given level. A subshells::Array{Subshell,1} is returned.
"""
function occupiedSubshells(level::Level)
    return( [subshell  for (is, subshell) in enumerate(level.basis.subshells)
                       if  any(csf.occupation[is] > 0  for csf in level.basis.csfs)] )
end


"""
`PhotonScattering.photonDensityMatrix(allReduced::Array{KramersHeisenberg.ReducedAmplitude,1}, gauge::EmGauge, initialLevel::Level,
                                      inOmega::Float64, outOmega::Float64, theta::Float64, phi::Float64, incidentStokes::ExpStokes)`
    ... to compute the density matrix of the photon that is scattered into the direction (theta, phi), for an unpolarized target and summed
        over all final substates,

            <l'_1 | rho_out | l'_2>  =  4 pi^2/(2 J_i + 1)  omega_out/omega_in  SUM_{K, q}  (2K+1)
                                        SUM_{l_1, l_2}  T^(K)_q (l_1, l'_1)  <l_1 | rho_in | l_2>  T^(K)_q (l_2, l'_2)^* ,

        with the amplitudes T^(K)_q of PhotonScattering.differentialCrossSection(), but multiplied by l l' for the helicities l and l' of
        the incoming and outgoing photon. This factor does not affect the cross section for unpolarized light. It arises since the electric
        (magnetic) multipoles of a plane wave with helicity l carry the factor l^0 (l^1), if the polarization vectors are
        e_(+-1) = -+ (e_x +- i e_y) / sqrt(2). The density matrix agrees with a direct three-dimensional integration of the plane waves.

        The Stokes parameters of the incident light refer to the x axis, from which phi is counted, with P2 > 0 for a linear polarization
        between the x and y axis, and P3 > 0 for positive helicity. The rows and columns of the density matrix refer to the linear
        polarization of the scattered photon along the directions of increasing theta (in the scattering plane) and increasing phi. Its
        trace is the angle-differential cross section. A rho::Array{ComplexF64,2} [a.u.] is returned.
"""
function photonDensityMatrix(allReduced::Array{KramersHeisenberg.ReducedAmplitude,1}, gauge::EmGauge, initialLevel::Level,
                             inOmega::Float64, outOmega::Float64, theta::Float64, phi::Float64, incidentStokes::ExpStokes)
    helicities = [1, -1]
    # The columns are the helicity states +1 and -1 in the basis of the linear polarizations.
    transform  = ComplexF64[-1. 1.;  -1.0im -1.0im] / sqrt(2)
    # The incident light with respect to the scattering plane, i.e. after a rotation by phi, and for the helicity states.
    P1         =  incidentStokes.P1 * cos(2phi) + incidentStokes.P2 * sin(2phi)
    P2         = -incidentStokes.P1 * sin(2phi) + incidentStokes.P2 * cos(2phi);    P3 = incidentStokes.P3
    rhoIn      = transform' * (0.5 * ComplexF64[1+P1  P2-im*P3;  P2+im*P3  1-P1]) * transform
    rhoOut     = zeros(ComplexF64, 2, 2)
    reduced    = filter(red -> red.gauge in [gauge, Basics.Magnetic], allReduced)
    for  K in unique([red.K  for red in reduced])
        Kx = div(Basics.twice(K), 2)
        for  q = -Kx:Kx
            T = zeros(ComplexF64, 2, 2)
            for  (i, lambdaIn) in enumerate(helicities),  (j, lambdaOut) in enumerate(helicities),  red in reduced
                Lin = red.inMultipole.L;    Lout = red.outMultipole.L;    m = lambdaIn - q
                if  red.K != K  ||  abs(m) > Lout    continue    end
                pIn    = Basics.multipole_p(red.inMultipole);    pOut = Basics.multipole_p(red.outMultipole)
                T[j,i] = T[j,i] + (1.0im)^(Lin + pIn - Lout - pOut) * lambdaIn^(pIn+1) * lambdaOut^(pOut+1) * sqrt( (2Lin+1) * (2Lout+1) ) *
                                  AngularMomentum.Wigner_3j(Lin, Lout, Kx, lambdaIn, -m, -q) *
                                  AngularMomentum.Wigner_dmatrix(Lout, m, lambdaOut, theta) * red.amplitude
            end
            rhoOut = rhoOut + (2Kx + 1) * T * rhoIn * T'
        end
    end
    factor = 4 * pi^2 * outOmega / inOmega / (Basics.twice(initialLevel.J) + 1)

    return( factor * transform * rhoOut * transform' )
end


"""
`PhotonScattering.rayleighAmplitude(channel::PhotonScattering.Channel, finalLevel::Level, initialLevel::Level,
                                    inOmega::Float64, outOmega::Float64, grid::Radial.Grid,
                                    settings::PhotonScattering.Settings; printout::Bool=true)`
    ... to compute the second-order amplitude of one Rayleigh/Raman channel by means of KramersHeisenberg.amplitude(), summed over the
        levels of settings.gMultiplet with the channel's symmetry. No width is applied, and a resonant level, for which the denominator
        falls below settings.selfTolerance, is SKIPPED. The velocity-form vertices are brought to the length form, unless the intermediate
        levels include the negative-energy states, for which the bare vertices of both gauges are equivalent. An amplitude::ComplexF64 is
        returned.
"""
function rayleighAmplitude(channel::PhotonScattering.Channel, finalLevel::Level, initialLevel::Level,
                           inOmega::Float64, outOmega::Float64, grid::Radial.Grid,
                           settings::PhotonScattering.Settings; printout::Bool=true)
    khChannel = KramersHeisenberg.Channel(channel.inMultipole, channel.outMultipole, channel.gauge, channel.timeOrdering,
                                          channel.totalSymmetry, ComplexF64(0.))

    return( KramersHeisenberg.amplitude(khChannel, finalLevel, initialLevel, inOmega, outOmega, settings.gMultiplet, grid;
                                        velocityAsLength=!KramersHeisenberg.hasNegativeEnergyStates(settings.gMultiplet, initialLevel),
                                        selfTolerance=settings.selfTolerance, printout=printout) )
end


"""
`PhotonScattering.rayleighCrossSection(allReduced::Array{KramersHeisenberg.ReducedAmplitude,1}, initialLevel::Level,
                                       inOmega::Float64, outOmega::Float64)`
    ... to compute the total cross section of a Rayleigh, Raman or resonant inelastic line for an unpolarized target, for which it does not
        depend on the polarization of the incident light, summed over all directions and polarizations of the outgoing photon,

            sigma  =  32 pi^3  (omega_out / omega_in)  /  (2 J_i + 1)   SUM_{mp_in, mp_out}  SUM_K  (2K+1)  | U^(K)(mp_in, mp_out) |^2 .

        The U^(K) are the rank-K amplitudes, as from KramersHeisenberg.reducedAmplitudes(), in which all intermediate symmetries and both
        time orderings interfere; different pairs of multipoles do not interfere in the total cross section.

        The prefactor follows from the emission rate 8 pi alpha omega |A|^2 / (2J+1) of PhotoEmission: a single vertex for photon states
        normalized per unit energy is 2 sqrt(alpha omega) A, the second-order T-matrix is 4 alpha sqrt(omega_in omega_out) times the sum
        over the products of amplitudes, and sigma = pi / k_in^2 * |2 pi T|^2, summed over all final and averaged over all initial substates
        including the two polarizations. For J_i = J_f = 0 and small frequencies, it becomes (8 pi/3) alpha^4 omega^4 alpha_d^2 with the
        static dipole polarizability alpha_d; near an isolated resonance, it becomes the Breit-Wigner formula with the partial widths of
        PhotoEmission. No factor omega^4 occurs explicitly since the length-form amplitudes are already proportional to the photon energies.

        Magnetic amplitudes contribute alike to both gauges. A crossSection::EmProperty [a.u.] is returned.
"""
function rayleighCrossSection(allReduced::Array{KramersHeisenberg.ReducedAmplitude,1}, initialLevel::Level,
                              inOmega::Float64, outOmega::Float64)
    wCo = 0.;   wBa = 0.
    for  reduced in allReduced
        wa = (Basics.twice(reduced.K) + 1) * abs2(reduced.amplitude)
        if  reduced.gauge in [Basics.Coulomb,   Basics.Magnetic]    wCo = wCo + wa    end
        if  reduced.gauge in [Basics.Babushkin, Basics.Magnetic]    wBa = wBa + wa    end
    end
    factor = 32 * pi^3 * outOmega / inOmega / (Basics.twice(initialLevel.J) + 1)

    return( EmProperty(factor * wCo, factor * wBa) )
end


"""
`PhotonScattering.rayleighCrossSection(channels::Array{PhotonScattering.Channel,1}, finalLevel::Level, initialLevel::Level,
                                       inOmega::Float64, outOmega::Float64)`
    ... to compute the same for the given channel amplitudes, which are first recoupled to the rank-K amplitudes. A
        crossSection::EmProperty [a.u.] is returned.
"""
function rayleighCrossSection(channels::Array{PhotonScattering.Channel,1}, finalLevel::Level, initialLevel::Level,
                              inOmega::Float64, outOmega::Float64)
    reduced = PhotonScattering.reducedAmplitudes(channels, finalLevel, initialLevel)

    return( PhotonScattering.rayleighCrossSection(reduced, initialLevel, inOmega, outOmega) )
end


"""
`PhotonScattering.reducedAmplitudes(channels::Array{PhotonScattering.Channel,1}, finalLevel::Level, initialLevel::Level)`
    ... to recouple the channel amplitudes of a second-order line to its rank-K amplitudes by means of
        KramersHeisenberg.reducedAmplitudes(). A reduced::Array{KramersHeisenberg.ReducedAmplitude,1} is returned.
"""
function reducedAmplitudes(channels::Array{PhotonScattering.Channel,1}, finalLevel::Level, initialLevel::Level)
    khChannels = [KramersHeisenberg.Channel(ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.totalSymmetry, ch.amplitude)
                  for ch in channels]

    return( KramersHeisenberg.reducedAmplitudes(khChannels, finalLevel, initialLevel) )
end


"""
`PhotonScattering.secondOrderObservables(reduced::Array{KramersHeisenberg.ReducedAmplitude,1}, initialLevel::Level, inOmega::Float64,
                                         outOmega::Float64, settings::PhotonScattering.Settings)`
    ... to compute the angle-differential cross sections of one second-order line and the Stokes parameters of the scattered photon, for the
        incident light with settings.incidentStokes and for all directions given by settings.polarThetas and settings.polarPhis, with
        phi = 0 if there is no azimuth. If no photon is scattered into some direction, the Stokes parameters are NaN. An
        observables::Array{PhotonScattering.Observables,1} is returned.
"""
function secondOrderObservables(reduced::Array{KramersHeisenberg.ReducedAmplitude,1}, initialLevel::Level, inOmega::Float64,
                                outOmega::Float64, settings::PhotonScattering.Settings)
    observables = PhotonScattering.Observables[]
    for  theta in settings.polarThetas,  phi in (isempty(settings.polarPhis)  ?  [0.]  :  settings.polarPhis)
        # The rows are the cross section and the Stokes parameters P1, P2 and P3 for the two gauges.
        values = zeros(4, 2)
        for  (ig, gauge) in enumerate([Basics.Coulomb, Basics.Babushkin])
            rho = PhotonScattering.photonDensityMatrix(reduced, gauge, initialLevel, inOmega, outOmega, theta, phi, settings.incidentStokes)
            dcs = real(rho[1,1] + rho[2,2])
            values[:,ig] = [dcs, real(rho[1,1] - rho[2,2]) / dcs, 2 * real(rho[1,2]) / dcs, -2 * imag(rho[1,2]) / dcs]
        end
        push!( observables, PhotonScattering.Observables(theta, phi, [EmProperty(values[i,1], values[i,2])  for i = 1:4]...) )
    end

    return( observables )
end
