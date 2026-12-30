
# Compton scattering with an ejected electron:   gamma(omega_in) + |i>  -->  |f; free electron> + gamma(omega_out)

# The outgoing photon and the electron share the available energy,  omega_out + E_electron  =  E_i + omega_in , so that omega_out is NOT
# fixed by energy conservation and the cross section is differential in omega_out. Three facts determine how this part is organized:

#   + The final level carries a free electron with well-defined kappa; different kappa do not interfere if the electron is not observed.
#   + For soft photons, d sigma / d omega_out behaves like 1 / omega_out, since the photon is then emitted as bremsstrahlung of the
#     photoelectron. The integral over omega_out diverges logarithmically, and a total cross section exists only for photons above a
#     given lower limit, settings.minPhotonEnergy.
#   + The sum over the intermediate levels needs their complete spectrum, which is available for a single electron. Several electrons are
#     treated as independent in one local potential. The terms with two different electrons cancel then between the two time orderings,
#     and the cross section, summed over all levels of the remaining ion, is the sum over the occupied subshells, each with its mean
#     occupation times the cross section of one electron. Single final levels of the ion are not distinguished.


"""
`struct  PhotonScattering.Sharing`
    ... defines a type for one energy sharing between the outgoing photon and the ejected electron of a Compton line.

    + outPhotonEnergy  ::Float64       ... energy omega_out of the outgoing photon [a.u.].
    + electronEnergy   ::Float64       ... kinetic energy of the ejected electron [a.u.].
    + weight           ::Float64       ... integration weight of this sharing for the integral over omega_out [a.u.].
    + differentialCs   ::EmProperty    ... energy-differential cross section d sigma / d omega_out [a.u.].
    + channels         ::Array{PhotonScattering.Channel,1}       ... the reduced amplitudes for all kappa of the ejected electron.
    + observables      ::Array{PhotonScattering.Observables,1}   ... d^2 sigma / (d Omega d omega_out) [a.u.], one for each angle theta.
"""
struct  Sharing
    outPhotonEnergy    ::Float64
    electronEnergy     ::Float64
    weight             ::Float64
    differentialCs     ::EmProperty
    channels           ::Array{PhotonScattering.Channel,1}
    observables        ::Array{PhotonScattering.Observables,1}
end


# `Base.show(io::IO, sharing::PhotonScattering.Sharing)`  ... prepares a proper printout of the variable sharing.
function Base.show(io::IO, sharing::PhotonScattering.Sharing)
    println(io, "outPhotonEnergy:    $(sharing.outPhotonEnergy)  ")
    println(io, "electronEnergy:     $(sharing.electronEnergy)  ")
    println(io, "weight:             $(sharing.weight)  ")
    println(io, "differentialCs:     $(sharing.differentialCs)  ")
    println(io, "channels:           $(length(sharing.channels)) channels  ")
    println(io, "observables:        $(sharing.observables)  ")
end


"""
`struct  PhotonScattering.ComptonLine`
    ... defines a type for the Compton scattering of a photon of given energy at an ion in a given initial level, with an ejected electron.

    + initialLevel     ::Level         ... initial level of the ion.
    + inPhotonEnergy   ::Float64       ... energy of the incoming photon [a.u.].
    + minPhotonEnergy  ::Float64       ... lower limit of the energy of the outgoing photon [a.u.].
    + crossSection     ::EmProperty    ... cross section for the emission of a photon above this limit [a.u.].
    + observables      ::Array{PhotonScattering.Observables,1}   ... d sigma / d Omega of these photons [a.u.], one for each angle theta.
    + sharings         ::Array{PhotonScattering.Sharing,1}
        ... all energy sharings; the primary result for a single electron. For an ion with several electrons, they describe the spectrum of
            the scattered photons, i.e. the sum over all electrons, at the photon energies of the most weakly bound subshell, and are
            obtained by PhotonScattering.comptonSharing(). They have no channels.
    + occupation       ::Float64       ... mean occupation of the subshell if the line describes ONE electron of an ion with several ones.
    + subshellLines    ::Array{PhotonScattering.ComptonLine,1}
        ... lines of the occupied subshells for an ion with several electrons, each for one electron and with its own sharings, since the
            largest photon energy depends on the subshell. The cross sections above are the sums of these lines, weighted with their
            occupation. For an ion with one electron, subshellLines is empty.
"""
struct  ComptonLine
    initialLevel       ::Level
    inPhotonEnergy     ::Float64
    minPhotonEnergy    ::Float64
    crossSection       ::EmProperty
    observables        ::Array{PhotonScattering.Observables,1}
    sharings           ::Array{PhotonScattering.Sharing,1}
    occupation         ::Float64
    subshellLines      ::Array{ComptonLine,1}
end


# `Base.show(io::IO, line::PhotonScattering.ComptonLine)`  ... prepares a proper printout of the variable line.
function Base.show(io::IO, line::PhotonScattering.ComptonLine)
    println(io, "initialLevel:       $(line.initialLevel.index)  ")
    println(io, "inPhotonEnergy:     $(line.inPhotonEnergy)  ")
    println(io, "minPhotonEnergy:    $(line.minPhotonEnergy)  ")
    println(io, "crossSection:       $(line.crossSection)  ")
    println(io, "observables:        $(line.observables)  ")
    println(io, "sharings:           $(length(line.sharings)) sharings  ")
    println(io, "occupation:         $(line.occupation)  ")
    println(io, "subshellLines:      $(length(line.subshellLines)) subshells  ")
end


#################################################################################################################################
#################################################################################################################################


"""
`PhotonScattering.checkComptonLines(lines::Array{PhotonScattering.ComptonLine,1}, nm::Nuclear.Model, grid::Radial.Grid,
                                    settings::PhotonScattering.Settings)`
    ... to check, before any amplitude is computed, that the given lines, each for a single electron, can be evaluated. An error is raised
        if settings.gMultiplet is not the complete one-electron spectrum or lacks a required symmetry, for photon energies that suffice for
        pair creation, and if the electron can emit a real photon omega_out into a lower level, for which the amplitude has a pole; for
        several electrons, this is the fluorescence after the ejection of an inner electron.

        An error is also raised if the phase of the electron wave E_i + omega_in within the widest knot interval exceeds 2.6. For neon and
        carbon at 5 and 10 keV, the cross sections were found reliable up to 2.55, whereas those for soft photons became wrong by many
        orders of magnitude from 2.9 on.

        Warnings are given if settings.maxKappa truncates the partial waves of the electron, or if box and mesh do not represent the
        continuum. For soft photons, the integrand oscillates with the difference p - p_f of the electron momenta before and after the
        emission of the photon, and the box must be large enough for (p - p_f) * rbox > 5; for hydrogen, the cross sections are then
        accurate to 1 % or better, while errors of several per cent occur for (p - p_f) * rbox = 3. Nothing is returned.
"""
function checkComptonLines(lines::Array{PhotonScattering.ComptonLine,1}, nm::Nuclear.Model, grid::Radial.Grid,
                           settings::PhotonScattering.Settings)
    for  line in lines
        level = line.initialLevel
        if  level.basis.NoElectrons != 1  ||  !KramersHeisenberg.hasNegativeEnergyStates(settings.gMultiplet, level)
            error("PhotonScattering: Compton scattering with an ejected electron requires the complete spectrum of one electron, " *
                  "gMultiplet = KramersHeisenberg.oneElectronSpectrum(nm, maxJ, grid), or that for a local potential in the case of " *
                  "several electrons. For scattering into BOUND levels, use RamanScattering().")
        end
        channels    = PhotonScattering.determineComptonChannels(level, settings; maxKappa=typemax(Int64))
        largest     = maximum( abs(ch.kappa)  for ch in channels )
        if  largest > settings.maxKappa
            @warn "PhotonScattering: maxKappa = $(settings.maxKappa) truncates the partial waves of the ejected electron; the given " *
                  "multipoles require maxKappa = $largest."
        end
        missingSyms = filter( symmetry -> isempty(KramersHeisenberg.intermediateLevels(settings.gMultiplet, symmetry)),
                              unique([ch.totalSymmetry  for ch in channels]) )
        if  length(missingSyms) > 0
            error("PhotonScattering: settings.gMultiplet has no levels of the symmetries $missingSyms; use maxJ = J_i + L in " *
                  "KramersHeisenberg.oneElectronSpectrum(), with L the highest multipole.")
        end
        available   = level.energy + line.inPhotonEnergy
        for  symmetry in unique([ch.totalSymmetry  for ch in channels  if ch.timeOrdering == EmitThenAbsorb()]),
             nuLevel  in KramersHeisenberg.intermediateLevels(settings.gMultiplet, symmetry)
            if  line.minPhotonEnergy <= level.energy - nuLevel.energy <= available
                eV = Defaults.convertUnits("energy: from atomic to eV", level.energy - nuLevel.energy)
                error("PhotonScattering: a $(level.basis.subshells[1]) electron can emit a photon of $eV eV, where the amplitude has a " *
                      "pole (fluorescence in the case of several electrons). Choose a minPhotonEnergy above this energy.")
            end
        end
        phase       = KramersHeisenberg.continuumResolution(available, grid)[2]
        if  phase > 2.6
            error("PhotonScattering: the mesh is too wide for Compton scattering at omega_in = " *
                  "$(Defaults.convertUnits("energy: from atomic to eV", line.inPhotonEnergy)) eV (phase per knot interval = " *
                  "$(round(phase, digits=2)) > 2.6); the cross sections for soft photons can then be wrong by orders of magnitude. " *
                  "Reduce hp of the grid.")
        end
        momentum    = real( KramersHeisenberg.momentum(ComplexF64(available)) )
        momentumf   = real( KramersHeisenberg.momentum(ComplexF64(available - minimum(sh.outPhotonEnergy  for sh in line.sharings))) )
        oscillation = (momentum - momentumf) * grid.r[end]
        if  oscillation < 5.
            @warn "PhotonScattering: the box is too small for the softest photon at omega_in = " *
                  "$(Defaults.convertUnits("energy: from atomic to eV", line.inPhotonEnergy)) eV, for which (p - p_f) * rbox = " *
                  "$(round(oscillation, digits=2)) < 5. Enlarge rbox or minPhotonEnergy."
        end
    end
    # All other checks do not depend on the final level and are shared with those for elastic scattering.
    PhotonScattering.checkIntermediateBasis([PhotonScattering.Line(line.initialLevel, line.initialLevel, line.inPhotonEnergy,
                                             line.inPhotonEnergy, 0., EmProperty(0., 0.), PhotonScattering.Channel[],
                                             PhotonScattering.Observables[])  for line in lines], nm, grid, settings)

    return( nothing )
end


"""
`PhotonScattering.comptonCrossSection(channels::Array{PhotonScattering.Channel,1}, initialLevel::Level, inOmega::Float64,
                                      outOmega::Float64)`
    ... to compute the energy-differential cross section d sigma / d omega_out of Compton scattering with an ejected electron, summed over
        all kappa of the given channels. For each kappa, it is given by PhotonScattering.rayleighCrossSection(), since the orbital of the
        electron is normalized per unit energy. A differentialCs::EmProperty [a.u.] is returned.
"""
function comptonCrossSection(channels::Array{PhotonScattering.Channel,1}, initialLevel::Level, inOmega::Float64, outOmega::Float64)
    crossSection = EmProperty(0., 0.)
    for  kappa in unique([ch.kappa  for ch in channels])
        crossSection = crossSection + PhotonScattering.rayleighCrossSection(filter(ch -> ch.kappa == kappa, channels),
                                          PhotonScattering.ejectedElectronLevel(kappa), initialLevel, inOmega, outOmega)
    end

    return( crossSection )
end


"""
`PhotonScattering.comptonDifferentialCrossSection(channels::Array{PhotonScattering.Channel,1}, initialLevel::Level, inOmega::Float64,
                                                  outOmega::Float64, theta::Float64)`
    ... to compute the double-differential cross section d^2 sigma / (d Omega d omega_out) of Compton scattering with an ejected electron,
        with theta the angle between the incoming and outgoing photon, for unpolarized light and summed over all kappa of the given
        channels; see PhotonScattering.differentialCrossSection(). A dcs::EmProperty [a.u.] is returned.
"""
function comptonDifferentialCrossSection(channels::Array{PhotonScattering.Channel,1}, initialLevel::Level, inOmega::Float64,
                                         outOmega::Float64, theta::Float64)
    dcs = EmProperty(0., 0.)
    for  kappa in unique([ch.kappa  for ch in channels])
        dcs = dcs + PhotonScattering.differentialCrossSection(filter(ch -> ch.kappa == kappa, channels),
                                          PhotonScattering.ejectedElectronLevel(kappa), initialLevel, inOmega, outOmega, theta)
    end

    return( dcs )
end


"""
`PhotonScattering.comptonPotential(initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid,
                                   settings::PhotonScattering.Settings)`
    ... to determine the potential in which the ejected electron moves: that of the nucleus for ions with one electron, and
        settings.potential for all others. An error is raised if settings.potential is missing or not needed, does not belong to the grid,
        or if its lowest 1s energy differs from that in settings.gMultiplet, i.e. if the bound and the ejected electrons would move in
        different potentials. A potential::Radial.Potential is returned.
"""
function comptonPotential(initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid, settings::PhotonScattering.Settings)
    potential = settings.potential
    if  all(level.basis.NoElectrons == 1  for level in initialMultiplet.levels)
        if  !isempty(potential.Zr)
            error("PhotonScattering: settings.potential is used only for several electrons; a single electron moves in the potential of " *
                  "the nucleus.")
        end
        return( Nuclear.nuclearPotential(nm, grid) )
    elseif  length(potential.Zr) != grid.NoPoints
        error("PhotonScattering: Compton scattering on several electrons requires settings.potential on all points of the grid, i.e. the " *
              "local potential of the nucleus and the electrons from which gMultiplet = KramersHeisenberg.oneElectronSpectrum(potential, " *
              "maxJ, grid) was computed.")
    end
    if  KramersHeisenberg.isOneElectronSpectrum(settings.gMultiplet)
        symmetry          = LevelSymmetry(1//2, Basics.plus)
        lowest(multiplet) = minimum( lev.energy  for lev in KramersHeisenberg.intermediateLevels(multiplet, symmetry)
                                     if  lev.basis.subshells[1].n < 5000 )
        energy, reference = lowest(settings.gMultiplet), lowest(KramersHeisenberg.oneElectronSpectrum(potential, AngularJ64(1//2), grid))
        if  abs(energy - reference) > 1.0e-6 * abs(reference)
            error("PhotonScattering: settings.gMultiplet was not computed for settings.potential, since the 1s energies $energy and " *
                  "$reference a.u. differ.")
        end
    end

    return( potential )
end


"""
`PhotonScattering.comptonSharing(line::PhotonScattering.ComptonLine, outOmega::Float64)`
    ... to provide the cross sections of the given and already computed line for any energy outOmega [a.u.] of the outgoing photon between
        line.minPhotonEnergy and the largest possible energy. The logarithm of the cross sections is interpolated by the polynomial through
        all sharings of the line. For an ion with several electrons, the subshells are interpolated separately and added up with their
        occupation, where each subshell contributes only to photon energies below E_i + omega_in; this gives the spectrum of the scattered
        photons with a step at each of these thresholds. The electronEnergy is that of the most weakly bound electron.

        The interpolation is only as good as the number of sharings: for neon at 5 keV and a range of 1 keV, 20 of them reproduce the
        spectrum to 2 % of its maximum, while 8 are not sufficient. The errors are larger for slow electrons, namely up to 7 % within
        20 eV of a threshold. Beyond the outermost sharings, i.e. in the last few eV before a threshold and close to minPhotonEnergy, the
        values are extrapolated and not reliable. A sharing::PhotonScattering.Sharing is returned with zero weight and without channels.
"""
function comptonSharing(line::PhotonScattering.ComptonLine, outOmega::Float64)
    parts   = PhotonScattering.oneElectronLines([line])
    largest = maximum( part.initialLevel.energy  for part in parts ) + line.inPhotonEnergy
    if  !(line.minPhotonEnergy <= outOmega <= largest)
        error("PhotonScattering: the photon energy $outOmega a.u. is outside of the range $(line.minPhotonEnergy) ... $largest a.u. of " *
              "this Compton line.")
    end
    active  = filter(part -> outOmega <= part.initialLevel.energy + line.inPhotonEnergy, parts)
    # A single electron has no occupation other than 1.
    factor(part) = isempty(line.subshellLines)  ?  1.0  :  part.occupation

    # Lagrange interpolation in the barycentric form; the differences are scaled to avoid very large or small products.
    function interpolate(energies::Array{Float64,1}, values::Array{Float64,1})
        position = findfirst(==(outOmega), energies)
        if      !isnothing(position)          return( values[position] )
        elseif  any(value <= 0.  for value in values)
            if  all(value == 0.  for value in values)    return( 0. )    end
            error("PhotonScattering: only positive cross sections can be interpolated.")
        end
        scale    = 4. / max(maximum(energies) - minimum(energies), 1.0e-10)
        factors  = [1. / prod(scale * (e - other)  for other in energies  if other != e; init=1.) / (outOmega - e)  for e in energies]
        return( exp( sum(factors .* log.(values)) / sum(factors) ) )
    end
    function add(property)
        value(part, gauge) = factor(part) * interpolate([sh.outPhotonEnergy  for sh in part.sharings],
                                                        [getfield(property(sh), gauge)  for sh in part.sharings])
        return( EmProperty( sum(value(part, :Coulomb)  for part in active), sum(value(part, :Babushkin)  for part in active) ) )
    end
    observables = [PhotonScattering.Observables(obs.theta, obs.phi, add(sh -> sh.observables[i].dcs))
                   for (i, obs) in enumerate(line.observables)]

    return( PhotonScattering.Sharing(outOmega, largest - outOmega, 0., add(sh -> sh.differentialCs), PhotonScattering.Channel[],
                                     observables) )
end


"""
`PhotonScattering.computeComptonAmplitudesProperties(line::PhotonScattering.ComptonLine, potential::Radial.Potential, grid::Radial.Grid,
                                                     settings::PhotonScattering.Settings)`
    ... to compute all amplitudes and cross sections of the given line for all its energy sharings, with the ejected electron in the given
        potential. The response of the ion to the incoming photon is the same for all sharings and is computed only once. For an ion with
        several electrons, the lines of all subshells are computed and added up. A newLine::PhotonScattering.ComptonLine is returned.
"""
function computeComptonAmplitudesProperties(line::PhotonScattering.ComptonLine, potential::Radial.Potential, grid::Radial.Grid,
                                            settings::PhotonScattering.Settings)
    if  !isempty(line.subshellLines)
        subshellLines = [PhotonScattering.computeComptonAmplitudesProperties(subshellLine, potential, grid, settings)
                         for subshellLine in line.subshellLines]
        add(property) = EmProperty( sum(sl.occupation * property(sl).Coulomb    for sl in subshellLines),
                                    sum(sl.occupation * property(sl).Babushkin  for sl in subshellLines) )
        observables   = [PhotonScattering.Observables(obs.theta, obs.phi, add(sl -> sl.observables[i].dcs))
                         for (i, obs) in enumerate(subshellLines[1].observables)]
        newLine       = PhotonScattering.ComptonLine(line.initialLevel, line.inPhotonEnergy, line.minPhotonEnergy,
                                                     add(sl -> sl.crossSection), observables, PhotonScattering.Sharing[], line.occupation,
                                                     subshellLines)
        # The spectrum of all electrons is given at the energies of the subshell with the lowest binding energy, i.e. the widest range.
        outermost     = subshellLines[ argmax([sl.initialLevel.energy  for sl in subshellLines]) ]
        for  sharing in outermost.sharings
            total = PhotonScattering.comptonSharing(newLine, sharing.outPhotonEnergy)
            push!( newLine.sharings, PhotonScattering.Sharing(total.outPhotonEnergy, total.electronEnergy, sharing.weight,
                                                              total.differentialCs, total.channels, total.observables) )
        end
        return( newLine )
    end

    initialLevel = line.initialLevel;    inOmega = line.inPhotonEnergy;    phi = isempty(settings.polarPhis) ? 0. : settings.polarPhis[1]
    primitives   = Bsplines.generatePrimitives(grid);     storage = Dict{String,Array{Float64,2}}()
    inResponses  = Dict{Any,KramersHeisenberg.ResponseOrbital}()
    channels     = PhotonScattering.determineComptonChannels(initialLevel, settings)
    kappas       = unique([ch.kappa  for ch in channels])
    newSharings  = PhotonScattering.Sharing[]
    for  sharing in line.sharings
        outOmega     = sharing.outPhotonEnergy
        outResponses = Dict{Any,KramersHeisenberg.ResponseOrbital}()
        newChannels  = PhotonScattering.Channel[]
        finalLevels  = Dict( kappa => redirect_stdout(devnull) do
                                          KramersHeisenberg.continuumLevel(sharing.electronEnergy, kappa, potential, grid;
                                                                           primitives=primitives, storage=storage)
                                      end   for kappa in kappas )
        for  ch in channels
            khChannel     = KramersHeisenberg.Channel(ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.totalSymmetry, 0.0im)
            absorbFirst   = ch.timeOrdering == AbsorbThenEmit()
            mp            = absorbFirst  ?  ch.inMultipole        :  ch.outMultipole
            first, second = absorbFirst  ?  (inOmega, outOmega)   :  (outOmega, inOmega)
            responses     = absorbFirst  ?  inResponses           :  outResponses
            response      = get!(responses, (mp, mp.electric ? ch.gauge : Basics.Magnetic, ch.totalSymmetry)) do
                            KramersHeisenberg.responseOrbital(khChannel, initialLevel, first, settings.gMultiplet, grid;
                                                              selfTolerance=settings.selfTolerance)
                        end
            amplitude     = KramersHeisenberg.amplitude(khChannel, finalLevels[ch.kappa], response, second, grid)
            push!( newChannels, PhotonScattering.Channel(ch.kappa, ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering,
                                                         ch.totalSymmetry, amplitude) )
        end
        differentialCs = PhotonScattering.comptonCrossSection(newChannels, initialLevel, inOmega, outOmega)
        observables    = [PhotonScattering.Observables(theta, phi,
                              PhotonScattering.comptonDifferentialCrossSection(newChannels, initialLevel, inOmega, outOmega, theta))
                          for theta in settings.polarThetas]
        push!( newSharings, PhotonScattering.Sharing(outOmega, sharing.electronEnergy, sharing.weight, differentialCs, newChannels,
                                                     observables) )
    end
    integrate(property) = EmProperty( sum(sh.weight * property(sh).Coulomb    for sh in newSharings),
                                      sum(sh.weight * property(sh).Babushkin  for sh in newSharings) )
    crossSection = integrate(sh -> sh.differentialCs)
    observables  = [PhotonScattering.Observables(theta, phi, integrate(sh -> sh.observables[i].dcs))
                    for (i, theta) in enumerate(settings.polarThetas)]

    return( PhotonScattering.ComptonLine(initialLevel, inOmega, line.minPhotonEnergy, crossSection, observables, newSharings,
                                         line.occupation, PhotonScattering.ComptonLine[]) )
end


"""
`PhotonScattering.computeComptonLines(initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid,
                                      settings::PhotonScattering.Settings; output=true)`
    ... to compute the Compton scattering with an ejected electron for all selected initial levels and photon energies, and to display the
        cross sections differential in the energy, and in the energy and angle of the outgoing photon as well as their integrals over all
        photon energies above settings.minPhotonEnergy. An Array{PhotonScattering.ComptonLine,1} is returned if output=true, and nothing
        otherwise.
"""
function computeComptonLines(initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid, settings::PhotonScattering.Settings;
                             output=true)
    println("")
    printstyled("PhotonScattering.computeComptonLines(): The computation of Compton cross sections starts now ... \n", color=:light_green)
    printstyled("------------------------------------------------------------------------------------------------ \n", color=:light_green)
    println(">> PhotonScattering: the final levels are formed by the free electron; the given final configurations are not used.")

    lines     = PhotonScattering.determineComptonLines(initialMultiplet, settings)
    if  settings.printBefore    PhotonScattering.displayComptonLines(stdout, lines)    end
    potential = PhotonScattering.comptonPotential(initialMultiplet, nm, grid, settings)
    PhotonScattering.checkComptonLines(PhotonScattering.oneElectronLines(lines), nm, grid, settings)
    newLines  = [PhotonScattering.computeComptonAmplitudesProperties(line, potential, grid, settings)  for line in lines]

    PhotonScattering.displayComptonResults(stdout, newLines)
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary    PhotonScattering.displayComptonResults(iostream, newLines)    end

    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`PhotonScattering.determineComptonChannels(initialLevel::Level, settings::PhotonScattering.Settings; maxKappa::Int64=settings.maxKappa)`
    ... to determine all channels of Compton scattering with an ejected electron for the multipoles and gauges of the given settings and for
        all partial waves with |kappa| <= maxKappa. An Array{PhotonScattering.Channel,1} is returned with the amplitudes not yet evaluated.
"""
function determineComptonChannels(initialLevel::Level, settings::PhotonScattering.Settings; maxKappa::Int64=settings.maxKappa)
    channels = PhotonScattering.Channel[]
    largest  = div(Basics.twice(initialLevel.J) + 1, 2) + 2 * maximum( mp.L  for mp in settings.multipoles )
    for  absKappa = 1:min(maxKappa, largest),  kappa in [-absKappa, absKappa]
        for  ch in PhotonScattering.determineSecondOrderChannels(PhotonScattering.ejectedElectronLevel(kappa), initialLevel, settings)
            push!( channels, PhotonScattering.Channel(kappa, ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.totalSymmetry,
                                                      ch.amplitude) )
        end
    end

    return( channels )
end


"""
`PhotonScattering.determineComptonLines(initialMultiplet::Multiplet, settings::PhotonScattering.Settings)`
    ... to determine the Compton lines with an ejected electron, one for each selected initial level and photon energy, together with
        settings.NoEnergySharings energy sharings. The energies of the outgoing photon are the Gauss-Legendre points between
        settings.minPhotonEnergy and the largest possible energy E_i + omega_in. For several electrons, this energy depends on the subshell,
        and each occupied subshell has its own line and sharings within the line of the ion. The number of sharings is then reduced with
        the square root of the range of energies, so that the slowest electron has about the same energy for all subshells; the box of the
        grid would otherwise be too small for the slow electrons from an inner subshell. A photon that cannot eject an electron, or
        only together with a photon below this limit, gives rise to no line, and a message is printed. An
        Array{PhotonScattering.ComptonLine,1} is returned with the amplitudes not yet evaluated.
"""
function determineComptonLines(initialMultiplet::Multiplet, settings::PhotonScattering.Settings)
    selection = settings.lineSelection
    if  selection.active  &&  (length(selection.symmetryPairs) > 0  ||  any(pair[2] != 0  for pair in selection.indexPairs))
        error("PhotonScattering: only the initial level can be selected for Compton scattering with an ejected electron; use " *
              "LineSelection(true, indexPairs=[(i,0)]).")
    end
    lines    = PhotonScattering.ComptonLine[]
    minOmega = Defaults.convertUnits("energy: to atomic", settings.minPhotonEnergy)
    for  iLevel in initialMultiplet.levels
        if  selection.active  &&  !any(pair[1] in [0, iLevel.index]  for pair in selection.indexPairs)    continue    end
        electrons = iLevel.basis.NoElectrons == 1  ?  [(iLevel, 1.0)]  :  PhotonScattering.occupiedElectrons(iLevel, settings)
        for  omega in settings.photonEnergies
            inOmega  = Defaults.convertUnits("energy: to atomic", omega);    newLines = PhotonScattering.ComptonLine[]
            widest   = maximum( electron.energy  for (electron, occupation) in electrons ) + inOmega - minOmega
            for  (electron, occupation) in electrons
                range = electron.energy + inOmega - minOmega
                if  range <= 0.
                    println(">> PhotonScattering: no Compton scattering for the $(electron.basis.subshells[1]) electrons of level " *
                            "$(iLevel.index) and the photon energy $omega, which does not exceed the binding energy plus minPhotonEnergy.")
                    continue
                end
                NoSharings = max(1, floor(Int64, settings.NoEnergySharings * sqrt(range / widest) + 1.0e-8))
                sharings = [PhotonScattering.Sharing(minOmega + share, electronEnergy, weight, EmProperty(0., 0.),
                                                     PhotonScattering.Channel[], PhotonScattering.Observables[])
                            for (share, electronEnergy, weight) in Basics.determineEnergySharings(range, NoSharings)]
                push!( newLines, PhotonScattering.ComptonLine(electron, inOmega, minOmega, EmProperty(0., 0.),
                                                              PhotonScattering.Observables[], sharings, occupation,
                                                              PhotonScattering.ComptonLine[]) )
            end
            if      isempty(newLines)
            elseif  iLevel.basis.NoElectrons == 1    append!(lines, newLines)
            else
                push!( lines, PhotonScattering.ComptonLine(iLevel, inOmega, minOmega, EmProperty(0., 0.), PhotonScattering.Observables[],
                                                           PhotonScattering.Sharing[], sum(sl.occupation  for sl in newLines), newLines) )
            end
        end
    end

    return( lines )
end


"""
`PhotonScattering.displayComptonLines(stream::IO, lines::Array{PhotonScattering.ComptonLine,1})`
    ... to list the selected Compton lines before their amplitudes are computed. A neat table is printed but nothing is returned otherwise.
"""
function displayComptonLines(stream::IO, lines::Array{PhotonScattering.ComptonLine,1})
    nx = 126
    println(stream, " ")
    println(stream, "  Selected Compton scattering lines with an ejected electron:  energies in $(TableStrings.inUnits("energy"))")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "  ", TableStrings.center(10, "i-level"; na=2),   TableStrings.center(10, "i--J^P"; na=4),
                          TableStrings.center(10, "Subshell"; na=4),
                          TableStrings.center(16, "Energy in"; na=4), TableStrings.center(34, "Range of energies out"; na=4),
                          TableStrings.center(16, "No. sharings"; na=2))
    println(stream, "  ", TableStrings.hLine(nx))
    energy(x) = @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", x))
    for  line in lines,  part in PhotonScattering.oneElectronLines([line])
        println(stream, "  ", TableStrings.center(10, string(line.initialLevel.index); na=2),
                              TableStrings.center(10, string(LevelSymmetry(line.initialLevel.J, line.initialLevel.parity)); na=4),
                              TableStrings.center(10, string(part.initialLevel.basis.subshells[1]); na=4),
                              TableStrings.center(16, energy(line.inPhotonEnergy); na=4),
                              TableStrings.center(34, energy(line.minPhotonEnergy) * " ... " *
                                                      energy(part.initialLevel.energy + line.inPhotonEnergy); na=4),
                              TableStrings.center(16, string(length(part.sharings)); na=2))
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotonScattering.displayComptonResults(stream::IO, lines::Array{PhotonScattering.ComptonLine,1})`
    ... to print the energy-differential cross sections of the given lines, those differential in energy and angle, if angles were
        requested, and the integrals over all photon energies above the lower limit. The last column of the first table shows the share of
        the highest multipole L, for the incoming or outgoing photon, in the cross section: a large share means that higher multipoles are
        missing. For several electrons, the energy-differential cross sections are those of ONE electron in the given subshell, while the
        rows 'all' show the spectrum of the scattered photons, summed over all electrons. The last table shows the contribution of each
        subshell with all its electrons as well as their sum. Neat tables are printed but nothing is returned otherwise.
"""
function displayComptonResults(stream::IO, lines::Array{PhotonScattering.ComptonLine,1})
    energy(x)   = @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", x))
    both(value) = @sprintf("%.6e", value.Coulomb) * "  " * @sprintf("%.6e", value.Babushkin)
    unit        = TableStrings.inUnits("energy")
    start(line) = "  " * TableStrings.center(10, string(line.initialLevel.index); na=2) *
                         TableStrings.center(16, energy(line.inPhotonEnergy); na=4)

    # The rows show the level of the ion and the subshell from which the electron is ejected.
    # For several electrons, the line of the ion itself follows with the sum over all electrons.
    parts = [(line, part)  for line in lines
                           for part in (isempty(line.subshellLines)  ?  [line]  :  vcat(line.subshellLines, line))]
    shell(part) = TableStrings.center(10, isempty(part.subshellLines)  ?  string(part.initialLevel.basis.subshells[1])  :  "all"; na=4)
    perElectron = any( !isempty(line.subshellLines)  for line in lines )  ?  " per electron, or for all"  :  ""

    nx = 142
    println(stream, " \n  Compton scattering with an ejected electron:  d sigma / d omega_out [a.u.]$perElectron;  energies in $unit \n ")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "  ", TableStrings.center(10, "i-level"; na=2),    TableStrings.center(16, "Energy in"; na=4),
                          TableStrings.center(10, "Subshell"; na=4),
                          TableStrings.center(16, "Energy out"; na=4), TableStrings.center(16, "Electron energy"; na=4),
                          TableStrings.center(30, "Cou--d sigma/d omega--Bab"; na=4), TableStrings.center(18, "Highest L share"; na=0))
    println(stream, "  ", TableStrings.hLine(nx))
    for  (line, part) in parts,  sh in part.sharings
        share = isempty(sh.channels)  ?  NaN  :  PhotonScattering.highestMultipoleShare(sh, part.initialLevel, line.inPhotonEnergy)
        println(stream, start(line), shell(part), TableStrings.center(16, energy(sh.outPhotonEnergy); na=4),
                        TableStrings.center(16, energy(sh.electronEnergy); na=4), TableStrings.center(30, both(sh.differentialCs); na=4),
                        TableStrings.center(18, isnan(share) ? "-" : @sprintf("%.1e", share)))
    end
    println(stream, "  ", TableStrings.hLine(nx))

    if  any( length(line.observables) > 0  for line in lines )
        nx = 118
        println(stream, " \n  Compton scattering with an ejected electron:  d^2 sigma / (d Omega d omega_out) [a.u.]$perElectron;  " *
                        "energies in $unit \n ")
        println(stream, "  ", TableStrings.hLine(nx))
        println(stream, "  ", TableStrings.center(10, "i-level"; na=2),    TableStrings.center(16, "Energy in"; na=4),
                              TableStrings.center(10, "Subshell"; na=4),
                              TableStrings.center(16, "Energy out"; na=4), TableStrings.center(12, "theta [deg]"; na=4),
                              TableStrings.center(30, "Cou--double-diff. cs--Bab"; na=0))
        println(stream, "  ", TableStrings.hLine(nx))
        for  (line, part) in parts,  sh in part.sharings,  obs in sh.observables
            println(stream, start(line), shell(part), TableStrings.center(16, energy(sh.outPhotonEnergy); na=4),
                            TableStrings.center(12, @sprintf("%.3f", obs.theta * 180 / pi); na=4), both(obs.dcs))
        end
        println(stream, "  ", TableStrings.hLine(nx))
    end

    nx = 118
    println(stream, " \n  Compton scattering with an ejected electron, integrated over all photons above the limit " *
                    "'Min. energy out' [a.u.];  energies in $unit \n ")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "  ", TableStrings.center(10, "i-level"; na=2),         TableStrings.center(16, "Energy in"; na=4),
                          TableStrings.center(10, "Subshell"; na=4),
                          TableStrings.center(16, "Min. energy out"; na=4), TableStrings.center(16, "Quantity"; na=4),
                          TableStrings.center(30, "Cou--cross section--Bab"; na=0))
    println(stream, "  ", TableStrings.hLine(nx))
    for  line in lines
        # All electrons of a subshell are counted here; the sum over the subshells is given at the end.
        rows = [(shell(part), part.occupation, part)  for part in PhotonScattering.oneElectronLines([line])]
        if  !isempty(line.subshellLines)    push!(rows, (shell(line), 1.0, line))    end
        for  (label, occupation, part) in rows
            sa = start(line) * label * TableStrings.center(16, energy(line.minPhotonEnergy); na=4)
            println(stream, sa, TableStrings.center(16, "total"; na=4), both(occupation * part.crossSection))
            for  obs in part.observables
                println(stream, sa, TableStrings.center(16, "dcs " * @sprintf("%.3f", obs.theta * 180 / pi) * " deg"; na=4),
                                both(occupation * obs.dcs))
            end
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotonScattering.ejectedElectronLevel(kappa::Int64)`
    ... to provide the symmetry of a one-electron final level with a free electron in the partial wave kappa, as needed for determining the
        channels and for the angular part of the cross sections. A level::Level without state representation is returned.
"""
function ejectedElectronLevel(kappa::Int64)
    symmetry = LevelSymmetry( Subshell(101, kappa) )

    return( Level(symmetry.J, AngularM64(symmetry.J), symmetry.parity, 1, 0., 0., false, Basis(), Float64[]) )
end


"""
`PhotonScattering.highestMultipoleShare(sharing::PhotonScattering.Sharing, initialLevel::Level, inOmega::Float64)`
    ... to determine which share of the energy-differential cross section arises from the highest multipole order L, for either the incoming
        or outgoing photon. The larger of the values in both gauges is returned as share::Float64, and NaN if all multipoles have the same
        order L, since the convergence with regard to the multipoles cannot be judged then.
"""
function highestMultipoleShare(sharing::PhotonScattering.Sharing, initialLevel::Level, inOmega::Float64)
    order(ch) = max(ch.inMultipole.L, ch.outMultipole.L)
    highest   = maximum( order(ch)  for ch in sharing.channels )
    if  highest == minimum( order(ch)  for ch in sharing.channels )    return( NaN )    end
    lower     = PhotonScattering.comptonCrossSection(filter(ch -> order(ch) < highest, sharing.channels), initialLevel, inOmega,
                                                     sharing.outPhotonEnergy)
    share(all, low) = all > 0.  ?  1. - low / all  :  0.

    return( max(share(sharing.differentialCs.Coulomb,   lower.Coulomb), share(sharing.differentialCs.Babushkin, lower.Babushkin)) )
end


"""
`PhotonScattering.occupiedElectrons(level::Level, settings::PhotonScattering.Settings)`
    ... to determine the occupied orbitals of the given level with several electrons, each as the level of a single electron in the complete
        one-electron spectrum settings.gMultiplet, together with their mean occupation. An error is raised if an occupied orbital is not
        bound in this spectrum. It is also raised if the level mixes CSF that differ by one electron in two subshells of the same symmetry
        kappa, such as 2s and 3s, since the amplitudes of these subshells would then interfere. An
        electrons::Array{Tuple{Level,Float64},1} is returned.
"""
function occupiedElectrons(level::Level, settings::PhotonScattering.Settings)
    if  !KramersHeisenberg.isOneElectronSpectrum(settings.gMultiplet)
        error("PhotonScattering: Compton scattering on several electrons requires the complete spectrum of one electron in their local " *
              "potential, gMultiplet = KramersHeisenberg.oneElectronSpectrum(potential, maxJ, grid), and this potential in " *
              "settings.potential.")
    end
    csfs = level.basis.csfs;    subshells = level.basis.subshells
    for  r = 1:length(csfs),  s = r+1:length(csfs)
        if  abs(level.mc[r] * level.mc[s]) < 1.0e-6    continue    end
        moved = findall(csfs[r].occupation .!= csfs[s].occupation)
        if  length(moved) == 2  &&  subshells[moved[1]].kappa == subshells[moved[2]].kappa  &&
            abs(csfs[r].occupation[moved[1]] - csfs[s].occupation[moved[1]]) == 1
            error("PhotonScattering: level $(level.index) mixes CSF with different occupation of $(subshells[moved[1]]) and " *
                  "$(subshells[moved[2]]), whose amplitudes interfere. This is not supported for Compton scattering.")
        end
    end
    electrons = Tuple{Level,Float64}[]
    for  (is, subshell) in enumerate(subshells)
        occupation = sum( level.mc[r]^2 * csf.occupation[is]  for (r, csf) in enumerate(csfs) )
        if  occupation < 1.0e-10    continue    end
        position   = findfirst(nuLevel -> nuLevel.basis.subshells[1] == subshell, settings.gMultiplet.levels)
        if  isnothing(position)  ||  settings.gMultiplet.levels[position].energy >= 0.
            error("PhotonScattering: the occupied subshell $subshell is not bound in the one-electron spectrum in settings.gMultiplet.")
        end
        push!( electrons, (settings.gMultiplet.levels[position], occupation) )
    end

    return( electrons )
end


"""
`PhotonScattering.oneElectronLines(lines::Array{PhotonScattering.ComptonLine,1})`
    ... to replace each line of an ion with several electrons by the lines of its subshells, while the lines of ions with one electron
        remain. An Array{PhotonScattering.ComptonLine,1} is returned.
"""
function oneElectronLines(lines::Array{PhotonScattering.ComptonLine,1})
    return( reduce(vcat, [isempty(line.subshellLines)  ?  [line]  :  line.subshellLines  for line in lines];
                   init=PhotonScattering.ComptonLine[]) )
end
