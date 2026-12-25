
# Compton scattering with an ejected electron:   gamma(omega_in) + |i>  -->  |f; free electron> + gamma(omega_out)

# The outgoing photon and the electron share the available energy,  omega_out + E_electron  =  E_i + omega_in , so that omega_out is NOT
# fixed by energy conservation and the cross section is differential in omega_out. Three facts determine how this part is organized:

#   + The final level carries a free electron with well-defined kappa; different kappa do not interfere if the electron is not observed.
#   + For soft photons, d sigma / d omega_out behaves like 1 / omega_out, since the photon is then emitted as bremsstrahlung of the
#     photoelectron. The integral over omega_out diverges logarithmically, and a total cross section exists only for photons above a
#     given lower limit, settings.minPhotonEnergy.
#   + The sum over the intermediate levels needs their complete spectrum, which is available for ions with one electron only.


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
    + sharings         ::Array{PhotonScattering.Sharing,1}       ... all energy sharings; the primary result.
"""
struct  ComptonLine
    initialLevel       ::Level
    inPhotonEnergy     ::Float64
    minPhotonEnergy    ::Float64
    crossSection       ::EmProperty
    observables        ::Array{PhotonScattering.Observables,1}
    sharings           ::Array{PhotonScattering.Sharing,1}
end


# `Base.show(io::IO, line::PhotonScattering.ComptonLine)`  ... prepares a proper printout of the variable line.
function Base.show(io::IO, line::PhotonScattering.ComptonLine)
    println(io, "initialLevel:       $(line.initialLevel.index)  ")
    println(io, "inPhotonEnergy:     $(line.inPhotonEnergy)  ")
    println(io, "minPhotonEnergy:    $(line.minPhotonEnergy)  ")
    println(io, "crossSection:       $(line.crossSection)  ")
    println(io, "observables:        $(line.observables)  ")
    println(io, "sharings:           $(length(line.sharings)) sharings  ")
end


#################################################################################################################################
#################################################################################################################################


"""
`PhotonScattering.checkComptonLines(lines::Array{PhotonScattering.ComptonLine,1}, nm::Nuclear.Model, grid::Radial.Grid,
                                    settings::PhotonScattering.Settings)`
    ... to check, before any amplitude is computed, that the given lines can be evaluated. An error is raised for ions with more than one
        electron, if settings.gMultiplet is not the complete one-electron spectrum or lacks a required symmetry, for photon energies that
        suffice for pair creation, and if the ion can emit a real photon omega_out into a lower level, for which the amplitude has a pole.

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
            error("PhotonScattering: Compton scattering with an ejected electron requires an ion with ONE electron as well as its " *
                  "complete spectrum, gMultiplet = KramersHeisenberg.oneElectronSpectrum(nm, maxJ, grid). For scattering into BOUND " *
                  "levels, use RamanScattering(); for several electrons, use ComptonScattering() with the FormFactorApproximation().")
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
                error("PhotonScattering: the initial level $(level.index) can decay by a photon of $eV eV, where the amplitude has a " *
                      "pole. Choose a minPhotonEnergy above this energy.")
            end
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
`PhotonScattering.computeComptonAmplitudesProperties(line::PhotonScattering.ComptonLine, nm::Nuclear.Model, grid::Radial.Grid,
                                                     settings::PhotonScattering.Settings)`
    ... to compute all amplitudes and cross sections of the given line for all its energy sharings. The response of the ion to the incoming
        photon is the same for all sharings and is computed only once. A newLine::PhotonScattering.ComptonLine is returned.
"""
function computeComptonAmplitudesProperties(line::PhotonScattering.ComptonLine, nm::Nuclear.Model, grid::Radial.Grid,
                                            settings::PhotonScattering.Settings)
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
                                          KramersHeisenberg.continuumLevel(sharing.electronEnergy, kappa, nm, grid;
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
                              PhotonScattering.comptonDifferentialCrossSection(newChannels, initialLevel, inOmega, outOmega, theta),
                              NaN, NaN, NaN)   for theta in settings.polarThetas]
        push!( newSharings, PhotonScattering.Sharing(outOmega, sharing.electronEnergy, sharing.weight, differentialCs, newChannels,
                                                     observables) )
    end
    integrate(property) = EmProperty( sum(sh.weight * property(sh).Coulomb    for sh in newSharings),
                                      sum(sh.weight * property(sh).Babushkin  for sh in newSharings) )
    crossSection = integrate(sh -> sh.differentialCs)
    observables  = [PhotonScattering.Observables(theta, phi, integrate(sh -> sh.observables[i].dcs), NaN, NaN, NaN)
                    for (i, theta) in enumerate(settings.polarThetas)]

    return( PhotonScattering.ComptonLine(initialLevel, inOmega, line.minPhotonEnergy, crossSection, observables, newSharings) )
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

    lines    = PhotonScattering.determineComptonLines(initialMultiplet, settings)
    if  settings.printBefore    PhotonScattering.displayComptonLines(stdout, lines)    end
    PhotonScattering.checkComptonLines(lines, nm, grid, settings)
    newLines = [PhotonScattering.computeComptonAmplitudesProperties(line, nm, grid, settings)  for line in lines]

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
        settings.minPhotonEnergy and the largest possible energy E_i + omega_in. A photon that cannot eject the electron, or only together
        with a photon below this limit, gives rise to no line, and a message is printed. An Array{PhotonScattering.ComptonLine,1} is
        returned with the amplitudes not yet evaluated.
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
        for  omega in settings.photonEnergies
            inOmega = Defaults.convertUnits("energy: to atomic", omega);    range = iLevel.energy + inOmega - minOmega
            if  range <= 0.
                println(">> PhotonScattering: no Compton line for level $(iLevel.index) and the photon energy $omega, which does not " *
                        "exceed the binding energy plus minPhotonEnergy.")
                continue
            end
            sharings = [PhotonScattering.Sharing(minOmega + share, electronEnergy, weight, EmProperty(0., 0.), PhotonScattering.Channel[],
                                                 PhotonScattering.Observables[])
                        for (share, electronEnergy, weight) in Basics.determineEnergySharings(range, settings.NoEnergySharings)]
            push!( lines, PhotonScattering.ComptonLine(iLevel, inOmega, minOmega, EmProperty(0., 0.), PhotonScattering.Observables[],
                                                       sharings) )
        end
    end

    return( lines )
end


"""
`PhotonScattering.displayComptonLines(stream::IO, lines::Array{PhotonScattering.ComptonLine,1})`
    ... to list the selected Compton lines before their amplitudes are computed. A neat table is printed but nothing is returned otherwise.
"""
function displayComptonLines(stream::IO, lines::Array{PhotonScattering.ComptonLine,1})
    nx = 112
    println(stream, " ")
    println(stream, "  Selected Compton scattering lines with an ejected electron:  energies in $(TableStrings.inUnits("energy"))")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "  ", TableStrings.center(10, "i-level"; na=2),   TableStrings.center(10, "i--J^P"; na=4),
                          TableStrings.center(16, "Energy in"; na=4), TableStrings.center(34, "Range of energies out"; na=4),
                          TableStrings.center(16, "No. sharings"; na=2))
    println(stream, "  ", TableStrings.hLine(nx))
    energy(x) = @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", x))
    for  line in lines
        println(stream, "  ", TableStrings.center(10, string(line.initialLevel.index); na=2),
                              TableStrings.center(10, string(LevelSymmetry(line.initialLevel.J, line.initialLevel.parity)); na=4),
                              TableStrings.center(16, energy(line.inPhotonEnergy); na=4),
                              TableStrings.center(34, energy(line.minPhotonEnergy) * " ... " *
                                                      energy(line.initialLevel.energy + line.inPhotonEnergy); na=4),
                              TableStrings.center(16, string(length(line.sharings)); na=2))
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`PhotonScattering.displayComptonResults(stream::IO, lines::Array{PhotonScattering.ComptonLine,1})`
    ... to print the energy-differential cross sections of the given lines, those differential in energy and angle, if angles were
        requested, and the integrals over all photon energies above the lower limit. The last column of the first table shows the share of
        the highest multipole L, for the incoming or outgoing photon, in the cross section: a large share means that higher multipoles are
        missing. Neat tables are printed but nothing is returned otherwise.
"""
function displayComptonResults(stream::IO, lines::Array{PhotonScattering.ComptonLine,1})
    energy(x)   = @sprintf("%.6e", Defaults.convertUnits("energy: from atomic", x))
    both(value) = @sprintf("%.6e", value.Coulomb) * "  " * @sprintf("%.6e", value.Babushkin)
    unit        = TableStrings.inUnits("energy")
    start(line) = "  " * TableStrings.center(10, string(line.initialLevel.index); na=2) *
                         TableStrings.center(16, energy(line.inPhotonEnergy); na=4)

    nx = 128
    println(stream, " \n  Compton scattering with an ejected electron:  d sigma / d omega_out [a.u.];  energies in $unit \n ")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "  ", TableStrings.center(10, "i-level"; na=2),    TableStrings.center(16, "Energy in"; na=4),
                          TableStrings.center(16, "Energy out"; na=4), TableStrings.center(16, "Electron energy"; na=4),
                          TableStrings.center(30, "Cou--d sigma/d omega--Bab"; na=4), TableStrings.center(18, "Highest L share"; na=0))
    println(stream, "  ", TableStrings.hLine(nx))
    for  line in lines,  sh in line.sharings
        share = PhotonScattering.highestMultipoleShare(sh, line.initialLevel, line.inPhotonEnergy)
        println(stream, start(line), TableStrings.center(16, energy(sh.outPhotonEnergy); na=4),
                        TableStrings.center(16, energy(sh.electronEnergy); na=4), TableStrings.center(30, both(sh.differentialCs); na=4),
                        TableStrings.center(18, isnan(share) ? "-" : @sprintf("%.1e", share)))
    end
    println(stream, "  ", TableStrings.hLine(nx))

    if  any( length(line.observables) > 0  for line in lines )
        nx = 104
        println(stream, " \n  Compton scattering with an ejected electron:  d^2 sigma / (d Omega d omega_out) [a.u.];  " *
                        "energies in $unit \n ")
        println(stream, "  ", TableStrings.hLine(nx))
        println(stream, "  ", TableStrings.center(10, "i-level"; na=2),    TableStrings.center(16, "Energy in"; na=4),
                              TableStrings.center(16, "Energy out"; na=4), TableStrings.center(12, "theta [deg]"; na=4),
                              TableStrings.center(30, "Cou--double-diff. cs--Bab"; na=0))
        println(stream, "  ", TableStrings.hLine(nx))
        for  line in lines,  sh in line.sharings,  obs in sh.observables
            println(stream, start(line), TableStrings.center(16, energy(sh.outPhotonEnergy); na=4),
                            TableStrings.center(12, @sprintf("%.3f", obs.theta * 180 / pi); na=4), both(obs.dcs))
        end
        println(stream, "  ", TableStrings.hLine(nx))
    end

    nx = 104
    println(stream, " \n  Compton scattering with an ejected electron, integrated over all photons above the limit " *
                    "'Min. energy out' [a.u.];  energies in $unit \n ")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "  ", TableStrings.center(10, "i-level"; na=2),         TableStrings.center(16, "Energy in"; na=4),
                          TableStrings.center(16, "Min. energy out"; na=4), TableStrings.center(16, "Quantity"; na=4),
                          TableStrings.center(30, "Cou--cross section--Bab"; na=0))
    println(stream, "  ", TableStrings.hLine(nx))
    for  line in lines
        sa = start(line) * TableStrings.center(16, energy(line.minPhotonEnergy); na=4)
        println(stream, sa, TableStrings.center(16, "total"; na=4), both(line.crossSection))
        for  obs in line.observables
            println(stream, sa, TableStrings.center(16, "dcs " * @sprintf("%.3f", obs.theta * 180 / pi) * " deg"; na=4), both(obs.dcs))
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
