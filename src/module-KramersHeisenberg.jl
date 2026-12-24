
"""
`module  JAC.KramersHeisenberg`
... a submodel of JAC that provides the SECOND-ORDER AMPLITUDES of photon scattering, gamma(omega_in) + |i> --> |f> + gamma(omega_out),
    i.e. the sum over intermediate levels in both time orderings (Kramers-Heisenberg).

    THIS MODULE COMPUTES AMPLITUDES AND NOTHING ELSE. It defines no Settings, no Line and no cross section, it prints nothing, and it is
    never reached by Basics.perform(). Cross sections, angular distributions, tables and the user's settings belong to PhotonScattering;
    every quantity that is needed here is passed explicitly.

    THE TWO TIME ORDERINGS carry different energy denominators and are therefore kept as separate channels:

        AbsorbThenEmit :   |i> --absorb omega_in-->  |nu> --emit omega_out-->  |f>     denominator  E_i + omega_in  - E_nu  [+ i Gamma/2]
        EmitThenAbsorb :   |i> --emit omega_out-->   |nu> --absorb omega_in--> |f>     denominator  E_i - omega_out - E_nu

    THE RANK-K AMPLITUDES. For given multipoles (L_in, L_out) the observables of a scattering event are not formed from the amplitudes of
    the individual intermediate symmetries J_nu but from their recoupling to a total rank K of the two photons,

        U^(K)  =  SUM_{J_nu}  (-1)^(J_nu - J_f + K)             { J_f  L_out  J_nu ;  L_in   J_i  K }   A(AbsorbThenEmit, J_nu)
                           +  (-1)^(J_nu - J_i + L_in + L_out)  { J_f  L_in   J_nu ;  L_out  J_i  K }   A(EmitThenAbsorb, J_nu) ,

    so that the sum over all magnetic quantum numbers of the squared matrix element becomes  SUM_K (2K+1) |U^(K)|^2. The two orderings
    enter with DIFFERENT 6-j symbols and phases, since the photons couple in the opposite sequence, and different J_nu interfere.

    THE INTERMEDIATE LEVELS are supplied by the caller, and two cases must be distinguished:

        (a) A set of bound levels, i.e. of positive-energy states only. The continuum is then missing, and so is the seagull (A^2) term of
            the non-relativistic theory, which arises here from the negative-energy states. The velocity form describes low-frequency
            scattering only if it is brought to the length form; see KramersHeisenberg.offShellFactor().
        (b) For ions with ONE electron, the complete spectrum in a box with bound, continuum and negative-energy states, as provided by
            KramersHeisenberg.oneElectronSpectrum(). The two gauges are then equivalent for the bare vertices, for all multipoles and
            photon energies, and the diamagnetic part of the magnetic multipoles is included.

    ABOVE THE IONIZATION THRESHOLD, the energy E = E_i + omega_in of the AbsorbThenEmit ordering lies in the continuum. For case (b), the
    amplitude is then continued to the real axis from complex energies, for which the sum over the box states equals the exact one; see
    KramersHeisenberg.continuedSum(). It becomes complex, and its imaginary part describes the photoionization (optical theorem).
"""
module KramersHeisenberg


using  ..AngularMomentum, ..AtomicState, ..Basics, ..Bsplines, ..Defaults, ..ManyElectron, ..Nuclear, ..PhotoEmission, ..Radial


"""
`abstract type KramersHeisenberg.AbstractTimeOrdering`
    ... defines an abstract type to distinguish the two time orderings of a second-order scattering amplitude.

    + struct AbsorbThenEmit   ... the incoming photon is absorbed first; the denominator is E_i + omega_in - E_nu.
    + struct EmitThenAbsorb   ... the outgoing photon is emitted first; the denominator is E_i - omega_out - E_nu.
"""
abstract type  AbstractTimeOrdering                             end
struct     AbsorbThenEmit    <:  AbstractTimeOrdering           end
struct     EmitThenAbsorb    <:  AbstractTimeOrdering           end


"""
`struct  KramersHeisenberg.Channel`
    ... defines a type for a single second-order amplitude of well-defined multipoles, gauge, time ordering and intermediate symmetry.

    + inMultipole     ::EmMultipole            ... multipole of the incoming photon.
    + outMultipole    ::EmMultipole            ... multipole of the outgoing photon.
    + gauge           ::EmGauge                ... gauge of the electric multipoles; Basics.Magnetic if both multipoles are magnetic.
    + timeOrdering    ::AbstractTimeOrdering   ... time ordering of the two photon vertices.
    + symmetry        ::LevelSymmetry          ... total symmetry J^P of the intermediate levels.
    + amplitude       ::ComplexF64             ... second-order amplitude, summed over all intermediate levels of this symmetry.
"""
struct  Channel
    inMultipole       ::EmMultipole
    outMultipole      ::EmMultipole
    gauge             ::EmGauge
    timeOrdering      ::KramersHeisenberg.AbstractTimeOrdering
    symmetry          ::LevelSymmetry
    amplitude         ::ComplexF64
end


"""
`KramersHeisenberg.Channel()`
    ... constructor for an `empty` instance of KramersHeisenberg.Channel.
"""
function Channel()
    Channel(E1, E1, Basics.Coulomb, AbsorbThenEmit(), LevelSymmetry(AngularJ64(0), Basics.plus), ComplexF64(0.))
end


# `Base.show(io::IO, channel::KramersHeisenberg.Channel)`  ... prepares a proper printout of the variable channel.
function Base.show(io::IO, channel::KramersHeisenberg.Channel)
    println(io, "inMultipole:        $(channel.inMultipole)  ")
    println(io, "outMultipole:       $(channel.outMultipole)  ")
    println(io, "gauge:              $(channel.gauge)  ")
    println(io, "timeOrdering:       $(channel.timeOrdering)  ")
    println(io, "symmetry:           $(channel.symmetry)  ")
    println(io, "amplitude:          $(channel.amplitude)  ")
end


"""
`struct  KramersHeisenberg.ReducedAmplitude`
    ... defines a type for a rank-K amplitude U^(K), summed coherently over all intermediate symmetries and both time orderings.

    + K               ::AngularJ64             ... rank to which the two photon multipoles are coupled.
    + inMultipole     ::EmMultipole            ... multipole of the incoming photon.
    + outMultipole    ::EmMultipole            ... multipole of the outgoing photon.
    + gauge           ::EmGauge                ... gauge in which both photon vertices are evaluated.
    + amplitude       ::ComplexF64             ... reduced amplitude U^(K).
"""
struct  ReducedAmplitude
    K                 ::AngularJ64
    inMultipole       ::EmMultipole
    outMultipole      ::EmMultipole
    gauge             ::EmGauge
    amplitude         ::ComplexF64
end


"""
`KramersHeisenberg.ReducedAmplitude()`
    ... constructor for an `empty` instance of KramersHeisenberg.ReducedAmplitude.
"""
function ReducedAmplitude()
    ReducedAmplitude(AngularJ64(0), E1, E1, Basics.Coulomb, ComplexF64(0.))
end


# `Base.show(io::IO, reduced::KramersHeisenberg.ReducedAmplitude)`  ... prepares a proper printout of the variable reduced.
function Base.show(io::IO, reduced::KramersHeisenberg.ReducedAmplitude)
    println(io, "K:                  $(reduced.K)  ")
    println(io, "inMultipole:        $(reduced.inMultipole)  ")
    println(io, "outMultipole:       $(reduced.outMultipole)  ")
    println(io, "gauge:              $(reduced.gauge)  ")
    println(io, "amplitude:          $(reduced.amplitude)  ")
end


#################################################################################################################################
#################################################################################################################################


"""
`KramersHeisenberg.amplitude(channel::KramersHeisenberg.Channel, finalLevel::Level, initialLevel::Level, inOmega::Float64,
                             outOmega::Float64, intermediates::Union{Multiplet, Array{AtomicState.GreenChannel,1}}, grid::Radial.Grid;
                             velocityAsLength::Bool, width::Float64=0., selfTolerance::Float64=1.0e-6, printout::Bool=false)`
    ... to compute the second-order amplitude of the given channel, i.e. the sum over all intermediate levels of the channel symmetry,

            SUM_nu   <f || O(second vertex) || nu> <nu || O(first vertex) || i>  /  denominator(nu) .

        If the intermediate levels form the complete spectrum of an ion with one electron, and if E_i + omega_in lies in the continuum, the
        sum of the AbsorbThenEmit ordering is evaluated with outgoing waves by KramersHeisenberg.continuedSum(), and no level is skipped.

        For width = 0., an intermediate level with |denominator| < selfTolerance is skipped since the perturbative expression is not defined
        there. For width > 0., the denominator of the AbsorbThenEmit ordering becomes E_i + omega_in - E_nu + i*width/2 and no level is
        skipped; the EmitThenAbsorb ordering moves away from the intermediate levels and carries no width in either case.

        velocityAsLength has deliberately NO default: with velocityAsLength = true each vertex in Coulomb gauge is multiplied with
        KramersHeisenberg.offShellFactor() and thus brought to the length form, whose cross section needs no contribution from the
        negative-energy states. It must be false if the intermediate levels include the negative-energy states;
        see KramersHeisenberg.hasNegativeEnergyStates(). All energies are in [a.u.]. An amplitude::ComplexF64 is returned, which is zero if
        no intermediate level has the requested symmetry; see KramersHeisenberg.missingSymmetries().
"""
function amplitude(channel::KramersHeisenberg.Channel, finalLevel::Level, initialLevel::Level, inOmega::Float64, outOmega::Float64,
                   intermediates::Union{Multiplet, Array{AtomicState.GreenChannel,1}}, grid::Radial.Grid;
                   velocityAsLength::Bool, width::Float64=0., selfTolerance::Float64=1.0e-6, printout::Bool=false)
    if  width < 0.    error("KramersHeisenberg.amplitude(): a negative width = $width is not allowed.")    end

    inGauge  = channel.inMultipole.electric   ?  channel.gauge  :  Basics.Magnetic
    outGauge = channel.outMultipole.electric  ?  channel.gauge  :  Basics.Magnetic
    U = ComplexF64(0.)
    # The energies of a one-electron spectrum are orbital energies, so that the continuum starts at zero.
    continuum = channel.timeOrdering == AbsorbThenEmit()  &&  initialLevel.energy + inOmega > 0.  &&
                KramersHeisenberg.hasNegativeEnergyStates(intermediates, initialLevel)
    energies  = Float64[];    products = ComplexF64[]
    for  nuLevel in KramersHeisenberg.intermediateLevels(intermediates, channel.symmetry)
        if      channel.timeOrdering == AbsorbThenEmit()
            denominator = initialLevel.energy + inOmega - nuLevel.energy
            if      continuum
            elseif  width > 0.                              denominator = ComplexF64(denominator, 0.5 * width)
            elseif  abs(denominator) < selfTolerance        continue
            end
            wa = emissionVertex(  channel.outMultipole, outGauge, outOmega, finalLevel, nuLevel,      grid, velocityAsLength, printout)
            wb = absorptionVertex(channel.inMultipole,  inGauge,  inOmega,  nuLevel,    initialLevel, grid, velocityAsLength, printout)
        else
            denominator = initialLevel.energy - outOmega - nuLevel.energy
            if  abs(denominator) < selfTolerance            continue    end
            wa = absorptionVertex(channel.inMultipole,  inGauge,  inOmega,  finalLevel, nuLevel,      grid, velocityAsLength, printout)
            wb = emissionVertex(  channel.outMultipole, outGauge, outOmega, nuLevel,    initialLevel, grid, velocityAsLength, printout)
        end
        if  continuum    push!(energies, nuLevel.energy);    push!(products, wa * wb)
        else             U = U + wa * wb / denominator
        end
    end
    if  continuum    U = KramersHeisenberg.continuedSum(initialLevel.energy + inOmega, energies, products, grid; width=width)    end

    return( U )
end


"""
`KramersHeisenberg.absorptionVertex(mp::EmMultipole, gauge::EmGauge, omega::Float64, upperLevel::Level, lowerLevel::Level,
                                    grid::Radial.Grid, velocityAsLength::Bool, printout::Bool)`
    ... to compute the reduced matrix element <upperLevel || O(mp, absorption) || lowerLevel> for a photon of energy omega, which need not
        agree with the transition energy. A value::ComplexF64 is returned.
"""
function absorptionVertex(mp::EmMultipole, gauge::EmGauge, omega::Float64, upperLevel::Level, lowerLevel::Level,
                          grid::Radial.Grid, velocityAsLength::Bool, printout::Bool)
    wa = PhotoEmission.amplitude(Basics.Absorption(), mp, gauge, omega, upperLevel, lowerLevel, grid; display=false, printout=printout)
    if  velocityAsLength    wa = wa * KramersHeisenberg.offShellFactor(gauge, omega, upperLevel.energy - lowerLevel.energy)    end

    return( wa )
end


"""
`KramersHeisenberg.continuedSum(energy::Float64, energies::Array{Float64,1}, products::Array{ComplexF64,1}, grid::Radial.Grid;
                                width::Float64=0.)`
    ... to compute the sum  SUM_nu  products[nu] / (energy + i*width/2 - energies[nu])  over the states of a box for an energy > 0 in the
        continuum, as if the box were infinitely large and with outgoing waves, energy --> energy + i*0.

        At complex energies z = energy + i*eta, the waves are damped, and the walls of the box have no effect if  exp(-2 Im p R) << 1. The
        sum is evaluated at eight such energies with 2 Im p R = 22 and more, and it is continued to the real axis by a rational function
        (Thiele's continued fraction) of the momentum p(z). The box should be large enough that the smallest eta is not much larger than the
        energy; see KramersHeisenberg.continuumResolution(). A value::ComplexF64 is returned.
"""
function continuedSum(energy::Float64, energies::Array{Float64,1}, products::Array{ComplexF64,1}, grid::Radial.Grid; width::Float64=0.)
    if  energy <= 0.    error("KramersHeisenberg.continuedSum(): the energy = $energy does not lie in the continuum.")    end
    eta    = KramersHeisenberg.dampingEnergy(energy, grid);    nodes = 8
    points = [ComplexF64(energy, eta * (2 - cos(pi * (j - 0.5) / nodes)))  for j = 1:nodes]
    p      = KramersHeisenberg.momentum.(points)
    # The coefficients of the continued fraction; a vanishing difference terminates the fraction.
    a      = [sum(products ./ (z .- energies))  for z in points]
    for  j = 2:nodes,  i = nodes:-1:j
        difference = a[i] - a[j-1]
        a[i]       = difference == 0.  ?  ComplexF64(1.0e200)  :  (p[i] - p[j-1]) / difference
    end
    target = KramersHeisenberg.momentum( ComplexF64(energy, 0.5 * width) );    value = a[nodes]
    for  j = nodes-1:-1:1    value = a[j] + (target - p[j]) / value    end

    return( value )
end


"""
`KramersHeisenberg.continuumResolution(energy::Float64, grid::Radial.Grid)`
    ... to determine how well the states of a box represent the continuum at the given energy > 0. Two numbers are returned as tuple
        (damping::Float64, phase::Float64): the ratio of the smallest damping energy to the energy, which is limited by the size of the box,
        and the phase of the electron wave within the widest knot interval of the B-splines, which is limited by the mesh.

        For hydrogen, the Rayleigh cross section is accurate to 1 % or better for damping < 2.5 and phase < 3., and to 1.0e-4 for
        damping < 1. The agreement of the two gauges does NOT reveal a mesh that is too wide.
"""
function continuumResolution(energy::Float64, grid::Radial.Grid)
    damping = KramersHeisenberg.dampingEnergy(energy, grid) / energy
    phase   = real( KramersHeisenberg.momentum(ComplexF64(energy)) ) * maximum( diff(grid.tL) )

    return( (damping, phase) )
end


"""
`KramersHeisenberg.dampingEnergy(energy::Float64, grid::Radial.Grid)`
    ... to determine the imaginary part eta of the energy for which an outgoing wave of energy + i*eta is damped by exp(-11) between the
        nucleus and the wall of the box. An eta::Float64 is returned.
"""
function dampingEnergy(energy::Float64, grid::Radial.Grid)
    lower = 0.;    upper = 1.
    damped(eta) = imag( KramersHeisenberg.momentum(ComplexF64(energy, eta)) ) * grid.r[end] > 11.
    while  !damped(upper)    upper = 2 * upper    end
    for  i = 1:60
        middle = (lower + upper) / 2
        if  damped(middle)    upper = middle    else    lower = middle    end
    end

    return( upper )
end


"""
`KramersHeisenberg.determineChannels(finalLevel::Level, initialLevel::Level, multipoles::Array{EmMultipole,1}, gauges::Array{UseGauge,1})`
    ... to determine all channels (incoming and outgoing multipole, gauge, time ordering, intermediate symmetry) that contribute to the
        scattering from initialLevel to finalLevel. Two magnetic multipoles give rise to a single channel with gauge = Basics.Magnetic, and
        all other pairs, including those of an electric with a magnetic multipole, to one channel per requested gauge. For inMultipole != outMultipole, the two time orderings proceed via different intermediate symmetries.
        A channels::Array{KramersHeisenberg.Channel,1} is returned with all amplitudes still set to zero.
"""
function determineChannels(finalLevel::Level, initialLevel::Level, multipoles::Array{EmMultipole,1}, gauges::Array{UseGauge,1})
    channels = KramersHeisenberg.Channel[]
    symi     = LevelSymmetry(initialLevel.J, initialLevel.parity);    symf = LevelSymmetry(finalLevel.J, finalLevel.parity)
    for  mpIn in multipoles,  mpOut in multipoles
        absorbFirst = AngularMomentum.allowedTotalSymmetries(symf, mpOut, mpIn, symi)
        emitFirst   = AngularMomentum.allowedTotalSymmetries(symf, mpIn, mpOut, symi)
        for  symmetry in union(absorbFirst, emitFirst)
            for  gauge in gauges
                electric = mpIn.electric  ||  mpOut.electric
                if      electric   &&  gauge == Basics.UseCoulomb      gaugex = Basics.Coulomb
                elseif  electric   &&  gauge == Basics.UseBabushkin    gaugex = Basics.Babushkin
                elseif  !electric  &&  gauge == gauges[1]              gaugex = Basics.Magnetic
                else    continue
                end
                if  symmetry in absorbFirst   push!(channels, Channel(mpIn, mpOut, gaugex, AbsorbThenEmit(), symmetry, 0.0im))    end
                if  symmetry in emitFirst     push!(channels, Channel(mpIn, mpOut, gaugex, EmitThenAbsorb(), symmetry, 0.0im))    end
            end
        end
    end

    return( channels )
end


"""
`KramersHeisenberg.emissionVertex(mp::EmMultipole, gauge::EmGauge, omega::Float64, lowerLevel::Level, upperLevel::Level,
                                  grid::Radial.Grid, velocityAsLength::Bool, printout::Bool)`
    ... to compute the reduced matrix element <lowerLevel || O(mp, emission) || upperLevel> for a photon of energy omega, which need not
        agree with the transition energy. A value::ComplexF64 is returned.
"""
function emissionVertex(mp::EmMultipole, gauge::EmGauge, omega::Float64, lowerLevel::Level, upperLevel::Level,
                        grid::Radial.Grid, velocityAsLength::Bool, printout::Bool)
    wa = PhotoEmission.amplitude(Basics.Emission(), mp, gauge, omega, lowerLevel, upperLevel, grid; display=false, printout=printout)
    if  velocityAsLength    wa = wa * KramersHeisenberg.offShellFactor(gauge, omega, upperLevel.energy - lowerLevel.energy)    end

    return( wa )
end


"""
`KramersHeisenberg.hasNegativeEnergyStates(intermediates::Union{Multiplet, Array{AtomicState.GreenChannel,1}}, level::Level)`
    ... to determine whether the intermediate levels include states of the negative-energy continuum, i.e. states that lie more than m c^2
        below the given (initial) level. A value::Bool is returned.
"""
function hasNegativeEnergyStates(intermediates::Union{Multiplet, Array{AtomicState.GreenChannel,1}}, level::Level)
    limit      = level.energy - Defaults.getDefaults("speed of light: c")^2
    multiplets = intermediates isa Multiplet  ?  [intermediates]  :  [gChannel.gMultiplet  for gChannel in intermediates]

    return( any( nuLevel.energy < limit  for multiplet in multiplets  for nuLevel in multiplet.levels ) )
end


"""
`KramersHeisenberg.intermediateLevels(multiplet::Multiplet, symmetry::LevelSymmetry)`
    ... to select all levels of the multiplet with the given symmetry; a levels::Array{Level,1} is returned, empty if there is none.
"""
function intermediateLevels(multiplet::Multiplet, symmetry::LevelSymmetry)
    return( filter(level -> LevelSymmetry(level.J, level.parity) == symmetry, multiplet.levels) )
end


"""
`KramersHeisenberg.intermediateLevels(gChannels::Array{AtomicState.GreenChannel,1}, symmetry::LevelSymmetry)`
    ... to collect the levels of all Green-function channels with the given symmetry; a levels::Array{Level,1} is returned, empty if there
        is no such channel.
"""
function intermediateLevels(gChannels::Array{AtomicState.GreenChannel,1}, symmetry::LevelSymmetry)
    levels = Level[]
    for  gChannel in gChannels
        if  gChannel.symmetry == symmetry    append!(levels, gChannel.gMultiplet.levels)    end
    end

    return( levels )
end


"""
`KramersHeisenberg.missingSymmetries(channels::Array{KramersHeisenberg.Channel,1},
                                     intermediates::Union{Multiplet, Array{AtomicState.GreenChannel,1}})`
    ... to determine those symmetries that are required by the channels but for which there is no intermediate level. The amplitudes of
        these channels are zero because of an incomplete intermediate basis and not because of a selection rule, and the caller should say
        so before any amplitude is computed. A symmetries::Array{LevelSymmetry,1} is returned.
"""
function missingSymmetries(channels::Array{KramersHeisenberg.Channel,1}, intermediates::Union{Multiplet, Array{AtomicState.GreenChannel,1}})
    symmetries = LevelSymmetry[]
    for  channel in channels
        if  channel.symmetry in symmetries    continue    end
        if  isempty( KramersHeisenberg.intermediateLevels(intermediates, channel.symmetry) )    push!(symmetries, channel.symmetry)    end
    end

    return( symmetries )
end


"""
`KramersHeisenberg.offShellFactor(gauge::EmGauge, omega::Float64, transitionEnergy::Float64)`
    ... to compute the factor omega / transitionEnergy by which a velocity-form (Coulomb) vertex is multiplied to bring it to the length
        form. The transitionEnergy is the energy that the atom gives to (emission) or takes from (absorption) the photon, and it is NEGATIVE
        if the photon is emitted towards a higher or absorbed towards a lower level, as it occurs for virtual intermediate levels. This sign
        matters since it differs among the intermediate levels of an inelastic amplitude.

        The length and velocity forms agree only on shell, omega = transitionEnergy, whereas both vertices of a second-order amplitude are
        evaluated at other photon energies. In the non-relativistic theory, the difference of the two forms is compensated by the seagull
        (A^2) term, which arises here from the negative-energy states and is not part of the intermediate sum. With this factor, the two
        gauges differ only by the quality of the wave functions. The factor holds in the long-wavelength limit. A factor::Float64 is
        returned, which is 1. for all gauges but Basics.Coulomb and for a vanishing transition energy.
"""
function offShellFactor(gauge::EmGauge, omega::Float64, transitionEnergy::Float64)
    if  gauge != Basics.Coulomb  ||  abs(transitionEnergy) < 1.0e-12    return( 1.0 )    end

    return( omega / transitionEnergy )
end


"""
`KramersHeisenberg.momentum(energy::ComplexF64)`
    ... to compute the relativistic momentum  p = sqrt( 2 E (1 + E / 2c^2) )  of an electron with the (complex) kinetic energy E. A
        p::ComplexF64 is returned.
"""
function momentum(energy::ComplexF64)
    return( sqrt( 2 * energy * (1 + energy / (2 * Defaults.getDefaults("speed of light: c")^2)) ) )
end


"""
`KramersHeisenberg.oneElectronSpectrum(nm::Nuclear.Model, maxJ::AngularJ64, grid::Radial.Grid)`
    ... to compute the complete spectrum of an ion with ONE electron in the box of the given grid, for all symmetries J^P with J <= maxJ and
        both parities. It comprises the bound states, the discretized (positive) continuum as well as the states of the negative-energy
        continuum, and it can be used as intermediate levels of a second-order amplitude. For an initial level J_i and multipoles up to
        rank L, all intermediate symmetries are covered by maxJ = J_i + L.

        The states are the eigenstates of the Dirac Hamiltonian in the B-spline basis of the grid, for the potential of the nucleus alone.
        The box must hold the initial and final level as well as those levels that are close to resonance; higher bound levels and the
        continuum are represented by box states. Each level is built on its own subshell n kappa, where n > 5000 numbers the
        negative-energy states. A multiplet::Multiplet is returned, whose energies are orbital energies, i.e. without the rest energy.
"""
function oneElectronSpectrum(nm::Nuclear.Model, maxJ::AngularJ64, grid::Radial.Grid)
    if  iseven( Basics.twice(maxJ) )    error("KramersHeisenberg.oneElectronSpectrum(): maxJ = $maxJ must be half-integer.")    end
    primitives = Bsplines.generatePrimitives(grid);    potential = Nuclear.nuclearPotential(nm, grid)
    storage    = Dict{String,Array{Float64,2}}();      nsL = grid.nsL;    nsS = grid.nsS
    overlap    = zeros(nsL+nsS, nsL+nsS)
    overlap[1:nsL,1:nsL]                 = Bsplines.generateTTpMatrix!("LL-overlap", 0, primitives, storage)
    overlap[nsL+1:nsL+nsS,nsL+1:nsL+nsS] = Bsplines.generateTTpMatrix!("SS-overlap", 0, primitives, storage)

    levels = Level[];    maxKappa = div(Basics.twice(maxJ) + 1, 2)
    for  kappa in vcat(-maxKappa:-1, 1:maxKappa)
        hamiltonian = Bsplines.setupLocalMatrix(kappa, primitives, potential, storage)
        eigen       = Bsplines.diagonalizeLocalMatrix(kappa, hamiltonian, overlap, primitives)
        nPositive   = Bsplines.findPositiveBranchStart(eigen.values)
        for  (i, energy) in enumerate(eigen.values)
            n        = i >= nPositive  ?  AngularMomentum.kappa_l(kappa).num + 1 + i - nPositive  :  5000 + nPositive - i
            subshell = Subshell(n, kappa);    symmetry = LevelSymmetry(subshell);    J = symmetry.J
            orbital  = Bsplines.generateOrbitalFromVector(subshell, energy, eigen.vectors[i], primitives)
            csf      = CsfR(true, J, symmetry.parity, [1], [1], [J], [J], Subshell[])
            basis    = Basis(true, 1, [subshell], [csf], Subshell[], Dict(subshell => orbital))
            push!( levels, Level(J, AngularM64(J), symmetry.parity, length(levels) + 1, energy, 0., true, basis, [1.0]) )
        end
    end

    return( Multiplet("one-electron spectrum", levels) )
end


"""
`KramersHeisenberg.reducedAmplitudes(channels::Array{KramersHeisenberg.Channel,1}, finalLevel::Level, initialLevel::Level)`
    ... to recouple the (already computed) channel amplitudes to the rank-K amplitudes U^(K), as given in the docstring of this module; one
        amplitude is formed for each combination of multipoles, gauge and allowed rank K. The sum over all magnetic quantum numbers of the
        squared matrix element is then SUM_K (2K+1) |U^(K)|^2. A reduced::Array{KramersHeisenberg.ReducedAmplitude,1} is returned.
"""
function reducedAmplitudes(channels::Array{KramersHeisenberg.Channel,1}, finalLevel::Level, initialLevel::Level)
    reduced = KramersHeisenberg.ReducedAmplitude[]
    Ji      = initialLevel.J;    Jf = finalLevel.J
    for  (mpIn, mpOut, gauge) in unique( [(ch.inMultipole, ch.outMultipole, ch.gauge)  for ch in channels] )
        Lin = AngularJ64(mpIn.L);    Lout = AngularJ64(mpOut.L)
        for  K in intersect( Basics.oplus(Ji, Jf), Basics.oplus(Lin, Lout) )
            U = ComplexF64(0.)
            for  ch in channels
                if  (ch.inMultipole, ch.outMultipole, ch.gauge) != (mpIn, mpOut, gauge)    continue    end
                J = ch.symmetry.J
                # All phases are obtained from twice the angular momenta; each of the two exponents is an integer.
                if      ch.timeOrdering == AbsorbThenEmit()
                    exponent = div( Basics.twice(J) - Basics.twice(Jf) + Basics.twice(K), 2)
                    w6j      = AngularMomentum.Wigner_6j(Jf, Lout, J, Lin, Ji, K)
                else
                    exponent = div( Basics.twice(J) - Basics.twice(Ji), 2) + mpIn.L + mpOut.L
                    w6j      = AngularMomentum.Wigner_6j(Jf, Lin, J, Lout, Ji, K)
                end
                U = U + (iseven(exponent) ? 1.0 : -1.0) * w6j * ch.amplitude
            end
            push!( reduced, ReducedAmplitude(K, mpIn, mpOut, gauge, U) )
        end
    end

    return( reduced )
end

end # module
