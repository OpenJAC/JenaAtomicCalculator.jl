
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

    ATOMS AND IONS WITH CLOSED SHELLS are treated for the elastic (Rayleigh) scattering with independent electrons in ONE common local
    potential, whose complete one-electron spectrum is provided as in case (b). The terms in which two different electrons absorb and emit
    cancel then between the two time orderings, and so do the transitions into occupied orbitals. The amplitude is therefore the sum over
    the one-electron amplitudes of all occupied subshells, and the two gauges agree again for all multipoles and photon energies. This
    agreement does not tell how good the potential is: the model applies to photon energies in and above the region of the inner shells, but
    the response of the electrons to each other is missing, which is large for light atoms and outer shells below and near their first
    resonances. See KramersHeisenberg.closedShellAmplitude().

    ATOMS AND IONS WITH OPEN SHELLS, and the Raman scattering into other levels, are treated in the same model. The terms with two different
    electrons cancel here as well, and the rank-K amplitudes of the atom follow directly from those of a single electron and the
    spin-angular coefficients of a one-particle operator of rank K. No many-electron intermediate level occurs. The transitions between
    occupied orbitals cancel only in part for open shells and are kept. See KramersHeisenberg.independentElectronAmplitudes().

    ABOVE THE IONIZATION THRESHOLD, the energy E = E_i + omega_in of the AbsorbThenEmit ordering lies in the continuum. For case (b), the
    amplitude is then continued to the real axis from complex energies, for which the sum over the box states equals the exact one; see
    KramersHeisenberg.continuedSum(). It becomes complex, and its imaginary part describes the photoionization (optical theorem).

    FOR A FINAL LEVEL WITH A FREE ELECTRON (Compton scattering), the second vertex connects two continuum waves. The amplitude is needed
    for many final energies and partial waves, whereas the first vertex remains the same. The sum over the intermediate levels is therefore
    performed only once, and it is kept as a KramersHeisenberg.ResponseOrbital at a few complex energies; each amplitude then requires only
    a few one-electron matrix elements. The final level is provided by KramersHeisenberg.continuumLevel().
"""
module KramersHeisenberg


using  ..AngularMomentum, ..AtomicState, ..Basics, ..Bsplines, ..Continuum, ..Defaults, ..ManyElectron, ..Nuclear, ..PhotoEmission,
       ..Radial, ..SpinAngular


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


"""
`struct  KramersHeisenberg.ResponseOrbital`
    ... defines a type for the response of a one-electron ion to its first photon, i.e. for the sum over all intermediate levels of one
        symmetry,   |response(z)>  =  SUM_nu  |nu>  <nu || O(first vertex) || i>  /  (z - E_nu) ,   at one or several energies z.

    + multipole       ::EmMultipole            ... multipole of the first photon.
    + gauge           ::EmGauge                ... gauge of the first photon; Basics.Magnetic for a magnetic multipole.
    + timeOrdering    ::AbstractTimeOrdering   ... AbsorbThenEmit() if the first photon is the incoming one, and EmitThenAbsorb() otherwise.
    + symmetry        ::LevelSymmetry          ... total symmetry J^P of the intermediate levels.
    + omega           ::Float64                ... energy of the first photon.
    + energy          ::Float64                ... (real) energy at which the response is needed, E_i + omega_in or E_i - omega_out.
    + energies        ::Array{ComplexF64,1}    ... energies z at which the response is given; it is the single value energy, unless the
                                                   energy lies in the continuum.
    + levels          ::Array{Tuple{Level,Level},1}   ... (not normalized) levels with the real and imaginary part of the response as
                                                   orbital, for each of the energies.
"""
struct  ResponseOrbital
    multipole         ::EmMultipole
    gauge             ::EmGauge
    timeOrdering      ::KramersHeisenberg.AbstractTimeOrdering
    symmetry          ::LevelSymmetry
    omega             ::Float64
    energy            ::Float64
    energies          ::Array{ComplexF64,1}
    levels            ::Array{Tuple{Level,Level},1}
end


# `Base.show(io::IO, response::KramersHeisenberg.ResponseOrbital)`  ... prepares a proper printout of the variable response.
function Base.show(io::IO, response::KramersHeisenberg.ResponseOrbital)
    println(io, "multipole:          $(response.multipole)  ")
    println(io, "gauge:              $(response.gauge)  ")
    println(io, "timeOrdering:       $(response.timeOrdering)  ")
    println(io, "symmetry:           $(response.symmetry)  ")
    println(io, "omega:              $(response.omega)  ")
    println(io, "energy:             $(response.energy)  ")
    println(io, "energies:           $(response.energies)  ")
    println(io, "levels:             $(length(response.levels)) pairs of levels  ")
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
        see KramersHeisenberg.hasNegativeEnergyStates(). For an initial level with several electrons and the complete one-electron spectrum
        of a local potential, KramersHeisenberg.closedShellAmplitude() is applied. All energies are in [a.u.]. An
        amplitude::ComplexF64 is returned, which is zero if no intermediate level has the requested symmetry; see
        KramersHeisenberg.missingSymmetries().
"""
function amplitude(channel::KramersHeisenberg.Channel, finalLevel::Level, initialLevel::Level, inOmega::Float64, outOmega::Float64,
                   intermediates::Union{Multiplet, Array{AtomicState.GreenChannel,1}}, grid::Radial.Grid;
                   velocityAsLength::Bool, width::Float64=0., selfTolerance::Float64=1.0e-6, printout::Bool=false)
    if  width < 0.    error("KramersHeisenberg.amplitude(): a negative width = $width is not allowed.")    end
    if  initialLevel.basis.NoElectrons > 1  &&  KramersHeisenberg.isOneElectronSpectrum(intermediates)
        if  velocityAsLength
            error("KramersHeisenberg.amplitude(): velocityAsLength must be false for the complete spectrum of a local potential.")
        end
        return( KramersHeisenberg.closedShellAmplitude(channel, finalLevel, initialLevel, inOmega, outOmega, intermediates, grid;
                                                       width=width, selfTolerance=selfTolerance, printout=printout) )
    end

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
`KramersHeisenberg.amplitude(channel::KramersHeisenberg.Channel, finalLevel::Level, response::KramersHeisenberg.ResponseOrbital,
                             omega::Float64, grid::Radial.Grid; printout::Bool=false)`
    ... to compute the second-order amplitude of the given channel from the response to the first photon, where omega is the energy of the
        second photon, i.e. omega_out for AbsorbThenEmit and omega_in for EmitThenAbsorb. The final level may be a bound level or a
        level with a free electron from KramersHeisenberg.continuumLevel(). For the same intermediate levels, this amplitude agrees with the
        one from the explicit sum over the intermediate levels. An amplitude::ComplexF64 is returned.
"""
function amplitude(channel::KramersHeisenberg.Channel, finalLevel::Level, response::KramersHeisenberg.ResponseOrbital, omega::Float64,
                   grid::Radial.Grid; printout::Bool=false)
    absorbFirst   = channel.timeOrdering == AbsorbThenEmit()
    first, second = absorbFirst  ?  (channel.inMultipole, channel.outMultipole)  :  (channel.outMultipole, channel.inMultipole)
    gauge(mp)     = mp.electric  ?  channel.gauge  :  Basics.Magnetic
    if  (response.multipole, response.gauge, response.timeOrdering, response.symmetry) !=
        (first, gauge(first), channel.timeOrdering, channel.symmetry)
        error("KramersHeisenberg.amplitude(): the response orbital does not belong to the given channel.")
    end
    vertex(level) = absorbFirst  ?  emissionVertex(  second, gauge(second), omega, finalLevel, level, grid, false, printout)  :
                                    absorptionVertex(second, gauge(second), omega, finalLevel, level, grid, false, printout)
    values = [vertex(realPart) + 1.0im * vertex(imagPart)  for (realPart, imagPart) in response.levels]
    if  response.energy <= 0.  ||  !absorbFirst    return( values[1] )    end

    # The matrix element of two continuum waves has a pole of second order (in length form) where their momenta agree, i.e. for omega = 0.
    pole = finalLevel.energy > 0.  ?  KramersHeisenberg.momentum( ComplexF64(finalLevel.energy) )  :  nothing

    return( KramersHeisenberg.continueToRealAxis(response.energy, response.energies, values; pole=pole) )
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
`KramersHeisenberg.closedShellAmplitude(channel::KramersHeisenberg.Channel, finalLevel::Level, initialLevel::Level, inOmega::Float64,
                                        outOmega::Float64, spectrum::Multiplet, grid::Radial.Grid; width::Float64=0.,
                                        selfTolerance::Float64=1.0e-6, printout::Bool=false)`
    ... to compute the second-order amplitude of the given channel for the elastic scattering on a closed-shell level J = 0, whose electrons
        move independently in the local potential of the given spectrum,

            A(channel, J_nu = L)  =  SUM_a  SUM_j  A_a(j) ,

        where a runs over all occupied subshells, j over the symmetries of the excited electron, and where A_a(j) is the amplitude of a
        single electron in subshell a with all occupied orbitals omitted from the intermediate levels. This is identical to the explicit
        sum over all (many-electron) levels with one excited electron and J_nu = L.

        The initial level merely tells which subshells are occupied; the orbitals are taken from the spectrum, so that they belong to the
        same potential as all intermediate levels. Above the ionization threshold of a subshell, its amplitude becomes complex. An
        amplitude::ComplexF64 is returned.
"""
function closedShellAmplitude(channel::KramersHeisenberg.Channel, finalLevel::Level, initialLevel::Level, inOmega::Float64,
                              outOmega::Float64, spectrum::Multiplet, grid::Radial.Grid; width::Float64=0.,
                              selfTolerance::Float64=1.0e-6, printout::Bool=false)
    occupied = KramersHeisenberg.closedSubshells(initialLevel)
    if  KramersHeisenberg.closedSubshells(finalLevel) != occupied  ||  abs(inOmega - outOmega) > 1.0e-8 * inOmega
        error("KramersHeisenberg.closedShellAmplitude(): only elastic scattering, with the same initial and final level, is supported.")
    end
    open     = Multiplet("open orbitals", filter(level -> !(level.basis.subshells[1] in occupied), spectrum.levels))
    U        = ComplexF64(0.)
    for  subshell in occupied
        position = findfirst(level -> level.basis.subshells[1] == subshell, spectrum.levels)
        if  isnothing(position)  ||  spectrum.levels[position].energy >= 0.
            error("KramersHeisenberg.closedShellAmplitude(): the occupied subshell $subshell is not bound in the given spectrum.")
        end
        level  = spectrum.levels[position]
        parity = channel.symmetry.parity == Basics.plus  ?  level.parity  :  Basics.invertParity(level.parity)
        for  j in Basics.oplus(level.J, channel.symmetry.J)
            symmetry   = LevelSymmetry(j, parity)
            if  isempty( KramersHeisenberg.intermediateLevels(spectrum, symmetry) )
                error("KramersHeisenberg.closedShellAmplitude(): the spectrum has no orbitals of symmetry $symmetry, which are needed " *
                      "for subshell $subshell and $(channel.inMultipole) photons; enlarge maxJ.")
            end
            oneChannel = Channel(channel.inMultipole, channel.outMultipole, channel.gauge, channel.timeOrdering, symmetry, ComplexF64(0.))
            U = U + KramersHeisenberg.amplitude(oneChannel, level, level, inOmega, outOmega, open, grid; velocityAsLength=false,
                                                width=width, selfTolerance=selfTolerance, printout=printout)
        end
    end

    return( U )
end


"""
`KramersHeisenberg.closedSubshells(level::Level)`
    ... to determine the occupied subshells of a level with only closed subshells; an error is raised for all other levels. A
        subshells::Array{Subshell,1} is returned.
"""
function closedSubshells(level::Level)
    subshells = Subshell[]
    for  (is, subshell) in enumerate(level.basis.subshells)
        occupations = unique( [csf.occupation[is]  for csf in level.basis.csfs] )
        if      occupations == [0]
        elseif  occupations == [Basics.subshell_2j(subshell) + 1]    push!(subshells, subshell)
        else
            error("KramersHeisenberg.closedSubshells(): subshell $subshell of level $(level.index) is not closed. For more than one " *
                  "electron, the channel amplitudes for the complete spectrum of a local potential are defined only for levels with " *
                  "closed subshells; use KramersHeisenberg.independentElectronAmplitudes() for open shells.")
        end
    end

    return( subshells )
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
    points = KramersHeisenberg.continuationEnergies(energy, grid; nodes=8, damping=11.)
    values = [sum(products ./ (z .- energies))  for z in points]

    return( KramersHeisenberg.continueToRealAxis(energy, points, values; width=width) )
end


"""
`KramersHeisenberg.continueToRealAxis(energy::Float64, energies::Array{ComplexF64,1}, values::Array{ComplexF64,1}; width::Float64=0.,
                                      pole::Union{Nothing,ComplexF64}=nothing)`
    ... to continue a function of the energy, whose values are known at the given complex energies, to energy + i*width/2 on or near
        the real axis. A rational function (Thiele's continued fraction) of the momentum p(z) is used. If a momentum pole is given, the
        function is multiplied by (p - pole)^2 before and divided by this factor after the continuation. A value::ComplexF64 is returned.
"""
function continueToRealAxis(energy::Float64, energies::Array{ComplexF64,1}, values::Array{ComplexF64,1}; width::Float64=0.,
                            pole::Union{Nothing,ComplexF64}=nothing)
    p         = KramersHeisenberg.momentum.(energies);    nodes = length(energies)
    factor(q) = isnothing(pole)  ?  ComplexF64(1.)  :  (q - pole)^2
    # The coefficients of the continued fraction; a vanishing difference terminates the fraction.
    a         = values .* factor.(p)
    for  j = 2:nodes,  i = nodes:-1:j
        difference = a[i] - a[j-1]
        a[i]       = difference == 0.  ?  ComplexF64(1.0e200)  :  (p[i] - p[j-1]) / difference
    end
    target = KramersHeisenberg.momentum( ComplexF64(energy, 0.5 * width) );    value = a[nodes]
    for  j = nodes-1:-1:1    value = a[j] + (target - p[j]) / value    end

    return( value / factor(target) )
end


"""
`KramersHeisenberg.continuationEnergies(energy::Float64, grid::Radial.Grid; nodes::Int64=12, damping::Float64=23.)`
    ... to determine the complex energies  energy + i*eta  from which an amplitude is continued to the real axis. At the smallest eta, an
        outgoing wave is damped by exp(-damping) between the nucleus and the wall of the box; the largest eta is three times larger.

        The default values are those for a final level with a free electron. The final wave is then cut off at the wall, and a stronger
        damping is needed than for a bound final level, for which nodes = 8 and damping = 11. are appropriate. An
        energies::Array{ComplexF64,1} is returned.
"""
function continuationEnergies(energy::Float64, grid::Radial.Grid; nodes::Int64=12, damping::Float64=23.)
    eta = KramersHeisenberg.dampingEnergy(energy, grid; damping=damping)

    return( [ComplexF64(energy, eta * (2 - cos(pi * (j - 0.5) / nodes)))  for j = 1:nodes] )
end


"""
`KramersHeisenberg.continuumLevel(energy::Float64, kappa::Int64, nm::Nuclear.Model, grid::Radial.Grid;
                                  primitives::Bsplines.Primitives=Bsplines.generatePrimitives(grid),
                                  storage::Dict{String,Array{Float64,2}}=Dict{String,Array{Float64,2}}())`
    ... to generate the level of a one-electron ion whose electron is free with the given kinetic energy > 0 and symmetry kappa, in the
        potential of the nucleus alone. The orbital is normalized per unit energy. The primitives and the storage depend only on the grid
        and should be handed over if several such levels are needed. A level::Level is returned.
"""
function continuumLevel(energy::Float64, kappa::Int64, nm::Nuclear.Model, grid::Radial.Grid;
                        primitives::Bsplines.Primitives=Bsplines.generatePrimitives(grid),
                        storage::Dict{String,Array{Float64,2}}=Dict{String,Array{Float64,2}}())
    return( KramersHeisenberg.continuumLevel(energy, kappa, Nuclear.nuclearPotential(nm, grid), grid; primitives=primitives,
                                             storage=storage) )
end


"""
`KramersHeisenberg.continuumLevel(energy::Float64, kappa::Int64, potential::Radial.Potential, grid::Radial.Grid;
                                  primitives::Bsplines.Primitives=Bsplines.generatePrimitives(grid),
                                  storage::Dict{String,Array{Float64,2}}=Dict{String,Array{Float64,2}}())`
    ... to generate the level of a free electron as above but in the given local potential of the nucleus and the electrons together. For
        the scattering on several electrons, this must be the potential of KramersHeisenberg.oneElectronSpectrum(), since the free orbital
        is then orthogonal to all bound ones. A level::Level is returned.
"""
function continuumLevel(energy::Float64, kappa::Int64, potential::Radial.Potential, grid::Radial.Grid;
                        primitives::Bsplines.Primitives=Bsplines.generatePrimitives(grid),
                        storage::Dict{String,Array{Float64,2}}=Dict{String,Array{Float64,2}}())
    if  energy <= 0.    error("KramersHeisenberg.continuumLevel(): the energy = $energy does not lie in the continuum.")    end
    if  length(potential.Zr) != grid.NoPoints
        error("KramersHeisenberg.continuumLevel(): the potential is not given on all points of the grid.")
    end
    subshell   = Subshell(101, kappa);    settings = Continuum.Settings(false, grid.NoPoints)
    orbital    = Continuum.generateOrbitalGalerkin(energy, subshell, potential, settings; primitives=primitives, storage=storage)
    orbital, _ = Continuum.normalizeOrbitalCoulombFunctions(orbital, potential, settings)

    return( KramersHeisenberg.oneElectronLevel(orbital) )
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
`KramersHeisenberg.dampingEnergy(energy::Float64, grid::Radial.Grid; damping::Float64=11.)`
    ... to determine the imaginary part eta of the energy for which an outgoing wave of energy + i*eta is damped by exp(-damping) between
        the nucleus and the wall of the box. An eta::Float64 is returned.
"""
function dampingEnergy(energy::Float64, grid::Radial.Grid; damping::Float64=11.)
    lower = 0.;    upper = 1.
    damped(eta) = imag( KramersHeisenberg.momentum(ComplexF64(energy, eta)) ) * grid.r[end] > damping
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
        below the given (initial) level. For a one-electron spectrum, the energies refer to a single electron, and the total energy of the
        level does not matter. A value::Bool is returned.
"""
function hasNegativeEnergyStates(intermediates::Union{Multiplet, Array{AtomicState.GreenChannel,1}}, level::Level)
    energy     = KramersHeisenberg.isOneElectronSpectrum(intermediates)  ?  0.  :  level.energy
    limit      = energy - Defaults.getDefaults("speed of light: c")^2
    multiplets = intermediates isa Multiplet  ?  [intermediates]  :  [gChannel.gMultiplet  for gChannel in intermediates]

    return( any( nuLevel.energy < limit  for multiplet in multiplets  for nuLevel in multiplet.levels ) )
end


"""
`KramersHeisenberg.independentElectronAmplitudes(finalLevel::Level, initialLevel::Level, inOmega::Float64, multipoles::Array{EmMultipole,1},
                                                 gauges::Array{UseGauge,1}, spectrum::Multiplet, grid::Radial.Grid; width::Float64=0.,
                                                 selfTolerance::Float64=1.0e-6, printout::Bool=false)`
    ... to compute the rank-K amplitudes U^(K) for the elastic (Rayleigh) or inelastic (Raman) scattering on a level with any number of
        electrons and with open or closed shells. All electrons move independently in the local potential of the given spectrum, and

            U^(K)(i -> f)  =  (-1)^(N+1)  SUM_rs  c_r(f) c_s(i)  SUM_ab  T^(K)_ab(r,s)  sqrt( (2J_f+1) / (2j_a+1) )  U^(K)(b -> a) ,

        where T^(K)_ab are the spin-angular coefficients of a one-particle operator of rank K, and where U^(K)(b -> a) is the amplitude of
        a single electron that is scattered from orbital b into orbital a. This is identical to the explicit sum over all many-electron
        levels in the given potential if each electron conserves the energy, omega_out = omega_in - (e_a - e_b). The photon energy of the
        one-electron amplitudes is therefore taken from the orbital energies; the energy omega_in - (E_f - E_i) of the observed photon
        differs from it if the final and initial level are split by the interaction of the electrons, and it enters the cross section only.

        The levels merely provide the occupation and the mixing of the CSF; the orbitals are taken from the spectrum, so that they belong to
        the same potential as all intermediate states. For multipoles up to rank L, all symmetries are covered by maxJ = j + L with j the
        largest angular momentum of the occupied subshells.

        The sum over the intermediate states includes the occupied orbitals. Those transitions which the Pauli principle forbids cancel
        between the amplitudes of different subshells, and they are omitted from the beginning between two closed subshells. For width > 0.,
        the denominators e_b + omega_in - e_nu become e_b + omega_in - e_nu + i*width/2, and the denominators of occupied orbitals in the
        EmitThenAbsorb ordering obtain -i*width/2, so that this cancellation is maintained. For width = 0., states with
        |denominator| < selfTolerance are skipped.

        The response of the electrons to each other and to an inner-shell hole is missing, so that the position and strength of resonances
        near an inner-shell threshold are only approximate. The order of the amplitudes is that of KramersHeisenberg.reducedAmplitudes(). A
        reduced::Array{KramersHeisenberg.ReducedAmplitude,1} is returned.
"""
function independentElectronAmplitudes(finalLevel::Level, initialLevel::Level, inOmega::Float64, multipoles::Array{EmMultipole,1},
                                       gauges::Array{UseGauge,1}, spectrum::Multiplet, grid::Radial.Grid; width::Float64=0.,
                                       selfTolerance::Float64=1.0e-6, printout::Bool=false)
    NoElectrons = initialLevel.basis.NoElectrons
    if  finalLevel.basis.NoElectrons != NoElectrons
        error("KramersHeisenberg.independentElectronAmplitudes(): the initial and final level differ in their number of electrons.")
    elseif  !KramersHeisenberg.isOneElectronSpectrum(spectrum)
        error("KramersHeisenberg.independentElectronAmplitudes(): the spectrum of a single electron is required; use " *
              "KramersHeisenberg.oneElectronSpectrum().")
    elseif  inOmega <= 0.  ||  width < 0.
        error("KramersHeisenberg.independentElectronAmplitudes(): inOmega = $inOmega must be positive, and width = $width not negative.")
    end

    # Both levels are brought to a common list of subshells, as it is needed for the spin-angular coefficients.
    subshells = initialLevel.basis.subshells;    iLevel = initialLevel;    fLevel = finalLevel
    if  finalLevel.basis.subshells != subshells
        subshells = Basics.merge(subshells, finalLevel.basis.subshells)
        iLevel    = Level(initialLevel, subshells);    fLevel = Level(finalLevel, subshells)
    end

    # The occupied orbitals are taken from the spectrum; a subshell is closed if it is filled in all CSF of both levels.
    orbitals = Dict{Subshell,Level}();    closed = Subshell[]
    for  (is, subshell) in enumerate(subshells)
        occupations = [csf.occupation[is]  for csf in vcat(iLevel.basis.csfs, fLevel.basis.csfs)]
        if  all(occupations .== 0)    continue    end
        position = findfirst(level -> level.basis.subshells[1] == subshell, spectrum.levels)
        if  isnothing(position)  ||  spectrum.levels[position].energy >= 0.
            error("KramersHeisenberg.independentElectronAmplitudes(): the occupied subshell $subshell is not bound in the given spectrum.")
        end
        orbitals[subshell] = spectrum.levels[position]
        if  all(occupations .== Basics.subshell_2j(subshell) + 1)    push!(closed, subshell)    end
    end
    unoccupied = Multiplet("unoccupied orbitals", filter(level -> !haskey(orbitals, level.basis.subshells[1]), spectrum.levels))

    # All amplitudes that are allowed for the two levels, and the weights of the one-electron amplitudes for each rank and parity.
    channels = KramersHeisenberg.determineChannels(finalLevel, initialLevel, multipoles, gauges)
    allowed  = KramersHeisenberg.reducedAmplitudes(channels, finalLevel, initialLevel)
    parity   = finalLevel.parity == initialLevel.parity  ?  Basics.plus  :  Basics.minus
    weights  = Dict{Tuple{Subshell,Subshell}, Dict{AngularJ64,Float64}}()
    for  K in unique( [reduced.K  for reduced in allowed] )
        operator = SpinAngular.OneParticleOperator(div(Basics.twice(K), 2), parity)
        for  (r, csfr) in enumerate(fLevel.basis.csfs),  (s, csfs) in enumerate(iLevel.basis.csfs)
            if  csfr.J != fLevel.J  ||  csfr.parity != fLevel.parity    continue    end
            if  csfs.J != iLevel.J  ||  csfs.parity != iLevel.parity    continue    end
            mixing = fLevel.mc[r] * iLevel.mc[s]
            if  abs(mixing) < 1.0e-12    continue    end
            for  coeff in SpinAngular.computeCoefficients(operator, csfr, csfs, subshells)
                pair   = get!(weights, (coeff.a, coeff.b), Dict{AngularJ64,Float64}())
                weight = mixing * coeff.T * sqrt( (Basics.twice(fLevel.J) + 1) / (Basics.subshell_2j(coeff.a) + 1) )
                pair[K] = get(pair, K, 0.) + weight
            end
        end
    end

    # Add up the one-electron amplitudes. Their recoupling (-1)^(J_nu - J) differs by (-1)^(N+1) from the one for N electrons.
    amplitudes = zeros(ComplexF64, length(allowed));    phase = isodd(NoElectrons)  ?  1.0  :  -1.0
    for  ((a, b), pair) in weights
        if  all(abs(weight) < 1.0e-10  for weight in values(pair))    continue    end
        final    = orbitals[a];    initial = orbitals[b];    outOmega = inOmega - (final.energy - initial.energy)
        if  outOmega <= 0.
            error("KramersHeisenberg.independentElectronAmplitudes(): inOmega = $inOmega is too small to excite an electron " *
                  "from subshell $b to $a.")
        end
        occupied = [level  for (subshell, level) in orbitals  if !(a == b  &&  a in closed  &&  subshell in closed)]
        channels = KramersHeisenberg.determineChannels(final, initial, multipoles, gauges)
        missing  = KramersHeisenberg.missingSymmetries(channels, spectrum)
        if  !isempty(missing)
            error("KramersHeisenberg.independentElectronAmplitudes(): the spectrum has no orbitals of symmetry $(join(missing, ", ")), " *
                  "which are needed for subshell $b; enlarge maxJ.")
        end
        for  (i, ch) in enumerate(channels)
            U = KramersHeisenberg.amplitude(ch, final, initial, inOmega, outOmega, unoccupied, grid; velocityAsLength=false,
                                            width=width, selfTolerance=selfTolerance, printout=printout) +
                KramersHeisenberg.occupiedOrbitalSum(ch, final, initial, inOmega, outOmega, occupied, grid; width=width,
                                                     selfTolerance=selfTolerance, printout=printout)
            channels[i] = Channel(ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.symmetry, U)
        end
        oneElectron = Dict( (red.K, red.inMultipole, red.outMultipole, red.gauge) => red.amplitude
                            for red in KramersHeisenberg.reducedAmplitudes(channels, final, initial) )
        for  (i, red) in enumerate(allowed)
            key = (red.K, red.inMultipole, red.outMultipole, red.gauge)
            amplitudes[i] = amplitudes[i] + phase * get(pair, red.K, 0.) * get(oneElectron, key, ComplexF64(0.))
        end
    end

    return( [ReducedAmplitude(red.K, red.inMultipole, red.outMultipole, red.gauge, U)  for (red, U) in zip(allowed, amplitudes)] )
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
`KramersHeisenberg.isOneElectronSpectrum(intermediates::Union{Multiplet, Array{AtomicState.GreenChannel,1}})`
    ... to determine whether the intermediate levels are those of a single electron, as from KramersHeisenberg.oneElectronSpectrum(). A
        value::Bool is returned.
"""
function isOneElectronSpectrum(intermediates::Union{Multiplet, Array{AtomicState.GreenChannel,1}})
    return( intermediates isa Multiplet  &&  !isempty(intermediates.levels)  &&
            all(level.basis.NoElectrons == 1  for level in intermediates.levels) )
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
`KramersHeisenberg.occupiedOrbitalSum(channel::KramersHeisenberg.Channel, finalLevel::Level, initialLevel::Level, inOmega::Float64,
                                      outOmega::Float64, occupied::Array{Level,1}, grid::Radial.Grid; width::Float64=0.,
                                      selfTolerance::Float64=1.0e-6, printout::Bool=false)`
    ... to compute the part of a one-electron amplitude for which the intermediate states are the given occupied orbitals. In contrast to
        KramersHeisenberg.amplitude(), the denominator of the EmitThenAbsorb ordering carries the width as well, with the opposite sign:

            AbsorbThenEmit :  E_i + omega_in - E_nu + i*width/2           EmitThenAbsorb :  E_i - omega_out - E_nu - i*width/2 .

        The absorption from orbital nu to i, which is forbidden if i is occupied, is then removed also close to its resonance. A
        value::ComplexF64 is returned.
"""
function occupiedOrbitalSum(channel::KramersHeisenberg.Channel, finalLevel::Level, initialLevel::Level, inOmega::Float64,
                            outOmega::Float64, occupied::Array{Level,1}, grid::Radial.Grid; width::Float64=0.,
                            selfTolerance::Float64=1.0e-6, printout::Bool=false)
    inGauge  = channel.inMultipole.electric   ?  channel.gauge  :  Basics.Magnetic
    outGauge = channel.outMultipole.electric  ?  channel.gauge  :  Basics.Magnetic
    U        = ComplexF64(0.)
    for  nuLevel in occupied
        if  LevelSymmetry(nuLevel.J, nuLevel.parity) != channel.symmetry    continue    end
        absorbFirst = channel.timeOrdering == AbsorbThenEmit()
        denominator = absorbFirst  ?  ComplexF64(initialLevel.energy + inOmega  - nuLevel.energy,  0.5 * width)  :
                                      ComplexF64(initialLevel.energy - outOmega - nuLevel.energy, -0.5 * width)
        if  width == 0.  &&  abs(denominator) < selfTolerance    continue    end
        if  absorbFirst
            wa = emissionVertex(  channel.outMultipole, outGauge, outOmega, finalLevel, nuLevel,      grid, false, printout)
            wb = absorptionVertex(channel.inMultipole,  inGauge,  inOmega,  nuLevel,    initialLevel, grid, false, printout)
        else
            wa = absorptionVertex(channel.inMultipole,  inGauge,  inOmega,  finalLevel, nuLevel,      grid, false, printout)
            wb = emissionVertex(  channel.outMultipole, outGauge, outOmega, nuLevel,    initialLevel, grid, false, printout)
        end
        U = U + wa * wb / denominator
    end

    return( U )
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
`KramersHeisenberg.oneElectronLevel(orbital::Orbital; index::Int64=1)`
    ... to form the level of a one-electron ion with the electron in the given orbital; the energy of the level is the orbital energy. A
        level::Level is returned.
"""
function oneElectronLevel(orbital::Orbital; index::Int64=1)
    subshell = orbital.subshell;    symmetry = LevelSymmetry(subshell);    J = symmetry.J
    csf      = CsfR(true, J, symmetry.parity, [1], [1], [J], [J], Subshell[])
    basis    = Basis(true, 1, [subshell], [csf], Subshell[], Dict(subshell => orbital))

    return( Level(J, AngularM64(J), symmetry.parity, index, orbital.energy, 0., true, basis, [1.0]) )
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
    return( KramersHeisenberg.oneElectronSpectrum(Nuclear.nuclearPotential(nm, grid), maxJ, grid) )
end


"""
`KramersHeisenberg.oneElectronSpectrum(potential::Radial.Potential, maxJ::AngularJ64, grid::Radial.Grid)`
    ... to compute the complete spectrum as above but for an electron in the given local potential, which is the potential of the nucleus
        and of the electrons together, for instance

            Basics.add( Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, level) ) .

        It is needed for atoms and ions with closed shells; see KramersHeisenberg.closedShellAmplitude(). For multipoles up to rank L, all
        symmetries are covered by maxJ = j + L with j the largest angular momentum of the occupied subshells. A multiplet::Multiplet is
        returned.
"""
function oneElectronSpectrum(potential::Radial.Potential, maxJ::AngularJ64, grid::Radial.Grid)
    if  iseven( Basics.twice(maxJ) )    error("KramersHeisenberg.oneElectronSpectrum(): maxJ = $maxJ must be half-integer.")    end
    if  length(potential.Zr) != grid.NoPoints
        error("KramersHeisenberg.oneElectronSpectrum(): the potential is not given on all points of the grid.")
    end
    primitives = Bsplines.generatePrimitives(grid)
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
            n       = i >= nPositive  ?  AngularMomentum.kappa_l(kappa).num + 1 + i - nPositive  :  5000 + nPositive - i
            orbital = Bsplines.generateOrbitalFromVector(Subshell(n, kappa), energy, eigen.vectors[i], primitives)
            push!( levels, KramersHeisenberg.oneElectronLevel(orbital; index=length(levels) + 1) )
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


"""
`KramersHeisenberg.responseOrbital(channel::KramersHeisenberg.Channel, initialLevel::Level, omega::Float64, spectrum::Multiplet,
                                   grid::Radial.Grid; selfTolerance::Float64=1.0e-6)`
    ... to compute the response of a one-electron ion to the first photon of the given channel, where omega is the energy of this photon,
        i.e. omega_in for AbsorbThenEmit and omega_out for EmitThenAbsorb. The same response applies to all channels with the same first
        photon, intermediate symmetry and time ordering, and to all final levels.

        The spectrum must be the complete one from KramersHeisenberg.oneElectronSpectrum(), since bare vertices are used in both gauges. If
        E_i + omega_in lies in the continuum, the response is given at the complex energies of KramersHeisenberg.continuationEnergies(). For
        all other energies, an intermediate level closer than selfTolerance is skipped. A response::KramersHeisenberg.ResponseOrbital is
        returned.
"""
function responseOrbital(channel::KramersHeisenberg.Channel, initialLevel::Level, omega::Float64, spectrum::Multiplet, grid::Radial.Grid;
                         selfTolerance::Float64=1.0e-6)
    if  initialLevel.basis.NoElectrons != 1  ||  !KramersHeisenberg.hasNegativeEnergyStates(spectrum, initialLevel)
        error("KramersHeisenberg.responseOrbital(): one electron and its complete spectrum are required; use oneElectronSpectrum().")
    end
    nuLevels    = KramersHeisenberg.intermediateLevels(spectrum, channel.symmetry)
    if  isempty(nuLevels)
        error("KramersHeisenberg.responseOrbital(): the spectrum has no levels of symmetry $(channel.symmetry); enlarge maxJ.")
    end
    absorbFirst = channel.timeOrdering == AbsorbThenEmit()
    mp          = absorbFirst  ?  channel.inMultipole  :  channel.outMultipole
    gauge       = mp.electric  ?  channel.gauge  :  Basics.Magnetic
    energy      = absorbFirst  ?  initialLevel.energy + omega  :  initialLevel.energy - omega
    if  absorbFirst
        vertices = [absorptionVertex(mp, gauge, omega, level, initialLevel, grid, false, false)  for level in nuLevels]
    else
        vertices = [emissionVertex(  mp, gauge, omega, level, initialLevel, grid, false, false)  for level in nuLevels]
    end
    continued   = absorbFirst  &&  energy > 0.
    energies    = continued  ?  KramersHeisenberg.continuationEnergies(energy, grid)  :  [ComplexF64(energy)]
    kappa       = nuLevels[1].basis.subshells[1].kappa

    levels = Tuple{Level,Level}[]
    for  z in energies
        weights = [!continued  &&  abs(z - level.energy) < selfTolerance  ?  ComplexF64(0.)  :  vertex / (z - level.energy)
                   for (vertex, level) in zip(vertices, nuLevels)]
        push!( levels, (KramersHeisenberg.superposition(kappa, energy, real.(weights), nuLevels, grid),
                        KramersHeisenberg.superposition(kappa, energy, imag.(weights), nuLevels, grid)) )
    end

    return( ResponseOrbital(mp, gauge, channel.timeOrdering, channel.symmetry, omega, energy, energies, levels) )
end


"""
`KramersHeisenberg.superposition(kappa::Int64, energy::Float64, weights::Array{Float64,1}, levels::Array{Level,1}, grid::Radial.Grid)`
    ... to form the (not normalized) superposition  SUM_n  weights[n] * orbital[n]  of the orbitals of the given one-electron levels, all
        with the same symmetry kappa. A level::Level with this orbital and the given energy is returned.
"""
function superposition(kappa::Int64, energy::Float64, weights::Array{Float64,1}, levels::Array{Level,1}, grid::Radial.Grid)
    P  = zeros(grid.NoPoints);    Q  = zeros(grid.NoPoints);    Pprime = zeros(grid.NoPoints);    Qprime = zeros(grid.NoPoints)
    for  (weight, level) in zip(weights, levels)
        orbital = level.basis.orbitals[level.basis.subshells[1]];    factor = weight * level.mc[1]
        for  (total, part) in ((P, orbital.P), (Q, orbital.Q), (Pprime, orbital.Pprime), (Qprime, orbital.Qprime))
            n = length(part);    @views total[1:n] .+= factor .* part
        end
    end
    orbital = Orbital(Subshell(102, kappa), false, true, energy, P, Q, Pprime, Qprime, Radial.Grid())

    return( KramersHeisenberg.oneElectronLevel(orbital) )
end

end # module
