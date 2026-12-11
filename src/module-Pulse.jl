
"""
`module  JAC.Pulse`  
... a submodel of JAC that contains all structs and methods to deal with time-dependent pulses of the em field.
"""
module Pulse


using   ..Basics, ..Defaults, ..Radial, GSL, SpecialFunctions

export  AbstractEnvelope, AbstractBeam, AbstractPulse


"""
`abstract type Pulse.AbstractEnvelope` 
    ... defines an abstract type to comprise various envelopes of (possible) laser pulses in terms of their shape,  
        pulse duration or number of cycles, etc.

    + InfiniteEnvelope         ... to represent an infinte (plane-wave) pulse.
    + RectangularEnvelope      ... to represent a finite rectangular pulse.
    + SinSquaredEnvelope       ... to represent a finite sin^2 pulse.
    + GaussianEnvelope         ... to represent a Gaussian light pulse.
"""
abstract type  AbstractEnvelope  end


"""
`struct  Pulse.InfiniteEnvelope  <: Pulse.AbstractEnvelope`   ... to represent an infinte (plane-wave) pulse.
"""
struct   InfiniteEnvelope        <: Pulse.AbstractEnvelope    end

function Base.string(env::InfiniteEnvelope)
    sa = "infinite pulse"
    return( sa )
end


function Base.show(io::IO, env::InfiniteEnvelope)
    sa = string(env);       print(io, sa, "\n")
end


"""
`struct  Pulse.RectangularEnvelope  <: Pulse.AbstractEnvelope`   ... to represent a finte rectangular pulse.

    + cycles      ::Int64     ... Number of cycles of the pulse.
"""
struct   RectangularEnvelope       <: Pulse.AbstractEnvelope
    cycles        ::Int64
end


function Base.string(env::RectangularEnvelope)
    sa = "rectangular pulse of $(env.cycles) cycles"
    return( sa )
end


function Base.show(io::IO, env::RectangularEnvelope)
    sa = string(env);       print(io, sa, "\n")
end


"""
`struct  Pulse.SinSquaredEnvelope  <: Pulse.AbstractEnvelope`   ... to represent a finite sin^2 pulse.

    + cycles      ::Int64     ... Number of cycles of the pulse.
"""
struct   SinSquaredEnvelope        <: Pulse.AbstractEnvelope
    cycles      ::Int64
end


function Base.string(env::SinSquaredEnvelope)
    sa = "sin^2 pulse of $(env.cycles) cycles"
    return( sa )
end


function Base.show(io::IO, env::SinSquaredEnvelope)
    sa = string(env);       print(io, sa, "\n")
end


"""
`struct  Pulse.GaussianEnvelope  <: Pulse.AbstractEnvelope`   ... to represent a (infinite) Gaussian pulse.

    + fwhm        ::Float64     ... FWHM which is often taken as pulse duration
"""
struct   GaussianEnvelope        <: Pulse.AbstractEnvelope
    fwhm          ::Float64
end


function Base.string(env::GaussianEnvelope)
    sa = "Gaussian pulse with pulse duration or FWHM = $(env.fwhm)"
    return( sa )
end


function Base.show(io::IO, env::GaussianEnvelope)
    sa = string(env);       print(io, sa, "\n")
end


"""
`abstract type Pulse.AbstractBeam` 
    ... defines an abstract type to comprise various basic laser pulses that are characterized in terms of their amplitude, 
        frequency, carrier-envelope phase, etc. In general, the basic beam properties are independent of the (pulse) envelope 
        and the polarization properties which are handled and communicated separately (to and within the program).

    + PlaneWaveBeam            ... to represent a plane-wave beam.
    + BesselBeam               ... to represent a Bessel beam (not yet).
"""
abstract type  AbstractBeam  end


"""
`struct  Pulse.PlaneWaveBeam  <: AbstractBeam`   
    ... to represent a plane-wave beam with given (real) amplitude, frequency and carrier-envelope phase.

    + A0            ::Float64            ... (Constant) peak amplitude of the VECTOR POTENTIAL of the light pulse [a.u.];
                                             the peak electric field is E0 = omega * A0.
    + omega         ::Float64            ... Central frequency. 
    + cep           ::Float64            ... Carrier-envelope phase. 
"""
struct   PlaneWaveBeam  <: AbstractBeam
    A0              ::Float64
    omega           ::Float64
    cep             ::Float64
end


"""
`Pulse.PlaneWaveBeam()`  ... constructor for an `empty` instance of Pulse.PlaneWaveBeam().
        A `planeWaveBeam::Pulse.PlaneWaveBeam` is returned.
"""
function PlaneWaveBeam()
    PlaneWaveBeam( 0., 0., 0. )
end


function Base.string(beam::PlaneWaveBeam)
    sa = "Plane-wave beam/pulse with amplitude A0=$(beam.A0), frequency omega=$(beam.omega) a.u. and carrier-envelope phase cep=$(beam.cep)"
    return( sa )
end


function Base.show(io::IO, beam::PlaneWaveBeam)
    sa = string(beam);       print(io, sa, "\n")
end


"""
`abstract type Pulse.AbstractPulseParameter` 
    ... defines an abstract type to deal with the (experimental) specification of light pulses of type Pulse.GeneratedPulse.
        These (experimental) GeneratedPulse's are always converted into (computational) Gaussian, SinSquared, ... pulses
        before they are used in Liouville time-evolutions and simulations. These parameters are usually defined as singletons
        but can provide also a few additional parameters (like the ellipticity of elliptical-polarized pulse).
        The list of these parameters can be readily extended, whereas the conversion from the GeneratedPulse's to the 
        computational pulses is usually nontrivial and need to be done step-by-step.

    + GaussianShape            ... to represent a Gaussian-shaped pulse with a given width.
    + SinSquaredShape          ... to represent a sin^2-shaped pulse of given period (a.u.).
    + LinearPolarized          ... to represent a linearly-polarized pulse.
    + EllipticalPolarized      ... to represent a elliptically-polarized pulse with given ellipticity.
    + LeftCircular             ... to represent a left-circular polarized pulse.
    + RightCircular            ... to represent a right-circular polarized pulse.
"""
abstract type  AbstractPulseParameter  end
struct   GaussianShape          <:  Pulse.AbstractPulseParameter   end
struct   SinSquaredShape        <:  Pulse.AbstractPulseParameter   end
struct   LinearPolarized        <:  Pulse.AbstractPulseParameter   end
struct   EllipticalPolarized    <:  Pulse.AbstractPulseParameter   end
struct   LeftCircular           <:  Pulse.AbstractPulseParameter   end
struct   RightCircular          <:  Pulse.AbstractPulseParameter   end


"""
`abstract type Pulse.AbstractPulse` 
    ... defines an abstract type to comprise different full laser pulses that are characterized in terms of their amplitude, 
        frequency, carrier-envelope phase, polarization as well their occurrence time (with regard to a reference time refTime).
        Here, we shall distinguish between an GeneratedPulse that is specified in terms of experimentally accessible parameters
        and specifications as well as various pulses (Gaussian, ...) that are used in computations. Each GeneratedPulse need
        first to be converted into the internal (computational) format before it can be applied in simulations.

    + FelPulse                 ... to represent an FEL pulse in experimentally simple terms and parameters.
    + GeneratedPulse           ... to represent a pulse in experimentally accessible terms and parameters.
    + Gaussian                 ... to represent a Gaussian pulse
    + SinSquared               ... to represent a SinSquared pulse
"""
abstract type  AbstractPulse  end


"""
`struct  Pulse.FelPulse   <:  Pulse.AbstractPulse`  
    ... defines an FEL pulse with experimentally accessible properties; these pulses need first to the converted into a 
        proper computational pulse before they can be utilized in Liouville time evolutions.

    + shape            ::String        ... Shape (GaussianSimplified) of the pulse.
    + omega            ::Float64       ... Central frequency [eV] of the em pulse.
    + intensity        ::Float64       ... Peak intensity [W/cm^2] of the pulse.
    + fwhm             ::Float64       ... full-width-half-maximum in time [fs] of pulse. 
    + timeDelay        ::Float64       ... Propagation time [fs] of the pulse before its peak arrives at the atomic target.
    + energySpread     ::Float64       ... Energy spread [eV] of the em pulse.
"""
struct FelPulse   <:  Pulse.AbstractPulse
    shape              ::String
    omega              ::Float64 
    intensity          ::Float64 
    fwhm               ::Float64 
    timeDelay          ::Float64
    energySpread       ::Float64
end 


"""
`Pulse.FelPulse()`  ... constructor for an `empty` instance of Pulse.FelPulse().
        A `felPulse::Pulse.FelPulse` is returned.
"""
function FelPulse()
    FelPulse( "NoShape", 0., 0., 0., 0., 0. )
end


function Base.show(io::IO, pulse::Pulse.FelPulse) 
    println(io, "shape:         $(pulse.shape)  ")
    println(io, "omega:         $(pulse.omega)  ")
    println(io, "intensity:     $(pulse.intensity)  ")
    println(io, "fwhm:          $(pulse.fwhm)       ")
    println(io, "timeDelay:     $(pulse.timeDelay)  ")
    println(io, "energySpread:  $(pulse.energySpread)  ")
end


"""
`struct  Pulse.GeneratedPulse   <:  Pulse.AbstractPulse`  
    ... defines a (full) GeneratedPulse light pulse in terms of experimentally accessible parameters, keywords, etc.

    + propagation      ::SolidAngle                     ... Propagation direction of the pulse as described by the unit vector u = u(Omega).
    + omega            ::Float64                        ... Central frequency of the em pulse (in atomic units)
    + intensity        ::Float64                        ... Peak intensity of the em pulse (in W/cm^2).
    + timeDelay        ::Float64                        
        ... Initial time-delay with regard to the reference time (a.u.); the detailed meaning of this time-delay depends
            on the shape of the pulse.
    + multipoles       ::Array{EmMultipole,1}           ... Multipoles of the em field to be included in the description of the light field.
    + shape            ::Pulse.AbstractPulseParameter   ... to characterize the shape/envelope of the light pulse.
    + polarization     ::Pulse.AbstractPulseParameter   ... to characterize the polarization of the light pulse.
"""
struct GeneratedPulse   <:  Pulse.AbstractPulse
    propagation        ::SolidAngle 
    omega              ::Float64 
    intensity          ::Float64 
    timeDelay          ::Float64
    multipoles         ::Array{EmMultipole,1}
    shape              ::Pulse.AbstractPulseParameter 
    polarization       ::Pulse.AbstractPulseParameter
end 


"""
`Pulse.GeneratedPulse()`  ... constructor for an `empty` instance of Pulse.GeneratedPulse().
        A `generatedPulse::Pulse.GeneratedPulse` is returned.
"""
function GeneratedPulse()
    # `Pulse.GaussianShape` and `Pulse.LinearPolarized` stood here as TYPES where the two AbstractPulseParameter
    # fields want instances, so this raised `MethodError: Cannot convert an object of type Type{GaussianShape}`.
    # Both are marker structs whose `()` form exists, and both are the intended defaults;  only the brackets were
    # missing.  Nothing calls this constructor, so no computed number depends on it.
    GeneratedPulse( SolidAngle(0., 0.), 0., 0., 0., EmMultipole[], Pulse.GaussianShape(), Pulse.LinearPolarized()  )
end


function Base.show(io::IO, pulse::Pulse.GeneratedPulse) 
    println(io, "propagation:        $(pulse.propagation)  ")
    println(io, "omega:              $(pulse.omega)  ")
    println(io, "intensity:          $(pulse.intensity)  ")
    println(io, "timeDelay:          $(pulse.timeDelay)  ")
    println(io, "multipoles:         $(pulse.multipoles)  ")
    println(io, "shape:              $(pulse.shape)  ")
    println(io, "polarization:       $(pulse.polarization)  ")
end


"""
`struct  Pulse.Gaussian   <:  Pulse.AbstractPulse`  
    ... defines a (full) Gaussian light pulse with well-defined frequency, carrier-envelope phase, polarization as well their 
        occurrence time (with regard to a reference time refTime).

    + propagation      ::SolidAngle                 ... Propagation direction of the pulse as described by the unit vector u = u(Omega).
    + omega            ::Float64                    ... Central frequency of the em pulse.
    + timeDelay        ::Float64                    ... Initial time-delay of the peak center with regard to the reference time (a.u.).
    + multipoles       ::Array{EmMultipole,1}       ... Multipoles of the em field to be included in the description of the light field.
    + envelope         ::Pulse.GaussianEnvelope     ... Gaussian envelope (function) of the light pulse.
    + polarization     ::Pulse.AbstractPolarization ... Polarization of the light pulse with typically well-defined 
                                                        g_+1 and g_-1 coefficients; not yet.
"""
struct Gaussian   <:  Pulse.AbstractPulse
    propagation        ::SolidAngle 
    omega              ::Float64 
    timeDelay          ::Float64 
    multipoles         ::Array{EmMultipole,1}
    envelope           ::Pulse.GaussianEnvelope
    # polarization     ::Pulse.AbstractPolarization
end 


"""
`Pulse.Gaussian()`  ... constructor for an `empty` instance of Pulse.Gaussian().
        A `gaussian::Pulse.Gaussian` is returned.
"""
function Gaussian()
    Gaussian( SolidAngle(0., 0.), 0., 0., EmMultipole[], Pulse.GaussianEnvelope(0.)  )
end


function Base.show(io::IO, pulse::Pulse.Gaussian) 
    println(io, "propagation:        $(pulse.propagation)  ")
    println(io, "omega:              $(pulse.omega)  ")
    println(io, "timeDelay:          $(pulse.timeDelay)  ")
    println(io, "multipoles:         $(pulse.multipoles)  ")
    println(io, "envelope:           $(pulse.envelope)  ")
end


"""
`struct  Pulse.GaussianSimplified   <:  Pulse.AbstractPulse`  
    ... defines a full but simplified and linearly-polarized Gaussian light pulse with well-defined frequency, 
        peak amplitude, fwhm as well as energy spread, such as they occur at FEL sources. These simplified pulses 
        always propagate along the z-axis and are polarized along the x-axis. The full pulse is internal 
        restricted to 5*fwhm.

    + omega            ::Float64       ... Central frequency (a.u.) of the em pulse.
    + A0               ::Float64       ... peak amplitude of the VECTOR POTENTIAL of the pulse [a.u.]; the peak electric
                                           field is E0 = omega * A0.
    + fwhm             ::Float64       ... full-width-half-maximum in time (a.u.) of the Gaussian pulse. 
    + timeDelay        ::Float64       ... Propagation time (a.u.) of the pulse before its peak arrives at the atomic target.
    + energySpread     ::Float64       ... Energy spread (a.u.) of the em pulse.
"""
struct GaussianSimplified   <:  Pulse.AbstractPulse
    omega              ::Float64 
    A0                 ::Float64 
    fwhm               ::Float64 
    timeDelay          ::Float64
    energySpread       ::Float64
end 


"""
`Pulse.GaussianSimplified()`  ... constructor for an `empty` instance of Pulse.GaussianSimplified().
        A `gaussianSimplified::Pulse.GaussianSimplified` is returned.
"""
function GaussianSimplified()
    # THE TYPE HERE WAS `Gaussian` UNTIL 07-Nov-2026, and unlike the sibling slip in
    # `Basics.LinearMesh` this one could never construct: `GaussianSimplified` has five Float64
    # fields while `Gaussian`'s first, fourth and fifth are a SolidAngle, an Array{EmMultipole,1}
    # and a GaussianEnvelope, so the call raised `MethodError: Cannot convert an object of type
    # Float64 to an object of type SolidAngle`.  Nothing called it, so no number moves.
    GaussianSimplified( 0., 0., 0., 0., 0.)
end


function Base.show(io::IO, pulse::Pulse.GaussianSimplified) 
    println(io, "omega:         $(pulse.omega)  ")
    println(io, "A0:            $(pulse.A0)  ")
    println(io, "fwhm:          $(pulse.fwhm)  ")
    println(io, "timeDelay:     $(pulse.timeDelay)  ")
    println(io, "energySpread:  $(pulse.energySpread)  ")
end


"""
`struct  Pulse.PartiallyCoherent   <:  Pulse.AbstractPulse`
    ... defines a linearly-polarized pulse whose DURATION and BANDWIDTH are independent, as they are at a SASE free-electron
        laser. Like `Pulse.GaussianSimplified` it propagates along z, is polarized along x, and is truncated at 5 fwhm; unlike
        it, its slowly-varying envelope is COMPLEX, because a pulse wider in frequency than its own duration allows cannot be
        described by a real envelope at all.

        WHY A SECOND TYPE RATHER THAN A FIELD ON THE FIRST ONE. `Pulse.GaussianSimplified` already carries an `energySpread`,
        and until 11-Dec-2026 every consumer ignored it: `Liouville.pulseEnvelope` returns omega*A0*exp(-4 ln2 (t/fwhm)^2) and
        reads no bandwidth. That is not a field one may simply start reading, because the bandwidth a Gaussian envelope implies
        is FIXED by its duration -- B_TL = 4 sqrt(2) ln2 / fwhm, the width of the transform of that very envelope -- so a
        larger value is not a parameter of a Gaussian pulse but a different pulse. What it needs in addition is a REALIZATION,
        and a realization is a property of the pulse rather than of the evolution; it is therefore stored here.

        WHY NOT A CHIRP, WHICH IS THE OTHER WAY TO EXCEED THE TRANSFORM LIMIT. A linear chirp gives a pulse of duration fwhm
        the required bandwidth while keeping it deterministic, and it was the first design tried. It does not describe a SASE
        pulse, and the difference is not cosmetic: a chirp ORDERS the frequencies in time, so two components separated by
        `dE` arrive `dE * fwhm / B` apart. For the neon stimulated-Raman case -- 8.5 fs, 8.5 eV, two photons 18.6 eV apart --
        that is 18.6 fs against a resonance that lives 2.5 fs, and the measured second-order Raman yield comes out 28 orders
        of magnitude below the partially-coherent one at the same duration, bandwidth and energy. What a two-photon process
        needs is bandwidth delivered SIMULTANEOUSLY, i.e. within one coherence time, and that is exactly what a chirp does not
        provide and what the mode decomposition below does.

        WHAT THE MODES ARE. The envelope is

            E(t) = omega * A0 * exp(-4 ln2 ((t-t0)/fwhm)^2) * sum_k c_k exp(-i d_k (t-t0))

        with `d_k` a comb of offsets from the carrier and `c_k` one complex amplitude per mode, drawn once and then kept. The
        amplitudes are normalized so that the ensemble mean of |sum_k c_k exp(...)|^2 is one, which makes the PEAK INTENSITY
        the one that was asked for ON AVERAGE while leaving the shot-to-shot fluctuation that a chaotic source really has.
        `Pulse.buildPartiallyCoherent` draws them; a different `seed` is a different shot of the same source, and averaging an
        observable over shots is the caller's job, not this type's.

    + omega            ::Float64                 ... Central frequency (a.u.) of the em pulse.
    + A0               ::Float64                 ... peak amplitude of the VECTOR POTENTIAL (a.u.); the peak electric field
                                                     is E0 = omega * A0, as for `Pulse.GaussianSimplified`.
    + fwhm             ::Float64                 ... full-width-half-maximum in time (a.u.) of the Gaussian ENVELOPE.
    + timeDelay        ::Float64                 ... Propagation time (a.u.) before the peak arrives at the atomic target.
    + energySpread     ::Float64                 ... total spectral full-width-half-maximum (a.u.); must not be below the
                                                     transform limit 4 sqrt(2) ln2 / fwhm of the envelope itself.
    + modeOffsets      ::Array{Float64,1}        ... the mode frequencies relative to `omega` (a.u.).
    + modeAmplitudes   ::Array{ComplexF64,1}     ... one complex amplitude per mode: THIS realization, one per entry of
                                                     `modeOffsets`.
"""
struct PartiallyCoherent   <:  Pulse.AbstractPulse
    omega              ::Float64
    A0                 ::Float64
    fwhm               ::Float64
    timeDelay          ::Float64
    energySpread       ::Float64
    modeOffsets        ::Array{Float64,1}
    modeAmplitudes     ::Array{ComplexF64,1}
end


"""
`Pulse.PartiallyCoherent()`  ... constructor for an `empty` instance of Pulse.PartiallyCoherent().
        A `pulse::Pulse.PartiallyCoherent` is returned.
"""
function PartiallyCoherent()
    PartiallyCoherent( 0., 0., 0., 0., 0., Float64[], ComplexF64[] )
end


function Base.show(io::IO, pulse::Pulse.PartiallyCoherent)
    println(io, "omega:          $(pulse.omega)  ")
    println(io, "A0:             $(pulse.A0)  ")
    println(io, "fwhm:           $(pulse.fwhm)  ")
    println(io, "timeDelay:      $(pulse.timeDelay)  ")
    println(io, "energySpread:   $(pulse.energySpread)  ")
    println(io, "modes:          $(length(pulse.modeOffsets)) mode(s) over "                                              *
                "$(isempty(pulse.modeOffsets) ? 0. : pulse.modeOffsets[end] - pulse.modeOffsets[1]) a.u.  ")
end


"""
`Pulse.transformLimit(fwhm::Float64)`
    ... gives the spectral full-width-half-maximum (same units as 1/`fwhm`, i.e. a.u. of energy for a `fwhm` in a.u. of time)
        of a pulse whose FIELD envelope is exp(-4 ln2 (t/fwhm)^2) -- the envelope `Pulse.GaussianSimplified` and
        `Pulse.PartiallyCoherent` both carry. A `bandwidth::Float64` is returned.

        THE CONSTANT IS 4 sqrt(2) ln2 AND NOT 4 ln2, AND THE SQUARE ROOT OF TWO IS THE CONVENTION, NOT AN ERROR. The textbook
        time-bandwidth product 4 ln2 relates two INTENSITY widths, while `fwhm` here is the width of the FIELD envelope -- the
        existing envelope is 1/2 at t = fwhm/2 by construction -- so the intensity is narrower by sqrt(2) and the spectrum
        correspondingly wider. Whether `fwhm` SHOULD mean the field or the intensity width is a separate question that this
        method deliberately does not settle: it reports the limit of the envelope that is actually implemented.
"""
function transformLimit(fwhm::Float64)
    fwhm > 0.  ||  error("Pulse.transformLimit(): fwhm = $fwhm must be positive.")

    return( 4 * sqrt(2.) * log(2.) / fwhm )
end


"""
`Pulse.buildPartiallyCoherent(omega::Float64, A0::Float64, fwhm::Float64, timeDelay::Float64, energySpread::Float64;
                              seed::Int64=0, modesPerLimit::Int64=8, extent::Float64=1.5)`
    ... draws ONE realization of a partially coherent pulse, all arguments in atomic units, and returns it as a
        `pulse::Pulse.PartiallyCoherent`. `seed` selects the shot and makes it reproducible; `modesPerLimit` fixes how finely
        the mode comb is spaced relative to the transform limit, and `extent` how far it reaches in units of the excess
        bandwidth.

        THE SPACING IS SET BY THE TIME WINDOW AND NOT BY TASTE, which is what `modesPerLimit` really controls. A comb of
        spacing `ds` repeats itself after 2 pi / ds, so a spacing chosen for the spectrum alone will hand the same field back
        twice inside a window the pulse still occupies. The envelope is truncated at 5 fwhm, a window of 10 fwhm, so the
        period must exceed that: the default spacing is 2 pi / (12 fwhm), which is the transform limit divided by
        12 / (4 sqrt 2 ln2 / 2 pi) ~ 8, hence the name.

        THE EXCESS IS TAKEN IN QUADRATURE because the mean spectral density is the transform of the envelope convolved with
        the mode power spectrum, and two Gaussians convolve by adding their widths in quadrature. So the modes carry
        sqrt(energySpread^2 - transformLimit(fwhm)^2) and a pulse asked for exactly its own transform limit comes back with a
        single mode at zero offset -- i.e. identical to `Pulse.GaussianSimplified`, which is the behaviour that makes the two
        types continuous with one another.
"""
function buildPartiallyCoherent(omega::Float64, A0::Float64, fwhm::Float64, timeDelay::Float64, energySpread::Float64;
                                seed::Int64=0, modesPerLimit::Int64=8, extent::Float64=1.5)
    bLimit = Pulse.transformLimit(fwhm)
    energySpread >= bLimit  ||
        error("Pulse.buildPartiallyCoherent(): the requested energySpread = $energySpread a.u. is BELOW the transform limit "  *
              "$bLimit a.u. of an envelope of fwhm = $fwhm a.u. No pulse has both. Either widen the spread or shorten the "    *
              "pulse; a spread equal to the limit gives the transform-limited Gaussian itself.")
    bExcess = sqrt( max(0., energySpread^2 - bLimit^2) )
    if  bExcess <= 0.
        return( PartiallyCoherent(omega, A0, fwhm, timeDelay, energySpread, [0.], ComplexF64[1.0 + 0.0im]) )
    end
    #
    spacing = 2 * pi / (modesPerLimit * 1.5 * fwhm)
    nHalf   = max(1, ceil(Int64, extent * bExcess / spacing))
    offsets = [ k * spacing  for k = -nHalf:nHalf ]
    weights = [ exp( -4 * log(2.) * (d/bExcess)^2 )  for d in offsets ]
    weights = weights ./ sum(weights)
    state   = UInt64(seed) * 0x2545F4914F6CDD1D + 0x9E3779B97F4A7C15
    amps    = ComplexF64[]
    for  k = 1:length(offsets)
        state, g1, g2 = Pulse.standardNormalPair(state)
        push!(amps, sqrt(weights[k]/2) * (g1 + im*g2))
    end

    return( PartiallyCoherent(omega, A0, fwhm, timeDelay, energySpread, offsets, amps) )
end


"""
`Pulse.splitMix64(state::UInt64)`
    ... advances the SplitMix64 generator by one step and returns the pair `(state, value)` -- the new state and the 64-bit
        output drawn from the old one.

        WHY A GENERATOR IS WRITTEN OUT HERE RATHER THAN TAKEN FROM `Random`. A `Pulse.PartiallyCoherent` STORES its
        realization and is meant to be reproducible from its seed indefinitely, and the stream of Julia's own default
        generator carries no such promise across versions of the language. Ten lines that will give the same pulse in ten
        years are worth more here than a library call, and they also keep `Random` out of the package's dependencies.
"""
function splitMix64(state::UInt64)
    state = state + 0x9E3779B97F4A7C15
    z     = state
    z     = (z ⊻ (z >> 30)) * 0xBF58476D1CE4E5B9
    z     = (z ⊻ (z >> 27)) * 0x94D049BB133111EB

    return( state, z ⊻ (z >> 31) )
end


"""
`Pulse.standardNormalPair(state::UInt64)`
    ... draws two independent standard normal deviates by the Box-Muller transform and returns the triple
        `(state, g1, g2)` -- the advanced generator state and the two deviates, each of zero mean and unit variance.
"""
function standardNormalPair(state::UInt64)
    state, z1 = Pulse.splitMix64(state)
    state, z2 = Pulse.splitMix64(state)
    u1 = max( (z1 >> 11) * 2.0^-53, 2.0^-53 )
    u2 = (z2 >> 11) * 2.0^-53
    r  = sqrt(-2 * log(u1))

    return( state, r * cos(2*pi*u2), r * sin(2*pi*u2) )
end


"""
`struct  Pulse.SinSquared   <:  Pulse.AbstractPulse`  
    ... defines a (full) sin^2 light pulse with well-defined frequency, carrier-envelope phase, polarization as well their 
        occurrence time (with regard to a reference time refTime).

    + propagation      ::SolidAngle                 ... Propagation direction of the pulse as described by the unit vector u = u(Omega).
    + omega            ::Float64                    ... Central frequency of the em pulse.
    + timeDelay        ::Float64                    ... Initial time-delay of the peak center with regard to the reference time (a.u.).
    + multipoles       ::Array{EmMultipole,1}       ... Multipoles of the em field to be included in the description of the light field.
    + envelope         ::Pulse.SinSquaredEnvelope   ... Gaussian envelope (function) of the light pulse.
    + polarization     ::Pulse.AbstractPolarization ... Polarization of the light pulse with typically well-defined 
                                                        g_+1 and g_-1 coefficients; not yet.
"""
struct SinSquared   <:  Pulse.AbstractPulse
    propagation        ::SolidAngle 
    omega              ::Float64 
    timeDelay          ::Float64 
    multipoles         ::Array{EmMultipole,1}
    envelope           ::Pulse.SinSquaredEnvelope
    # polarization     ::Pulse.AbstractPolarization
end 


"""
`Pulse.SinSquared()`  ... constructor for an `empty` instance of Pulse.SinSquared().
        A `sinSquared::Pulse.SinSquared` is returned.
"""
function SinSquared()
    SinSquared( SolidAngle(0., 0.), 0., 0., EmMultipole[], Pulse.SinSquaredEnvelope(0.)  )
end


function Base.show(io::IO, pulse::Pulse.SinSquared) 
    println(io, "propagation:        $(pulse.propagation)  ")
    println(io, "omega:              $(pulse.omega)  ")
    println(io, "timeDelay:          $(pulse.timeDelay)  ")
    println(io, "multipoles:         $(pulse.multipoles)  ")
    println(io, "envelope:           $(pulse.envelope)  ")
end


###################################################################################################################
###################################################################################################################
###################################################################################################################



"""
`Pulse.computeFieldAmplitude(intensity::Float64, omega::Float64)`  
    ... computes A0 = sqrt(intensity) / omega from the given (maximum) intensity [in a.u.] and the central frequency
        [in a.u.] of the light field. An `A0::Float64` is returned, in atomic units.

        WHAT IS RETURNED IS THE VECTOR POTENTIAL AND NOT THE ELECTRIC FIELD, which the name invites a reader to assume. The
        peak electric field of the same pulse is E0 = omega * A0, so a caller that needs a dipole coupling -d.E needs E0 and
        must multiply. The convention is fixed by the rest of this module rather than by this docstring: every ponderomotive
        energy here is written Up = A0^2/4, which holds for A0 = E0/omega only, so the strong-field machinery is consistent
        with what is returned. Only the reading of the name goes wrong, and it did on 06-Dec-2026 in a Liouville field-regime
        report that fed this method a W/cm^2 number and then used the result as a field.

        THE INTENSITY IS EXPECTED IN ATOMIC UNITS, NOT IN W/cm^2. `Defaults.convertUnits("intensity: from W/cm^2 to atomic",
        ...)` is the conversion an experimental number needs first; `Pulse.convertPulse` does exactly that before calling here.

        THE FACTOR sqrt(8pi*alpha) THAT STOOD HERE UNTIL 07-Dec-2026 WAS A UNITS MISMATCH AND NOT A CONVENTION, and the
        measurement that settles it is worth keeping, because the two numbers involved are both real and both quotable.
        The atomic unit of energy flux is E_h/(a0^2 * t_au) = 6.436410e15 W/cm^2, while the intensity at which the field
        reaches one atomic unit, I = c eps0 E0^2 / 2, is 3.509446e16 W/cm^2 -- which is
        `Defaults.CONVERT_INTENSITY_AU_TO_W_CM2` to seven digits. Their ratio is 5.452489 = 1/(8pi*alpha) EXACTLY, and that
        is not a coincidence: it is the very factor this method used to carry. So `sqrt(8pi*alpha*I)` is the correct
        Gaussian-cgs expression for I in FLUX units, `sqrt(I)` is the correct expression for I in units of
        `CONVERT_INTENSITY_AU_TO_W_CM2`, and both give E0 = 0.998653 at 3.5e16 W/cm^2. The old form applied the first
        expression to an intensity normalised for the second and so returned 0.427678, low by sqrt(8pi*alpha) = 0.428255.

        THE PACKAGE NOW CARRIES ONE RELATION AND ONE CONSTANT, on the maintainer's decision of 07-Dec-2026:
        I[a.u.] = E0[a.u.]^2 against `CONVERT_INTENSITY_AU_TO_W_CM2`, which is the standard strong-field relation
        I[W/cm^2] = 3.50945e16 * E0[a.u.]^2 and is what `Empirical.electricFieldFromIntensity` already stated and used.
        `Empirical` is therefore unchanged. What moved is everything that reached a field through this method: the field is
        larger by 1/sqrt(8pi*alpha) = 2.33505, the strong-field branches of `examples/example-Ib.jl`, `-Ic.jl` and `-Id.jl`
        move with it (none of them is dated), and the closed form asserted in `TestFrames.testModule_Pulse` was changed
        deliberately alongside. Do NOT reintroduce a second intensity unit for the Gaussian form; one constant was the
        point of the decision.
"""
function computeFieldAmplitude(intensity::Float64, omega::Float64)
    intensity >= 0.  ||  error("Pulse.computeFieldAmplitude(): a NEGATIVE intensity = $intensity was given. The square root "  *
                               "below would raise a bare DomainError that says nothing about where the number came from.")
    omega > 0.       ||  error("Pulse.computeFieldAmplitude(): omega = $omega must be positive, since A0 = E0/omega is not "  *
                               "defined at a vanishing frequency.")
    wa = sqrt(intensity) / omega

    return( wa )
end


"""
`Pulse.convertPulse(expPulse::Pulse.FelPulse; seed::Int64=0)`  
    ... converts the experimentally specified FEL pulse -- frequency and energy spread in eV, peak intensity in W/cm^2, fwhm
        and time delay in fs -- into a proper computational pulse in atomic units that can be utilized for the Liouville time
        evolution. A `compPulse::Pulse.AbstractPulse` is returned: a `Pulse.GaussianSimplified` for the shape of that name
        and a `Pulse.PartiallyCoherent` for the shape "PartiallyCoherent".

        THE PEAK INTENSITY BECOMES AN AMPLITUDE HERE, WHICH UNTIL 07-Dec-2026 IT DID NOT. The `A0` field of every computational
        pulse is an amplitude (see `Pulse.computeFieldAmplitude`), and this method used to assign it the intensity converted
        to atomic units and nothing more -- so a pulse built from experimental parameters carried an intensity in the field
        every consumer reads as a vector potential. Measured at the parameters of `examples/example-La.jl`, 3.5e16 W/cm^2 at
        890 eV: it stored 0.997308 where the amplitude is 1.307609e-02, a factor of 76.3. Nothing dated used this path, so no
        recorded number moves.

        `seed` IS WHAT MAKES A SHOT AVERAGE REACHABLE FROM THIS ROUTE, and it is ignored by every shape but
        "PartiallyCoherent". A partially coherent pulse is ONE realization of a source, so a single evolution driven by it
        is one shot of the experiment and may sit far from the mean; an expectation value is an average over pulses built
        from DIFFERENT seeds, which is a loop over this keyword. `Pulse.FelPulse` carries no seed field because a seed is
        not an experimental parameter -- the experiment does not choose its noise -- so it enters here instead.
"""
function convertPulse(expPulse::Pulse.FelPulse; seed::Int64=0)
    
    omega        = Defaults.convertUnits("energy: from eV to atomic",        expPulse.omega)
    energySpread = Defaults.convertUnits("energy: from eV to atomic",        expPulse.energySpread)
    intensity    = Defaults.convertUnits("intensity: from W/cm^2 to atomic", expPulse.intensity)
    A0           = Pulse.computeFieldAmplitude(intensity, omega)
    fwhm         = expPulse.fwhm      * 1.0e-15 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    timeDelay    = expPulse.timeDelay * 1.0e-15 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    
    if    expPulse.shape == "GaussianSimplified"
        # A Gaussian envelope's bandwidth is fixed by its duration, so an energySpread that exceeds the transform limit is
        # not a parameter this shape has -- and it was accepted and then ignored by every consumer until 11-Dec-2026.
        bLimit = Pulse.transformLimit(fwhm)
        energySpread <= bLimit * (1 + 1.0e-10)  ||
            error("Pulse.convertPulse(): a GaussianSimplified pulse of fwhm = $(expPulse.fwhm) fs has a transform-limited "  *
                  "bandwidth of $(Defaults.convertUnits("energy: from atomic to eV", bLimit)) eV, and an energySpread of "   *
                  "$(expPulse.energySpread) eV was asked for. A Gaussian envelope cannot carry it: use the shape "           *
                  "\"PartiallyCoherent\", which draws one realization of a source whose duration and bandwidth are "        *
                  "independent. (Until 11-Dec-2026 this value was accepted here and then ignored downstream.)")
        compPulse = Pulse.GaussianSimplified(omega, A0, fwhm, timeDelay, energySpread);
    elseif  expPulse.shape == "PartiallyCoherent"
        compPulse = Pulse.buildPartiallyCoherent(omega, A0, fwhm, timeDelay, energySpread; seed=seed)
    else  error("Unknown pulse shape = $(expPulse.shape) ")
    end 
    
    return( compPulse )
end


"""
`Pulse.pulseShapeIntegral(plus::Bool, envelope::Pulse.InfiniteEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)`  
    ... evaluates the pulse-shape integral F^(orderSFA) [+/-; omega; f^(infinite); A; angles & energies] for an infinite pulse with given 
        parameters; an ntg::Complex{Float64} is retured.
"""
function pulseShapeIntegral(plus::Bool, envelope::Pulse.InfiniteEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)
    if orderSFA == 0
    wa = 0. * im;                            
    phiCep = beam.cep;       a = beam.A0 * sqrt(2*energyp) * sin(thetap) / sqrt(2) / beam.omega;   Up = beam.A0^2 / 4
    lambda = Basics.determinePolarizationLambda(polarization)

    # Compute the summation over the Bessel functions first; start with value for s = 0
    for  s = -10:10
        if  plus   wb = Basics.diracDelta((s-1)*beam.omega + energyp - initialEn + Up, 1.0e-3)
        else       wb = Basics.diracDelta((s+1)*beam.omega + energyp - initialEn + Up, 1.0e-3)       
        end

        if  wb != 0.
            wa = wa + GSL.sf_bessel_Jn(s, a) * exp(im*s * (phiCep - lambda*phip)) * wb
        end
    end
    if  plus   wa = wa * 2pi * beam.A0 * exp(-im*phiCep)
    else       wa = wa * 2pi * beam.A0 * exp(im*phiCep)
    end
end
    
    return( wa )
end


"""
`Pulse.pulseShapeIntegral(plus::Bool, envelope::Pulse.RectangularEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)`  
    ... evaluates the pulse-shape integral F^(orderSFA) [+/-; omega; f^(rectangular); A; angles & energies] for an infinite pulse with given
        parameters; an ntg::Complex{Float64} is retured.
"""
function pulseShapeIntegral(plus::Bool, envelope::Pulse.RectangularEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)
    if orderSFA == 0
    wa = 0. * im;   Tp = 2pi * envelope.cycles / beam.omega
    phiCep = beam.cep;       a = beam.A0 * sqrt(2*energyp) * sin(thetap) / ( sqrt(2) * beam.omega );   Up = beam.A0^2 / 4
    lambda = Basics.determinePolarizationLambda(polarization)
    phaseConstant = phiCep - lambda*phip

    # Compute the summation over the Bessel functions first; start with value for s = 0
    for  s = -20:20
        if  plus   wb = (s-1)*beam.omega + energyp - initialEn + Up
        else       wb = (s+1)*beam.omega + energyp - initialEn + Up       
        end

        if  wb != 0.
            wa = wa + GSL.sf_bessel_Jn(s, a) * exp(im*s * phaseConstant) / wb * ( exp(im*wb*Tp) - 1 )
        end
    end
    if  plus   wa = wa * (-im) * exp(-im * a * sin(phaseConstant)) * beam.A0 * exp(-im*phiCep)
    else       wa = wa * (-im) * exp(-im * a * sin(phaseConstant)) * beam.A0 * exp(im*phiCep)
    end
    end
    
    return( wa )
end


"""
`Pulse.pulseShapeIntegral(plus::Bool, envelope::Pulse.SinSquaredEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)`  
    ... evaluates the pulse-shape integral F^(orderSFA) [+/-; omega; f^(rectangular); A; angles & energies] for a sine-squared pulse with
    given
        parameters; an ntg::Complex{Float64} is retured.
"""
function pulseShapeIntegral(plus::Bool, envelope::Pulse.SinSquaredEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)
    if orderSFA == 0
    wa = 0. * im;   np = envelope.cycles;   Tp = 2pi * np / beam.omega
    omega = beam.omega
    phiCep = beam.cep;
    sinSqrArg = 0.5 * omega / np;
    lambda = Basics.determinePolarizationLambda(polarization)
    
    p = sqrt(2.0*energyp)
    px = p*sin(thetap)*cos(phip)
    py = p*sin(thetap)*sin(phip)
    
    epsilon = 1.0
    if polarization != Basics.RightCircular() && polarization != Basics.LeftCircular()
        epsilon = polarization.ellipticity
    end
    
    A0eps = beam.A0/sqrt(1.0 + epsilon^2)
    
    #Define Gauss-Legendre grid, convergence is typically good for orderGL = 100 * np (time consuming for np > 10); tested up to np = 20
    if  np <= 10     orderGL = 100*np
    else             orderGL = 1000
    end
    gaussLegendre = Radial.GridGL(Radial.GridGaussLegendreFinite(),0.0,Tp,orderGL)
    tgrid = gaussLegendre.t
    weights = gaussLegendre.wt
    
    #Sum over grid and compute Gauss-Legendre sum
    for    j = 1:orderGL
        t = tgrid[j]
        
        #Compute Volkov phase at gridpoint t
        cosIntegral = 0.25 / (omega * (np^2-1)) * (  2*sin(phiCep) + 2 * (np^2-1) * sin(phiCep + omega*t) - np * ( (1+np)*sin( phiCep + (np-1)/np * omega*t ) + (np-1) * sin( phiCep + (np+1)/np * omega*t )  ) )
        
        sinIntegral = 0.25 / (omega * (np^2-1)) * ( -2*cos(phiCep) - 2 * (np^2-1) * cos(phiCep + omega*t) + np * ( (1+np)*cos( phiCep + (np-1)/np * omega*t ) + (np-1) * cos( phiCep + (np+1)/np * omega*t )  ) )
        
        cos2Integral = sin(2*phiCep)/omega * ( -6 - np/(np-1) - np/(np+1) + 8*np/(2*np-1) + 8*np/(2*np+1) )
                        + 12*t + 6/omega * cos(2*omega*t) * sin(2*phiCep) + 6/omega * cos(2*phiCep) * sin(2*omega*t) - 16/omega*np*sin(omega*t/np) + 2/omega*np*sin(2*omega*t/np)
                        - 8*np/(omega*(1+2*np)) * sin(2*phiCep + (2+1/np)*omega*t) + np/(omega*(np-1)) * sin(2*(phiCep + (np-1)/np *omega*t))
                        + np/(omega*(1+np)) * sin(2*(phiCep + (np+1)/np * omega*t)) - 8*np/(omega*(2*np-1))*sin(2*phiCep + (2*np-1)/np * omega*t )
        cos2Integral = cos2Integral / 64
        
        sin2Integral = 12*t + 6/omega * sin(2*phiCep) * ( 1/(1-5*np^2+4*np^4) - cos(2*omega*t) ) - 6/omega * cos(2*phiCep)*sin(2*omega*t)
                        - 16/omega * np * sin(omega*t/np) + 2/omega * np * sin(2*omega*t/np) + 8*np/(omega*(1+2*np)) * sin(2*phiCep + (2+1/np)*omega*t)
                        - np/(omega*(np-1)) * sin(2*(phiCep + (np-1)/np *omega*t )) - np/(omega*(1+np)) * sin(2*(phiCep + (np+1)/np*omega*t)) + 8/omega * np/(2*np-1) * sin(2*phiCep + (2*np-1)/np*omega*t)
        sin2Integral = sin2Integral / 64
        
        SVolkov = energyp*t + A0eps*px*cosIntegral + A0eps*lambda*epsilon*py*sinIntegral + 0.5 * A0eps^2 * ( cos2Integral + epsilon^2 * sin2Integral )
        
        #Compute integrand at gridpoint t
        if  plus    integrand = sin( sinSqrArg * t )^2 * exp( -im * ( ( initialEn + beam.omega ) * t - SVolkov ) )
        else        integrand = sin( sinSqrArg * t )^2 * exp( -im * ( ( initialEn - beam.omega ) * t - SVolkov ) )
        end
        
        #Gauss-Legendre sum
        wa = wa + weights[j] * integrand
    end
    
    #Multiply with global factor
    if  plus    wa = beam.A0 * exp(-im * phiCep) * wa
    else        wa = beam.A0 * exp(im * phiCep) * wa
    end
    end
    
    return( wa )
end    


"""
`Pulse.pulseShapeIntegral(plus::Bool, envelope::Pulse.GaussianEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)`  
    ... evaluates the pulse-shape integral F^(orderSFA) [+/-; omega; f^(rectangular); A; angles & energies] for a gaussian pulse with given 
        parameters; an ntg::Complex{Float64} is retured.
"""
function pulseShapeIntegral(plus::Bool, envelope::Pulse.GaussianEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int )
if orderSFA == 0
    wa = 0. * im;  Tp = envelope.fwhm
    phiCep = beam.cep;   Up = beam.A0^2 / 4
    a1 = 0.25 * Up * sqrt(pi/log(4)) * Tp
    a2 = 0.125 * Tp * sqrt(pi/log(2)) * beam.A0 * sqrt(2*energyp) * sin(thetap) / sqrt(2) * exp( -beam.omega^2 * Tp^2 / log( 65536 ) )
    lambda = Basics.determinePolarizationLambda(polarization)
    phaseConstant = phiCep - lambda*phip
    
    transformFac = Tp/(2*sqrt(log(2))) #factor from (linear) variable transformation tau -> t in order to allow Gauss-Hermite integration ( weight function e^(-t^2) )
    
    #Define Gauss-Hermite grid, convergence is typically good for orderGH = 10000
    orderGH = 10000
    gaussHermite = Radial.GridGH(orderGH)
    tgrid = gaussHermite.t
    weights = gaussHermite.wt
    
    #Sum over grid and compute Gauss-Legendre sum
    for    j = 1:orderGH
        t = transformFac * tgrid[j]
        
        #Compute Volkov phase at gridpoint t
        SVolkov = energyp * t + a1 * erf(2 * sqrt(log(4)) * t/Tp) 
                    + a2 * ( exp( -im*phaseConstant ) * erf( (im*Tp^2*beam.omega + 8*log(2)*t)/(4*Tp*sqrt(log(2))) )
                                - exp( im*phaseConstant ) * erf( (im*Tp^2*beam.omega - 8*log(2)*t)/(4*Tp*sqrt(log(2))) ) )
        
        #Compute integrand at gridpoint t
        if  plus    integrand = exp( -im * ( ( initialEn + beam.omega ) * t - SVolkov ) )
        else        integrand = exp( -im * ( ( initialEn - beam.omega ) * t - SVolkov ) )
        end
        
        #Gauss-Hermite sum
        wa = wa + weights[j] * integrand
    end
    
    #Multiply with global factor
    if  plus    wa = transformFac * beam.A0 * exp(-im * phiCep) * wa
    else        wa = transformFac * beam.A0 * exp(im * phiCep) * wa
    end
end
    
    return( wa )
end  


"""
`Pulse.pulseShapeIntegral(plus::Bool, envelope::Pulse.GaussianEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderGH::Int64, orderSFA::Int)`  
    ... evaluates the pulse-shape integral F^(orderSFA) [+/-; omega; f^(rectangular); A; angles & energies] for a gaussian pulse with given 
        parameters; an ntg::Complex{Float64} is retured.
"""
function pulseShapeIntegral(plus::Bool, envelope::Pulse.GaussianEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderGH::Int64, orderSFA::Int)
    if orderSFA == 0
    wa = 0. * im;  Tp = envelope.fwhm
    phiCep = beam.cep;   Up = beam.A0^2 / 4
    a1 = 0.25 * Up * sqrt(pi/log(4)) * Tp
    a2 = 0.125 * Tp * sqrt(pi/log(2)) * beam.A0 * sqrt(2*energyp) * sin(thetap) / sqrt(2) * exp( -beam.omega^2 * Tp^2 / log( 65536 ) )
    lambda = Basics.determinePolarizationLambda(polarization)
    phaseConstant = phiCep - lambda*phip
    
    transformFac = Tp/(2*sqrt(log(2))) #factor from (linear) variable transformation tau -> t in order to allow Gauss-Hermite integration ( weight function e^(-t^2) )
    
    gaussHermite = Radial.GridGH(orderGH)
    tgrid = gaussHermite.t
    weights = gaussHermite.wt
    
    #Sum over grid and compute Gauss-Legendre sum
    for    j = 1:orderGH
        t = transformFac * tgrid[j]
        
        #Compute Volkov phase at gridpoint t
        SVolkov = energyp * t + a1 * erf(2 * sqrt(log(4)) * t/Tp) 
                    + a2 * ( exp( -im*phaseConstant ) * erf( (im*Tp^2*beam.omega + 8*log(2)*t)/(4*Tp*sqrt(log(2))) )
                                - exp( im*phaseConstant ) * erf( (im*Tp^2*beam.omega - 8*log(2)*t)/(4*Tp*sqrt(log(2))) ) )
        
        #Compute integrand at gridpoint t
        if  plus    integrand = exp( -im * ( ( initialEn + beam.omega ) * t - SVolkov ) )
        else        integrand = exp( -im * ( ( initialEn - beam.omega ) * t - SVolkov ) )
        end
        
        #Gauss-Hermite sum
        wa = wa + weights[j] * integrand
    end
    
    #Multiply with global factor
    if  plus    wa = transformFac * beam.A0 * exp(-im * phiCep) * wa
    else        wa = transformFac * beam.A0 * exp(im * phiCep) * wa
    end
end
    
    return( wa )
end  


"""
`Pulse.pulseShapeQuadIntegral(envelope::Pulse.InfiniteEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                    thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)`  
    ... evaluates the pulse-shape integral F^(orderSFA)_2[f^(infinite); A; angles & energies] for an infinite pulse with given 
        parameters; an ntg::Complex{Float64} is retured.
"""
function pulseShapeQuadIntegral(envelope::Pulse.InfiniteEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                    thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)
if orderSFA == 0
    wa = 0. * im;                            
    phiCep = beam.cep;       a = beam.A0 * sqrt(2*energyp) * sin(thetap) / sqrt(2) / beam.omega;   Up = beam.A0^2 / 4
    lambda = Basics.determinePolarizationLambda(polarization)

    # Compute the summation over the Bessel functions first; start with value for s = 0
    for  s = -10:10
        wb = Basics.diracDelta(s*beam.omega + energyp - initialEn + Up, 1.0e-3)

        if  wb != 0.    wa = wa + GSL.sf_bessel_Jn(s, a) * exp(im*s * (phiCep - lambda*phip)) * wb     
        end
    end
    wa = wa * 4pi * Up
end
return( wa )
end


"""
`Pulse.pulseShapeQuadIntegral(envelope::Pulse.RectangularEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                    thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)`  
    ... evaluates the pulse-shape integral F^(orderSFA)_2[f^(infinite); A; angles & energies]  for a rectangular pulse with given 
        parameters; an ntg::Complex{Float64} is retured.
"""
function pulseShapeQuadIntegral(envelope::Pulse.RectangularEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                    thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)
    if orderSFA == 0
    wa = 0. * im;   Tp = 2pi * envelope.cycles / beam.omega
    phiCep = beam.cep;       a = beam.A0 * sqrt(2*energyp) * sin(thetap) / sqrt(2) / beam.omega;   Up = beam.A0^2 / 4
    lambda = Basics.determinePolarizationLambda(polarization)
    phaseConstant = phiCep - lambda*phip

    # Compute the summation over the Bessel functions first; start with value for s = 0
    for  s = -20:20
        wb = s*beam.omega + energyp - initialEn + Up

        if  wb != 0.    wa = wa + GSL.sf_bessel_Jn(s, a) * exp(im*s * phaseConstant) / wb * ( exp(im*wb*Tp) - 1 )   
        end
    end
    wa = wa * (-im) * 2 * Up * exp(-im * a * sin(phaseConstant))
    end
    
    return( wa )
end


"""
`Pulse.pulseShapeQuadIntegral(envelope::Pulse.SinSquaredEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                    thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)`  
    ... evaluates the pulse-shape integral F^(orderSFA)_2[f^(infinite); A; angles & energies] for a sine-squared pulse with given 
        parameters; an ntg::Complex{Float64} is retured.
"""
function pulseShapeQuadIntegral(envelope::Pulse.SinSquaredEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)
    if orderSFA == 0
    wa = 0. * im;   np = envelope.cycles;   Tp = 2pi * np / beam.omega
    omega = beam.omega
    phiCep = beam.cep
    sinSqrArg = 0.5 * omega / np
    lambda = Basics.determinePolarizationLambda(polarization)
    
    p = sqrt(2.0*energyp)
    px = p*sin(thetap)*cos(phip)
    py = p*sin(thetap)*sin(phip)
    
    epsilon = 1.0
    if polarization != Basics.RightCircular() && polarization != Basics.LeftCircular()
        epsilon = polarization.ellipticity
    end
    
    A0eps = beam.A0/sqrt(1.0 + epsilon^2)
    
    #Define Gauss-Legendre grid, convergence is typically good for orderGL = 100 * np (time consuming for np > 10); tested up to np = 20
    if  np <= 10     orderGL = 100*np
    else             orderGL = 1000
    end
    gaussLegendre = Radial.GridGL(Radial.GridGaussLegendreFinite(),0.0,Tp,orderGL)
    tgrid = gaussLegendre.t
    weights = gaussLegendre.wt
    
    #Sum over grid and compute Gauss-Legendre sum
    for    j = 1:orderGL
        t = tgrid[j]
        
        #Compute Volkov phase at gridpoint t
        cosIntegral = 0.25 / (omega * (np^2-1)) * (  2*sin(phiCep) + 2 * (np^2-1) * sin(phiCep + omega*t) - np * ( (1+np)*sin( phiCep + (np-1)/np * omega*t ) + (np-1) * sin( phiCep + (np+1)/np * omega*t )  ) )
        
        sinIntegral = 0.25 / (omega * (np^2-1)) * ( -2*cos(phiCep) - 2 * (np^2-1) * cos(phiCep + omega*t) + np * ( (1+np)*cos( phiCep + (np-1)/np * omega*t ) + (np-1) * cos( phiCep + (np+1)/np * omega*t )  ) )
        
        cos2Integral = sin(2*phiCep)/omega * ( -6 - np/(np-1) - np/(np+1) + 8*np/(2*np-1) + 8*np/(2*np+1) )
                        + 12*t + 6/omega * cos(2*omega*t) * sin(2*phiCep) + 6/omega * cos(2*phiCep) * sin(2*omega*t) - 16/omega*np*sin(omega*t/np) + 2/omega*np*sin(2*omega*t/np)
                        - 8*np/(omega*(1+2*np)) * sin(2*phiCep + (2+1/np)*omega*t) + np/(omega*(np-1)) * sin(2*(phiCep + (np-1)/np *omega*t))
                        + np/(omega*(1+np)) * sin(2*(phiCep + (np+1)/np * omega*t)) - 8*np/(omega*(2*np-1))*sin(2*phiCep + (2*np-1)/np * omega*t )
        cos2Integral = cos2Integral / 64
        
        sin2Integral = 12*t + 6/omega * sin(2*phiCep) * ( 1/(1-5*np^2+4*np^4) - cos(2*omega*t) ) - 6/omega * cos(2*phiCep)*sin(2*omega*t)
                        - 16/omega * np * sin(omega*t/np) + 2/omega * np * sin(2*omega*t/np) + 8*np/(omega*(1+2*np)) * sin(2*phiCep + (2+1/np)*omega*t)
                        - np/(omega*(np-1)) * sin(2*(phiCep + (np-1)/np *omega*t )) - np/(omega*(1+np)) * sin(2*(phiCep + (np+1)/np*omega*t)) + 8/omega * np/(2*np-1) * sin(2*phiCep + (2*np-1)/np*omega*t)
        sin2Integral = sin2Integral / 64
        
        SVolkov = energyp*t + A0eps*px*cosIntegral + A0eps*lambda*epsilon*py*sinIntegral + 0.5 * A0eps^2 * ( cos2Integral + epsilon^2 * sin2Integral )
        
        #Compute integrand at gridpoint t
        integrand = sin( sinSqrArg * t )^4 * ( cos(omega*t+phiCep)^2 + epsilon^2 * sin(omega*t+phiCep)^2 ) * exp( -im * ( initialEn * t - SVolkov ) )
        
        #Gauss-Legendre sum
        wa = wa + weights[j] * integrand
    end
    
    #Multiply with global factor
    wa = A0eps^2 * wa
    end
    
    return( wa )
end



"""
`Pulse.pulseShapeQuadIntegral(envelope::Pulse.GaussianEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                    thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)` 
    ... evaluates the pulse-shape integral F^(orderSFA)_2[f^(infinite); A; angles & energies] for a gaussian pulse with given 
        parameters; an ntg::Complex{Float64} is retured.
"""
function pulseShapeQuadIntegral(envelope::Pulse.GaussianEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)
    if orderSFA == 0
    wa = 0. * im;  Tp = envelope.fwhm
    phiCep = beam.cep;   Up = beam.A0^2 / 4
    a1 = 0.25 * Up * sqrt(pi/log(4)) * Tp
    a2 = 0.125 * Tp * sqrt(pi/log(2)) * beam.A0 * sqrt(2*energyp) * sin(thetap) / sqrt(2) * exp( -beam.omega^2 * Tp^2 / log( 65536 ) )
    lambda = Basics.determinePolarizationLambda(polarization)
    phaseConstant = phiCep - lambda*phip
    
    transformFac = Tp/(2*sqrt(2*log(2))) #factor from (linear) variable transformation tau -> t in order to allow Gauss-Hermite integration ( weight function e^(-t^2) )
    
    #Define Gauss-Hermite grid, convergence is typically good for ......
    orderGH = 10000
    gaussHermite = Radial.GridGH(orderGH)
    tgrid = gaussHermite.t
    weights = gaussHermite.wt
    
    #Sum over grid and compute Gauss-Legendre sum
    for    j = 1:orderGH
        t = transformFac * tgrid[j]
        
        #Compute Volkov phase at gridpoint t
        SVolkov = energyp * t + a1 * erf(2 * sqrt(log(4)) * t/Tp) 
                    + a2 * ( exp( -im*phaseConstant ) * erf( (im*Tp^2*beam.omega + 8*log(2)*t)/(4*Tp*sqrt(log(2))) )
                                - exp( im*phaseConstant ) * erf( (im*Tp^2*beam.omega - 8*log(2)*t)/(4*Tp*sqrt(log(2))) ) )
        
        #Compute integrand at gridpoint t
        integrand = exp( -im * ( initialEn * t - SVolkov ) )
        
        #Gauss-Hermite sum
        wa = wa + weights[j] * integrand
    end
    
    #Multiply with global factor
    wa = 0.5 * transformFac * beam.A0^2 * wa
    end
    
    return( wa )
end  


"""
`Pulse.pulseShapeQuadIntegral(envelope::Pulse.AbstractEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                    thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)`  
    ... evaluates the pulse-shape integral F^(orderSFA)_2[f^(infinite); A; angles & energies]  for all pulses for which no analytical
        expression is so easily available.an ntg::Complex{Float64} is retured.
"""
function pulseShapeQuadIntegral(envelope::Pulse.AbstractEnvelope, beam::AbstractBeam, polarization::Basics.AbstractPolarization,
                                    thetap::Float64, phip::Float64, energyp::Float64, initialEn::Float64, orderSFA::Int)
    if orderSFA == 0
    wa = 0. * im;   
    # Collect parameters that are specific to a given pulse envelope
    if       typeof(envelope) == SinSquaredEnvelope
    elseif   typeof(envelope) == GaussianEnvelope
    end

    # Determine first the integrant; the timeGrid must still be adapted to thos
    timeGrid = [0.1i for i = 1:10]
    for   t  in  timeGrid 
        phase = Pulse.volkovPhase(t, envelope) # , ...)
    end

    error("Not yet implemented.")
end
return( wa )
end



###################################################################################################################
###################################################################################################################
###################################################################################################################

end # module
