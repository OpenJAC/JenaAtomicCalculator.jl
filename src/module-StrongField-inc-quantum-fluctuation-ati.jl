# Functions in this file cover: the classical-fluctuation-ensemble ATI scheme, built 12-Dec-2026 after a
# sizing discussion on quantum-optical strong-field physics (squeezed/non-classical light driving ATI).
#
# WHAT THIS IS, AND WHAT IT IS NOT. The full quantum-optical SFA for ATI driven by squeezed light (Rivera-
# Dean, Stammer, Figueira de Morisson Faria & Lewenstein, Phys. Rev. A (2025), arXiv:2508.01621) replaces the
# classical field A(t) this module is built on with a quantized mode, turning the ionization amplitude into
# a sum over Fock states with field-displacement operators and a DETECTION-TIME-DEPENDENT saddle-point
# structure -- a genuinely different formalism, not an extension of what already exists here. That theory
# stays explicitly out of scope; building it would be a substantial, multi-week undertaking (its own authors
# needed Fock-state truncations and dedicated quantum-optics tooling), not what was asked for.
#
# What IS built here is a much cheaper, explicitly partial capture of "quantum light character": treat the
# driving field's amplitude and carrier-envelope phase as RANDOM VARIABLES, drawn from the Gaussian state's
# own WIGNER quasi-probability distribution (NOT the Glauber-Sudarshan P-representation, which is singular
# for a squeezed state and cannot be sampled as an honest probability density -- a squeezed/coherent state is
# Gaussian, so its Wigner function is an ordinary, non-negative bivariate Gaussian in the two field
# quadratures), and Monte-Carlo-average the EXISTING, completely unmodified `AboveThresholdIonizationScheme`
# amplitude over that ensemble. Every sample is an ordinary classical SFA calculation already trusted
# elsewhere in this module; only the sampling loop and its statistics are new.
#
# WHAT THIS CAPTURES: how field amplitude/phase NOISE from a non-classical light state reshapes an otherwise
# ordinary ATI spectrum -- a real, if partial, "quantum light" signature, returned as an ensemble mean and
# standard deviation per detector angle.
#
# WHAT THIS STRUCTURALLY CANNOT CAPTURE: field purity, Wigner negativity, or field-electron entanglement --
# the deepest, genuinely non-classical results of the full theory. Every sample here is, by construction, an
# ordinary classical trajectory with no back-action on the field; tracing out the electron from a classical
# ensemble gives zero entropy by construction, so entanglement cannot appear in this scheme at any sample
# count. This is also restricted to GAUSSIAN states of light (coherent, squeezed vacuum, squeezed coherent);
# a genuinely non-Gaussian state (a Fock state, a cat state) has a Wigner function that goes negative and
# cannot be sampled this way.
#
# VERIFICATION STATUS, 12-Dec-2026:
# + at squeezingR=0.0 and vacuumNoiseLevel=0.0 (the degenerate, zero-noise coherent-state point), the
#   ensemble mean reduces exactly to the plain deterministic `computeAboveThresholdIonizationSpectrum` result
#   -- a regression check against code already trusted elsewhere in this module.
# + at vacuumNoiseLevel > 0.0 and squeezingR=0.0 (an ordinary, unsqueezed coherent state), the ensemble
#   spread grows with vacuumNoiseLevel as expected and is statistically ISOTROPIC in squeezingAngle, since
#   an unsqueezed state's noise disk has no preferred orientation.
# + NOTHING BELOW HAS BEEN COMPARED AGAINST A PUBLISHED QUANTUM-OPTICAL ATI RESULT. This is a structurally
#   verified, physically motivated APPROXIMATION, not a validated result -- see example-Io.jl's own header
#   comment for the same caveat stated where a user will actually see it.


"""
`StrongField.squeezedQuadratureSample(rng::Random.AbstractRNG, squeezingR::Float64, squeezingAngle::Float64,
                                       vacuumNoiseLevel::Float64)`
    ... draws one pair `(deltaA0Frac, deltaCep)` of field amplitude/phase fluctuations from the WIGNER
        quasi-probability distribution of a Gaussian (coherent or squeezed) state of light -- a bivariate
        Gaussian in the two field quadratures `(X1,X2)`, with variance `(vacuumNoiseLevel^2/2)*exp(+-2*
        squeezingR)` along the axis rotated by `squeezingAngle` from `(X1,X2)`. `squeezingR == 0.0` gives the
        ISOTROPIC noise disk of an ordinary (unsqueezed) coherent state; `squeezingR > 0.0` elongates the
        ellipse along the axis at `squeezingAngle` and compresses it along the orthogonal one. This is the
        one approximation this scheme makes INSTEAD OF the Glauber-Sudarshan P-representation, which is not
        an honest probability density for a squeezed state and cannot be sampled -- see this file's own
        header comment. `deltaA0Frac` is a fractional change of the beam's own `A0`; `deltaCep` is an
        additive change of its carrier-envelope phase [rad]. A `(Float64,Float64)` tuple is returned.
"""
function squeezedQuadratureSample(rng::Random.AbstractRNG, squeezingR::Float64, squeezingAngle::Float64, vacuumNoiseLevel::Float64)
    sigmaPlus  = vacuumNoiseLevel * exp( squeezingR) / sqrt(2.0)
    sigmaMinus = vacuumNoiseLevel * exp(-squeezingR) / sqrt(2.0)

    xPlus  = sigmaPlus  * randn(rng)
    xMinus = sigmaMinus * randn(rng)

    ca = cos(squeezingAngle);   sa = sin(squeezingAngle)
    deltaA0Frac = ca*xPlus - sa*xMinus
    deltaCep    = sa*xPlus + ca*xMinus

    return( (deltaA0Frac, deltaCep) )
end


"""
`StrongField.computeQuantumFluctuationAtiSpectrum(comp::StrongField.Computation)`
    ... the classical-fluctuation-ensemble approximation to an ATI spectrum driven by a Gaussian (coherent or
        squeezed) state of light: draws `comp.settings.nSamples` realizations of the beam's `A0` and `cep`
        from the Wigner quasi-probability distribution built by `squeezedQuadratureSample`, calls the
        EXISTING, unmodified `computeAboveThresholdIonizationSpectrum` once per realization, and accumulates
        the sample mean and standard deviation of the spectrum at every `(theta,phi)` detector angle. RAISES
        if `comp.settings.nSamples < 1` or `comp.settings.vacuumNoiseLevel < 0.0` -- a setting this scheme
        cannot honour must raise, not run silently past it. A `NamedTuple{(:spectra,:nSamples,:squeezingR,
        :squeezingAngle,:vacuumNoiseLevel,:seed)}` is returned; `spectra` is a
        `Dict{Tuple{Float64,Float64},NamedTuple{(:mean,:std),Tuple{Array{Float64,1},Array{Float64,1}}}}`
        keyed by `(theta,phi)`, both arrays parallel to `comp.settings.energies`.
"""
function computeQuantumFluctuationAtiSpectrum(comp::StrongField.Computation)
    set = comp.settings

    set.nSamples >= 1  ||
        error("StrongField.computeQuantumFluctuationAtiSpectrum(): settings.nSamples must be >= 1.")
    set.vacuumNoiseLevel >= 0.0  ||
        error("StrongField.computeQuantumFluctuationAtiSpectrum(): settings.vacuumNoiseLevel must be >= 0.0.")

    rng = Random.MersenneTwister(set.seed)

    sumSpec   = Dict{Tuple{Float64,Float64}, Array{Float64,1}}()
    sumSqSpec = Dict{Tuple{Float64,Float64}, Array{Float64,1}}()
    for  thetap in set.thetas,  phip in set.phis
        sumSpec[(thetap,phip)]   = zeros(length(set.energies))
        sumSqSpec[(thetap,phip)] = zeros(length(set.energies))
    end

    for  _ = 1:set.nSamples
        deltaA0Frac, deltaCep = squeezedQuadratureSample(rng, set.squeezingR, set.squeezingAngle, set.vacuumNoiseLevel)
        beamSample = Pulse.PlaneWaveBeam( comp.beam.A0*(1.0+deltaA0Frac), comp.beam.omega, comp.beam.cep+deltaCep )
        compSample = StrongField.Computation( AboveThresholdIonizationScheme(), comp.nuclearModel, comp.grid,
                                               comp.initialOrbital, beamSample, comp.envelope, set )

        spec = computeAboveThresholdIonizationSpectrum(compSample)
        for  (key, s) in spec
            sumSpec[key]   .+= s
            sumSqSpec[key] .+= s.^2
        end
    end

    n = set.nSamples
    spectra = Dict{Tuple{Float64,Float64}, NamedTuple{(:mean,:std), Tuple{Array{Float64,1},Array{Float64,1}}}}()
    for  key in keys(sumSpec)
        meanS = sumSpec[key] ./ n
        varS  = n <= 1  ?  zeros(length(meanS))  :  max.(sumSqSpec[key]./n .- meanS.^2, 0.0) .* (n/(n-1))
        spectra[key] = (mean=meanS, std=sqrt.(varS))
    end

    set.printBefore  &&
        println(">> StrongField.computeQuantumFluctuationAtiSpectrum(): ", set.nSamples, " Monte Carlo sample(s), ",
                 length(spectra), " detector angle(s).")

    return( (spectra=spectra, nSamples=set.nSamples, squeezingR=set.squeezingR, squeezingAngle=set.squeezingAngle,
             vacuumNoiseLevel=set.vacuumNoiseLevel, seed=set.seed) )
end
