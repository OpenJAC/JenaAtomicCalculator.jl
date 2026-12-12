
"""
`module  JAC.StrongField`
... a submodel of JAC for strong-field ionization processes (above-threshold ionization and its
    rescattering extensions), built on the SFA formulated in partial waves and spherical tensors, due to
    Boening & Fritzsche -- see the module docstring of `Volkov`, which carries the full literature list and
    is the shared infrastructure this module consumes (the Volkov continuum states and the reduced matrix
    elements of the momentum operator). `HighHarmonics`, for the recombination/photon-emission branch of the
    same theory, is a separate, sibling module -- the two terminate in categorically different observables
    (a free photoelectron here, an emitted photon there) even though they share the same underlying machinery.

    Every process is selected by a scheme <: AbstractStrongFieldScheme, following the pattern already used by
    `Liouville`, `Plasma`, `Cascade` and `MultiPhotonTransition`: scheme structs and their constructors live in
    this file, while the algorithm for each scheme lives one-scheme-per-file in the `-inc-` includes below, and
    `perform` dispatches on the scheme.

    SCHEME NAMING, the maintainer's own instruction, 08-Dec-2026: "a standard user will not understand the
    details of the amplitude evaluation ... he/she should always recognize the physics to be modeled." So
    schemes are named by the PHYSICAL PROCESS (above-threshold ionization, high-order above-threshold
    ionization, nonsequential double ionization), never by which amplitude term computes it. For the same
    reason, the length/velocity GAUGE and the MULTIPOLE expansion are NOT separate schemes -- they are
    `Settings` fields (`gauges`, `multipoles`), exactly as `PhotoIonization.Settings` already treats them,
    since neither changes the physics being modeled.

    STATUS, 08-Dec-2026: UNDER ACTIVE CONSTRUCTION, the second of three modules (Volkov done; StrongField and
    HighHarmonics to follow) rebuilding strong-field physics on the partial-wave SFA, replacing the retired
    `module-StrongField.jl` (commit cc1e2fe9). `AboveThresholdIonizationScheme` is the only scheme implemented
    so far; `HighOrderAboveThresholdIonizationScheme` (the rescattering amplitude) and
    `NonsequentialDoubleIonizationScheme` (explicitly deferred by the maintainer to a later phase) are not yet
    built. Non-dipole physics is NOT a separate scheme either (per the maintainer's instruction) but is not yet
    implemented as a `multipoles` option beyond E1 -- see `Settings`' own docstring.

    STATUS UPDATE, 11-Dec-2026: `NonsequentialDoubleIonizationScheme` is NOW BUILT, but only as the classical-
    return + Born-type-knockout HYBRID the maintainer asked for after reading a capability survey of this
    module -- see `NonsequentialDoubleIonizationScheme`'s own docstring and
    `internal/maintainance/b26.07-strongfield-highharmonics-capability-survey-claude.txt` for the sizing
    argument. The FULLY COHERENT QUANTUM NSDI amplitude stays explicitly deferred: no formula for the
    inelastic, two-body rescattering-and-knockout transition exists anywhere in this module's own source
    theory (the Boening-Fritzsche *Atoms* 2022 paper calls it a "desirable extension" and cites semiclassical
    references rather than deriving it), so building it would be a genuine theoretical-research task, not an
    engineering one -- do not pick it up without asking.

    STATUS UPDATE, 12-Dec-2026: `QuantumFluctuationAtiScheme` is NOW BUILT -- a classical-fluctuation-ensemble
    approximation to ATI driven by non-classical (squeezed) light, requested after a sizing discussion on the
    FULL quantum-optical SFA (Rivera-Dean, Stammer, Figueira de Morisson Faria & Lewenstein, Phys. Rev. A
    (2025), arXiv:2508.01621), which stays explicitly out of scope: that theory needs a Fock-state sum with
    detection-time-dependent saddle points, a genuinely different formalism from everything else in this
    module, which is built throughout on a classical c-number field `A(t)`. The scheme built instead reuses
    `AboveThresholdIonizationScheme` completely unmodified, Monte-Carlo-averaged over a sampled ensemble of
    its own classical field parameters -- see `QuantumFluctuationAtiScheme`'s own docstring for exactly what
    this captures and what it structurally cannot (field purity, Wigner negativity, field-electron
    entanglement all require genuine back-action this scheme's classical samples do not have).
"""
module  StrongField

using  QuadGK, Random, SpecialFunctions
using  ..AngularMomentum, ..Basics, ..Levin, ..ManyElectron, ..Nuclear, ..Pulse, ..Radial, ..Volkov


"""
`abstract type StrongField.AbstractStrongFieldScheme`
    ... defines an abstract type to distinguish different strong-field processes; see also:

    + struct AboveThresholdIonizationScheme
        ... the direct SFA amplitude: a bound electron absorbs enough photons from the pulse to reach the
            continuum directly, with NO rescattering off the photoion. Gives the above-threshold ionization
            (ATI) photoelectron energy, angular and momentum distributions. Does NOT account for the electron
            returning to and rescattering off the photoion -- that is `HighOrderAboveThresholdIonizationScheme`.
    + struct HighOrderAboveThresholdIonizationScheme
        ... the rescattering amplitude T1 (HATI): a bound electron is promoted to the continuum by the laser
            (same birth factor as `AboveThresholdIonizationScheme`), propagates freely in the laser field,
            scatters ONCE off the ionic potential `comp.settings.potential`, and is detected. Gives the
            energy-differential ionization probability |T0+T1|^2, which is what extends the plateau beyond
            the 2*Up cutoff `AboveThresholdIonizationScheme` alone cannot reach. UNVERIFIED, 10-Dec-2026 --
            see `internal/maintainance/b26.05-strongfield-hati-derivation-claude.txt`, Sections 13-15, for the
            derivation, and this module's own `-inc-high-order-ati.jl` header comment for what has and has
            not been checked so far.
    + struct NonsequentialDoubleIonizationScheme
        ... a CLASSICAL-RETURN-TRAJECTORY + BORN-TYPE-KNOCKOUT hybrid for non-sequential double ionization
            (NSDI), NOT the fully coherent quantum amplitude (which stays explicitly deferred -- no formula
            for it exists in this module's own source theory, see
            `internal/maintainance/b26.07-strongfield-highharmonics-capability-survey-claude.txt`). The first
            electron's return energy/time follow the standard simple-man classical trajectory (reusing
            `envelopeIntegral1`/`envelopeValue`, verified against the textbook 3.17*Up cutoff); its relative
            birth-phase weight is the dominant EXPONENTIAL factor of the ADK tunnelling rate only (no
            polynomial prefactor); the knock-out step on a SECOND, separately-specified bound electron
            (`Settings.ip2`) uses the Mott (Born + exchange) electron-electron cross section, treating that
            second electron as initially at rest. See this module's own `-inc-nonsequential-double-
            ionization.jl` header comment for exactly what is and is not included.
    + struct QuantumFluctuationAtiScheme
        ... a classical-fluctuation-ensemble approximation to ATI driven by a Gaussian (coherent or squeezed)
            state of light, built 12-Dec-2026 after a sizing discussion on the full quantum-optical SFA
            (Fock-state sums, detection-time-dependent saddle points -- see
            `internal/maintainance/b26.07-strongfield-highharmonics-capability-survey-claude.txt`). Draws the
            beam's amplitude and carrier-envelope phase from the Wigner quasi-probability distribution of the
            chosen squeezed state (the Glauber-Sudarshan P-representation is singular for a squeezed state and
            cannot be sampled), and Monte-Carlo-averages the EXISTING, unmodified
            `AboveThresholdIonizationScheme` amplitude over the ensemble. Captures field amplitude/phase NOISE
            reshaping the ATI spectrum; does NOT capture field purity, Wigner negativity or field-electron
            entanglement, since every sample is an ordinary classical trajectory with no back-action on the
            field. See this module's own `-inc-quantum-fluctuation-ati.jl` header comment.
"""
abstract type  AbstractStrongFieldScheme  end


"""
`struct  StrongField.AboveThresholdIonizationScheme  <: StrongField.AbstractStrongFieldScheme`
    ... the direct-amplitude above-threshold ionization scheme; see the abstract type's own docstring. It has
        no fields of its own -- every parameter of the computation lives in `StrongField.Settings`.
"""
struct   AboveThresholdIonizationScheme  <: AbstractStrongFieldScheme   end


"""
`struct  StrongField.HighOrderAboveThresholdIonizationScheme  <: StrongField.AbstractStrongFieldScheme`
    ... the rescattering (HATI) scheme; see the abstract type's own docstring. It has no fields of its own --
        every parameter of the computation lives in `StrongField.Settings` (`potential`, `pPrimeMax`,
        `nPprime`, `nThetaPrime`, `nPhiPrime`, `nKernelNodes`, `levinRtol`, `levinAtol` are specific to this
        scheme and ignored by `AboveThresholdIonizationScheme`).
"""
struct   HighOrderAboveThresholdIonizationScheme  <: AbstractStrongFieldScheme   end


"""
`struct  StrongField.NonsequentialDoubleIonizationScheme  <: StrongField.AbstractStrongFieldScheme`
    ... the classical-return + Born-type-knockout NSDI hybrid; see the abstract type's own docstring. It has
        no fields of its own -- every parameter of the computation lives in `StrongField.Settings`
        (`ip2`, `birthTimes`, `knockoutThetas` are specific to this scheme and ignored by the other two).
"""
struct   NonsequentialDoubleIonizationScheme  <: AbstractStrongFieldScheme   end


"""
`struct  StrongField.QuantumFluctuationAtiScheme  <: StrongField.AbstractStrongFieldScheme`
    ... the classical-fluctuation-ensemble ATI scheme; see the abstract type's own docstring. It has no
        fields of its own -- every parameter of the computation lives in `StrongField.Settings`
        (`squeezingR`, `squeezingAngle`, `vacuumNoiseLevel`, `nSamples`, `seed` are specific to this scheme
        and ignored by the other two).
"""
struct   QuantumFluctuationAtiScheme  <: AbstractStrongFieldScheme   end


#####  Settings and Computation  #####

"""
`struct  StrongField.Settings`
    ... defines a type for the details and parameters of a strong-field computation.

    + multipoles          ::Array{Basics.EmMultipole,1}
        ... Multipoles of the laser-electron coupling to include. ONLY [E1] is presently supported -- the
            partial-wave SFA this module implements (Boening & Fritzsche, Phys. Rev. A 102, 053108 (2020))
            is, in its published form, an electric-dipole theory; a multipole list other than [E1] RAISES
            rather than silently falling back to E1-only.
    + gauges              ::Array{Basics.UseGauge,1}
        ... Gauge(s) of the laser-electron coupling to compute. ONLY [UseCoulomb] (velocity gauge) is
            presently supported -- length gauge (UseBabushkin) is explicitly left as future work by the
            theory's own source paper ("we will therefore focus on the SFA in velocity gauge and leave the
            reformulation in length gauge ... a future task") and RAISES rather than silently no-op'ing.
    + volkov              ::Volkov.AbstractVolkovState
        ... Representation of the outgoing photoelectron's continuum state. ONLY `Volkov.PlaneWaveVolkov()` is
            presently wired into `pulseShapeIntegral1`/`pulseShapeIntegral2` -- those functions take `volkov`
            as a concrete, dispatched argument with no other method defined, so a `CoulombVolkov`/`AtomVolkov`
            choice RAISES Julia's own `MethodError` rather than silently reusing the plane-wave Volkov phase.
    + lambda              ::Int64                         ... Helicity of the driving pulse, +-1 (cf. Volkov module docstring).
    + epsilon             ::Float64                       ... Ellipticity of the driving pulse, 0 (linear) to 1 (circular).
    + thetas              ::Array{Float64,1}               ... Polar detector angles [rad] at which the spectrum is evaluated.
    + phis                ::Array{Float64,1}               ... Azimuthal detector angles [rad] at which the spectrum is evaluated.
    + energies            ::Array{Float64,1}               ... Photoelectron energies [a.u.] at which the spectrum is evaluated.
    + lpMax               ::Int64                          ... Largest continuum partial-wave orbital angular momentum kept in the sum.
    + potential           ::Radial.Potential
        ... The ionic potential V(r) the intermediate electron rescatters off, used only by
            `HighOrderAboveThresholdIonizationScheme` via `Volkov.potentialMomentumSpace`; ignored by
            `AboveThresholdIonizationScheme`. Defaults to `Radial.Potential()` (no rescattering), so the
            default `Settings()` still describes a well-defined (if physically empty) HATI computation.
    + pPrimeMax           ::Float64
        ... Upper limit [a.u.] of the intermediate-momentum radial integral int_0^pPrimeMax dp' p'^2 ... of
            Eq. (13.4). Used only by `HighOrderAboveThresholdIonizationScheme`. NOT YET TUNED against a real
            case -- see `internal/maintainance/b26.05-strongfield-hati-derivation-claude.txt`, Section 14d.
    + nPprime             ::Int64
        ... Number of quadrature nodes for the p' integral above. Ordinary smooth quadrature, not Levin's
            method (Section 14c: Vtilde(|p-p'|) and the birth factor's own l''/j'' sum are amplitude-like in
            p', not oscillatory). Used only by `HighOrderAboveThresholdIonizationScheme`.
    + nThetaPrime         ::Int64                          ... Number of quadrature nodes for the intermediate polar angle theta_p'. Used only by `HighOrderAboveThresholdIonizationScheme`.
    + nPhiPrime           ::Int64                          ... Number of quadrature nodes for the intermediate azimuthal angle phi_p'. Used only by `HighOrderAboveThresholdIonizationScheme`.
    + nKernelNodes         ::Int64
        ... STARTING Chebyshev node count `buildKernelInterpolant` uses to interpolate `rescatterKernel(tau)`
            ONCE per (p',Omega_p') quadrature node in `computeHighOrderAmplitude`, rather than re-solving it
            fresh inside every one of the F1p/F1m/F2 x (mj,mjPrime) Levin integrals that share it
            (challenges-list item S49's second mitigation candidate). This is NOT the final node count: the
            interpolant doubles it adaptively until converged (a fixed count is not accurate across the whole
            quadrature range -- see this module's own `buildKernelInterpolant` docstring), so raising this
            field only changes where the doubling starts. Used only by `HighOrderAboveThresholdIonizationScheme`.
    + levinRtol           ::Float64
        ... Relative tolerance passed to `Levin.integrate` for the OUTER (p') tau-integral that
            `computeHighOrderAmplitude` folds `rescatterKernel` into via `levinAmplitude`. Used only by
            `HighOrderAboveThresholdIonizationScheme`; the plain T0 call inside it (and every call from
            `AboveThresholdIonizationScheme`) keeps `Levin.integrate`'s own tight default (1.0e-10) regardless
            of this field -- see challenges-list item S49's first mitigation candidate and this module's own
            `computeHighOrderAmplitude` docstring for the measured trade-off.
    + levinAtol           ::Float64                        ... Absolute tolerance passed to `Levin.integrate` for the same outer (p') call; see `levinRtol`.
    + ip2                 ::Float64
        ... Ionization potential [a.u.] of the SECOND (target) electron knocked out in the NSDI collision.
            Used only by `NonsequentialDoubleIonizationScheme`, which RAISES if this is left at its default
            0.0 rather than silently computing a meaningless threshold.
    + birthTimes          ::Array{Float64,1}
        ... Birth (tunnelling) times [a.u.] at which the first electron's classical return trajectory and ADK
            weight are evaluated. Used only by `NonsequentialDoubleIonizationScheme`, which RAISES on an
            empty list.
    + knockoutThetas      ::Array{Float64,1}
        ... Center-of-mass scattering angles [rad] at which the Mott knock-out cross section is evaluated.
            Used only by `NonsequentialDoubleIonizationScheme`.
    + squeezingR          ::Float64
        ... Squeezing parameter r of the driving light's Gaussian quantum state; 0.0 is an ordinary
            (unsqueezed) coherent state. Used only by `QuantumFluctuationAtiScheme`.
    + squeezingAngle      ::Float64
        ... Orientation [rad] of the squeezing ellipse in the (amplitude, phase) quadrature plane. Used only
            by `QuantumFluctuationAtiScheme`.
    + vacuumNoiseLevel    ::Float64
        ... Baseline (unsqueezed) coherent-state noise, as a fraction of the beam's own `A0` -- the
            1/sqrt(mean photon number) shot-noise scale a real focusing geometry would fix, taken here as an
            input rather than derived. Used only by `QuantumFluctuationAtiScheme`, which RAISES on a negative
            value.
    + nSamples            ::Int64
        ... Monte Carlo ensemble size for `QuantumFluctuationAtiScheme`, which RAISES if this is less than 1.
    + seed                ::Int64
        ... Random-number-generator seed for `QuantumFluctuationAtiScheme`, so a quoted ensemble result is
            exactly reproducible.
    + printBefore         ::Bool                           ... True if the settings are printed before the computation starts.
"""
struct Settings
    multipoles            ::Array{Basics.EmMultipole,1}
    gauges                ::Array{Basics.UseGauge,1}
    volkov                ::Volkov.AbstractVolkovState
    lambda                ::Int64
    epsilon               ::Float64
    thetas                ::Array{Float64,1}
    phis                  ::Array{Float64,1}
    energies              ::Array{Float64,1}
    lpMax                 ::Int64
    potential             ::Radial.Potential
    pPrimeMax             ::Float64
    nPprime               ::Int64
    nThetaPrime           ::Int64
    nPhiPrime             ::Int64
    nKernelNodes          ::Int64
    levinRtol             ::Float64
    levinAtol             ::Float64
    ip2                   ::Float64
    birthTimes            ::Array{Float64,1}
    knockoutThetas        ::Array{Float64,1}
    squeezingR            ::Float64
    squeezingAngle        ::Float64
    vacuumNoiseLevel      ::Float64
    nSamples              ::Int64
    seed                  ::Int64
    printBefore           ::Bool
end


"""
`StrongField.Settings()`  ... constructor for the default values of strong-field computations.
        A `settings::StrongField.Settings` is returned.
"""
function Settings()
    Settings( [Basics.E1], [Basics.UseCoulomb], Volkov.PlaneWaveVolkov(), 1, 1.0, [pi/2], [0.0], Float64[], 15,
              Radial.Potential(), 10.0, 20, 10, 10, 50, 1.0e-10, 1.0e-13, 0.0, Float64[], [pi/2],
              0.0, 0.0, 0.0, 100, 1234, false )
end


"""
`StrongField.Settings(set::StrongField.Settings; multipoles=.., gauges=.., volkov=.., lambda=.., epsilon=..,
                                                  thetas=.., phis=.., energies=.., lpMax=.., potential=..,
                                                  pPrimeMax=.., nPprime=.., nThetaPrime=.., nPhiPrime=..,
                                                  nKernelNodes=.., levinRtol=.., levinAtol=.., ip2=..,
                                                  birthTimes=.., knockoutThetas=.., squeezingR=..,
                                                  squeezingAngle=.., vacuumNoiseLevel=.., nSamples=.., seed=..,
                                                  printBefore=..)`
    ... constructor for modifying the given StrongField.Settings by 'overwriting' the previously selected parameters.
        A settings::StrongField.Settings is returned.
"""
function Settings(set::StrongField.Settings;
    multipoles::Union{Nothing,Array{Basics.EmMultipole,1}}=nothing,   gauges::Union{Nothing,Array{Basics.UseGauge,1}}=nothing,
    volkov::Union{Nothing,Volkov.AbstractVolkovState}=nothing,        lambda::Union{Nothing,Int64}=nothing,
    epsilon::Union{Nothing,Float64}=nothing,
    thetas::Union{Nothing,Array{Float64,1}}=nothing,                  phis::Union{Nothing,Array{Float64,1}}=nothing,
    energies::Union{Nothing,Array{Float64,1}}=nothing,                lpMax::Union{Nothing,Int64}=nothing,
    potential::Union{Nothing,Radial.Potential}=nothing,               pPrimeMax::Union{Nothing,Float64}=nothing,
    nPprime::Union{Nothing,Int64}=nothing,                            nThetaPrime::Union{Nothing,Int64}=nothing,
    nPhiPrime::Union{Nothing,Int64}=nothing,                          nKernelNodes::Union{Nothing,Int64}=nothing,
    levinRtol::Union{Nothing,Float64}=nothing,                        levinAtol::Union{Nothing,Float64}=nothing,
    ip2::Union{Nothing,Float64}=nothing,                              birthTimes::Union{Nothing,Array{Float64,1}}=nothing,
    knockoutThetas::Union{Nothing,Array{Float64,1}}=nothing,
    squeezingR::Union{Nothing,Float64}=nothing,                       squeezingAngle::Union{Nothing,Float64}=nothing,
    vacuumNoiseLevel::Union{Nothing,Float64}=nothing,                 nSamples::Union{Nothing,Int64}=nothing,
    seed::Union{Nothing,Int64}=nothing,
    printBefore::Union{Nothing,Bool}=nothing)

    if  isnothing(multipoles)    multipolesx = set.multipoles    else   multipolesx = multipoles    end
    if  isnothing(gauges)        gaugesx     = set.gauges        else   gaugesx     = gauges         end
    if  isnothing(volkov)        volkovx     = set.volkov        else   volkovx     = volkov         end
    if  isnothing(lambda)        lambdax     = set.lambda        else   lambdax     = lambda         end
    if  isnothing(epsilon)       epsilonx    = set.epsilon       else   epsilonx    = epsilon        end
    if  isnothing(thetas)        thetasx     = set.thetas        else   thetasx     = thetas         end
    if  isnothing(phis)          phisx       = set.phis          else   phisx       = phis           end
    if  isnothing(energies)      energiesx   = set.energies      else   energiesx   = energies       end
    if  isnothing(lpMax)         lpMaxx      = set.lpMax         else   lpMaxx      = lpMax          end
    if  isnothing(potential)     potentialx  = set.potential     else   potentialx  = potential      end
    if  isnothing(pPrimeMax)     pPrimeMaxx  = set.pPrimeMax     else   pPrimeMaxx  = pPrimeMax       end
    if  isnothing(nPprime)       nPprimex    = set.nPprime       else   nPprimex    = nPprime         end
    if  isnothing(nThetaPrime)   nThetaPrimex= set.nThetaPrime   else   nThetaPrimex= nThetaPrime     end
    if  isnothing(nPhiPrime)     nPhiPrimex  = set.nPhiPrime     else   nPhiPrimex  = nPhiPrime       end
    if  isnothing(nKernelNodes)  nKernelNodesx = set.nKernelNodes   else   nKernelNodesx = nKernelNodes   end
    if  isnothing(levinRtol)     levinRtolx  = set.levinRtol     else   levinRtolx  = levinRtol       end
    if  isnothing(levinAtol)     levinAtolx  = set.levinAtol     else   levinAtolx  = levinAtol       end
    if  isnothing(ip2)           ip2x        = set.ip2           else   ip2x        = ip2            end
    if  isnothing(birthTimes)    birthTimesx = set.birthTimes    else   birthTimesx = birthTimes      end
    if  isnothing(knockoutThetas) knockoutThetasx = set.knockoutThetas   else   knockoutThetasx = knockoutThetas   end
    if  isnothing(squeezingR)     squeezingRx     = set.squeezingR       else   squeezingRx     = squeezingR       end
    if  isnothing(squeezingAngle) squeezingAnglex = set.squeezingAngle   else   squeezingAnglex = squeezingAngle   end
    if  isnothing(vacuumNoiseLevel) vacuumNoiseLevelx = set.vacuumNoiseLevel   else   vacuumNoiseLevelx = vacuumNoiseLevel   end
    if  isnothing(nSamples)       nSamplesx       = set.nSamples         else   nSamplesx       = nSamples         end
    if  isnothing(seed)           seedx           = set.seed             else   seedx           = seed             end
    if  isnothing(printBefore)   printBeforex= set.printBefore   else   printBeforex= printBefore    end

    Settings( multipolesx, gaugesx, volkovx, lambdax, epsilonx, thetasx, phisx, energiesx, lpMaxx,
              potentialx, pPrimeMaxx, nPprimex, nThetaPrimex, nPhiPrimex, nKernelNodesx, levinRtolx, levinAtolx,
              ip2x, birthTimesx, knockoutThetasx, squeezingRx, squeezingAnglex, vacuumNoiseLevelx, nSamplesx,
              seedx, printBeforex )
end


function Base.show(io::IO, settings::StrongField.Settings)
    println(io, "multipoles:         $(settings.multipoles)  ")
    println(io, "gauges:             $(settings.gauges)  ")
    println(io, "volkov:             $(settings.volkov)  ")
    println(io, "lambda:             $(settings.lambda)  ")
    println(io, "epsilon:            $(settings.epsilon)  ")
    println(io, "thetas:             $(settings.thetas)  ")
    println(io, "phis:               $(settings.phis)  ")
    println(io, "energies:           $(settings.energies)  ")
    println(io, "lpMax:              $(settings.lpMax)  ")
    println(io, "potential:          $(settings.potential)  ")
    println(io, "pPrimeMax:          $(settings.pPrimeMax)  ")
    println(io, "nPprime:            $(settings.nPprime)  ")
    println(io, "nThetaPrime:        $(settings.nThetaPrime)  ")
    println(io, "nPhiPrime:          $(settings.nPhiPrime)  ")
    println(io, "nKernelNodes:       $(settings.nKernelNodes)  ")
    println(io, "levinRtol:          $(settings.levinRtol)  ")
    println(io, "levinAtol:          $(settings.levinAtol)  ")
    println(io, "ip2:                $(settings.ip2)  ")
    println(io, "birthTimes:         $(settings.birthTimes)  ")
    println(io, "knockoutThetas:     $(settings.knockoutThetas)  ")
    println(io, "squeezingR:         $(settings.squeezingR)  ")
    println(io, "squeezingAngle:     $(settings.squeezingAngle)  ")
    println(io, "vacuumNoiseLevel:   $(settings.vacuumNoiseLevel)  ")
    println(io, "nSamples:           $(settings.nSamples)  ")
    println(io, "seed:               $(settings.seed)  ")
    println(io, "printBefore:        $(settings.printBefore)  ")
end


"""
`struct  StrongField.Computation`
    ... defines a type for a strong-field computation of a single bound electron's response to an intense laser pulse.

    + scheme              ::StrongField.AbstractStrongFieldScheme   ... Scheme (kind) of strong-field computation.
    + nuclearModel        ::Nuclear.Model                           ... Model, charge and parameters of the nucleus.
    + grid                ::Radial.Grid                             ... The radial grid to be used for the computation.
    + initialOrbital      ::Radial.Orbital                          ... The (single-active-electron) bound orbital ionized by the pulse.
    + beam                ::Pulse.AbstractBeam                      ... Amplitude, frequency and CEP of the driving pulse.
    + envelope            ::Pulse.AbstractEnvelope                  ... Temporal shape of the driving pulse.
    + settings            ::StrongField.Settings                    ... communicates the general settings of the computation.
"""
struct  Computation
    scheme                ::AbstractStrongFieldScheme
    nuclearModel           ::Nuclear.Model
    grid                  ::Radial.Grid
    initialOrbital        ::Radial.Orbital
    beam                  ::Pulse.AbstractBeam
    envelope              ::Pulse.AbstractEnvelope
    settings              ::StrongField.Settings
end


include("module-StrongField-inc-above-threshold-ionization.jl")
include("module-StrongField-inc-high-order-ati.jl")
include("module-StrongField-inc-nonsequential-double-ionization.jl")
include("module-StrongField-inc-quantum-fluctuation-ati.jl")


"""
`StrongField.perform(comp::StrongField.Computation)`
    ... performs the strong-field computation specified by `comp.scheme`, dispatching to the one `-inc-` file
        that implements it. For `AboveThresholdIonizationScheme`, a Dict mapping each (theta,phi) detector
        angle pair to its photoelectron energy spectrum (an Array{Float64,1}, parallel to `comp.settings.energies`)
        is returned; see `computeAboveThresholdIonizationSpectrum`'s own docstring for the full return shape.
        For `HighOrderAboveThresholdIonizationScheme`, the same shape is returned by
        `computeHighOrderAboveThresholdIonizationSpectrum` -- UNVERIFIED, see that function's own docstring.
        For `NonsequentialDoubleIonizationScheme`, a `Dict{Float64,NamedTuple}` keyed by birth time is
        returned by `computeNonsequentialDoubleIonizationYield`; see that function's own docstring.
        For `QuantumFluctuationAtiScheme`, a `NamedTuple` carrying the ensemble-mean-and-spread spectra plus
        its own run metadata is returned by `computeQuantumFluctuationAtiSpectrum`; see that function's own
        docstring.
"""
function perform(comp::StrongField.Computation)
    any(m -> m != Basics.E1, comp.settings.multipoles)  &&
        error("StrongField.perform(): only multipoles = [Basics.E1] is supported; the partial-wave SFA this " *
              "module implements is, in its published form, an electric-dipole theory.")
    any(g -> g != Basics.UseCoulomb, comp.settings.gauges)  &&
        error("StrongField.perform(): only gauges = [Basics.UseCoulomb] (velocity gauge) is supported; length " *
              "gauge is explicitly future work in the theory's own source paper, not a silent fallback here.")

    if      comp.scheme == AboveThresholdIonizationScheme()
        return( computeAboveThresholdIonizationSpectrum(comp) )
    elseif  comp.scheme == HighOrderAboveThresholdIonizationScheme()
        return( computeHighOrderAboveThresholdIonizationSpectrum(comp) )
    elseif  comp.scheme == NonsequentialDoubleIonizationScheme()
        return( computeNonsequentialDoubleIonizationYield(comp) )
    elseif  comp.scheme == QuantumFluctuationAtiScheme()
        return( computeQuantumFluctuationAtiSpectrum(comp) )
    else    error("StrongField.perform(): unsupported scheme $(comp.scheme).")
    end
end

end # module
