
"""
`module  JAC.HighHarmonics`
... a submodel of JAC for high-harmonic generation (HHG), the recombination/photon-emission branch of the
    strong-field approximation (SFA) formulated in partial waves and spherical tensors, due to Boening &
    Fritzsche -- see the module docstring of `Volkov`, which carries the full literature list and is the
    shared infrastructure this module consumes (the Volkov continuum states, the bound-state momentum-space
    transform, and the Gaunt/3j angular weights). `StrongField` (above-threshold ionization) is a separate,
    sibling module, terminating in a categorically different observable (a free photoelectron there, an
    emitted photon here) even though the two share the same underlying machinery; this module also directly
    reuses `StrongField`'s own pulse-envelope and Volkov-phase helpers (`envelopeValue`, `pulseSupport`,
    `volkovPhase`) rather than re-implementing them.

    THE DERIVATION. Every published treatment of SFA-based HHG (e.g. B. Minneker, PhD thesis, FSU Jena (2023);
    Minneker, Boening, Fritzsche, Phys. Rev. A 106, 053109 (2022)) couples the bound-continuum transition via
    the LENGTH-gauge position operator r-hat while using velocity-gauge Volkov continuum states, which forces
    a momentum SHIFT p -> p+A(t) inside the recombination matrix element and, with it, a saddle-point
    approximation (SPA) to do the resulting 3D momentum integral. This module does NEITHER: by staying in
    PURE velocity gauge throughout (coupling via A(t).p-hat, Volkov states as usual) and choosing the
    observable to be the dipole VELOCITY v(t) = <p-hat>(t) rather than the dipole moment <r-hat>(t), the
    recombination and ionization matrix elements both collapse onto the bound state's own momentum-space wave
    function (p-hat is diagonal on a plane wave), and the remaining 3D momentum integral can be done EXACTLY,
    with no saddle point, no Hessian and no branch choice between trajectories -- a finite, closed-form
    Gaunt/3j angular sum (`Volkov.angularWeight_Coulomb`) times an ordinary 1D radial quadrature, because the
    Volkov phase is an EXACT quadratic form in the canonical momentum. The full derivation, including the
    general jj-coupled closed form this module implements (its Eq. (6.10), as corrected -- see below) and the
    two decidable sanity checks this module's implementation was verified against, is at
    internal/maintainance/b26.06-highharmonics-velocity-spherical-derivation-claude.txt.

    A BUG FOUND WHILE CODING THIS MODULE, 08-Dec-2026, RECORDED RATHER THAN SILENTLY FIXED: the derivation
    note's first-written "assembled formula" (its Eq. 6.10/7.1) dropped two factors that its own Sec. 4 had
    already derived correctly: the instantaneous field amplitude A(tau) (a tau-only scalar prefactor,
    distinct from the ACCUMULATED alpha(t,tau)=int_tau^t A), and the Rayleigh-expansion coefficient
    (2L+1)(-i)^L that must weight each L-term of the angular/radial sum. Both are restored in the note (Sec.
    6.4) and in `computeHighHarmonicGenerationDipoleVelocity` below. The note's own "(6.9)-(6.10) can be trusted" line was an
    overclaim -- only (6.9), the bare angular weight w_L, had actually been numerically checked; the assembly
    downstream of it had not.

    VERIFICATION STATUS, 08-Dec-2026: `computeHighHarmonicGenerationDipoleVelocity` was run on the hydrogen-like-krypton test case
    used throughout the Volkov/StrongField construction, with Minneker's own argon pulse parameters (sin^2,
    lambda=1030nm, I0=1e14 W/cm^2), and checked against the derivation note's Sec. 8(b) decidable, literature-
    free fact -- for linear polarization and a parity-eigenstate bound orbital, the TIME-DOMAIN statement
    equivalent to "only odd harmonics", v(t+T/2) = -v(t) (T the optical cycle), must hold. A first attempt via
    a direct DFT of v(t) at integer harmonics, on the 3-cycle pulse, was INCONCLUSIVE by itself: even-harmonic
    bins (q=2,4) showed power comparable to nearby odd ones -- but a 3-cycle pulse's own harmonic lines are
    intrinsically about 1/3-harmonic-order WIDE (an ordinary Fourier-uncertainty effect of a short pulse), so
    a bin-by-bin comparison at exact integer q cannot cleanly separate real even-harmonic leakage from that
    broadening. Testing v(t+T/2)=-v(t) directly in the TIME domain instead: on the 3-cycle pulse, pairs
    (t,t+T/2) in the pulse's middle cycle showed a 10-18% residual, which SHRANK to 2.6-5.3% when the same
    pairs were re-evaluated near the center of a 10-cycle pulse of the same peak intensity (where the envelope
    varies far more slowly across one cycle) -- the residual shrinking as the envelope flattens is exactly
    what a genuine, envelope-curvature-driven violation of the IDEALIZED (infinite-pulse) half-cycle symmetry
    should do, and is the behaviour expected of a CORRECT implementation on a short pulse, not evidence of an
    error. This is a STRUCTURAL check (the right symmetry emerges, and strengthens as the idealization's own
    premise is approached).

    A SPECTRAL COMPARISON WAS THEN ATTEMPTED, 09-Dec-2026, AND HIT A NUMERICAL WALL RATHER THAN A PHYSICS ONE.
    `v(t)` was computed over a 4-cycle sin^2 pulse (hydrogen-like, Ip=14 eV, omega=0.057, two intensities) at a
    quadrature tolerance affordable for 160 output times (radialTolerance=1e-4, tauTolerance=1e-3, ~5 s per
    time), and the odd-harmonic Fourier components q=3..21 were formed directly from the time series. NEITHER
    case showed a plateau-then-cutoff shape -- instead, a roughly FLAT floor appeared from q~7 onward, with no
    knee near the Krause-Schafer-Kulander/Corkum cutoff (Ip+3.17*Up) either case predicts. A tolerance-
    convergence probe (the same 16 time points at tauTolerance=1e-5/radialTolerance=1e-6, 21x the cost) showed
    why: the RMS difference between loose and tight v(t) is ~5.7e-6 absolute, which propagated through the same
    Fourier sum predicts a noise floor at log10|S|^2 ~ -7.4 -- matching the OBSERVED floor (-6.6 to -8.3) almost
    exactly. So the flat tail is the quadrature's OWN residual error, not a real harmonic signal: a genuine HHG
    plateau sits 6-10 orders of magnitude below the fundamental, well below what this tolerance resolves, and
    tightening tolerance 100x only bought 21x more accuracy -- extrapolating that trade, reaching the needed
    accuracy would cost on the order of tens to 100+ hours per spectrum with the present generic adaptive-
    quadrature approach. See the assistant's challenges list, item S48, for the proposal to use an oscillatory-
    quadrature method matched to the integrand's own known phase structure instead of generic adaptive
    refinement; until that exists, a literature-spectrum comparison is NOT attempted by this module's example branches
    (`example-Ih.jl`/`Ii.jl`/`Ij.jl`), which check only that `computeHighHarmonicGenerationDipoleVelocity` runs and returns
    physically-sized numbers, not that its spectrum matches a published one.

    STATUS, 08-Dec-2026: THE THIRD OF THREE MODULES (Volkov, StrongField, HighHarmonics) REBUILDING STRONG-
    FIELD PHYSICS FROM SCRATCH, and the first version of this one. `HighHarmonicGenerationScheme` is the only
    scheme implemented -- the DIRECT amplitude, a single continuum visit (ionization then recombination, no
    rescattering off the photoion in between), the harmonic-generation analogue of `Volkov`'s own T0(p) term.
    A two-return/rescattering extension (the HHG analogue of `StrongField.HighOrderAboveThresholdIonizationScheme`)
    is NOT yet built -- see the abstract type's own docstring. Only LINEAR polarization is supported: the
    exact Rayleigh-expansion collapse of Sec. 4 of the derivation note relies on the vector potential A(tau)
    staying along one fixed axis for every tau, which holds only for linear polarization; elliptical or
    circular polarization has not been derived and is not accepted (see `perform`).

    STATUS UPDATE, 12-Dec-2026: `Settings.tauLookback` adds a real, partial mitigation for item S48's cost
    pathology -- restricting the outer tau-integral to a bounded lookback window gives a verified 3-20x
    speedup, to within 0.1-0.6%, at output times away from the pulse's own end (the dipole-velocity
    integrand's magnitude is dominated by recently-born trajectories there, the standard short-trajectory HHG
    picture). It does NOT fix the pulse's final few percent, where a 1-cycle and a 2-cycle lookback disagree
    by 73% and the mechanism this field relies on evidently does not apply -- that region, and the literature-
    spectrum comparison S48 was originally opened for, stay exactly as open as before. See `Settings`' own
    docstring for the measured numbers and challenges-list item S48 for the full account.
"""
module  HighHarmonics

using  QuadGK, GSL
using  ..AngularMomentum, ..Basics, ..Nuclear, ..Pulse, ..Radial, ..StrongField, ..Volkov


"""
`abstract type HighHarmonics.AbstractHighHarmonicsScheme`
    ... defines an abstract type to distinguish different high-harmonic-generation processes; see also:

    + struct HighHarmonicGenerationScheme
        ... the direct SFA amplitude: a bound electron is ionized by the pulse, propagates as a Volkov
            continuum state, and recombines with the photoion WITHOUT any intervening rescattering, emitting
            one photon per recombination event. Gives the dipole-velocity signal v(t), whose Fourier transform
            is the HHG spectrum. Does NOT account for the electron rescattering off the photoion before a
            LATER recombination -- a two-return extension, the HHG analogue of
            `StrongField.HighOrderAboveThresholdIonizationScheme`, is not yet built.
"""
abstract type  AbstractHighHarmonicsScheme  end


"""
`struct  HighHarmonics.HighHarmonicGenerationScheme  <: HighHarmonics.AbstractHighHarmonicsScheme`
    ... the direct-amplitude high-harmonic-generation scheme; see the abstract type's own docstring. It has no
        fields of its own -- every parameter of the computation lives in `HighHarmonics.Settings`.
"""
struct   HighHarmonicGenerationScheme  <: AbstractHighHarmonicsScheme   end


#####  Settings and Computation  #####

"""
`struct  HighHarmonics.Settings`
    ... defines a type for the details and parameters of a high-harmonic-generation computation.

    + multipoles          ::Array{Basics.EmMultipole,1}
        ... Multipoles of the laser-electron coupling to include. ONLY [E1] is presently supported -- the
            no-saddle-point derivation this module implements is, like StrongField's, an electric-dipole
            theory; a multipole list other than [E1] RAISES rather than silently falling back to E1-only.
            Mirrors `StrongField.Settings.multipoles` field-for-field, even though neither module has a
            non-dipole formula yet, so the SAME setting is specified the same way in both places.
    + gauges              ::Array{Basics.UseGauge,1}
        ... Gauge(s) of the laser-electron coupling to compute. ONLY [UseCoulomb] (velocity gauge) is
            presently supported -- this is the gauge the whole no-saddle-point derivation relies on (see the
            module docstring); a length-gauge (UseBabushkin) construction would need a genuinely different
            formula and RAISES rather than silently falling back.
    + volkov              ::Volkov.AbstractVolkovState
        ... Representation of the outgoing/returning photoelectron's continuum state. ONLY PlaneWaveVolkov()
            is presently supported -- the collapse of the ionization and recombination matrix elements (Sec.
            3 of the derivation note) is specific to a plane-wave continuum completeness relation, and RAISES
            for any other choice. UNLIKE StrongField's own `volkov` field, this is NOT yet enforced by
            dispatch (no method-error path exists here): the plane-wave completeness collapse is baked
            directly into the closed-form formula (Eq. 6.10) rather than called through a dispatched function,
            so there is no natural seam to dispatch on yet -- see `perform`'s own explicit check instead.
    + lambda              ::Int64
        ... Helicity of the driving pulse, +-1. Mirrors `StrongField.Settings.lambda`; irrelevant while
            `epsilon` is held at 0 (linear polarization has no helicity), but specified the same way as
            StrongField so the two modules agree on how a pulse's polarization is described.
    + epsilon             ::Float64
        ... Ellipticity of the driving pulse, 0 (linear) to 1 (circular). ONLY epsilon=0.0 (linear) is
            presently supported: the exact Rayleigh-expansion collapse this module relies on (Sec. 4 of the
            derivation note) holds only when the vector potential stays along one fixed axis for every tau,
            which is a QUALITATIVE restriction, not a graceful degradation -- so `perform` RAISES with an
            explicit, named message for any epsilon != 0.0, rather than silently running the linear-only
            formula on an elliptical request.
    + mj                  ::AngularM64
        ... The single magnetic sublevel of the active bound orbital that v(t) is evaluated for. Summing
            incoherently over mj (for an open or closed subshell's full population) is NOT yet implemented;
            that is a straightforward extension (each mj is an independent run) left for when an application
            needs it.
    + times               ::Array{Float64,1}       ... Output times t [a.u.] at which the dipole velocity v(t) is evaluated.
    + pMax                ::Float64
        ... Upper cutoff of the bound-state momentum-space radial integral. UNLIKE the angular sum's own
            exact bound (0 <= L <= 2l+2, from angular-momentum coupling), this IS a numerical truncation: it
            must be chosen large enough that |R-tilde_nl(p)|^2 is negligible beyond it for the bound orbital
            at hand.
    + radialTolerance     ::Float64   ... Relative tolerance of the inner (radial, p) QuadGK quadrature.
    + tauTolerance        ::Float64   ... Relative tolerance of the outer (time, tau) QuadGK quadrature.
    + tauLookback         ::Float64
        ... Restricts the outer tau-integral at output time t to `[max(t0,t-tauLookback), min(t,t1)]` instead
            of the full `[t0,t]` -- challenges-list item S48's lookback-window mitigation, added 12-Dec-2026.
            Physically motivated: the dipole-velocity integrand's magnitude grows by several orders of
            magnitude as the birth time tau approaches t (recently-born trajectories dominate; this is the
            standard short/long-trajectory picture of HHG), so a bounded lookback captures nearly all of the
            signal at a fraction of the cost AWAY FROM THE PULSE'S OWN END. Measured, on `example-Ih.jl`'s own
            test case: at t = 91% of the 4-cycle pulse, a lookback of 1-2 optical cycles reproduces the full-
            domain value to 0.1-0.6% at a 3-20x speedup. THIS DOES NOT HOLD NEAR THE PULSE'S OWN END: at
            t = 99% of the pulse, a 1-cycle and a 2-cycle lookback disagree by 73% -- the integrand there is
            NOT dominated by short excursion times the same way, and this field gives no help whatsoever in
            that region (see `computeHarmonicSpectrum`'s own docstring, which already avoids it by
            truncating `times` short of the pulse's end). Defaults to `Inf`, under which
            `max(t0,t-Inf) = t0` exactly -- the full, unrestricted domain, so every existing result is
            reproduced byte-for-byte unless this field is set explicitly.
    + printBefore         ::Bool      ... True if the settings are printed before the computation starts.
"""
struct Settings
    multipoles            ::Array{Basics.EmMultipole,1}
    gauges                ::Array{Basics.UseGauge,1}
    volkov                ::Volkov.AbstractVolkovState
    lambda                ::Int64
    epsilon               ::Float64
    mj                    ::AngularM64
    times                 ::Array{Float64,1}
    pMax                  ::Float64
    radialTolerance       ::Float64
    tauTolerance          ::Float64
    tauLookback           ::Float64
    printBefore           ::Bool
end


"""
`HighHarmonics.Settings()`  ... constructor for the default values of high-harmonic-generation computations.
        A `settings::HighHarmonics.Settings` is returned.
"""
function Settings()
    Settings( [Basics.E1], [Basics.UseCoulomb], Volkov.PlaneWaveVolkov(), 1, 0.0, AngularM64(1//2), Float64[], 12.0, 1.0e-6, 1.0e-4, Inf, false )
end


"""
`HighHarmonics.Settings(set::HighHarmonics.Settings; multipoles=.., gauges=.., volkov=.., lambda=.., epsilon=..,
                                                       mj=.., times=.., pMax=.., radialTolerance=..,
                                                       tauTolerance=.., tauLookback=.., printBefore=..)`
    ... constructor for modifying the given HighHarmonics.Settings by 'overwriting' the previously selected
        parameters. A settings::HighHarmonics.Settings is returned.
"""
function Settings(set::HighHarmonics.Settings;
    multipoles::Union{Nothing,Array{Basics.EmMultipole,1}}=nothing,
    gauges::Union{Nothing,Array{Basics.UseGauge,1}}=nothing,   volkov::Union{Nothing,Volkov.AbstractVolkovState}=nothing,
    lambda::Union{Nothing,Int64}=nothing,                      epsilon::Union{Nothing,Float64}=nothing,
    mj::Union{Nothing,AngularM64}=nothing,                     times::Union{Nothing,Array{Float64,1}}=nothing,
    pMax::Union{Nothing,Float64}=nothing,                      radialTolerance::Union{Nothing,Float64}=nothing,
    tauTolerance::Union{Nothing,Float64}=nothing,              tauLookback::Union{Nothing,Float64}=nothing,
    printBefore::Union{Nothing,Bool}=nothing)

    if  isnothing(multipoles)         multipolesx      = set.multipoles        else   multipolesx      = multipoles       end
    if  isnothing(gauges)             gaugesx          = set.gauges            else   gaugesx          = gauges           end
    if  isnothing(volkov)             volkovx          = set.volkov            else   volkovx          = volkov           end
    if  isnothing(lambda)             lambdax          = set.lambda            else   lambdax          = lambda           end
    if  isnothing(epsilon)            epsilonx         = set.epsilon           else   epsilonx         = epsilon          end
    if  isnothing(mj)                 mjx              = set.mj                else   mjx              = mj               end
    if  isnothing(times)              timesx           = set.times             else   timesx           = times            end
    if  isnothing(pMax)               pMaxx            = set.pMax              else   pMaxx            = pMax             end
    if  isnothing(radialTolerance)    radialTolerancex = set.radialTolerance   else   radialTolerancex = radialTolerance  end
    if  isnothing(tauTolerance)       tauTolerancex    = set.tauTolerance      else   tauTolerancex    = tauTolerance     end
    if  isnothing(tauLookback)        tauLookbackx     = set.tauLookback       else   tauLookbackx     = tauLookback      end
    if  isnothing(printBefore)        printBeforex     = set.printBefore       else   printBeforex     = printBefore      end

    Settings( multipolesx, gaugesx, volkovx, lambdax, epsilonx, mjx, timesx, pMaxx, radialTolerancex, tauTolerancex,
              tauLookbackx, printBeforex )
end


function Base.show(io::IO, settings::HighHarmonics.Settings)
    println(io, "multipoles:         $(settings.multipoles)  ")
    println(io, "gauges:             $(settings.gauges)  ")
    println(io, "volkov:             $(settings.volkov)  ")
    println(io, "lambda:             $(settings.lambda)  ")
    println(io, "epsilon:            $(settings.epsilon)  ")
    println(io, "mj:                 $(settings.mj)  ")
    println(io, "times:              $(settings.times)  ")
    println(io, "pMax:               $(settings.pMax)  ")
    println(io, "radialTolerance:    $(settings.radialTolerance)  ")
    println(io, "tauTolerance:       $(settings.tauTolerance)  ")
    println(io, "tauLookback:        $(settings.tauLookback)  ")
    println(io, "printBefore:        $(settings.printBefore)  ")
end


"""
`struct  HighHarmonics.Computation`
    ... defines a type for a high-harmonic-generation computation of a single bound electron's response to an
        intense, linearly polarized laser pulse.

    + scheme              ::HighHarmonics.AbstractHighHarmonicsScheme   ... Scheme (kind) of HHG computation.
    + nuclearModel        ::Nuclear.Model                               ... Model, charge and parameters of the nucleus.
    + grid                ::Radial.Grid                                 ... The radial grid to be used for the computation.
    + initialOrbital      ::Radial.Orbital                              ... The (single-active-electron) bound orbital driven by the pulse.
    + beam                ::Pulse.AbstractBeam                          ... Amplitude, frequency and CEP of the driving pulse (LINEARLY polarized).
    + envelope            ::Pulse.AbstractEnvelope                      ... Temporal shape of the driving pulse.
    + settings            ::HighHarmonics.Settings                      ... communicates the general settings of the computation.
"""
struct  Computation
    scheme                ::AbstractHighHarmonicsScheme
    nuclearModel          ::Nuclear.Model
    grid                  ::Radial.Grid
    initialOrbital        ::Radial.Orbital
    beam                  ::Pulse.AbstractBeam
    envelope              ::Pulse.AbstractEnvelope
    settings              ::HighHarmonics.Settings
end


include("module-HighHarmonics-inc-direct-recombination.jl")


"""
`HighHarmonics.perform(comp::HighHarmonics.Computation)`
    ... performs the high-harmonic-generation computation specified by `comp.scheme`, dispatching to the one
        `-inc-` file that implements it. For `HighHarmonicGenerationScheme`, an `Array{Float64,1}` of the
        dipole velocity v(t), parallel to `comp.settings.times`, is returned; see
        `computeHighHarmonicGenerationDipoleVelocity`'s own docstring for the formula evaluated.
"""
function perform(comp::HighHarmonics.Computation)
    any(m -> m != Basics.E1, comp.settings.multipoles)  &&
        error("HighHarmonics.perform(): only multipoles = [Basics.E1] is supported; the no-saddle-point " *
              "derivation this module implements is, like StrongField's, an electric-dipole theory.")
    any(g -> g != Basics.UseCoulomb, comp.settings.gauges)  &&
        error("HighHarmonics.perform(): only gauges = [Basics.UseCoulomb] (velocity gauge) is supported; the " *
              "no-saddle-point derivation this module implements relies on staying in velocity gauge throughout.")
    comp.settings.volkov isa Volkov.PlaneWaveVolkov  ||
        error("HighHarmonics.perform(): only volkov = Volkov.PlaneWaveVolkov() is supported; the collapse of " *
              "the ionization and recombination matrix elements is specific to a plane-wave continuum " *
              "completeness relation. Ask before extending this to CoulombVolkov/AtomVolkov.")
    comp.settings.epsilon == 0.0  ||
        error("HighHarmonics.perform(): only epsilon = 0.0 (linear polarization) is supported; the exact " *
              "Rayleigh-expansion collapse this module relies on (Sec. 4 of the derivation note) holds only " *
              "when the vector potential stays along one fixed axis for every tau, which is a QUALITATIVE " *
              "restriction and not a graceful approximation -- elliptical/circular polarization has not been " *
              "derived and is refused rather than silently run as if it were linear.")

    if      comp.scheme == HighHarmonicGenerationScheme()
        return( computeHighHarmonicGenerationDipoleVelocity(comp) )
    else    error("HighHarmonics.perform(): unsupported scheme $(comp.scheme).")
    end
end

end # module
