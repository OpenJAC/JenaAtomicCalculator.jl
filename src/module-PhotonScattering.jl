
"""
`module  JAC.PhotonScattering`
... a submodel of JAC for the SCATTERING OF PHOTONS at atoms and ions, i.e. for those processes that have a photon on BOTH sides of
    the reaction, or that convert an incoming photon into particles -- as distinct from the absorption and emission processes of
    PhotoIonization, PhotoExcitation, PhotoEmission and PhotoRecombination, which have a photon on one side only.

    The module is organized along three orthogonal axes, `beamType` x `process` x `approximation`, the same arrangement that
    ParticleScattering uses for massive projectiles; see module-PhotonScattering-inc-structs.jl for what each axis carries and why
    the third one is worth having.

    IMPLEMENTED TODAY: bound-free pair creation, gamma + |i(N)> --> |f(N+1)> + e^+, in module-PhotonScattering-inc-pair-creation.jl;
    Rayleigh/Raman scattering in module-PhotonScattering-inc-rayleigh.jl; Compton scattering with an ejected electron in
    module-PhotonScattering-inc-compton.jl; and resonant inelastic scattering (RIXS) in
    module-PhotonScattering-inc-resonant.jl. The last three take their channels and second-order amplitudes from KramersHeisenberg.
    Rayleigh SKIPS a resonant intermediate level, whereas RIXS keeps it and regularises the denominator with settings.width.
    This module holds the settings, lines, cross sections and tables; KramersHeisenberg only computes.

    ON COMPTON: `ComptonScattering()` with the SecondOrderGreen() approximation means inelastic scattering with an EJECTED electron, and
    `RamanScattering()` that into bound final levels. The energy of the outgoing photon is then a free variable: the results are the
    cross sections differential in this energy, or in energy and angle, for settings.NoEnergySharings energies, as well as their integrals
    above settings.minPhotonEnergy. This limit is needed since the cross section behaves like 1/omega_out for soft photons. The results
    are returned as ComptonLine rather than Line. Several electrons move independently in the local potential settings.potential, and the
    cross sections are then summed over all levels of the remaining ion.

    ON RIXS: it is likewise a FRESH implementation and is LINE-shaped, not pathway-shaped. The older module ResonantInelastic
    carries a Pathway type and takes its intermediate levels from the intermediateMultiplet that Basics.perform builds from
    intermediateConfigs; here they come from settings.gMultiplet like every other second-order process, so the module keeps ONE
    result type and ONE entry point. PhotonScattering.Settings is therefore deliberately NOT added to the intermediateMultiplet
    list in module-BasicsAZ-inc-perform.jl.

    PLANNED: scattering of TWISTED (Bessel) photon beams, for which Beam.BesselBeam already provides the beam side. Not done.

    VERIFICATION STATUS, 22-Aug-2026 -- collected here because each example branch reports only itself, and the DIFFERENCE
    between the entries is the useful part:

      FORM-FACTOR RAYLEIGH        magnitude ABSOLUTE, one part in 10^5 against N^2 sigma_Thomson, a closed form with no
                                  free prefactor; the departure at q a_0 = 1.07 shown PHYSICAL by grid refinement (four
                                  parts in 10^6 over 301 -> 1183 points). DATED. example-Pd.jl branch a.
      FORM-FACTOR COMPTON         both LIMITS verified -- sigma ~ omega^2 at small q from S(q) ~ N q^2 <r^2>/3, and
                                  sigma/N sigma_T rising toward 1 -- the middle resting on the closure approximation.
                                  Undated. example-Pd.jl branch b.
      RAYLEIGH / RAMAN, 2nd order magnitude ABSOLUTE since 23-Dec-2026, the prefactor being derived from the emission rate of
                                  PhotoEmission: (8 pi/3) alpha^4 omega^4 alpha_d^2 with the polarizability of the same
                                  intermediate levels, (sum f)^2 sigma_Thomson far above them, and detailed balance for
                                  open shells. The result is as complete as the given intermediate levels.
      RESONANT (RIXS)             magnitude ABSOLUTE as above: the Breit-Wigner formula with the partial widths of PhotoEmission
                                  for isolated resonances. The total width is an input and not computed.
      ANGULAR DISTRIBUTION        for Rayleigh, Raman and RIXS with all multipoles interfering: equal to the explicit sum over all
                                  magnetic quantum numbers, with the multipole phases of the plane wave alpha.e exp(ikz), and equal
                                  on resonance to the anisotropy functions of PhotoEmission.
      POLARIZATION                for the same processes, 29-Dec-2026: the cross section for polarized incident light and the Stokes
                                  parameters of the scattered photon agree to 1.0e-13 with a direct three-dimensional integration of
                                  alpha.e exp(ikr) for Z = 60, i.e. without any multipole expansion. For carbon and neon at 4 keV,
                                  elastic photons are polarized as by free electrons. Not for Compton scattering, form factors and
                                  twisted beams.
      COMPLETE SPECTRUM           for ions with one electron, with gMultiplet = KramersHeisenberg.oneElectronSpectrum(): both gauges agree
                                  to six digits from hydrogen to U^91+ for all multipoles; the exact polarizability and Raman
                                  amplitudes of hydrogen, the Thomson amplitude of the negative-energy states and the diamagnetic
                                  susceptibility are reproduced. Above the ionization threshold, the amplitude is complex: it agrees for
                                  hydrogen with the exact one to 1.0e-4, and its imaginary part with the photoionization cross section
                                  (optical theorem). Not for photon energies that suffice for pair creation.
      CLOSED SHELLS               Rayleigh scattering with independent electrons in a local potential, with gMultiplet as above but for
                                  this potential, 25-Dec-2026: both gauges agree; for neon and xenon in the Dirac-Fock-Slater potential,
                                  the forward scattering factors f1 agree with tabulated X-ray data to 2 % and f2 to 15 % between 0.3
                                  (Xe: 2) and 8 keV. Not for light atoms and outer shells at low energies, where the electrons respond
                                  to each other: the static polarizability of neon is 40 % too large.
      OPEN SHELLS AND RAMAN       in the same model, 29-Dec-2026: the amplitudes are equal to the explicit sum over all many-electron
                                  levels of independent electrons, and both gauges agree. The forward scattering factor of carbon
                                  agrees at 1 keV with tabulated X-ray data to 0.2 %. Near an inner-shell threshold, the position and
                                  strength of the resonances are only approximate. If gMultiplet consists of many-electron levels instead,
                                  the continuum and the diamagnetic part of M1 are missing.
      COMPTON, EJECTED ELECTRON   for ions with one electron, 25-Dec-2026: d sigma/d omega_out of hydrogen in dipole approximation agrees
                                  with exact non-relativistic values to 1.0e-3 or better, and to 5.0e-3 for the softest photons in a
                                  box of 100 a.u. For Z = 10 at 27.2 keV with L <= 4, the integrated cross section exceeds that of the
                                  A^2 term alone by 2 %, and both gauges agree to 1.0e-6 in the Compton peak. Not yet compared with
                                  relativistic data for heavy ions.
      COMPTON, SEVERAL ELECTRONS  for independent electrons in the Dirac-Fock-Slater potential, 29-Dec-2026: d sigma/d Omega of neon at 5
                                  and 10 keV agrees to 1 % or better from 60 degrees on with that of the A^2 term for the same orbitals,
                                  and to 2 % from 90 degrees on with tabulated incoherent scattering functions. The spectrum of the
                                  photons scattered at 5 keV agrees with the A^2 term to 2 % in the Compton peak, 30-Dec-2026; see
                                  example-Pf.jl branch c. For carbon at small angles, the potential is not good enough. The excitation
                                  into bound levels is not included.
      BOUND-FREE PAIR CREATION    energy conservation and the lowered threshold verified; detailed balance against the
                                  annihilation crossing partner FAILS, with prefactor and amplitude both implicated.
                                  Undated. example-Pa.jl.

    WHAT NO TEST HERE CONSTRAINS. An overall PHASE. The exchange (Hermiticity) test of example-Pb.jl branch c returns
    exactly zero for every channel and the result is VACUOUS: bound-bound E1 amplitudes over real non-resonant denominators
    are purely real, so conjugation is the identity and A = A. The repair is impossible in principle -- making the
    amplitude complex requires a width, and a width breaks the relation, a decaying state genuinely violating time
    reversal. Only the RELATIVE sign between orderings is established, by the additivity test.
"""
module PhotonScattering

using  Printf,
        ..AngularMomentum, ..AtomicState, ..Basics, ..Beam, ..Bsplines, ..Continuum, ..Defaults, ..ManyElectron, ..Nuclear,
        ..FormFactor, ..KramersHeisenberg, ..ParticleScattering, ..PhotoEmission, ..Radial, ..TableStrings

using  ..KramersHeisenberg: AbstractTimeOrdering, AbsorbThenEmit, EmitThenAbsorb


include("module-PhotonScattering-inc-structs.jl")


"""
`struct  PhotonScattering.Settings  <:  AbstractProcessSettings`
    ... defines a type for the settings of a photon-scattering computation.

    + process             ::PhotonScattering.AbstractPhotonProcess          ... what happens to the target.
    + approximation       ::PhotonScattering.AbstractScatteringApproximation ... how the amplitude is evaluated.
    + beamType            ::Beam.AbstractBeamType                           ... how the incoming photon is prepared.
    + photonEnergies      ::Array{Float64,1}    ... energies of the incoming photon [in the user-specified energy unit].
    + multipoles          ::Array{EmMultipole,1}
        ... multipoles of the radiation field to be included. For pair creation the incoming photon carries omega > 2 m c^2, i.e.
            q a_0 > 274, so the series is short only where the captured electron sits close to the nucleus; cf. the note on q <r> in
            module-ParticleScattering-inc-annihilation.jl, which applies here unchanged.
    + gauges              ::Array{UseGauge,1}   ... gauges in which the amplitudes are evaluated; two that disagree are the standard
                                                    internal check on a photon amplitude, so both are the default.
    + minPhotonEnergy     ::Float64
        ... lower limit for the energy of the outgoing photon [in the user-specified energy unit], used only for Compton scattering with
            an ejected electron and required there since the cross section behaves like 1/omega_out for soft photons.
    + NoEnergySharings    ::Int64
        ... number of energies of the outgoing photon between minPhotonEnergy and the largest possible one; used only for Compton
            scattering with an ejected electron. These are Gauss-Legendre points: for hydrogen, 6 to 8 of them give the integral to
            1 % if minPhotonEnergy is about 10 % of the largest energy, and 12 if it is only 2 %. A Compton peak that is narrow
            compared with the range of energies needs more: about 20 for the outer electrons of neon at 5 to 10 keV and a range of 1 keV,
            where 8 points can be wrong by 10 % and more. For several electrons, this is the number for the most weakly bound subshell;
            it is reduced for the others in line with their smaller range of energies.
    + polarThetas         ::Array{Float64,1}    ... polar angles at which the differential observables are wanted [rad].
    + polarPhis           ::Array{Float64,1}    ... azimuthal angles [rad].
    + incidentStokes      ::ExpStokes
        ... Stokes parameters of the incident light with respect to the x axis, from which the azimuthal angles are counted; it is
            unpolarized by default. Only Rayleigh, Raman and resonant scattering with SecondOrderGreen() support polarized light.
    + maxKappa            ::Int64
        ... largest |kappa| of the continuum particle to be included. For Compton scattering, J_i + 1/2 + 2L is needed for multipoles
            up to order L.
    + gMultiplet          ::Union{Multiplet, Array{AtomicState.GreenChannel,1}}
        ... the intermediate levels over which a SECOND-order amplitude is summed, needed by every SecondOrderGreen process and
            ignored by a first-order one. Compton scattering with an ejected electron requires the complete spectrum of
            KramersHeisenberg.oneElectronSpectrum(). The same spectrum, but for the potential of the nucleus and the electrons together,
            can be used for the Rayleigh, Raman and Compton scattering on atoms and ions with several electrons. Either a plain Multiplet --
            typically a short, explicitly chosen list of 2-4 levels, which is what makes the sum inspectable -- or a Green expansion,
            exactly as MultiPhotonTransition accepts both.
    + potential           ::Radial.Potential
        ... local potential of the nucleus and the electrons together, in which the ejected electron moves; needed only for the Compton
            scattering on several electrons, and it must be the potential from which gMultiplet was computed. Empty by default.
    + width               ::Float64
        ... resonance width Gamma of the intermediate levels [a.u.], read ONLY by ResonantScattering(). It regularises the
            resonant denominator as E_i + omega_in - E_nu + i*Gamma/2, which is what lets RIXS be evaluated ON resonance where
            Rayleigh must skip. It is zero by default, and the resonant pipeline refuses to run with a zero width rather than
            dividing by something arbitrarily small.
    + impactVectors       ::Array{Tuple{Float64,Float64},1}
        ... (bPerp [a.u.], phiB [rad]) impact vectors of the atom from the beam axis, read ONLY by a twisted beam. A
            vortex beam is not translationally invariant, so where the atom sits relative to the axis is a physical
            variable rather than a convention, and scanning it is how the vortex structure is seen. Ignored for a plane
            wave. Default [(0., 0.)], a single on-axis entry.
    + selfTolerance       ::Float64
        ... a resonant intermediate level, where the energy denominator vanishes, is SKIPPED once |denominator| falls below this
            value. That is the boundary between non-resonant and resonant scattering, and it is guarded rather than hidden: the
            perturbative expression is simply not defined there.
    + printBefore         ::Bool                ... True, if all lines are printed before their evaluation.
    + lineSelection       ::LineSelection       ... Specifies the selected levels, if any.
"""
struct Settings  <:  AbstractProcessSettings
    process               ::PhotonScattering.AbstractPhotonProcess
    approximation         ::PhotonScattering.AbstractScatteringApproximation
    beamType              ::Beam.AbstractBeamType
    photonEnergies        ::Array{Float64,1}
    multipoles            ::Array{EmMultipole,1}
    gauges                ::Array{UseGauge,1}
    minPhotonEnergy       ::Float64
    NoEnergySharings      ::Int64
    polarThetas           ::Array{Float64,1}
    polarPhis             ::Array{Float64,1}
    incidentStokes        ::ExpStokes
    maxKappa              ::Int64
    gMultiplet            ::Union{Multiplet, Array{AtomicState.GreenChannel,1}}
    potential             ::Radial.Potential
    impactVectors         ::Array{Tuple{Float64,Float64},1}
    width                 ::Float64
    selfTolerance         ::Float64
    printBefore           ::Bool
    lineSelection         ::LineSelection
end


"""
`PhotonScattering.Settings()`  ... constructor for the default PhotonScattering.Settings.
        A `settings::PhotonScattering.Settings` is returned.
"""
function Settings()
    Settings( PhotonScattering.BoundFreePairCreation(), PhotonScattering.FirstOrderVertex(), Beam.PlaneWave(),
              Float64[], EmMultipole[E1], UseGauge[Basics.UseCoulomb, Basics.UseBabushkin], 0., 0, Float64[], Float64[],
              ExpStokes(0., 0., 0.), 4, Multiplet(), Radial.Potential(), [(0., 0.)], 0., 1.0e-8, false, LineSelection() )
end


"""
`PhotonScattering.Settings(set::PhotonScattering.Settings;
    process::Union{Nothing,PhotonScattering.AbstractPhotonProcess}=nothing,
    approximation::Union{Nothing,PhotonScattering.AbstractScatteringApproximation}=nothing,
    beamType::Union{Nothing,Beam.AbstractBeamType}=nothing,      photonEnergies::Union{Nothing,Array{Float64,1}}=nothing,
    multipoles::Union{Nothing,Array{EmMultipole,1}}=nothing,     gauges::Union{Nothing,Array{UseGauge,1}}=nothing,
    minPhotonEnergy::Union{Nothing,Float64}=nothing,             NoEnergySharings::Union{Nothing,Int64}=nothing,
    polarThetas::Union{Nothing,Array{Float64,1}}=nothing,        polarPhis::Union{Nothing,Array{Float64,1}}=nothing,
    incidentStokes::Union{Nothing,ExpStokes}=nothing,            maxKappa::Union{Nothing,Int64}=nothing,
    gMultiplet::Union{Nothing,Multiplet,Array{AtomicState.GreenChannel,1}}=nothing,
    potential::Union{Nothing,Radial.Potential}=nothing,
    impactVectors::Union{Nothing,Array{Tuple{Float64,Float64},1}}=nothing,
    width::Union{Nothing,Float64}=nothing,                       selfTolerance::Union{Nothing,Float64}=nothing,
    printBefore::Union{Nothing,Bool}=nothing,                    lineSelection::Union{Nothing,LineSelection}=nothing)`

    ... constructor for modifying the given PhotonScattering.Settings by 'overwriting' the previously selected parameters.
        A `settings::PhotonScattering.Settings` is returned.
"""
function Settings(set::PhotonScattering.Settings;
    process::Union{Nothing,PhotonScattering.AbstractPhotonProcess}=nothing,
    approximation::Union{Nothing,PhotonScattering.AbstractScatteringApproximation}=nothing,
    beamType::Union{Nothing,Beam.AbstractBeamType}=nothing,      photonEnergies::Union{Nothing,Array{Float64,1}}=nothing,
    multipoles::Union{Nothing,Array{EmMultipole,1}}=nothing,     gauges::Union{Nothing,Array{UseGauge,1}}=nothing,
    minPhotonEnergy::Union{Nothing,Float64}=nothing,             NoEnergySharings::Union{Nothing,Int64}=nothing,
    polarThetas::Union{Nothing,Array{Float64,1}}=nothing,        polarPhis::Union{Nothing,Array{Float64,1}}=nothing,
    incidentStokes::Union{Nothing,ExpStokes}=nothing,            maxKappa::Union{Nothing,Int64}=nothing,
    gMultiplet::Union{Nothing,Multiplet,Array{AtomicState.GreenChannel,1}}=nothing,
    potential::Union{Nothing,Radial.Potential}=nothing,
    impactVectors::Union{Nothing,Array{Tuple{Float64,Float64},1}}=nothing,
    width::Union{Nothing,Float64}=nothing,                       selfTolerance::Union{Nothing,Float64}=nothing,
    printBefore::Union{Nothing,Bool}=nothing,                    lineSelection::Union{Nothing,LineSelection}=nothing)

    if  isnothing(process)          processx        = set.process         else  processx        = process         end
    if  isnothing(approximation)    approximationx  = set.approximation   else  approximationx  = approximation   end
    if  isnothing(beamType)         beamTypex       = set.beamType        else  beamTypex       = beamType        end
    if  isnothing(photonEnergies)   photonEnergiesx = set.photonEnergies  else  photonEnergiesx = photonEnergies  end
    if  isnothing(multipoles)       multipolesx     = set.multipoles      else  multipolesx     = multipoles      end
    if  isnothing(gauges)           gaugesx         = set.gauges          else  gaugesx         = gauges          end
    if  isnothing(minPhotonEnergy)  minPhotonEnergyx  = set.minPhotonEnergy  else minPhotonEnergyx  = minPhotonEnergy  end
    if  isnothing(NoEnergySharings) NoEnergySharingsx = set.NoEnergySharings else NoEnergySharingsx = NoEnergySharings end
    if  isnothing(polarThetas)      polarThetasx    = set.polarThetas     else  polarThetasx    = polarThetas     end
    if  isnothing(polarPhis)        polarPhisx      = set.polarPhis       else  polarPhisx      = polarPhis       end
    if  isnothing(incidentStokes)   incidentStokesx = set.incidentStokes  else  incidentStokesx = incidentStokes  end
    if  isnothing(maxKappa)         maxKappax       = set.maxKappa        else  maxKappax       = maxKappa        end
    if  isnothing(gMultiplet)       gMultipletx     = set.gMultiplet      else  gMultipletx     = gMultiplet      end
    if  isnothing(potential)        potentialx      = set.potential       else  potentialx      = potential       end
    if  isnothing(impactVectors)    impactVectorsx    = set.impactVectors    else impactVectorsx    = impactVectors    end
    if  isnothing(width)            widthx          = set.width           else  widthx          = width           end
    if  isnothing(selfTolerance)    selfTolerancex  = set.selfTolerance   else  selfTolerancex  = selfTolerance   end
    if  isnothing(printBefore)      printBeforex    = set.printBefore     else  printBeforex    = printBefore     end
    if  isnothing(lineSelection)    lineSelectionx  = set.lineSelection   else  lineSelectionx  = lineSelection   end

    Settings( processx, approximationx, beamTypex, photonEnergiesx, multipolesx, gaugesx, minPhotonEnergyx,
              NoEnergySharingsx, polarThetasx, polarPhisx, incidentStokesx, maxKappax, gMultipletx, potentialx, impactVectorsx,
              widthx, selfTolerancex, printBeforex, lineSelectionx )
end


function Base.show(io::IO, settings::PhotonScattering.Settings)
    println(io, "process:               $(settings.process)  ")
    println(io, "approximation:         $(settings.approximation)  ")
    println(io, "beamType:              $(settings.beamType)  ")
    println(io, "photonEnergies:        $(settings.photonEnergies)  ")
    println(io, "multipoles:            $(settings.multipoles)  ")
    println(io, "gauges:                $(settings.gauges)  ")
    println(io, "minPhotonEnergy:       $(settings.minPhotonEnergy)  ")
    println(io, "NoEnergySharings:      $(settings.NoEnergySharings)  ")
    println(io, "polarThetas:           $(settings.polarThetas)  ")
    println(io, "polarPhis:             $(settings.polarPhis)  ")
    println(io, "incidentStokes:        $(settings.incidentStokes)  ")
    println(io, "maxKappa:              $(settings.maxKappa)  ")
    println(io, "gMultiplet:            $(typeof(settings.gMultiplet))  ")
    println(io, "potential:             $(settings.potential.name) on $(length(settings.potential.Zr)) points  ")
    println(io, "impactVectors:         $(settings.impactVectors)  ")
    println(io, "width:                 $(settings.width)  ")
    println(io, "selfTolerance:         $(settings.selfTolerance)  ")
    println(io, "printBefore:           $(settings.printBefore)  ")
    println(io, "lineSelection:         $(settings.lineSelection)  ")
end


"""
`PhotonScattering.checkCombination(settings::PhotonScattering.Settings)`
    ... to check, BEFORE anything is computed, that the requested (beamType, process, approximation) triple is one the module can
        actually evaluate. Nothing is returned if it can; otherwise this raises. The three axes are orthogonal by design, which
        means most of the grid is EMPTY, and a Settings object can be constructed for any point on it -- so without this check a
        request for a Bessel beam or a form-factor amplitude would be accepted and silently answered with plane-wave second-order
        numbers. That is the failure mode this exists to prevent, and it follows the fallback pattern of
        ParticleScattering.scatteringPotential.

        TWO KINDS OF REFUSAL, deliberately worded differently, because they tell the user to do different things. A combination
        that is NOT YET IMPLEMENTED is a feature to wait for. A combination that is MEANINGLESS is a request to rethink: bound-free
        pair creation has ONE vertex, so SecondOrderGreen is not a more expensive version of it but a category error, and a
        second-order process cannot be evaluated with FirstOrderVertex for the same reason in reverse.
"""
function checkCombination(settings::PhotonScattering.Settings)
    secondOrder = [PhotonScattering.RayleighScattering(), PhotonScattering.ComptonScattering(),
                   PhotonScattering.RamanScattering(),    PhotonScattering.ResonantScattering()]
    firstOrder  = [PhotonScattering.BoundFreePairCreation()]

    # (a) meaningless combinations -- the order of the process and the order of the approximation disagree
    if      settings.process in firstOrder   &&  !(settings.approximation == PhotonScattering.FirstOrderVertex())
        error("\n\nThe combination\n    process       = $(settings.process)\n" *
              "    approximation = $(settings.approximation)\n\n" *
              "does not describe anything. Bound-free pair creation has a SINGLE photon vertex, so FirstOrderVertex() is not an " *
              "approximation to it -- it is exact, and is the only setting that means anything. SecondOrderGreen() and " *
              "FormFactorApproximation() both presuppose two vertices. Use FirstOrderVertex().")
    elseif  settings.process in secondOrder  &&  settings.approximation == PhotonScattering.FirstOrderVertex()
        error("\n\nThe combination\n    process       = $(settings.process)\n" *
              "    approximation = $(settings.approximation)\n\n" *
              "does not describe anything. A scattering process has TWO photon vertices -- one for the incoming photon and one " *
              "for the outgoing -- so it cannot be evaluated with a single-vertex amplitude. Use SecondOrderGreen().")
    end

    # (b) not yet implemented
    if      settings.beamType isa Beam.BesselBeam  &&
            !(settings.approximation == PhotonScattering.FormFactorApproximation()  &&
              settings.process in [PhotonScattering.RayleighScattering(), PhotonScattering.ComptonScattering()])
        error("\n\nA Bessel beam is implemented only in the FORM-FACTOR approximation, and only for Rayleigh and Compton.\n" *
              "    process       = $(settings.process)\n    approximation = $(settings.approximation)\n\n" *
              "The reason is structural rather than incidental: a twisted beam is a coherent superposition of plane waves on a " *
              "cone, and superposing a SECOND-ORDER amplitude over that cone needs the partial-wave/OAM coupling that " *
              "ParticleScattering also declined to re-derive. In the form-factor approximation the amplitude depends only on " *
              "the momentum transfer q, so the superposition collapses to a one-dimensional integral. Use " *
              "FormFactorApproximation() with RayleighScattering() or ComptonScattering().")
    elseif  !(settings.beamType isa Beam.PlaneWave)  &&  !(settings.beamType isa Beam.BesselBeam)
        error("\n\nNo photon-scattering process is implemented for\n    beamType = $(settings.beamType)\n\n" *
              "Implemented today: Beam.PlaneWave() for every supported process, and Beam.BesselBeam() in the form-factor " *
              "approximation for Rayleigh and Compton. Beam.LaguerreGauss awaits the same treatment.")
    elseif  settings.approximation == PhotonScattering.FormFactorApproximation()  &&
            !(settings.process in [PhotonScattering.RayleighScattering(), PhotonScattering.ComptonScattering()])
        error("\n\nThe form-factor approximation does not apply to\n    process = $(settings.process)\n\n" *
              "It is available for RayleighScattering() and ComptonScattering() only, and that is a limit of the physics " *
              "rather than of the implementation: the form factor describes a target that returns to its initial state and " *
              "carries no intermediate levels at all, so it cannot express a RAMAN transition into a different discrete level " *
              "nor a RESONANT amplitude, both of which live entirely in the sum over intermediates. Use SecondOrderGreen().")
    end

    # (c) the energy sharings belong to Compton scattering with an ejected electron, and to no other process
    if  settings.process == PhotonScattering.ComptonScattering()  &&  settings.approximation == PhotonScattering.SecondOrderGreen()
        if  settings.minPhotonEnergy <= 0.  ||  settings.NoEnergySharings < 1
            error("PhotonScattering: Compton scattering with an ejected electron needs minPhotonEnergy > 0 and NoEnergySharings > 0, " *
                  "since the cross section behaves like 1/omega_out for soft photons; the given values are " *
                  "$(settings.minPhotonEnergy) and $(settings.NoEnergySharings). For inelastic scattering into BOUND levels, which was " *
                  "previously also available as ComptonScattering(), use RamanScattering().")
        end
    elseif  settings.minPhotonEnergy != 0.  ||  settings.NoEnergySharings != 0  ||  !isempty(settings.potential.Zr)
        error("PhotonScattering: minPhotonEnergy, NoEnergySharings and potential apply only to ComptonScattering() with " *
              "SecondOrderGreen(); for " *
              "all other processes, they have no effect and must not be set.")
    end

    # (d) polarized incident light
    stokes = settings.incidentStokes;    degree = sqrt(stokes.P1^2 + stokes.P2^2 + stokes.P3^2)
    if  !(degree <= 1. + 1.0e-10)
        error("PhotonScattering: the degree of polarization sqrt(P1^2 + P2^2 + P3^2) = $degree of incidentStokes must not exceed 1.")
    elseif  degree > 0.  &&  !(settings.approximation == PhotonScattering.SecondOrderGreen()  &&
                               settings.process in [PhotonScattering.RayleighScattering(), PhotonScattering.RamanScattering(),
                                                    PhotonScattering.ResonantScattering()])
        error("PhotonScattering: polarized incident light is supported only for Rayleigh, Raman and resonant scattering with " *
              "SecondOrderGreen(); for all other processes and approximations, incidentStokes has no effect and must not be set.")
    end

    return( nothing )
end


"""
`PhotonScattering.computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid,
                               settings::PhotonScattering.Settings; output=true)`
    ... the single entry point of the module, reached from Basics.perform(::Atomic.Computation). It dispatches on settings.process,
        every process having its own pipeline in its own -inc- file, and a process that is named but not yet implemented saying so
        rather than failing obscurely. An Array{PhotonScattering.Line,1}, or an Array{PhotonScattering.ComptonLine,1} for Compton
        scattering with an ejected electron, is returned if output=true, and nothing otherwise.
"""
function computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid,
                      settings::PhotonScattering.Settings; output=true)
    PhotonScattering.checkCombination(settings)
    # The APPROXIMATION axis is consulted before the process axis: a form-factor request is answered by one pipeline for
    # every process it supports, there being no sum over intermediate states to specialise.
    if      settings.beamType isa Beam.BesselBeam
        return( PhotonScattering.computeTwistedLines(finalMultiplet, initialMultiplet, nm, grid, settings; output=output) )
    elseif  settings.approximation == PhotonScattering.FormFactorApproximation()
        return( PhotonScattering.computeFormFactorLines(finalMultiplet, initialMultiplet, nm, grid, settings; output=output) )
    elseif  settings.process == PhotonScattering.BoundFreePairCreation()
        return( PhotonScattering.computePairCreationLines(finalMultiplet, initialMultiplet, nm, grid, settings; output=output) )
    elseif  settings.process == PhotonScattering.ComptonScattering()
        return( PhotonScattering.computeComptonLines(initialMultiplet, nm, grid, settings; output=output) )
    elseif  settings.process in [PhotonScattering.RayleighScattering(), PhotonScattering.RamanScattering()]
        return( PhotonScattering.computeRayleighLines(finalMultiplet, initialMultiplet, nm, grid, settings; output=output) )
    elseif  settings.process == PhotonScattering.ResonantScattering()
        return( PhotonScattering.computeResonantLines(finalMultiplet, initialMultiplet, nm, grid, settings; output=output) )
    else
        error("PhotonScattering: no pipeline for process $(settings.process).")
    end
end


"""
`PhotonScattering.displaySupportedCombinations(stream::IO)`
    ... to print which (beamType, process, approximation) combinations this module can evaluate and which it cannot, so that a user
        can ask BEFORE running rather than discover it by being refused. A neat table is printed but nothing is returned otherwise.

        The three axes are orthogonal by design and most of the grid is therefore empty. That is a feature -- the empty places are
        named so the intended scope is visible -- but it does mean the supported set is much smaller than the type system allows,
        and it is worth being able to see it at a glance.
"""
function displaySupportedCombinations(stream::IO)
    nx = 118
    println(stream, " ")
    println(stream, "  PhotonScattering: which combinations can be computed today")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "    beamType        process                  approximation             state")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "    PlaneWave       BoundFreePairCreation    FirstOrderVertex          YES")
    println(stream, "    PlaneWave       RayleighScattering       SecondOrderGreen          YES")
    println(stream, "    PlaneWave       RamanScattering          SecondOrderGreen          YES")
    println(stream, "    PlaneWave       ResonantScattering       SecondOrderGreen          YES  (needs settings.width > 0)")
    println(stream, "    PlaneWave       ComptonScattering        SecondOrderGreen          YES  (ejected electron)")
    println(stream, "    PlaneWave       RayleighScattering       FormFactorApproximation   YES  (elastic only; carries the")
    println(stream, "    PlaneWave       ComptonScattering        FormFactorApproximation   YES   Thomson absolute check)")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "    BesselBeam      any                      any                       not implemented")
    println(stream, "    LaguerreGauss   any                      any                       not implemented")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, "    any             BoundFreePairCreation    SecondOrderGreen          MEANINGLESS -- one vertex only")
    println(stream, "    any             any scattering process   FirstOrderVertex          MEANINGLESS -- two vertices")
    println(stream, "    any             Raman / Resonant         FormFactorApproximation   MEANINGLESS -- no intermediates")
    println(stream, "  ", TableStrings.hLine(nx))
    println(stream, " ")
    println(stream, "  ComptonScattering with SecondOrderGreen means scattering with an EJECTED electron and needs")
    println(stream, "  settings.minPhotonEnergy and settings.NoEnergySharings, and settings.potential for several electrons. Use")
    println(stream, "  RamanScattering for BOUND final levels.")
    println(stream, "  RayleighScattering and RamanScattering with SecondOrderGreen include the continuum, for several electrons in the")
    println(stream, "  model of independent electrons, if settings.gMultiplet = KramersHeisenberg.oneElectronSpectrum(...).")
    println(stream, " ")

    return( nothing )
end



include("module-PhotonScattering-inc-pair-creation.jl")
include("module-PhotonScattering-inc-rayleigh.jl")
include("module-PhotonScattering-inc-compton.jl")
include("module-PhotonScattering-inc-resonant.jl")
include("module-PhotonScattering-inc-formfactor.jl")
include("module-PhotonScattering-inc-twisted.jl")

end # module
