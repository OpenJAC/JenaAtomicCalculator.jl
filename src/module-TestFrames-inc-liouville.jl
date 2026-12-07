
# Functions in this file cover: open quantum systems and Liouville-space computations.
# Alphabetical order within this file.


"""
`TestFrames.testLiouvilleRaises(f::Function, fragment::String)`
    ... calls the given zero-argument function and asks whether it raised an error whose message contains the given
        fragment. A `raisedAsExpected::Bool` is returned, and `false` both when nothing was raised and when something
        else was.

        THE FRAGMENT IS WHAT MAKES A GUARD TEST WORTH RUNNING. A bare `@test_throws` passes when the call dies of an
        EARLIER and unrelated fault, so a broken guard and a masked guard look alike -- and a guard that cannot fail is
        decoration. Matching the message pins the test to the refusal the guard exists to make.
"""
function testLiouvilleRaises(f::Function, fragment::String)
    try
        f()
    catch  ex
        return( occursin(fragment, sprint(showerror, ex)) )
    end

    return( false )
end


"""
`TestFrames.testLiouvilleSpace(energies::Array{Float64,1}, notations::Array{String,1}; withLoss::Bool=false)`
    ... builds a hand-made Liouville level space from a list of level energies [Hartree] and their notations, optionally
        with a loss state appended as the last row. A `space::Liouville.LevelSpace` is returned.

        IT BYPASSES THE SCF ON PURPOSE, AND THAT IS WHAT MAKES THESE TESTS CHEAP ENOUGH TO LIVE IN THE SUITE. Every
        analytic check below needs only level energies and dipoles, so taking them from a real atom would spend minutes
        of self-consistent field for inputs the closed form never looks at -- while making the test's verdict depend on
        the structure code rather than on the evolution it is meant to judge. The dipoles are supplied the same way, as a
        matrix handed straight to `Liouville.CouplingMatrix`.
"""
function testLiouvilleSpace(energies::Array{Float64,1}, notations::Array{String,1}; withLoss::Bool=false)
    states = Liouville.BasisState[]
    for  (i, en)  in  enumerate(energies)
        level = Level( AngularJ64(1//2), AngularM64(1//2), Basics.plus, i, en, 0., false, Basis(), Float64[] )
        push!( states, Liouville.BasisState(i, notations[i], level, false) )
    end
    if  withLoss
        push!( states, Liouville.BasisState(length(energies)+1, "loss", Level(), true) )
    end

    return( Liouville.LevelSpace(states, withLoss ? length(energies)+1 : 0, true) )
end


"""
`TestFrames.testModule_Liouville(; short::Bool=true)`  ... tests on module Liouville.
"""
function testModule_Liouville(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-Liouville-new.sum")
    printstyled("\n\nTest the module  Liouville  ... \n", color=:cyan)
    ### Make the tests
    # REWRITTEN 08-Aug-2026; it previously asserted nothing at all -- an empty body and an unconditional
    # success = true, so the suite counted a pass for a module it never touched. See the note in
    # testModule_CoulombExcitation for what these scaffold checks cover.
    #
    # EXTENDED 07-Dec-2026 FROM A SCAFFOLD CHECK TO FOUR CLOSED-FORM PHYSICS CHECKS, FIVE GUARDS AND ONE RUN THROUGH
    # Basics.perform. Until then this
    # testset asserted only that two types construct and print, and said so in its own comment; the density-matrix
    # evolution, which is the whole of the module, was reached by nothing in the suite and was verified only by hand in
    # examples/example-La.jl -- a lab note that nothing re-runs. What follows is anchored on closed forms and on
    # decidable facts throughout, so no approved reference file is needed and none exists for this module.
    success = true
    atol    = 1.0e-7

    # 1. SCAFFOLD. Every declared type must construct and print; a scheme that exists as a type but cannot be shown is
    #    the defect that hid for months in MultiPhotonTransition.
    settings = Liouville.Settings()
    if  length(sprint(show, settings)) == 0     success = false;   println("** empty show for Liouville.Settings")   end
    for  scheme  in  [ Liouville.StimulatedEmissionScheme(), Liouville.StimulatedRamanScheme(),
                       Liouville.TransientAbsorptionScheme() ]
        if  length(sprint(show, scheme)) == 0   success = false;   println("** empty show for $(typeof(scheme))")      end
        if  length(Base.string(scheme))  == 0   success = false;   println("** empty string for $(typeof(scheme))")    end
    end
    for  scheme  in  [ Liouville.StimulatedEmissionScheme(Liouville.StimulatedEmissionScheme(); initialState = 2),
                       Liouville.StimulatedRamanScheme(Liouville.StimulatedRamanScheme();       targetState  = 3),
                       Liouville.TransientAbsorptionScheme(Liouville.TransientAbsorptionScheme(); probeFwhm = 10.) ]
        if  length(sprint(show, scheme)) == 0   success = false;   println("** empty show for a copy-constructed "  *
                                                                           "$(typeof(scheme))")                        end
    end

    # 2. THE RESONANT TWO-LEVEL PULSE AREA, against the exact sin^2(A/2).
    #    A Gaussian pulse exactly on resonance drives a closed two-level problem whose rotating-frame solution is
    #    rho_ee = sin^2(A/2) with the pulse area A = int d_eff E(t) dt = d_eff E0 fwhm sqrt(pi/(4 ln2)). One run per
    #    area enters buildRotatingFrame, pairEnvelopes, the rotating-frame hamiltonian, propagate and populations at
    #    once, and A = pi and A = 2 pi fix the scale rather than only the shape: a complete inversion and a complete
    #    return are each a single number no overall factor can fake. This is the check that catches the factor 1/2 of
    #    the rotating-wave coupling, or the factor omega between the vector potential and the field, going missing.
    space2 = TestFrames.testLiouvilleSpace([0., 0.1], ["g", "e"])
    cm2    = Liouville.CouplingMatrix( Basics.Babushkin, [0. 1.0; 1.0 0.] )
    relax2 = Liouville.Relaxation( Basics.Babushkin, zeros(2,2), zeros(2), zeros(2,2) )
    for  area  in  [pi/2, pi, 2pi]
        a0     = area / ( cm2.dipoles[1,2] * 0.1 * 200. * sqrt(pi/(4*log(2.))) )
        pulses = Pulse.AbstractPulse[ Pulse.GaussianSimplified(0.1, a0, 200., 1000., 0.) ]
        frame  = Liouville.buildRotatingFrame(space2, cm2, pulses)
        result = Liouville.propagate(space2, cm2, relax2, pulses, Liouville.RungeKutta4();
                                     tStart=0., tStop=2000., dt=0.5, storeEvery=50, frame=frame)
        rhoEe  = real( result.matrices[end][2,2] )
        exact  = sin(area/2)^2
        if  abs(rhoEe - exact) > atol
            success = false
            println("** two-level pulse area A = $area: rho_ee = $rhoEe against the exact $exact")
        end
        if  result.worstTrace > 1.0e-10  ||  result.worstHermitian > 1.0e-10  ||  result.worstNegative < -1.0e-10
            success = false
            println("** two-level invariants at A = $area: trace $(result.worstTrace), "  *
                    "hermiticity $(result.worstHermitian), negativity $(result.worstNegative)")
        end
    end

    # 3. DECAY AND BRANCHING, against exp(-Gamma t) and the branching ratios.
    #    With no field at all, a state carrying a spontaneous rate into the ground state and a loss rate out of the
    #    space decays as exp(-(A + lambda) t), and the two channels share the ensemble as A/(A+lambda) and
    #    lambda/(A+lambda). Nothing here is a convention: the rates are the ones the relaxation already carries, and
    #    the two yields are read from the coherent-free diagonal, so this fixes the Lindblad bookkeeping -- which row
    #    loses population, which row gains it, and that the loss state is a sink and not a source.
    gammaA = 1.0e-4;    lambda = 2.0e-4;    tStop3 = 30000.
    space3 = TestFrames.testLiouvilleSpace([0., 0.1], ["g", "e"]; withLoss = true)
    cm3    = Liouville.CouplingMatrix( Basics.Babushkin, [0. 1.0 0.; 1.0 0. 0.; 0. 0. 0.] )
    spont  = zeros(3,3);    spont[2,1] = gammaA
    relax3 = Liouville.Relaxation( Basics.Babushkin, spont, [0., lambda, 0.], zeros(3,3) )
    rho3   = zeros(ComplexF64, 3, 3);    rho3[2,2] = 1.0 + 0.0im
    res3   = Liouville.propagate(space3, cm3, relax3, Pulse.AbstractPulse[], Liouville.RungeKutta4();
                                 tStart=0., tStop=tStop3, dt=10., storeEvery=1, rho0=rho3)
    if  abs( Liouville.totalWidth(relax3, 2) - (gammaA + lambda) ) > 1.0e-14
        success = false;   println("** totalWidth gives $(Liouville.totalWidth(relax3, 2)) for $(gammaA + lambda)")
    end
    for  it  in  [100, 1000, length(res3.times)]
        decayed = exp( -(gammaA + lambda) * res3.times[it] )
        if  abs( real(res3.matrices[it][2,2]) - decayed ) > 1.0e-9
            success = false
            println("** exponential decay at t = $(res3.times[it]): $(real(res3.matrices[it][2,2])) against $decayed")
        end
    end
    arrived = 1.0 - exp( -(gammaA + lambda) * tStop3 )
    for  (what, got, exact)  in  [ ("fluorescence yield", Liouville.fluorescenceYield(res3, space3, relax3, 2, 1),
                                                          arrived * gammaA / (gammaA + lambda)),
                                   ("loss yield",         Liouville.lossYield(res3, space3),
                                                          arrived * lambda / (gammaA + lambda)),
                                   ("ground population",  real(res3.matrices[end][1,1]),
                                                          arrived * gammaA / (gammaA + lambda)) ]
        # The two yields are read off a trapezoidal integral of the decay over a step of 10 a.u., whose own error is
        # 1e-6 relative; the ground-state population comes from the integrator itself and is far tighter than that.
        if  abs(got - exact) > 1.0e-5   success = false;   println("** $what: $got against the exact $exact")   end
    end
    if  abs( real(res3.matrices[end][1,1] + res3.matrices[end][2,2] + res3.matrices[end][3,3]) - 1. ) > 1.0e-10
        success = false;   println("** the three channels of the decay run do not add to one")
    end

    # 3b. PURE DEPHASING, which nothing above reaches. The three checks so far all run at zero dephasing, and two of
    #     them keep the coherences at zero throughout, so Liouville.coherenceDamping is entered and contributes
    #     nothing. Started instead from a coherent superposition with no field at all, |rho_12| must fall as
    #     exp(-gamma t) while BOTH populations stay exactly where they were -- the second half being a decidable fact
    #     rather than a comparison: pure dephasing destroys phase and moves no population, so a dephasing term that
    #     has leaked onto the diagonal shows up here with no reference value needed.
    gammaD = 1.0e-3
    deph   = zeros(2,2);    deph[1,2] = gammaD;    deph[2,1] = gammaD
    relaxD = Liouville.Relaxation( Basics.Babushkin, zeros(2,2), zeros(2), deph )
    rhoD   = ComplexF64[0.5 0.5; 0.5 0.5]
    # The step here is finer than the pulsed runs need, and for a different reason: with no field, the coherence
    # rotates at the full 0.1 Ha splitting rather than at a Rabi frequency, and Runge-Kutta's amplitude error on a
    # resolved oscillation accumulates LINEARLY in t. Measured at dt = 0.5 it reached 8.7e-08 relative by t = 2000,
    # growing exactly in proportion to t -- truncation and not a defect, but above the bar this check wants.
    resD   = Liouville.propagate(space2, cm2, relaxD, Pulse.AbstractPulse[], Liouville.RungeKutta4();
                                 tStart=0., tStop=2000., dt=0.2, storeEvery=100, rho0=rhoD)
    for  it  in  [11, 21, length(resD.times)]
        damped = 0.5 * exp( -gammaD * resD.times[it] )
        if  abs( abs(resD.matrices[it][1,2]) - damped ) > 1.0e-9
            success = false
            println("** dephasing at t = $(resD.times[it]): |rho_12| = $(abs(resD.matrices[it][1,2])) for $damped")
        end
        for  i  in  [1, 2]
            if  abs( real(resD.matrices[it][i,i]) - 0.5 ) > 1.0e-12
                success = false
                println("** pure dephasing moved population: rho_$(i)$(i) = $(real(resD.matrices[it][i,i])) at "  *
                        "t = $(resD.times[it])")
            end
        end
    end

    # 4. THE MATCHED-PULSE LAMBDA SYSTEM, against its closed form.
    #    Two pulses on the two legs of a Lambda, matched so that d_p E_p(t) = d_s E_s(t) at every instant, make
    #    (|1> - |3>)/sqrt(2) exactly dark; the remaining bright state and the intermediate form a closed two-level
    #    problem at sqrt(2) Omega, so rho_11 = (cos(A/2)+1)^2/4, rho_22 = sin^2(A/2)/2 and rho_33 = (cos(A/2)-1)^2/4
    #    with A = sqrt(2) int Omega dt. At A = 2 pi the transfer is complete AND the intermediate is empty, which is
    #    the one place a two-colour construction is checked against something other than itself: it fails if either
    #    carrier is assigned to the wrong pair, or if the two-photon detuning the frame carries on the target's
    #    diagonal is not zero.
    #
    #    THE TWO LEGS ARE GIVEN DIFFERENT DIPOLES ON PURPOSE, AND THE PULSES COMPENSATE. With equal dipoles the match
    #    d_p E_p = d_s E_s is reached by equal fields, and then the defect worth catching here -- one field handed to
    #    every pair instead of one envelope per pair, which is what Liouville.pairEnvelopes exists to prevent -- leaves
    #    the match intact and passes. With d_p = 2 d_s and E_s = 2 E_p the match holds while the two fields differ by a
    #    factor of two, so a shared field breaks the dark state and the transfer comes out incomplete.
    #
    #    WHAT IT WOULD MISS: everything about the rotating-wave approximation. The closed form solves the same
    #    rotating-frame problem the propagation does, so an agreement here says nothing at all about the RWA's own
    #    error -- that is measured against a laboratory-frame propagation in examples/example-La.jl branch (e).
    dLa    = 0.8;    fwhmLa = 200.
    space4 = TestFrames.testLiouvilleSpace([0., 0.15, 0.05], ["1", "2", "3"])
    cm4    = Liouville.CouplingMatrix( Basics.Babushkin, [0. dLa 0.; dLa 0. dLa/2; 0. dLa/2 0.] )
    relax4 = Liouville.Relaxation( Basics.Babushkin, zeros(3,3), zeros(3), zeros(3,3) )
    for  area  in  [pi, 2pi]
        e0     = area / ( sqrt(2.) * dLa * fwhmLa * sqrt(pi/(4*log(2.))) )
        pulses = Pulse.AbstractPulse[ Pulse.GaussianSimplified(0.15,    e0/0.15, fwhmLa, 1000., 0.),
                                      Pulse.GaussianSimplified(0.10, 2*e0/0.10, fwhmLa, 1000., 0.) ]
        frame  = Liouville.buildRotatingFrame(space4, cm4, pulses)
        inter  = Liouville.determineRamanPathway(space4, cm4, 1, 3)
        legs   = Liouville.determineRamanLegs(frame, 1, 3, inter)
        if  inter != [2]    success = false;   println("** the Lambda pathway came out as $inter rather than [2]")    end
        if  legs  != (1,2)  success = false;   println("** the Lambda legs came out as $legs rather than (1, 2)")      end
        Liouville.requireFrameCompleteness(devnull, space4, cm4, frame, pulses)
        result = Liouville.propagate(space4, cm4, relax4, pulses, Liouville.RungeKutta4();
                                     tStart=0., tStop=2000., dt=0.5, storeEvery=50, frame=frame)
        cosA   = cos(area/2)
        for  (i, exact)  in  [ (1, (cosA + 1)^2/4), (2, sin(area/2)^2/2), (3, (cosA - 1)^2/4) ]
            got = real( result.matrices[end][i,i] )
            if  abs(got - exact) > atol
                success = false
                println("** matched-pulse Lambda at A = $area, rho_$(i)$(i) = $got against the exact $exact")
            end
        end
    end

    # 5. FIVE GUARDS, each of which must refuse BY NAME.
    #    Four of them protect a setting that would otherwise be used wrongly and silently, which is the failure class
    #    this module has produced most often; the fifth is the structural property the trace conservation rests on.
    carrier = Pulse.AbstractPulse[ Pulse.GaussianSimplified(0.1, 1.0, 200., 1000., 0.) ]
    guards  = [ ("a carrier with no rotating frame",
                 () -> Liouville.propagate(space2, cm2, relax2, carrier, Liouville.RungeKutta4();
                                           tStart=0., tStop=10., dt=1.),                      "would be DISCARDED"),
                ("a Raman pathway between two E1-coupled states",
                 () -> Liouville.determineRamanPathway(space2, cm2, 1, 2),                    "ONE-PHOTON transition"),
                ("a coupling that closes a loop with a wrong carrier",
                 () -> Liouville.buildRotatingFrame(space4,
                              Liouville.CouplingMatrix(Basics.Babushkin,
                                                       [0. dLa dLa; dLa 0. dLa; dLa dLa 0.]),
                              Pulse.AbstractPulse[ Pulse.GaussianSimplified(0.15, 1., 200., 0., 0.),
                                                   Pulse.GaussianSimplified(0.10, 1., 200., 0., 0.) ]),
                                                                                              "CLOSES A LOOP"),
                ("a second pulse of the same colour on one pair",
                 () -> begin
                     twice = Pulse.AbstractPulse[ Pulse.GaussianSimplified(0.1, 1.0, 200., 1000., 0.),
                                                  Pulse.GaussianSimplified(0.1, 1.0, 200., 1000., 0.) ]
                     Liouville.requireFrameCompleteness(devnull, space2, cm2,
                                       Liouville.buildRotatingFrame(space2, cm2, twice), twice)
                 end,                                                                         "DROPS"),
                ("a coupling matrix that is not symmetric",
                 () -> Liouville.propagate(space2, Liouville.CouplingMatrix(Basics.Babushkin, [0. 1.0; 0.5 0.]),
                                           relax2, Pulse.AbstractPulse[], Liouville.RungeKutta4();
                                           tStart=0., tStop=10., dt=1.),                      "not symmetric") ]
    for  (what, f, fragment)  in  guards
        if  !TestFrames.testLiouvilleRaises(f, fragment)
            success = false;   println("** the guard on $what did not refuse with \"$fragment\"")
        end
    end

    # 6. THE SCHEME AS A COLLABORATOR DRIVES IT: Basics.perform on a Liouville.Computation.
    #    Everything above hands the level space and the dipoles in by hand, which is what makes it cheap and is also
    #    its limit: it never enters the route a user takes. This one does, and it is the ASSEMBLY that is under test
    #    rather than the physics -- the SCF, buildLevelSpace, the couplings from the Einstein A, buildRelaxation, the
    #    rotating frame, the step, the window, the evolution, the field-free control, the printed report, and the
    #    result keys a caller reaches through. Li 2s-2p stands in for an inner-shell pair, which is the soft-X-ray
    #    question in miniature: how much does a near-resonant pulse rescue radiatively before the hole Augers away.
    #    The configuration is example-La.jl branch (g)'s, so the two records are directly comparable.
    #
    #    NOT ONE HAND-RECORDED NUMBER APPEARS HERE, which is the whole design. The resonance and d_eff come from a
    #    throw-away structure run, the pi-area intensity is computed from that d_eff, and every check below is either
    #    a closed form or a decidable fact -- so an SCF that moves changes no expected value, and a test that nothing
    #    re-derives cannot go stale against the code.
    #
    #    TWO FIELDS ARE RUN, AND THE WEAK ONE IS NOT A CHEAPER COPY OF THE STRONG ONE: it is the only one that tests
    #    the STEP. Measured by injection, 07-Dec-2026: removing the envelope constraint from the step choice
    #    altogether -- which is the defect branch (g) found in this exact configuration -- is INVISIBLE at a pi-area,
    #    because there the Rabi frequency already bounds the step and the phase constraint binds. At 1e-4 of a
    #    pi-area the Rabi frequency is a hundred times smaller, the envelope is the only thing left to resolve, and
    #    the defective step returned a smallest eigenvalue of -3.41e-04 -- a negative probability -- with a photon
    #    yield a factor 7.4 off. So the invariants and the perturbative check below are load-bearing at the weak
    #    field and decoration at the strong one, and dropping the weak case would leave the step choice untested.
    #
    #    WHAT NEITHER CASE WOULD CATCH, and it is a whole class: the MAGNITUDE of d_eff. The pi-area intensity is
    #    formed from the same d_eff the evolution then uses, so a dipole wrong by any factor cancels and every check
    #    here still passes. That is pinned elsewhere, by Basics.recast(RecastRateToOscillatorF()) against the exact
    #    hydrogenic oscillator strength, and by example-La.jl branch (f). Neither would catch a resonance wrong in
    #    both the pre-run and the computation's own SCF, since the two drift together.
    gridLi  = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=40.0)
    confsLi = [Configuration("1s^2 2s"), Configuration("1s^2 2p")]
    sel     = LevelSelection(true, indices=[1,2]);    notes = ["2s_1/2", "2p_1/2"]
    mp0     = redirect_stdout(devnull) do
                  perform(Atomic.Computation(Atomic.Computation(); name="Li 2s/2p, to find the resonance",
                              grid = gridLi, nuclearModel = Nuclear.Model(3.), configs = confsLi,
                              asfSettings = AsfSettings(AsfSettings(); generateScf=true)); output=true)[ResultKeys.Multiplet]
              end
    omEv    = Defaults.convertUnits("energy: from atomic to eV", mp0.levels[2].energy - mp0.levels[1].energy)
    dEff    = Liouville.buildCouplingMatrix(Liouville.buildLevelSpace(mp0, sel, notes), gridLi,
                                            Basics.Babushkin).dipoles[1,2]
    # A pulse of roughly pi area over its fwhm: V T = pi/2 with V = d_eff E0/2 gives E0 = pi/(d_eff T).
    fwhmFs  = 5.0
    tauAu   = fwhmFs * 1.0e-15 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    iPi     = (pi/(dEff*tauAu))^2 * Defaults.convertUnits("intensity: from atomic to W/cm^2", 1.0)
    for  (label, iFactor, lossPerSec)  in  [ ("1e-4 of a pi-area, no loss",     1.0e-4, 0.),
                                             ("a pi-area against 1e13/s Auger", 1.0,    1.0e13) ]
        out = perform( Liouville.Computation(Liouville.Computation();
                           scheme = Liouville.StimulatedEmissionScheme(Liouville.StimulatedEmissionScheme();
                                        levelSelection = sel,              levelNotations = notes,
                                        initialState   = 2,                gauge          = Basics.Babushkin,
                                        lossRates      = [0., lossPerSec], storeEvery     = 1),
                           approach = Liouville.RungeKutta4(),
                           pulses   = Pulse.AbstractPulse[ Pulse.FelPulse("GaussianSimplified", omEv, iPi*iFactor,
                                                                          fwhmFs, 0., 0.) ],
                           nuclearModel = Nuclear.Model(3.), grid = gridLi, refConfigs = confsLi,
                           asfSettings = AsfSettings(AsfSettings(); generateScf=true),
                           settings = Liouville.Settings() ); output=true )
        for  key  in  ["level space", "coupling matrix", "relaxation", "rotating frame", "evolution",
                       "photon yields", "field-free control", "field-free photons", "pulses"]
            if  !haskey(out, key)  ||  isnothing(get(out, key, nothing))
                success = false;   println("** perform returned no usable \"$key\" entry at $label")
            end
        end
        space  = out["level space"];    relax = out["relaxation"]
        onRes  = out["evolution"];      offRes = out["field-free control"]
        labs, yields = Liouville.channelYields(onRes, space, relax)
        popLo  = yields[ findfirst(l -> l == "left in 2s_1/2",    labs) ]
        fluor  = yields[ findfirst(l -> occursin("A( 2p_1/2", l), labs) ]
        phot   = out["photon yields"][1]
        # (a) EVERY QUANTUM ACCOUNTED FOR. The photons the pulse gains must equal the population that arrived below,
        #     less whatever got there spontaneously: each coherently driven transition puts one photon into the pulse
        #     and each spontaneous one does not. The two sides come by entirely separate routes -- the coherences
        #     through photonYield, the diagonal through channelYields -- and nothing forces them to agree.
        if  abs( phot - (popLo - fluor) ) > 1.0e-5
            success = false
            println("** $label: photons $phot against (population below - fluorescence) $(popLo - fluor)")
        end
        # (b) THE FIELD-FREE CONTROL IS EXACT ON BOTH COUNTS. A silenced pulse has a zero envelope, so the coupling
        #     is exactly zero, no coherence is built, and the stimulated yield is zero in floating point rather than
        #     merely small. What is left is pure exponential branching, so the fluorescence is
        #     (A/(A+L))(1 - exp(-(A+L)T)).
        if  out["field-free photons"][1] != 0.
            success = false;   println("** $label: the field-free control emitted $(out["field-free photons"][1])")
        end
        aAu    = Liouville.einsteinA(space, 2, 1, gridLi).Babushkin
        totAu  = aAu + lossPerSec / Defaults.convertUnits("rate: from atomic to 1/s", 1.0)
        tAu    = offRes.times[end] - offRes.times[1]
        offLab, offY = Liouville.channelYields(offRes, space, relax)
        offF   = offY[ findfirst(l -> occursin("A( 2p_1/2", l), offLab) ]
        exactF = (aAu/totAu) * (1. - exp(-totAu*tAu))
        if  abs(offF - exactF) / exactF > 1.0e-5
            success = false;   println("** $label: field-free fluorescence $offF against the exact $exactF")
        end
        # (c) THE INVARIANTS. Load-bearing at the weak field, where only the envelope constrains the step; see the
        #     injection measurement above. A negative eigenvalue is a negative probability and needs no reference.
        if  onRes.worstTrace > 1.0e-10  ||  onRes.worstHermitian > 1.0e-10  ||  onRes.worstNegative < -1.0e-10
            success = false
            println("** $label: invariants trace $(onRes.worstTrace), hermiticity $(onRes.worstHermitian), "  *
                    "negativity $(onRes.worstNegative)")
        end
        if  iFactor < 1.
            # (d) THE WEAK FIELD IS IN THE PERTURBATIVE LIMIT. At a field 1e-2 of the pi-area one the transferred
            #     population is sin^2(A/2) with A = pi*1e-2, i.e. 2.467e-04, and the measured yield sits 13 % above
            #     it because the window is longer than the pulse and decay continues. A 20 % bar therefore passes
            #     comfortably and still rejects the coarse-step defect, which came out a factor 7.4 high.
            aWeak = pi * sqrt(iFactor)
            if  abs( phot / sin(aWeak/2)^2 - 1. ) > 0.2
                success = false
                println("** $label: $phot photons against the perturbative sin^2(A/2) = $(sin(aWeak/2)^2)")
            end
        else
            # (e) THE TRANSFER IS REAL, without which (a) and (b) pass trivially: a frame that drove nothing would
            #     leave both sides of (a) at zero and agree perfectly. At a pi-area it is 0.771 photons per atom.
            if  phot < 0.5
                success = false;   println("** $label: the pulse moved almost nothing, $phot photons per atom")
            end
            # (f) THE PULSE TOOK POPULATION OUT OF THE AUGER CHANNEL. A decidable fact and not a comparison:
            #     population brought down radiatively cannot also Auger, so the loss yield MUST fall below its
            #     field-free value.
            if  !( Liouville.lossYield(onRes, space) < Liouville.lossYield(offRes, space) )
                success = false
                println("** $label: the pulse did not reduce the Auger yield, "                 *
                        "$(Liouville.lossYield(onRes, space)) with the field against "          *
                        "$(Liouville.lossYield(offRes, space)) without")
            end
        end
    end
    ###
    Defaults.setDefaults("print summary: close", "")
    printTest, iostream = Defaults.getDefaults("test flag/stream")
    println(iostream, "Liouville: the exact two-level pulse area, exponential decay with branching, pure "       *
                      "dephasing and the matched-pulse Lambda transfer, each against its closed form, plus "     *
                      "five guards, and one Liouville.StimulatedEmissionScheme driven through Basics.perform. "  *
                      "Calibrated by injecting six defect classes into src/, all six caught.")
    testPrint("testModule_Liouville()::", success)

    return( success )
end
