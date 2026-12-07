#
println("La) Apply & test the Liouville (time-evolution) computations for the stimulated Raman scattering.")
#
# THREE BRANCHES, AND THEY DIFFER IN WHAT THEY CAN CLAIM:
#
#   a)  the StimulatedRamanScheme as it stands -- a SCAFFOLD, no evolution; kept, not dated
#   b)  the atomic input of a stimulated absorption/emission problem: line strengths, rates, and the field regime
#   c)  the evolution itself, against three EXACT solutions
#   d)  the OBSERVABLES taken off the evolved density matrix, against five more exact ones, plus three guards
#   e)  the ROTATING FRAME: the near-resonant problem, against exact solutions and against the lab frame itself
#
# WHY b AND c CAN CARRY A DATE WHILE a CANNOT. Branches (b) and (c) claim only quantities that are fixed by angular
# momentum, by an analytic solution, or by a ratio -- nothing whose value needs a measurement to confirm. Branch (a)
# drives `Liouville.perform`, whose evolution and analysis calls are still commented out in
# `module-Liouville-inc-stimulated-raman.jl`, so it exercises the setup and prints a density matrix of zeros. That is
# worth keeping as the entry point it will become, and worth NOT dating.
#
# AND ONE MAGNITUDE IS DELIBERATELY NOT CLAIMED ANYWHERE BELOW: the absolute field strength that an experimental
# `Pulse.FelPulse` maps to. Of the three things that stood in the way, two are now fixed and one remains.
#
#   FIXED 07-Dec-2026: `Pulse.convertPulse` used to store the peak intensity in the field it calls A0 -- a factor of
#   76.3 at 3.5e16 W/cm^2 and 890 eV -- and now calls `Pulse.computeFieldAmplitude`.  And that method carried a factor
#   sqrt(8 pi alpha), correct for an intensity in true atomic flux units but not for the one `Defaults` hands it; the
#   package now carries ONE relation, I[a.u.] = E0[a.u.]^2 against `CONVERT_INTENSITY_AU_TO_W_CM2`, which is what
#   `Empirical.electricFieldFromIntensity` always used.  Fields formed from an intensity are larger by 2.33505.
#
#   STILL OPEN, and larger than either factor was: A0 is the VECTOR POTENTIAL amplitude, so the field a d*E coupling
#   needs is E0 = omega*A0 and that factor is applied nowhere -- and, underneath that, there is no CARRIER FREQUENCY in
#   the evolution at all.  The diagonal carries bare level energies and the coupling a slowly varying envelope, so the
#   field is quasi-static and a pulse's own omega is never read.
#
# So every branch below forms its own field, or drives a constant one, and claims only quantities that are exact at
# whatever field is supplied.

if  false
    # Last visit:  16-Oct-2026
    # Last successful:  unknown ...
    nm          = Nuclear.Model(10.0)
    grid        = Radial.Grid(true)
    refConfigs  = [Configuration("[Ne]"), Configuration("1s 2s^2 2p^6 3p"), Configuration("1s^2 2s^2 2p^5 3p")]
    pulse1      = Pulse.FelPulse("GaussianSimplified", 890.0, 3.5e16, 8.5, 50.,  8.0)
    pulse2      = Pulse.FelPulse("GaussianSimplified", 880.0, 3.0e16, 8.5, 50., 10.0)
    pulses      = JenaAtomicCalculator.Pulse.AbstractPulse[pulse1, pulse2]
    notations   = ["     1S_0 ground       == |1>", "1P1 exited        == |2>", "J=1 stimulated    == |3>", "J=1 spontaneous   == |4>", 
                   "               autoionizing/loss == |5>", ]
    settings    = Liouville.Settings(true)
    scheme      = Liouville.StimulatedRamanScheme(LevelSelection(true, indices=[1,2,3, 3]), notations, 0., 0., true)
    
    wa          = Liouville.Computation(Liouville.Computation(), scheme=scheme, pulses=pulses, freeTime=30.,
                                        approach=Liouville.FirstOrderTimeEvolution(), 
                                        nuclearModel=nm, grid=grid, refConfigs=refConfigs,
                                        settings=settings)
    @show wa
    wb          = perform(wa, output=true)

elseif  true
    # Last successful:  07-Dec-2026   # Line-strength ratio S(2p_3/2)/S(2p_1/2) = 2.000035 against the statistical 4:2;
    #                                 # d_eff equal across the two partners to 3.0e-05 relative, as the M-average requires;
    #                                 # S(2p_3/2 -> 2p_1/2) = 0 exactly, same parity, no E1;
    #                                 # coupling matrix symmetric to 0.0e+00 and the loss row exactly 0;
    #                                 # the rate/density-matrix boundary is crossed between 1e10 and 1e14 W/cm^2,
    #                                 # Omega/detuning = 1.36e-02 -> 1.36e+00 -> 1.36e+02 at 1e10/1e14/1e18 W/cm^2.
    #
    #   RE-MEASURED 07-Dec-2026, and only the FIELD-DEPENDENT half of the line moved. The four angular and structural
    #   claims above it are unchanged to every digit, as they must be -- they do not read the field at all. The ratios
    #   grew by 1/sqrt(8 pi alpha) = 2.33505 because the package now carries one relation between an intensity and a
    #   field (see the note at the top of this file), and that is enough to move the VERDICT at 1e14 W/cm^2 from
    #   'MARGINAL' to 'STRONG -- dm required'. The boundary therefore falls between 1e10 and 1e14 rather than somewhere
    #   below 1e18, which is the whole point of the table: at an FEL intensity no rate coefficient exists.
    #
    # --- Branch b: THE ATOMIC INPUT of a stimulated absorption/emission problem, on Li 2s - 2p.
    #
    # WHAT A COLLABORATOR GETS FROM JAC BEFORE ANY TIME EVOLUTION IS RUN. A stimulated problem needs four things, and
    # three of them are already JAC's: the level space, the coupling between its states, and the rates that damp it. This
    # branch forms all three and prints them, so that the atomic input can be inspected -- and handed on -- on its own.
    #
    # THE COUPLING IS BUILT FROM THE EINSTEIN A COEFFICIENT, NOT FROM THE REDUCED AMPLITUDE, AND THAT IS A RULE 18
    # PRECAUTION RATHER THAN A DETOUR. JAC assembles its rate as A = 8 pi alpha omega |amp|^2 / (2J_u+1), whose prefactor
    # is NOT the textbook (4/3) alpha^3 omega^3 -- so `amp` already carries the photon-field normalisation and is not a
    # dipole matrix element. A is an observable and carries no convention to misread, so `Liouville.lineStrength` computes
    # A and inverts the textbook relation for it.
    #
    # FOUR CLAIMS, NONE OF WHICH NEEDS A MEASUREMENT:
    #   (i)   the two fine-structure partners' line strengths stand in the statistical ratio (2J+1), i.e. 4:2;
    #   (ii)  their M-AVERAGED dipoles are therefore equal, since the average divides the degeneracy out -- an independent
    #         check of the averaging, where (i) checks the strength;
    #   (iii) 2p_3/2 -> 2p_1/2 vanishes exactly: same parity, no E1;
    #   (iv)  the coupling matrix is symmetric and the loss state is uncoupled -- structural, and checked before any run,
    #         because a non-symmetric coupling does not raise, it quietly stops conserving the trace.
    #
    # AND ONE NUMBER IS COMPARED WITH THE LITERATURE, HONESTLY: A(2p -> 2s) comes out near 4.4e+07 1/s against NIST's
    # 3.69e+07 1/s, i.e. about 19 % high, with the two gauges 12 % apart. That is what a SINGLE-CONFIGURATION DFS
    # calculation gives for a lithium valence transition; it is a statement about the atomic input and not about the
    # Liouville machinery, and it is why `Liouville.effectiveDipole` carries both gauges instead of choosing one.
    grid        = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=40.0)
    wa          = Atomic.Computation(Atomic.Computation(), name="Li 2s/2p for a Liouville level space",
                        grid=grid, nuclearModel=Nuclear.Model(3.),
                        configs=[Configuration("1s^2 2s"), Configuration("1s^2 2p")],
                        asfSettings=AsfSettings(AsfSettings(); generateScf=true))
    multiplet   = perform(wa; output=true)[ResultKeys.Multiplet]
    #
    space       = Liouville.buildLevelSpace(multiplet, LevelSelection(true, indices=[1,2,3]),
                                            ["2s_1/2", "2p_1/2", "2p_3/2"])
    Liouville.displayLevelSpace(stdout, space)
    #
    println("\n  (i)-(iii)  line strengths and M-averaged dipoles, both gauges:")
    for  (up, lo) in [(2,1), (3,1), (3,2)]
        s  = Liouville.lineStrength(space, up, lo, grid)
        dC = Liouville.effectiveDipole(s, space, Basics.Coulomb)
        dB = Liouville.effectiveDipole(s, space, Basics.Babushkin)
        @printf("      %-8s -> %-8s  S = %.6e / %.6e      d_eff = %.6f / %.6f a.u.\n",
                space.states[up].notation, space.states[lo].notation, s.value.Coulomb, s.value.Babushkin, dC, dB)
    end
    s21 = Liouville.lineStrength(space, 2, 1, grid);    s31 = Liouville.lineStrength(space, 3, 1, grid)
    @printf("      ratio S(2p_3/2)/S(2p_1/2) = %.6f   against the statistical (2J+1) ratio 4/2 = 2\n",
            s31.value.Babushkin / s21.value.Babushkin)
    #
    println("\n  (iv)  the coupling matrix and its structural invariants:")
    cm       = Liouville.buildCouplingMatrix(space, grid, Basics.Babushkin)
    ok, worst = Liouville.checkHermitian(cm)
    @printf("      %s;  symmetric = %s, worst asymmetry %.1e;  loss row sums to %.1e\n",
            string(cm), ok, worst, sum(abs, cm.dipoles[space.lossIndex, :]))
    #
    relax = Liouville.buildRelaxation(space, grid, Basics.Babushkin)
    Liouville.reportRelaxation(stdout, space, relax)
    #
    # The field is formed HERE, as E0 = sqrt(I[a.u.]) -- the one relation the package carries since 07-Dec-2026, and the
    # same one Empirical.electricFieldFromIntensity uses -- rather than taken from a pulse, since the omega that turns a
    # vector potential into a field is still applied nowhere. See the note at the top of this file. The three intensities
    # bracket the boundary this table exists to locate.
    println("\n  WHICH DESCRIPTION IS ADMISSIBLE, across eight orders of magnitude in intensity:")
    for  intensity in [1.0e10, 1.0e14, 1.0e18]
        iAu = Defaults.convertUnits("intensity: from W/cm^2 to atomic", intensity)
        e0  = sqrt( iAu )
        println("\n      intensity $intensity W/cm^2  ->  E0 = $e0 a.u.")
        Liouville.reportFieldRegime(stdout, space, cm, relax, e0)
    end

elseif  false
    # Last successful:  06-Dec-2026   # Exact two-level solution reproduced to 1.1e-12 / 8.9e-11 / 3.8e-10 / 4.3e-10
    #                                 # at 2V/Delta = 0.051 / 0.509 / 2.543 / 10.172;
    #                                 # spontaneous decay = exp(-2) to 3.7e-10 with the population conserved to 1e-14;
    #                                 # and with a loss channel five times the radiative rate, the branching to 2s comes
    #                                 # out 0.1666666667 against the exact A/(A+loss) = 1/6, trace 1 to 4.4e-16.
    #
    # --- Branch c: THE EVOLUTION ITSELF, against three exact solutions. No reference value is used anywhere.
    #
    # WHY THESE THREE AND NOT A COMPARISON WITH A PAPER. Each of the three fixes a different part of the machinery, and
    # each is exact rather than measured:
    #
    #   (1) THE EXACT TWO-LEVEL SOLUTION. For H = [[0, V], [V, Delta]] starting in the lower state,
    #           rho_22(t) = 4V^2/(Delta^2 + 4V^2) * sin^2( sqrt(Delta^2 + 4V^2) t/2 )
    #       holds for all V and Delta. It tests the Hamiltonian, the sign of the coupling, the removal of the common
    #       energy, and the integrator TOGETHER, and it is run from weak coupling out to 2V/Delta ~ 10 -- i.e. well past
    #       the point where no rate coefficient describes the physics at all, which is the whole reason for using a
    #       density matrix instead of an Einstein B.
    #       NOTE THE FACTOR 4 under the square root. Writing sqrt(Delta^2 + V^2) is the natural slip -- the generalized
    #       Rabi frequency of the ROTATING-FRAME problem has that form, with Delta a DETUNING -- and it makes the test
    #       evaluate at the wrong period and report deviations of order 0.5. It is the same shape as the Rule 18 trap:
    #       one factor, two conventions, one symbol.
    #   (2) PURE SPONTANEOUS DECAY must be exp(-Gamma t) exactly, and with no loss channel the population must stay in
    #       the space to the last digit.
    #   (3) WITH A LOSS CHANNEL the trace must still be exactly 1 -- that is what the loss state is FOR -- and the
    #       population that arrives in the lower level must be the branching ratio A/(A + loss), which is a RATIO and so
    #       needs no absolute rate to be right.
    grid        = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=40.0)
    wa          = Atomic.Computation(Atomic.Computation(), name="Li 2s/2p for a Liouville evolution",
                        grid=grid, nuclearModel=Nuclear.Model(3.),
                        configs=[Configuration("1s^2 2s"), Configuration("1s^2 2p")],
                        asfSettings=AsfSettings(AsfSettings(); generateScf=true))
    multiplet   = perform(wa; output=true)[ResultKeys.Multiplet]
    #
    # A fixed-step RK4 written out here rather than through Liouville.propagate, so that the branch drives a CONSTANT
    # field and the exact solution above applies without any pulse envelope entering.
    function evolveLa(rho, hm, space, relax, dt, tEnd)
        t = 0.
        while  t < tEnd
            h  = min(dt, tEnd - t)
            k1 = Liouville.lindbladRhs(rho, hm, space, relax)
            k2 = Liouville.lindbladRhs(rho + (h/2)*k1, hm, space, relax)
            k3 = Liouville.lindbladRhs(rho + (h/2)*k2, hm, space, relax)
            k4 = Liouville.lindbladRhs(rho + h*k3,     hm, space, relax)
            rho = rho + (h/6)*(k1 + 2k2 + 2k3 + k4);    t = t + h
        end
        return( (rho, t) )
    end
    #
    space2  = Liouville.buildLevelSpace(multiplet, LevelSelection(true, indices=[1,2]),
                                        ["2s_1/2", "2p_1/2"]; addLossChannel=false)
    cm2     = Liouville.buildCouplingMatrix(space2, grid, Basics.Babushkin)
    dEff    = cm2.dipoles[1,2];    delta = Liouville.relativeEnergies(space2)[2]
    noDecay = Liouville.Relaxation(Basics.Babushkin, zeros(2,2), zeros(2), zeros(2,2))
    @printf("\n  d_eff = %.6f a.u.,  splitting Delta = %.8f Ha\n", dEff, delta)
    #
    println("\n  (1)  rho22(t) = 4V^2/(Delta^2+4V^2) sin^2( sqrt(Delta^2+4V^2) t/2 ),  V = -d_eff * E0:")
    for  e0 in [0.001, 0.01, 0.05, 0.2]
        vv = dEff * e0;    ww = sqrt(delta^2 + 4vv^2)
        rho, t = evolveLa(Liouville.initialDensityMatrix(space2), Liouville.hamiltonian(space2, cm2, e0),
                          space2, noDecay, 2pi/(ww*400), 0.37 * 2pi/ww)
        exact  = 4vv^2/(delta^2 + 4vv^2) * sin(ww*t/2)^2
        trDev, herm, minEv = Liouville.checkDensityMatrix(rho)
        @printf("      2V/Delta = %8.4f :  rho22 = %.12f   exact %.12f   deviation %.1e   (tr %.1e, herm %.1e, minEv %.1e)\n",
                2vv/delta, real(rho[2,2]), exact, abs(real(rho[2,2]) - exact), trDev, herm, minEv)
    end
    #
    println("\n  (2)  pure spontaneous decay, and the population that must stay in the space:")
    relax2 = Liouville.buildRelaxation(space2, grid, Basics.Babushkin)
    gamma  = Liouville.totalWidth(relax2, 2)
    rho0   = zeros(ComplexF64, 2, 2);    rho0[2,2] = 1.0
    rho, t = evolveLa(rho0, Liouville.hamiltonian(space2, cm2, 0.), space2, relax2, 0.02/gamma, 2.0/gamma)
    @printf("      A = %.6e a.u. = %.6e 1/s;  at t = 2/Gamma:  rho22 = %.12f against exp(-2) = %.12f, deviation %.1e\n",
            gamma, Defaults.convertUnits("rate: from atomic to 1/s", gamma), real(rho[2,2]), exp(-2.0),
            abs(real(rho[2,2]) - exp(-2.0)))
    @printf("      rho11 + rho22 = %.14f   (must be 1 to the last digit: no loss channel in this space)\n",
            real(rho[1,1] + rho[2,2]))
    #
    println("\n  (3)  with a loss channel, the trace must stay 1 and the branching must be A/(A+loss):")
    space3 = Liouville.buildLevelSpace(multiplet, LevelSelection(true, indices=[1,2]), ["2s_1/2", "2p_1/2"])
    cm3    = Liouville.buildCouplingMatrix(space3, grid, Basics.Babushkin)
    relax3 = Liouville.buildRelaxation(space3, grid, Basics.Babushkin; lossRates=[0., 5.0*gamma, 0.])
    rho0   = zeros(ComplexF64, 3, 3);    rho0[2,2] = 1.0
    rho, t = evolveLa(rho0, Liouville.hamiltonian(space3, cm3, 0.), space3, relax3, 0.02/gamma, 3.0/gamma)
    trDev, herm, minEv = Liouville.checkDensityMatrix(rho)
    @printf("      rho = diag(%.10f, %.10f, %.10f),  sum = %.14f\n",
            real(rho[1,1]), real(rho[2,2]), real(rho[3,3]), real(rho[1,1] + rho[2,2] + rho[3,3]))
    @printf("      branching to 2s_1/2 = %.10f   against the exact A/(A+loss) = %.10f\n",
            real(rho[1,1]) / (1.0 - real(rho[2,2])), 1.0/6.0)
    @printf("      tr %.1e, herm %.1e, minEv %.1e\n", trDev, herm, minEv)

elseif  false
    # Last successful:  07-Dec-2026   # fluorescence yield 0.864664717484 against the exact 1-exp(-2) to 7.2e-10;
    #                                 # branching 0.166666686667 / 0.833333333333 against 1/6 and 5/6 to 2.0e-08 / 3.0e-14;
    #                                 # net photons over 20 CLOSED Rabi cycles vanish to 2e-09, 1e-09, 6e-11 of the peak
    #                                 # instantaneous power at 2V/Delta = 0.102, 1.017, 25.43;
    #                                 # the dipole line sits at Omega' = sqrt(Delta^2+4V^2) within 0.002 of a DFT bin at
    #                                 # all three fields, and at E0 = 0.5 that is 1.7599 Ha against a splitting of 0.0691;
    #                                 # max rho22 = 4V^2/(Delta^2+4V^2) to 1.4e-14 / 7.0e-13 / 1.4e-12;
    #                                 # energy balance 1.8e-16 / 3.2e-17 / 2.2e-17, and all three guards fire.
    #
    # --- Branch d: THE OBSERVABLES, taken off the evolved density matrix.
    #
    # WHAT THIS BRANCH IS FOR. Branch (c) proved that the density matrix evolves correctly. That is not yet a result: a
    # collaborator asks for a yield, a gain, a spectrum. This branch exercises every method of
    # `module-Liouville-inc-observables.jl` and checks each against a quantity that is exact rather than measured, so that
    # the derivation of an observable from rho(t) is verified separately from the evolution that produced rho.
    #
    # THE ONE DISTINCTION THE WHOLE FILE RESTS ON: THE DIAGONAL GIVES YIELDS, THE OFF-DIAGONAL GIVES THE LIGHT. A
    # population by itself has no dipole, so a stationary ensemble does not radiate however excited it is. Spontaneous
    # emission is therefore a rate times a population and nothing else -- the vacuum field is weak, cannot be saturated,
    # and builds no coherence worth keeping. Stimulated emission is the opposite case: it is the interference between the
    # driving field and the dipole the field induces, it lives entirely in the COHERENCES, and it changes sign with their
    # phase. That is why `Liouville.fluorescenceYield` and `Liouville.stimulatedPhotonYield` look nothing alike, and why
    # no rate coefficient exists for the second once the Rabi frequency reaches the detuning.
    #
    # FIVE EXACT CHECKS, none of them needing a literature value:
    #
    #   (1) PURE DECAY, FIELD EXACTLY ZERO. The photons emitted on 2p -> 2s up to time T must be 1 - exp(-Gamma T), since
    #       the integral of A exp(-Gamma t) with A = Gamma is exactly that. At T = 2/Gamma it is 1 - exp(-2). And the
    #       stimulated yield must be exactly zero, not merely small: with no field there is no coupling to interfere with.
    #   (2) A LOSS CHANNEL AT FIVE TIMES THE RADIATIVE RATE. The fluorescence yield must be the branching ratio
    #       A/(A+loss) = 1/6 and the loss yield 5/6, and the two must sum to 1. Both are RATIOS, so neither needs an
    #       absolute rate to be right -- which is what makes this check independent of everything upstream of it.
    #   (3) A CLOSED RABI CYCLE. With no decay and a constant field the system is closed and periodic, so over a whole
    #       number of Rabi periods it returns to where it started and the NET energy exchanged with the field must vanish.
    #       It is a strong check precisely because the instantaneous power does not: the cancellation below is nine orders
    #       of magnitude at the weak field, and it would fail at once if the coherent power carried a spurious constant.
    #   (4) THE DIPOLE OSCILLATES AT THE GENERALISED RABI FREQUENCY sqrt(Delta^2 + 4V^2), not at the level splitting. At
    #       E0 = 0.5 a.u. the two differ by a factor of 25, so finding the line at the first and not the second is a real
    #       discrimination rather than a formality -- and it is what says the spectrum is taken off the coherences.
    #   (5) THE PEAK EXCURSION of the upper population must be 4V^2/(Delta^2 + 4V^2) exactly, which is branch (c)'s
    #       two-level solution read at its maximum rather than at a chosen time.
    #
    # AND THREE GUARDS THAT MUST FIRE, because a guard that cannot fail is decoration: an angular observable asked of a
    # J-resolved space, a spectrum taken of a record too coarse to resolve the level splitting, and one taken of a record
    # whose last step was shortened to land on tStop.
    grid        = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=40.0)
    wa          = Atomic.Computation(Atomic.Computation(), name="Li 2s/2p for the Liouville observables",
                        grid=grid, nuclearModel=Nuclear.Model(3.),
                        configs=[Configuration("1s^2 2s"), Configuration("1s^2 2p")],
                        asfSettings=AsfSettings(AsfSettings(); generateScf=true))
    multiplet   = perform(wa; output=true)[ResultKeys.Multiplet]
    noPulse     = Pulse.AbstractPulse[]
    #
    # A CONSTANT field cannot go through Liouville.propagate, since Liouville.determineLightField knows only
    # Pulse.GaussianSimplified -- so the integrator is written out here and its record wrapped in an EvolutionResult.
    # The field is then genuinely IN the evolution, which matters: driving propagate with an empty pulse list and
    # supplying the field only to the observables leaves rho without any coherence, and every check below passes
    # trivially on a dipole that is identically zero.
    function runDc(sp, cm, relax, e0, tEnd, nStep, rho0)
        hm = Liouville.hamiltonian(sp, cm, e0);    h = tEnd/nStep;    rho = copy(rho0)
        ts = [0.];   ms = [copy(rho)];   wTr = 0.;   wH = 0.;   wN = 0.
        f(r) = Liouville.lindbladRhs(r, hm, sp, relax)
        for  k = 1:nStep
            k1 = f(rho);   k2 = f(rho + (h/2)*k1);   k3 = f(rho + (h/2)*k2);   k4 = f(rho + h*k3)
            rho = rho + (h/6)*(k1 + 2k2 + 2k3 + k4)
            a, b, c = Liouville.checkDensityMatrix(rho);   wTr = max(wTr,a);   wH = max(wH,b);   wN = min(wN,c)
            push!(ts, k*h);   push!(ms, copy(rho))
        end
        return( Liouville.EvolutionResult(ts, ms, wTr, wH, wN) )
    end
    #
    sp3    = Liouville.buildLevelSpace(multiplet, LevelSelection(true, indices=[1,2]), ["2s_1/2", "2p_1/2"])
    cm3    = Liouville.buildCouplingMatrix(sp3, grid, Basics.Babushkin)
    relax0 = Liouville.buildRelaxation(sp3, grid, Basics.Babushkin)
    gamma  = Liouville.totalWidth(relax0, 2);     delta = Liouville.relativeEnergies(sp3)[2]
    noLoss = Liouville.Relaxation(Basics.Babushkin, relax0.spontaneous, zeros(3), zeros(3,3))
    rho0   = zeros(ComplexF64, 3, 3);    rho0[2,2] = 1.0
    @printf("\n  A = %.6e a.u.,  Delta = %.8f Ha,  d_eff = %.8f a.u.\n", gamma, delta, cm3.dipoles[1,2])
    #
    println("\n  (1)  pure decay, field exactly zero -- the yield is a rate times a population:")
    r1 = runDc(sp3, cm3, noLoss, 0., 2.0/gamma, 20000, rho0);    z1 = zeros(length(r1.times))
    fy = Liouville.fluorescenceYield(r1, sp3, noLoss, 2, 1)
    @printf("      fluorescenceYield(2p -> 2s) = %.12f   against the exact 1-exp(-2) = %.12f,  deviation %.1e\n",
            fy, 1.0-exp(-2.0), abs(fy - (1.0-exp(-2.0))))
    @printf("      stimulatedPhotonYield       = %.3e   (must be EXACTLY zero: no field, no coherence)\n",
            Liouville.stimulatedPhotonYield(r1, sp3, cm3, noLoss, z1, delta))
    @printf("      CHECK energy balance        = %.2e\n", Liouville.checkEnergyBalance(r1, sp3, cm3, noLoss, z1))
    #
    println("\n  (2)  a loss channel at 5A -- the yields must be the branching ratios, which need no absolute rate:")
    relaxL = Liouville.buildRelaxation(sp3, grid, Basics.Babushkin; lossRates=[0., 5.0*gamma, 0.])
    r2  = runDc(sp3, cm3, relaxL, 0., 12.0/gamma, 60000, rho0);    z2 = zeros(length(r2.times))
    fy2 = Liouville.fluorescenceYield(r2, sp3, relaxL, 2, 1);      ly2 = Liouville.lossYield(r2, sp3)
    @printf("      fluorescenceYield = %.12f   against A/(A+loss) = %.12f,  deviation %.1e\n", fy2, 1/6, abs(fy2-1/6))
    @printf("      lossYield         = %.12f   against 5/6        = %.12f,  deviation %.1e\n", ly2, 5/6, abs(ly2-5/6))
    @printf("      the two sum to    = %.12f   (must be 1; the gap is the quadrature, which the next check measures)\n",
            fy2 + ly2)
    @printf("      CHECK loss channel = %.2e   (the trapezoid against the integrator's own accumulation)\n",
            Liouville.checkChannelBalance(r2, sp3, relaxL))
    Liouville.reportObservables(stdout, r2, sp3, cm3, relaxL, noPulse, delta)
    #
    println("\n  (3,4,5)  a CLOSED Rabi cycle: the net exchange vanishes, and the line sits at Omega' not at Delta:")
    sp2 = Liouville.buildLevelSpace(multiplet, LevelSelection(true, indices=[1,2]), ["2s", "2p"]; addLossChannel=false)
    cm2 = Liouville.buildCouplingMatrix(sp2, grid, Basics.Babushkin)
    nd  = Liouville.Relaxation(Basics.Babushkin, zeros(2,2), zeros(2), zeros(2,2))
    dEf = cm2.dipoles[1,2];    del = Liouville.relativeEnergies(sp2)[2]
    for  e0  in  [0.002, 0.02, 0.5]
        vv = dEf * e0;    om = sqrt(del^2 + 4vv^2);    nper = 20
        r  = runDc(sp2, cm2, nd, e0, nper*2pi/om, nper*600, Liouville.initialDensityMatrix(sp2))
        ff = fill(e0, length(r.times))
        net = Liouville.stimulatedPhotonYield(r, sp2, cm2, nd, ff, del)
        pc, pInc = Liouville.absorbedPowerHistory(r, sp2, cm2, nd, ff)
        fr, am = Liouville.dipoleSpectrum(r, sp2, cm2);    kpk = argmax(abs.(am[2:end])) + 1
        pk  = maximum( real(m[2,2])  for m in r.matrices )
        @printf("\n      E0 = %6.3f a.u.:  2V/Delta = %9.4f,  Omega' = %.8f Ha  (Delta = %.8f Ha)\n",
                e0, 2vv/del, om, del)
        @printf("          net photons over %2d closed cycles = %+.3e, i.e. %.0e of the peak |P_coh| = %.3e\n",
                nper, net, abs(net*del)/maximum(abs, pc), maximum(abs, pc))
        @printf("          dipole line at %.8f Ha, DFT bin %d of %d, %.3f bin from Omega'\n",
                fr[kpk], kpk, length(fr), abs(fr[kpk]-om)/(fr[2]-fr[1]))
        @printf("          max rho22 = %.8f   against 4V^2/(Delta^2+4V^2) = %.8f,  deviation %.1e\n",
                pk, 4vv^2/(del^2+4vv^2), abs(pk - 4vv^2/(del^2+4vv^2)))
        @printf("          CHECK energy balance = %.2e,  worst |Tr rho - 1| = %.1e\n",
                Liouville.checkEnergyBalance(r, sp2, cm2, nd, ff), r.worstTrace)
    end
    #
    println("\n  (6)  the three guards must FIRE -- a guard that cannot fail is decoration:")
    for  (what, f)  in  [ ("an angular observable of a J-resolved space",
                           () -> Liouville.requireMResolution(sp3, "alignment A2")),
                          ("a spectrum of a record too coarse for the splitting",
                           () -> Liouville.dipoleSpectrum(runDc(sp3, cm3, noLoss, 0., 4000., 40, rho0), sp3, cm3)),
                          ("a spectrum of a non-uniformly stored record",
                           () -> Liouville.dipoleSpectrum(
                                    Liouville.EvolutionResult([0., 1., 2., 3.3], [rho0, rho0, rho0, rho0], 0., 0., 0.),
                                    sp3, cm3)) ]
        try    f();   @printf("      NOT REFUSED: %s   <-- a defect\n", what)
        catch  e;     @printf("      refused -- %s:\n          %s\n", what, first(split(sprint(showerror, e), ". ")))
        end
    end

elseif  false
    # Last successful:  08-Dec-2026   # On resonance rho22 = sin^2(Vt) to 1.4e-15 over three decades of field; off
    #                                 # resonance the peak excursion is 4V^2/(d^2+4V^2) -- 1, 0.8, 0.2, 0.0153846 at
    #                                 # detuning/2V = 0, 0.5, 2, 8 -- to 2.4e-15;
    #                                 # a pi-pulse absorbs EXACTLY one photon per atom, photonYield = -0.999999997944;
    #                                 # the 4-level 2s-2p-3s-3p loop closes with residual 0.00e+00 and all four
    #                                 # detunings exactly 0, while detuning one pulse by 0.01 Ha is refused;
    #                                 # and against a LAB-FRAME propagation carrying the full cos(omega t), the RWA error
    #                                 # is 7.998e-04 / 1.993e-04 / 4.977e-05 / 1.246e-05 at Omega/omega = 0.1 / 0.05 /
    #                                 # 0.025 / 0.0125 -- exponent 2.00 at every step, and 1.28x the closed-form
    #                                 # Bloch-Siegert deficit (Omega/4omega)^2 at all four points.
    #
    # --- Branch e: THE ROTATING FRAME, i.e. the near-resonant problem this module exists for.
    #
    # WHY A FRAME AT ALL, IN ONE NUMBER. In the laboratory frame the field oscillates at omega, so an integrator must
    # resolve 2pi/omega -- for the Li 2s-2p transition that is 90.9 a.u. of time, and for a soft X-ray at 890 eV it is
    # 0.19 against a pulse of 351, some 1800 optical cycles. Every one of them has to be stepped through for a result
    # that depends only on their DIFFERENCE. The rotating frame removes the carrier exactly: detunings go on the
    # diagonal, half the coupling goes off it, and the step is set by the Rabi frequency instead.
    #
    # THE THREE THINGS BEING TESTED ARE DIFFERENT IN KIND, which is the point of doing all three:
    #
    #   (1,2) THE ALGEBRA. In the frame the two-level problem has a closed-form solution, so the implementation can be
    #         checked exactly: on resonance rho22 = sin^2(Vt) with V = d_eff*E0/2, and off resonance the familiar
    #         4V^2/(d^2+4V^2) sin^2(sqrt(d^2+4V^2) t/2) -- but now with d the DETUNING omega - Delta rather than the
    #         transition energy, which is precisely what the frame changed. Note the factor 1/2 in V: a real field
    #         E0 cos(omega t) is the sum of two counter-rotating halves and the frame keeps one. Forgetting it gives a
    #         Rabi frequency exactly twice too large, and the test below would show it at once.
    #
    #   (3) THE FRAME ITSELF, AND THAT ITS REFERENCES ARE NOT FREE. Fixing one state at zero fixes every state the
    #       couplings reach: a pair driven at omega must have its two reference energies differ by exactly omega, or the
    #       carrier fails to cancel. So a coupling that CLOSES A LOOP is a constraint rather than a free edge. The
    #       4-level 2s-2p-3s-3p cycle below is the smallest real E1 loop -- three mutually coupled levels are impossible,
    #       since parity forbids one of the three edges -- and it closes to 0.00e+00 by itself when every pulse is
    #       resonant, which is the physical statement that the photon energies around a resonant cycle sum to zero.
    #       Detune one pulse and no time-independent frame exists, so it is refused rather than averaged.
    #
    #   (4) THE APPROXIMATION, WHICH NO AMOUNT OF ALGEBRA CAN CHECK. Dropping the counter-rotating term is the one
    #       uncontrolled step here, and the only honest test is to not drop it: the same problem is propagated in the
    #       LABORATORY frame with the full cos(omega t) and a step resolving the optical cycle, and compared. The
    #       discrepancy must vanish as Omega/omega is reduced, and the EXPONENT is the result -- it comes out 2.00, not
    #       1, because on resonance the population is at a maximum and so stationary in the detuning, which makes a
    #       detuning error enter quadratically. The ratio to the closed-form Bloch-Siegert deficit is then constant at
    #       1.28 over a 64-fold range of the error, and that constancy is what identifies the mechanism rather than
    #       merely bounding it.
    #
    # AND ONE OBSERVABLE IS EXACT HERE IN A WAY IT NEVER IS IN THE LAB FRAME: a pi-pulse transfers the whole population
    # upward, so it must remove EXACTLY one photon per atom from the driving pulse. `Liouville.photonYield` returns -1 to
    # nine digits. That is the check that ties the photon bookkeeping to the population, and it is why the rotating frame
    # reports photons per pulse rather than an energy -- off resonance the atom's energy changes by E_u - E_l while the
    # field loses omega, and those are different numbers.
    grid  = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=40.0)
    wa    = Atomic.Computation(Atomic.Computation(), name="Li 2s/2p for the rotating frame",
                    grid=grid, nuclearModel=Nuclear.Model(3.),
                    configs=[Configuration("1s^2 2s"), Configuration("1s^2 2p")],
                    asfSettings=AsfSettings(AsfSettings(); generateScf=true))
    mp    = perform(wa; output=true)[ResultKeys.Multiplet]
    sp    = Liouville.buildLevelSpace(mp, LevelSelection(true, indices=[1,2]), ["2s", "2p"]; addLossChannel=false)
    cm    = Liouville.buildCouplingMatrix(sp, grid, Basics.Babushkin)
    nd    = Liouville.Relaxation(Basics.Babushkin, zeros(2,2), zeros(2), zeros(2,2))
    dEf   = cm.dipoles[1,2];     delta = Liouville.relativeEnergies(sp)[2]
    @printf("\n  d_eff = %.8f a.u.,  Delta = %.8f Ha,  one optical cycle = %.4f a.u.\n", dEf, delta, 2pi/delta)
    #
    # A general fixed-step RK4 over an EXPLICITLY time-dependent Hamiltonian, so that the lab-frame run can carry the
    # carrier.  Liouville.propagate cannot: its field comes from a pulse envelope, which is the thing being tested.
    function runLa(hmOf, relax, tEnd, nStep, rho0, sampleAt)
        h = tEnd/nStep;    rho = copy(rho0);    out = Float64[];    nxt = 1
        f(t, r) = Liouville.lindbladRhs(r, hmOf(t), sp, relax)
        for  k = 1:nStep
            t  = (k-1)*h
            k1 = f(t, rho);    k2 = f(t+h/2, rho+(h/2)*k1);    k3 = f(t+h/2, rho+(h/2)*k2);    k4 = f(t+h, rho+h*k3)
            rho = rho + (h/6)*(k1 + 2k2 + 2k3 + k4)
            while  nxt <= length(sampleAt)  &&  k*h >= sampleAt[nxt] - 1.0e-9
                push!(out, real(rho[2,2]));    nxt = nxt + 1
            end
        end
        return( out )
    end
    # A two-state frame written out by hand, so that a CONSTANT envelope can be driven and the closed forms apply.
    # Liouville.buildRotatingFrame is exercised on the real 4-level loop further down.
    function frameLa(omega)
        db = zeros(Int64,2,2);   db[1,2] = 1;   db[2,1] = 1
        fr = zeros(2,2);         fr[1,2] = omega;   fr[2,1] = omega
        return( Liouville.RotatingFrame([0., omega], db, fr, 0.) )
    end
    #
    println("\n  (1)  ON RESONANCE in the frame:  rho22(t) = sin^2(V t)  with V = d_eff*E0/2  (note the 1/2):")
    for  e0  in  [1.0e-4, 1.0e-3, 1.0e-2]
        vv = dEf*e0/2;    tEnd = pi/vv;    ts = collect(range(tEnd/8, tEnd, length=8))
        got = runLa(t -> Liouville.hamiltonian(sp, cm, frameLa(delta), e0), nd, tEnd, 20000,
                    Liouville.initialDensityMatrix(sp), ts)
        @printf("       E0 = %.1e :  V = %.4e Ha,  Rabi period %.3e a.u.;  max |rho22 - sin^2(Vt)| = %.2e\n",
                e0, vv, tEnd, maximum(abs.(got .- [sin(vv*t)^2  for t in ts])))
    end
    #
    println("\n  (2)  OFF RESONANCE:  the closed form now carries the DETUNING, not the transition energy:")
    e0 = 1.0e-3;    vv = dEf*e0/2
    for  det  in  [0.0, 0.5*2vv, 2.0*2vv, 8.0*2vv]
        ww = sqrt(det^2 + 4vv^2);    tEnd = 2pi/ww;    ts = collect(range(tEnd/8, tEnd, length=8))
        got = runLa(t -> Liouville.hamiltonian(sp, cm, frameLa(delta + det), e0), nd, tEnd, 20000,
                    Liouville.initialDensityMatrix(sp), ts)
        @printf("       detuning/2V = %7.3f :  peak rho22 = %.8f  against 4V^2/(d^2+4V^2) = %.8f;  max dev = %.2e\n",
                det/(2vv), maximum(got), 4vv^2/(det^2+4vv^2),
                maximum(abs.(got .- [4vv^2/(det^2+4vv^2) * sin(ww*t/2)^2  for t in ts])))
    end
    #
    println("\n  (3)  a pi-pulse must remove EXACTLY one photon per atom from the driving pulse:")
    vvp  = dEf*1.0e-3/2;    tPi = pi/(2vvp)
    cst  = Pulse.AbstractPulse[ Pulse.GaussianSimplified(delta, 1.0e-3/delta, 1.0e9, 0., 0.) ]
    resP = Liouville.propagate(sp, cm, nd, cst, Liouville.RungeKutta4();
                               tStart=0., tStop=tPi, dt=tPi/20000, frame=frameLa(delta))
    pyP  = Liouville.photonYield(resP, sp, cm, frameLa(delta), cst)
    hmsP = Liouville.hamiltonianHistory(resP, sp, cm, frameLa(delta), cst)
    @printf("       rho22 at the end = %.12f  (a pi-pulse: exactly 1);  photonYield = %+.12f  (exactly -1)\n",
            real(resP.matrices[end][2,2]), pyP[1])
    @printf("       |photonYield + 1| = %.2e ;  CHECK energy balance = %.2e\n",
            abs(pyP[1] + 1.0), Liouville.checkEnergyBalance(resP, sp, nd, hmsP))
    #
    println("\n  (4)  THE RWA ITSELF: lab frame WITH the carrier against the frame without it.")
    println("       one full Rabi period each, sampled at whole optical cycles;  the EXPONENT is the result:")
    # The devs are collected first and printed after, so that nothing is assigned to an outer name inside a top-level
    # `for` -- Julia's soft scope makes such an assignment a NEW LOCAL and the loop then fails on the second pass.
    ratios = [0.1, 0.05, 0.025, 0.0125];    devs = Float64[];    ncycs = Int64[]
    for  ratio  in  ratios
        e0r  = ratio * delta / dEf;    vvr = dEf*e0r/2
        tOpt = 2pi/delta;    ncyc = floor(Int, (pi/vvr)/tOpt);    ts = [n*tOpt  for n = 1:ncyc]
        lab  = runLa(t -> Liouville.hamiltonian(sp, cm, e0r*cos(delta*t)), nd, ncyc*tOpt, ncyc*500,
                     Liouville.initialDensityMatrix(sp), ts)
        rot  = runLa(t -> Liouville.hamiltonian(sp, cm, frameLa(delta), e0r), nd, ncyc*tOpt, ncyc*500,
                     Liouville.initialDensityMatrix(sp), ts)
        push!( devs, maximum(abs.(lab .- rot)) );    push!( ncycs, ncyc )
    end
    for  k = 1:length(ratios)
        @printf("       Omega/omega = %7.4f (%3d cycles/Rabi period):  max |rho22_lab - rho22_rot| = %.4e",
                ratios[k], ncycs[k], devs[k])
        k > 1  &&  @printf("   exponent %.2f", log(devs[k-1]/devs[k]) / log(ratios[k-1]/ratios[k]))
        @printf(" ;  /(Omega/4omega)^2 = %.2f\n", devs[k] / (ratios[k]^2/16))
    end
    #
    println("\n  (5)  buildRotatingFrame on the smallest REAL E1 loop, 2s - 2p - 3s - 3p - 2s:")
    # rbox = 90 and not the 60 first tried: the n = 3 orbitals of NEUTRAL lithium see Z_eff = Z - N + 1 = 1, so Rule 12
    # puts their outer turning point near 17 a.u. and the 3p density still reaches 55.8 -- at which point a 60 a.u. box
    # draws "BOX TOO SMALL, extent/box = 0.929" and the run has not passed, whatever it printed afterwards.
    gridL = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=90.0)
    waL   = Atomic.Computation(Atomic.Computation(), name="Li 2s/2p/3s/3p for the loop test",
                    grid=gridL, nuclearModel=Nuclear.Model(3.),
                    configs=[Configuration("1s^2 2s"), Configuration("1s^2 2p"),
                             Configuration("1s^2 3s"), Configuration("1s^2 3p")],
                    asfSettings=AsfSettings(AsfSettings(); generateScf=true))
    mpL   = perform(waL; output=true)[ResultKeys.Multiplet]
    spL   = Liouville.buildLevelSpace(mpL, LevelSelection(true, indices=[1,2,4,5]),
                                      ["2s", "2p", "3s", "3p"]; addLossChannel=false)
    cmL   = Liouville.buildCouplingMatrix(spL, gridL, Basics.Babushkin)
    enL   = Liouville.relativeEnergies(spL)
    pulL  = Pulse.AbstractPulse[]
    for  i = 1:4,  j = 1:4
        i < j  &&  cmL.dipoles[i,j] != 0.  ||  continue
        push!( pulL, Pulse.GaussianSimplified(abs(enL[j]-enL[i]), 1.0e-4, 400., 0., 0.) )
    end
    @printf("       %d coupled pairs, each given an exactly resonant pulse\n", length(pulL))
    Liouville.reportRotatingFrame(stdout, spL, Liouville.buildRotatingFrame(spL, cmL, pulL))
    #
    println("\n  (6)  two guards that must FIRE:")
    badL = copy(pulL);    badL[end] = Pulse.GaussianSimplified(pulL[end].omega + 0.01, 1.0e-4, 400., 0., 0.)
    for  (what, f)  in  [ ("a loop whose carrier disagrees with the frame",
                           () -> Liouville.buildRotatingFrame(spL, cmL, badL)),
                          ("a carrier that propagate would discard",
                           () -> Liouville.propagate(sp, cm, nd, cst, Liouville.RungeKutta4();
                                                     tStart=0., tStop=10., dt=0.1)) ]
        try    f();   @printf("       NOT REFUSED: %s   <-- a defect\n", what)
        catch  e;     @printf("       refused -- %s:\n           %s\n", what, first(split(sprint(showerror, e), ". ")))
        end
    end

else
    println("Unknown branch of example-La.jl; set exactly one of the five guards to `true`.")
end
