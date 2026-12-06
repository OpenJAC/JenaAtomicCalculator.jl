#
println("La) Apply & test the Liouville (time-evolution) computations for the stimulated Raman scattering.")
#
# THREE BRANCHES, AND THEY DIFFER IN WHAT THEY CAN CLAIM:
#
#   a)  the StimulatedRamanScheme as it stands -- a SCAFFOLD, no evolution; kept, not dated
#   b)  the atomic input of a stimulated absorption/emission problem: line strengths, rates, and the field regime
#   c)  the evolution itself, against three EXACT solutions
#
# WHY b AND c CAN CARRY A DATE WHILE a CANNOT. Branches (b) and (c) claim only quantities that are fixed by angular
# momentum, by an analytic solution, or by a ratio -- nothing whose value needs a measurement to confirm. Branch (a)
# drives `Liouville.perform`, whose evolution and analysis calls are still commented out in
# `module-Liouville-inc-stimulated-raman.jl`, so it exercises the setup and prints a density matrix of zeros. That is
# worth keeping as the entry point it will become, and worth NOT dating.
#
# AND ONE MAGNITUDE IS DELIBERATELY NOT CLAIMED ANYWHERE BELOW: the absolute field strength that an experimental
# `Pulse.FelPulse` maps to. `Pulse.computeFieldAmplitude` returns the VECTOR POTENTIAL A0 = sqrt(8 pi alpha I)/omega,
# so the electric field a d*E coupling needs is E0 = omega*A0 and that factor is applied nowhere; and
# `Pulse.convertPulse` stores an intensity in the field it calls A0. Both live in `module-Pulse.jl` and are a separate
# task. Branches (b) and (c) therefore form the field themselves, as E0 = sqrt(8 pi alpha I) in atomic units, and say so.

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
    # Last successful:  06-Dec-2026   # Line-strength ratio S(2p_3/2)/S(2p_1/2) = 2.000035 against the statistical 4:2;
    #                                 # d_eff equal across the two partners to 3.0e-05 relative, as the M-average requires;
    #                                 # S(2p_3/2 -> 2p_1/2) = 0 exactly, same parity, no E1;
    #                                 # coupling matrix symmetric to 0.0e+00 and the loss row exactly 0;
    #                                 # the rate/density-matrix boundary is crossed between 1e10 and 1e18 W/cm^2,
    #                                 # Omega/detuning = 5.8e-03 -> 5.8e-01 -> 5.8e+01.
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
    # The field is formed HERE, as E0 = sqrt(8 pi alpha I), rather than taken from Pulse.convertPulse -- see the note at
    # the top of this file. The three intensities bracket the boundary this table exists to locate.
    println("\n  WHICH DESCRIPTION IS ADMISSIBLE, across eight orders of magnitude in intensity:")
    for  intensity in [1.0e10, 1.0e14, 1.0e18]
        iAu = Defaults.convertUnits("intensity: from W/cm^2 to atomic", intensity)
        e0  = sqrt( 8pi * Defaults.getDefaults("alpha") * iAu )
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

else
    println("Unknown branch of example-La.jl; set exactly one of the three guards to `true`.")
end
