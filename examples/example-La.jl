#
println("La) Apply & test the Liouville (time-evolution) computations for the stimulated Raman scattering.")
#
# EIGHT BRANCHES, AND THEY DIFFER IN WHAT THEY CAN CLAIM:
#
#   a)  the StimulatedRamanScheme: a two-colour Lambda transfer against its EXACT matched-pulse solution
#   b)  the atomic input of a stimulated absorption/emission problem: line strengths, rates, and the field regime
#   c)  the evolution itself, against three EXACT solutions
#   d)  the OBSERVABLES taken off the evolved density matrix, against five more exact ones, plus three guards
#   e)  the ROTATING FRAME: the near-resonant problem, against exact solutions and against the lab frame itself
#   f)  the WEAK-FIELD test that PINS the M-average, against the oscillator strength -- it found the old one wrong
#   g)  the StimulatedEmissionScheme itself, through Basics.perform, with its field-free control
#   h)  the TransientAbsorptionScheme: a pump-probe MAP, against the exact weak-probe lineshape and population
#
# WHAT EVERY BRANCH HERE CLAIMS IS FIXED BY SOMETHING OTHER THAN A MEASUREMENT -- angular momentum, an analytic
# solution of the same problem, a ratio, or a conservation law that two independent routes through the density matrix
# must both respect. None of them quotes a literature value, and that is deliberate: this module's parts were built
# in an order chosen so that each could be pinned without one.
#
# AND THE THREE THINGS THAT ONCE STOOD IN THE WAY OF AN ABSOLUTE FIELD STRENGTH ARE NOW ALL CLOSED, so the branches
# below may form a field from an experimental `Pulse.FelPulse` and mean it:
#
#   07-Dec-2026: `Pulse.convertPulse` used to store the peak intensity in the field it calls A0 -- a factor of 76.3 at
#   3.5e16 W/cm^2 and 890 eV -- and now calls `Pulse.computeFieldAmplitude`.  And that method carried a factor
#   sqrt(8 pi alpha), correct for an intensity in true atomic flux units but not for the one `Defaults` hands it; the
#   package now carries ONE relation, I[a.u.] = E0[a.u.]^2 against `CONVERT_INTENSITY_AU_TO_W_CM2`, which is what
#   `Empirical.electricFieldFromIntensity` always used.  Fields formed from an intensity are larger by 2.33505.
#
#   07-Dec-2026: A0 is the VECTOR POTENTIAL amplitude, so the field a d*E coupling needs is E0 = omega*A0, and that
#   factor is now applied in `Liouville.pulseEnvelope` -- along with two further defects in the same expression, a
#   probability-density normalisation that made the peak field 440x too small and an exponent that widened the fwhm by
#   1.665.  And the evolution now HAS a carrier frequency: `Liouville.buildRotatingFrame` removes it, so the diagonal
#   carries detunings rather than bare level energies and a pulse's own omega is read rather than discarded.
#
if  false
    # Last visit:  27-Dec-2026
    # Last reproduced:  27-Dec-2026 (1 of 1 numbers on the claim line)
    # Last successful:  07-Dec-2026   # Matched-pulse Lambda against its EXACT solution at A_eff = pi/2, pi, 3pi/2 and
    #                                 # 2pi: worst |diff| 1.18e-11 over the four areas and all three populations.
    #                                 # At A_eff = 2pi the transfer is 9.999993e-01 into 3s with the intermediate left
    #                                 # at 3.4e-07, and the pathway balance -- photons off the COHERENCES against
    #                                 # population off the DIAGONAL -- closes to 8.66e-13 with no loss and 8.58e-13
    #                                 # against 5e11/s on the intermediate (transfer then 9.707969e-01).
    #                                 # Photons: pump -1.000000, Stokes +9.999991 per atom, one each per atom moved.
    #                                 # CROSS-FEED: the Stokes pulse silenced leaves the target at 2.97e-06 while the
    #                                 # pump runs at full strength -- so no colour reaches a pair it does not drive.
    #                                 # The control is itself two-level: 3p = 0.6331185 against sin^2(A/(2 sqrt 2)) =
    #                                 # 0.6331277, the 9.2e-06 being the 1.13e-05 it lost to spontaneous decay.
    #                                 # Tr-1 = 2.8e-14, min eigenvalue -2.5e-16;  both pathway guards refused.
    #
    # THE StimulatedRamanScheme, ON A LAMBDA SYSTEM THAT HAS AN EXACT SOLUTION. Rebuilt on 07-Dec-2026; what stood here
    # before drove the scaffold, whose evolution and analysis calls were commented out, and printed a density matrix of
    # zeros.
    #
    # WHY LITHIUM 2s -> 3p -> 3s. A Raman pair must have the SAME parity and the intermediate the opposite one, and the
    # intermediate must lie ABOVE both -- otherwise it is a ladder and the physics is two-photon absorption. In an
    # alkali the smallest arrangement that satisfies all three is ns -> n'p -> n's, here 2s -> 3p -> 3s, with a pump at
    # 3.887 eV and a Stokes photon at 0.472 eV. The price is that the Stokes transition is in the infrared, so the
    # rotating-wave approximation has the least room there: Omega/omega is quoted for that leg at every field below,
    # since it is the one that limits the whole calculation.
    #
    # AND THE CHECK THIS BRANCH IS FOR: A MATCHED-PULSE LAMBDA IS EXACTLY SOLVABLE, which is a far better test than a
    # literature number. If the two pulses have the same shape and the same delay, and their amplitudes are scaled so
    # that d_pump*E_pump(t) = d_Stokes*E_Stokes(t) at EVERY time, then |D> = (|1> - |3>)/sqrt(2) is exactly dark -- the
    # Hamiltonian annihilates it at all times -- and the remaining |B> = (|1> + |3>)/sqrt(2) and |2> form a closed
    # two-level problem with Rabi frequency sqrt(2)*Omega(t). Starting in |1> = (|B> + |D>)/sqrt(2):
    #
    #     rho_11 = (cos(A/2) + 1)^2 / 4,     rho_22 = sin^2(A/2) / 2,     rho_33 = (cos(A/2) - 1)^2 / 4
    #
    # with ONE parameter, the effective area A = sqrt(2) * integral Omega dt, which for a Gaussian is
    # sqrt(2)*Omega_peak*fwhm*sqrt(pi/(4 ln 2)). At A = 2pi the transfer is COMPLETE and the intermediate ends EMPTY,
    # which is the case the scheme is run on below. Nothing in the implementation knows any of this.
    #
    # THE THREE THINGS BEING TESTED ARE INDEPENDENT, and that is the point of running all three:
    #   (1) the EVOLUTION against the closed form above, over four areas, with decay switched off;
    #   (2) the SCHEME through Basics.perform, whose photon balance compares photons counted off the COHERENCES against
    #       population read off the DIAGONAL -- two routes that share no arithmetic;
    #   (3) the CROSS-FEED control: with the Stokes pulse silenced and the pump left at full strength, the target must
    #       stay at what spontaneous decay puts there. It would NOT if the two colours were ever summed into one field,
    #       which is the mistake `Liouville.pairEnvelopes` exists to prevent and the only one a single-colour scheme
    #       cannot expose.
    #
    # AND WHAT CHECK (1) DOES NOT TEST, WHICH HAS TO BE SAID OR THE 1e-11 WILL BE READ FOR MORE THAN IT IS. The
    # propagation runs in the ROTATING FRAME, so it solves the rotating-wave problem; the closed form above is the exact
    # solution of that SAME rotating-wave problem. So the agreement tests the construction and the integrator -- the
    # per-pair envelopes, the factor 1/2 on the coupling, the frame's reference energies, the Runge-Kutta step -- and it
    # is completely blind to the error of the rotating-wave approximation itself, which would need a laboratory-frame
    # propagation carrying the full cos(omega t). That is branch (e)'s job, and it measured the error as O((Omega/omega)^2)
    # at 1.28 times the Bloch-Siegert deficit. Omega/w_Stokes is printed on every line here so that the regime in which
    # branch (e)'s measurement applies can be read off.
    #
    # NOR DOES ANY NUMBER HERE CLAIM AN ACCURATE DIPOLE. The three-configuration DFS used below gives d_eff(2s-3p) =
    # 0.265 a.u., i.e. an absorption oscillator strength near 0.02 against a measured 0.0055 -- the orbitals are
    # optimized for these three configurations with no correlation, and dropping 1s^2 2p from the set moves d_eff by a
    # factor of 3. Every claim above is exact at WHATEVER dipole the structure run supplies, which is why the pulses are
    # built from the coupling matrix rather than from written-down numbers.
    #
    # rbox = 90 rather than the 40 the 2s-2p branches use: the n = 3 orbitals of NEUTRAL lithium see Z_eff = 1, so Rule
    # 12 puts their outer turning point near 17 a.u. while the 3p density still reaches 55.8 -- and a 60 a.u. box drew
    # "BOX TOO SMALL, extent/box = 0.929" when branch (e) first tried it.
    grid    = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=90.0)
    configs = [Configuration("1s^2 2s"), Configuration("1s^2 3s"), Configuration("1s^2 3p")]
    #
    # one throw-away structure run, to find the two carriers and the two dipoles that fix the pulses
    mp0  = perform(Atomic.Computation(Atomic.Computation(), name="Li 2s/3s/3p, the Lambda system", grid=grid,
                        nuclearModel=Nuclear.Model(3.), configs=configs,
                        asfSettings=AsfSettings(AsfSettings(); generateScf=true)); output=true)[ResultKeys.Multiplet]
    # The roles are found by PARITY and energy order rather than written down as indices, so that a change in the
    # multiplet's ordering is caught here instead of silently assigning the roles to the wrong levels.
    evenLa = [ lev.index  for lev in mp0.levels  if  lev.parity == Basics.plus  ]
    oddLa  = [ lev.index  for lev in mp0.levels  if  lev.parity == Basics.minus ]
    length(evenLa) >= 2 && length(oddLa) >= 1  ||
        error("example-La(a): expected at least two even and one odd level, got $(length(evenLa)) and $(length(oddLa)).")
    selLa  = LevelSelection(true, indices=[evenLa[1], oddLa[1], evenLa[2]])
    notLa  = ["2s", "3p", "3s"]
    @printf("\n  roles by parity and energy:  2s = level %d,  3p = level %d,  3s = level %d\n",
            evenLa[1], oddLa[1], evenLa[2])
    #
    sp0  = Liouville.buildLevelSpace(mp0, selLa, notLa)
    cm0  = Liouville.buildCouplingMatrix(sp0, grid, Basics.Babushkin)
    en0  = Liouville.relativeEnergies(sp0)
    wP   = en0[2] - en0[1];     wS = en0[2] - en0[3]
    dP   = cm0.dipoles[1,2];    dS = cm0.dipoles[2,3]
    wPev = Defaults.convertUnits("energy: from atomic to eV", wP)
    wSev = Defaults.convertUnits("energy: from atomic to eV", wS)
    @printf("  the Lambda:  2s  --pump %.6f eV-->  3p  --Stokes %.6f eV-->  3s\n", wPev, wSev)
    @printf("  d_eff(pump) = %.6e a.u.,  d_eff(Stokes) = %.6e a.u.,  ratio %.3f\n", dP, dS, dS/dP)
    @printf("  the 2s - 3s dipole is %.3e  (exactly 0 is required: same parity, no E1, no closed loop)\n", cm0.dipoles[1,3])
    @printf("  two-photon resonance:  w_pump - w_Stokes = %.10f Ha  against  E(3s) = %.10f Ha\n", wP - wS, en0[3])
    #
    fwhmFs    = 193.0
    tauAu     = fwhmFs * 1.0e-15 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    gaussArea = tauAu * sqrt(pi/(4*log(2.)))
    #
    # One MATCHED pair of pulses for a wanted effective area: equal peak Rabi frequency on both legs, same shape, same
    # delay -- which is exactly the condition under which the closed form above holds.
    function pulsesLa(aEff::Float64)
        om = aEff / (sqrt(2.0) * gaussArea)
        wa = Defaults.convertUnits("intensity: from atomic to W/cm^2", 1.0)
        return( (om, Pulse.AbstractPulse[
                        Pulse.FelPulse("GaussianSimplified", wPev, (om/dP)^2 * wa, fwhmFs, 0., 0.),
                        Pulse.FelPulse("GaussianSimplified", wSev, (om/dS)^2 * wa, fwhmFs, 0., 0.) ]) )
    end
    #
    println("\n  (1)  the matched-pulse Lambda against its EXACT solution, spontaneous decay switched off:")
    ndLa   = Liouville.Relaxation(Basics.Babushkin, zeros(4,4), zeros(4), zeros(4,4))
    rhoLa  = zeros(ComplexF64, 4, 4);    rhoLa[1,1] = 1.0 + 0.0im
    worstA = 0.
    for  aEff  in  [0.5*pi, pi, 1.5*pi, 2.0*pi]
        om, expLa = pulsesLa(aEff)
        plLa = Pulse.AbstractPulse[ Pulse.convertPulse(p)  for p in expLa ]
        frLa = Liouville.buildRotatingFrame(sp0, cm0, plLa)
        dtLa = min( Liouville.suggestTimeStep(sp0, cm0, frLa, Liouville.determineLightField(plLa, 0.);
                                              pointsPerPeriod=80), tauAu/80 )
        rsLa = Liouville.propagate(sp0, cm0, ndLa, plLa, Liouville.RungeKutta4();
                                   tStart=-5*tauAu, tStop=5*tauAu, dt=dtLa, storeEvery=1, rho0=rhoLa, frame=frLa)
        rhE  = rsLa.matrices[end];    ca = cos(aEff/2)
        ex1  = (ca+1)^2/4;    ex2 = sin(aEff/2)^2/2;    ex3 = (ca-1)^2/4
        g1   = real(rhE[1,1]);    g2 = real(rhE[2,2]);    g3 = real(rhE[3,3])
        dev  = max( abs(g1-ex1), abs(g2-ex2), abs(g3-ex3) )
        global worstA = max(worstA, dev)
        @printf("       A_eff = %.4f pi,  Omega/w_Stokes = %.4f:  rho = %.6f  %.6f  %.6f\n",
                aEff/pi, om/wS, g1, g2, g3)
        @printf("                                                 exact %.6f  %.6f  %.6f    worst |diff| %.2e\n",
                ex1, ex2, ex3, dev)
    end
    @printf("       worst deviation over the four areas:  %.2e\n", worstA)
    #
    println("\n  (2+3)  the scheme itself, through Basics.perform, with the STOKES pulse silenced as the control:")
    for  (labLa, aEff, lossMid)  in  [("A_eff = 2 pi, the complete transfer, no loss",       2.0*pi, 0.0),
                                      ("the same against 5e11/s loss on the intermediate",  2.0*pi, 5.0e11)]
        println("\n", "="^112);    println("  ", labLa);    println("="^112)
        om, expLa = pulsesLa(aEff)
        schLa = Liouville.StimulatedRamanScheme(Liouville.StimulatedRamanScheme();
                      levelSelection  = selLa,              levelNotations = notLa,
                      initialState    = 1,                  targetState    = 3,
                      gauge           = Basics.Babushkin,   lossRates      = [0.0, lossMid, 0.0],
                      pointsPerPeriod = 80,                 storeEvery     = 1,
                      controlSilences = [2])
        cpLa  = Liouville.Computation(Liouville.Computation();
                      scheme = schLa, approach = Liouville.RungeKutta4(), pulses = expLa,
                      nuclearModel = Nuclear.Model(3.), grid = grid, refConfigs = configs,
                      asfSettings = AsfSettings(AsfSettings(); generateScf=true), settings = Liouville.Settings())
        out   = perform(cpLa; output=true)
        #
        labs, lhs, rhs = out["pathway balance"]
        @printf("\n  CHECK 1, pathway balance over %d rows:  worst |(photons + yields) - population| = %.2e\n",
                length(labs), isempty(labs) ? NaN : maximum(abs.(lhs .- rhs)))
        @printf("  CHECK 2, the photons:  pump %+.6e, Stokes %+.6e per atom  (one each per atom transferred)\n",
                out["photon yields"][1], out["photon yields"][2])
        ctrl = out["control run"]
        @printf("  CHECK 3, cross-feed:  target with the Stokes pulse %.6e, with it silenced %.3e\n",
                out["transfer"], real(ctrl.matrices[end][3,3]))
        # The control is itself exactly solvable, and checking it is what keeps it from being decoration: with the
        # Stokes pulse silenced the pump alone drives 2s - 3p as a TWO-level problem of area A/sqrt(2), so the
        # intermediate must end at sin^2(A/(2 sqrt 2)). The residue is the spontaneous decay of 3p, quoted beside it.
        #
        # IT IS GATED ON ZERO LOSS, AND THAT IS NOT A CONVENIENCE. A loss rate on the intermediate makes the control a
        # DAMPED two-level problem, for which sin^2 is simply not the solution -- at 5e11/s it misses by 0.24, which
        # would read as a failure of a check that does not apply. Printing it there would be worse than not printing
        # it, since a large number beside the word CHECK trains a reader to ignore the ones that matter.
        if  lossMid == 0.
            spLa  = out["level space"];    rxLa = out["relaxation"]
            decLa = Liouville.fluorescenceYield(ctrl, spLa, rxLa, 2, 1) +
                    Liouville.fluorescenceYield(ctrl, spLa, rxLa, 2, 3)
            exLa  = sin(aEff/(2*sqrt(2.0)))^2
            @printf("  CHECK 4, the control is a two-level problem:  3p = %.7f against sin^2(A/(2 sqrt 2)) = %.7f, diff %.1e\n",
                    real(ctrl.matrices[end][2,2]), exLa, abs(real(ctrl.matrices[end][2,2]) - exLa))
            @printf("            and 3p lost %.2e to spontaneous decay during that same control run\n", decLa)
        else
            @printf("  CHECK 4 is not applicable here:  a loss rate on the intermediate makes the control a DAMPED\n")
            @printf("            two-level problem, whose population is not sin^2 of anything.  3p ends at %.7f.\n",
                    real(ctrl.matrices[end][2,2]))
        end
    end
    #
    println("\n  (4)  three guards that must FIRE or report:")
    spD = Liouville.buildLevelSpace(mp0, LevelSelection(true, indices=[evenLa[1], evenLa[2]]), ["2s", "3s"])
    cmD = Liouville.buildCouplingMatrix(spD, grid, Basics.Babushkin)
    for  (whatLa, fLa)  in  [ ("a target DIRECTLY E1-coupled to the initial state -- a one-photon transition",
                               () -> Liouville.determineRamanPathway(sp0, cm0, 1, 2)),
                              ("a target with NO common intermediate in the space",
                               () -> Liouville.determineRamanPathway(spD, cmD, 1, 2)) ]
        try    fLa();   @printf("       NOT REFUSED: %s   <-- a defect\n", whatLa)
        catch  e;       @printf("       refused -- %s:\n           %s\n", whatLa,
                                first(split(sprint(showerror, e), ". ")))
        end
    end
    # the degenerate case is not an error: both legs driven by one colour, so the per-leg balance is withheld
    degLa = Pulse.AbstractPulse[ Pulse.convertPulse(Pulse.FelPulse("GaussianSimplified", wPev, 1.0e10, fwhmFs, 0., 0.)),
                                 Pulse.convertPulse(Pulse.FelPulse("GaussianSimplified", wPev, 1.0e10, fwhmFs, 0., 0.)) ]
    pdLa, sdLa = Liouville.determineRamanLegs(Liouville.buildRotatingFrame(sp0, cm0, degLa), 1, 3, [2])
    @printf("       two pulses of the SAME colour:  legs come back as (%d, %d) -- equal, so the balance is withheld\n",
            pdLa, sdLa)

elseif  false
    # Last visit:  27-Dec-2026
    # Last successful:  07-Dec-2026   # Line-strength ratio S(2p_3/2)/S(2p_1/2) = 2.000035 against the statistical 4:2;
    #                                 # d_eff = 1.435851 and 2.030618 a.u. for the two partners, a ratio of 1.414214 =
    #                                 # sqrt(2), which the absorption strengths require (f = 0.28513 against 0.57029);
    #                                 # S(2p_3/2 -> 2p_1/2) = 0 exactly, same parity, no E1;
    #                                 # coupling matrix symmetric to 0.0e+00 and the loss row exactly 0;
    #                                 # the rate/density-matrix boundary is crossed between 1e10 and 1e14 W/cm^2,
    #                                 # Omega/detuning = 1.11e-02 -> 1.11e+00 -> 1.11e+02 at 1e10/1e14/1e18 W/cm^2.
    #
    #   RE-MEASURED TWICE, AND THE SECOND TIME A CLAIM ON THIS LINE WAS WITHDRAWN RATHER THAN RESCALED.
    #
    #   07-Dec-2026: only the field-dependent half moved, by 1/sqrt(8 pi alpha) = 2.33505, when the package took up one
    #   relation between an intensity and a field (see the note at the top of this file). That was enough to move the
    #   VERDICT at 1e14 W/cm^2 from 'MARGINAL' to 'STRONG -- dm required', so the boundary falls between 1e10 and 1e14
    #   rather than somewhere below 1e18 -- which is the whole point of the table: at an FEL intensity no rate
    #   coefficient exists.
    #
    #   07-Dec-2026: this line used to claim that d_eff is EQUAL across the two fine-structure partners, "as the
    #   M-average requires". IT DOES NOT, and the equality was an artefact of a wrong convention -- see branch (f),
    #   which measured the M-average against the oscillator strength and found the old form off by sqrt(3/(2J_u+1)).
    #   The absorption strength of 2p_3/2 is twice that of 2p_1/2, so d_eff must be sqrt(2) larger there, and it now is.
    #   The old equality held to 3.0e-05 and looked exactly like a passing check, which is why it is worth recording
    #   that it was never evidence. Omega/detuning fell by sqrt(2/3) = 0.8165 with the correction.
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
    # Last visit:  27-Dec-2026
    # Last successful:  07-Dec-2026   # Exact two-level solution reproduced to 7.5e-13 / 6.4e-11 / 3.5e-10 / 4.3e-10
    #                                 # at 2V/Delta = 0.0415 / 0.4153 / 2.0764 / 8.3057  (the labels moved with the
    #                                 # M-average correction of branch (f), d_eff 1.758552 -> 1.435851 a.u.);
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
    # Last visit:  27-Dec-2026
    # Last successful:  07-Dec-2026   # fluorescence yield 0.864664717484 against the exact 1-exp(-2) to 7.2e-10;
    #                                 # branching 0.166666686667 / 0.833333333333 against 1/6 and 5/6 to 2.0e-08 / 3.0e-14;
    #                                 # net photons over 20 CLOSED Rabi cycles vanish to 2e-09, 1e-09, 8e-11 of the peak
    #                                 # instantaneous power at 2V/Delta = 0.0831, 0.8306, 20.76;
    #                                 # the dipole line sits at Omega' = sqrt(Delta^2+4V^2) within 0.002 of a DFT bin at
    #                                 # all three fields, and at E0 = 0.5 that is 1.4375 Ha against a splitting of 0.0691;
    #                                 # max rho22 = 4V^2/(Delta^2+4V^2) to 9.4e-15 / 5.6e-13 / 1.4e-12;
    #                                 # energy balance 5.3e-17 / 1.2e-16 / 4.4e-17, and all three guards fire.
    #                                 # The field-dependent labels moved with the M-average correction of branch (f);
    #                                 # every DEVIATION is unchanged in order of magnitude, as it must be -- the exact
    #                                 # solutions are expressed in the same d_eff the evolution uses.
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
    # Last visit:  27-Dec-2026
    # Last reproduced:  27-Dec-2026 (2 of 2 numbers on the claim line)
    # Last successful:  07-Dec-2026   # On resonance rho22 = sin^2(Vt) to 1.6e-15 over three decades of field; off
    #                                 # resonance the peak excursion is 4V^2/(d^2+4V^2) -- 1, 0.8, 0.2, 0.0153846 at
    #                                 # detuning/2V = 0, 0.5, 2, 8 -- to 2.4e-15;
    #                                 # a pi-pulse absorbs EXACTLY one photon per atom, photonYield = -0.999999997944;
    #                                 # the 4-level 2s-2p-3s-3p loop closes with residual 0.00e+00 and all four
    #                                 # detunings exactly 0, while detuning one pulse by 0.01 Ha is refused;
    #                                 # and against a LAB-FRAME propagation carrying the full cos(omega t), the RWA error
    #                                 # is 7.998e-04 / 1.993e-04 / 4.977e-05 / 1.246e-05 at Omega/omega = 0.1 / 0.05 /
    #                                 # 0.025 / 0.0125 -- exponent 2.00 at every step, and 1.28x the closed-form
    #                                 # Bloch-Siegert deficit (Omega/4omega)^2 at all four points.
    #                                 # RE-RUN 07-Dec-2026 after the M-average correction of branch (f): every number
    #                                 # on this line is UNCHANGED except the first bound, 1.4e-15 -> 1.6e-15. That is
    #                                 # the expected outcome and worth stating -- part (4) solves for E0 from the
    #                                 # Omega/omega it wants, so V = ratio*Delta/2 does not contain d_eff at all, and
    #                                 # parts (1)-(3) compare against closed forms written in the same V they drive.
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

elseif  false
    # Last visit:  25-Dec-2026
    # Last successful:  07-Dec-2026   # The weak-field chain is reproduced to 1e-08: the steady state against
    #                                 # V^2/(d^2 + G^2/4 + 2V^2) at five detunings, and the photon flux equal to G rho_uu;
    #                                 # and f_implied = 2 w d_eff^2 now equals JAC's own oscillator strength to 1.1e-15
    #                                 # on all four pairs -- H 1s-2p_1/2, H 1s-2p_3/2, Li 2s-2p_1/2, Li 2s-2p_3/2.
    #                                 # The arbiter is anchored outside JAC: its recast reproduces the exact hydrogenic
    #                                 # f = 0.13875 and 0.27750 to 0.999854 and 0.999826.
    #                                 # Before the correction of 07-Dec-2026 the ratio was EXACTLY 3/(2J_u+1) --
    #                                 # 1.500000, 0.750000, 1.500000, 0.750000 -- which is how the defect was found.
    #
    # --- Branch f: THE TEST THAT PINS THE M-AVERAGE, and it found the previous convention wrong.
    #
    # WHAT WAS AT STAKE. A J-resolved density matrix has one coupling per PAIR of levels, but a degenerate pair has no
    # single Rabi frequency -- the M-resolved couplings differ from one sublevel pair to the next. So one number has to
    # stand in for all of them, and which number that is was, until this branch was written, a CHOICE: the module carried
    # the symmetric guess d_eff = sqrt(S/((2J_u+1)(2J_l+1))) and said in its own docstring that a magnitude from it was a
    # SHAPE until this comparison had been made.
    #
    # THE CHOICE IS FIXED BY EXACTLY ONE NUMBER, THE ABSORPTION OSCILLATOR STRENGTH, and the chain to it is short:
    #
    #   (1) a weakly driven pair reaches a steady state rho_uu = V^2/(d^2 + G^2/4 + 2V^2) with V = d_eff*E0/2 -- a
    #       Lorentzian in the detuning d of half-width G/2 -- and the photons removed from the field per unit time are
    #       G rho_uu, since in steady state everything absorbed is re-emitted spontaneously;
    #   (2) a Lorentzian of that shape has area int R dd = 2 pi V^2, INDEPENDENT of G, which is why no linewidth enters
    #       the conclusion;
    #   (3) dividing by the photon flux E0^2/(8 pi alpha w) gives int sigma dw = 4 pi^2 alpha w d_eff^2;
    #   (4) and the standard integrated cross section int sigma dw = 2 pi^2 alpha f then forces
    #
    #           f  =  2 w d_eff^2 .
    #
    # STEPS (1) AND (2) ARE MEASURED HERE AND NOT ASSUMED, which is what licenses (3) and (4). Without that the test
    # would be comparing one formula against another.
    #
    # THE ARBITER IS JAC'S OWN AND IT IS ANCHORED OUTSIDE JAC. `Basics.recast(RecastRateToOscillatorF(), ...)` turns an
    # Einstein A into f through A = 2 alpha^3 w^2 (g_l/g_u) f. That code is independent of everything in Liouville, and
    # it was itself corrected in Sep-2026 against the EXACT hydrogenic f -- which this branch re-checks, finding 0.13875
    # and 0.27750 reproduced to 1.5e-04. So a disagreement here could not be blamed on the arbiter.
    #
    # WHAT IT FOUND. The ratio f_implied/f came out at exactly 3/(2J_u+1) on every pair -- 1.5, 0.75, 1.5, 0.75 -- which
    # is a factor, not a scatter, and names its own cause. The correct average is
    #
    #           d_eff  =  sqrt( S / (3 (2J_l+1)) ) ,
    #
    # the mean squared dipole for ONE polarization direction: for fixed q the sum of |<u M_u|d_q|l M_l>|^2 over both M is
    # S/3, because summing over the three q gives S, and dividing by (2J_l+1) averages over the initial sublevels.
    #
    # AND THE OLD CONVENTION CAME WITH A COINCIDENCE THAT LOOKED LIKE A CHECK. It made d_eff EQUAL for the two
    # fine-structure partners of a doublet, which branch (b) recorded as "as the M-average requires". It is not required.
    # The absorption strength of 2p_3/2 is twice that of 2p_1/2 -- f = 0.57029 against 0.28513 below, a ratio of exactly
    # 2.000 -- so d_eff must be sqrt(2) LARGER for the 3/2 partner, which is what the corrected form gives and the old one
    # hid. A coincidence that survives a wrong convention is the most expensive kind of evidence, and branch (b)'s claim
    # line was re-measured on the strength of this.
    alphaLa = Defaults.getDefaults("alpha")
    #
    function steadyLa(sp, cm, relax, frame, e0, tEnd, nStep)
        hm = Liouville.hamiltonian(sp, cm, frame, e0);    h = tEnd/nStep
        rho = Liouville.initialDensityMatrix(sp)
        f(r) = Liouville.lindbladRhs(r, hm, sp, relax)
        for  k = 1:nStep
            k1 = f(rho);   k2 = f(rho+(h/2)*k1);   k3 = f(rho+(h/2)*k2);   k4 = f(rho+h*k3)
            rho = rho + (h/6)*(k1 + 2k2 + 2k3 + k4)
        end
        return( (rho, hm) )
    end
    function frameLaF(omega)
        db = zeros(Int64,2,2);   db[1,2] = 1;   db[2,1] = 1
        fr = zeros(2,2);         fr[1,2] = omega;   fr[2,1] = omega
        return( Liouville.RotatingFrame([0., omega], db, fr, 0.) )
    end
    #
    function examineLa(label, nm, configs, rbox, pairs)
        gridF = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=rbox)
        waF   = Atomic.Computation(Atomic.Computation(), name=label, grid=gridF, nuclearModel=nm,
                      configs=configs, asfSettings=AsfSettings(AsfSettings(); generateScf=true))
        mpF   = perform(waF; output=true)[ResultKeys.Multiplet]
        println("\n  ", label, ":")
        for  (lo, up, nameLo, nameUp, fExact)  in  pairs
            spF = Liouville.buildLevelSpace(mpF, LevelSelection(true, indices=[lo,up]), [nameLo, nameUp];
                                            addLossChannel=false)
            cmF = Liouville.buildCouplingMatrix(spF, gridF, Basics.Babushkin)
            rxF = Liouville.buildRelaxation(spF, gridF, Basics.Babushkin)
            stF = Liouville.lineStrength(spF, 2, 1, gridF);     aaF = Liouville.einsteinA(spF, 2, 1, gridF)
            omF = stF.omega;    dEfF = cmF.dipoles[1,2];    gamF = Liouville.totalWidth(rxF, 2)
            gUF = Basics.twice(mpF.levels[up].J) + 1;    gLF = Basics.twice(mpF.levels[lo].J) + 1
            lineF = PhotoEmission.Line(mpF.levels[up], mpF.levels[lo], omF, EmProperty(aaF.Babushkin),
                                       EmProperty(0.), JAC.ManyElectron.MultipoleAmplitude[])
            fJac  = Basics.recast(Basics.RecastRateToOscillatorF(), lineF, aaF.Babushkin)
            @printf("\n    %-6s -> %-8s  g_l = %d, g_u = %d,  omega = %.8f Ha,  A = %.6e a.u.\n",
                    nameLo, nameUp, gLF, gUF, omF, aaF.Babushkin)
            @printf("        S = %.8e a.u. ;  d_eff = sqrt(S/(3 g_l)) = %.8f a.u.\n", stF.value.Babushkin, dEfF)
            @printf("        f from JAC's own recast = %.8f", fJac)
            fExact > 0.  &&  @printf("   against the EXACT hydrogenic %.8f, ratio %.6f", fExact, fJac/fExact)
            @printf("\n        f implied by d_eff, 2 w d_eff^2 = %.8f\n", 2*omF*dEfF^2)
            @printf("        >>> RATIO f_implied/f = %.15f   (must be 1; it was exactly 3/g_u = %.6f before 09-Dec)\n",
                    2*omF*dEfF^2/fJac, 3.0/gUF)
            #
            if  fExact < 0.  &&  nameUp == "2p_1/2"
                println("\n        STEPS (1) AND (2) MEASURED -- the steady state and the photon bookkeeping:")
                vvF = 0.01*gamF;    e0F = 2*vvF/dEfF
                @printf("          Gamma = %.4e Ha,  V = Gamma/100 = %.4e Ha,  E0 = %.4e a.u.\n", gamF, vvF, e0F)
                for  dd  in  [0.0, 0.25*gamF, 0.5*gamF, 1.0*gamF, 3.0*gamF]
                    rhoF, hmF = steadyLa(spF, cmF, rxF, frameLaF(omF+dd), e0F, 40.0/gamF, 4000)
                    exF  = vvF^2/(dd^2 + gamF^2/4 + 2vvF^2)
                    flF  = Liouville.photonFlux(spF, frameLaF(omF+dd), hmF, rhoF, 1)[1]
                    @printf("          detuning/Gamma = %5.2f :  rho_uu = %.8e  vs %.8e, dev %.1e ;  flux/(G rho) = %.8f\n",
                            dd/gamF, real(rhoF[2,2]), exF, abs(real(rhoF[2,2])-exF)/exF, flF/(gamF*real(rhoF[2,2])))
                end
            end
        end
    end
    #
    # Hydrogen needs a POINT nucleus: JAC refuses the default Fermi model at Z = 1, because its fixed skin thickness
    # cannot represent an rms radius below about 1.86 fm against hydrogen's 0.88.
    examineLa("Hydrogen 1s - 2p, where f is known exactly", Nuclear.Model(1., Nuclear.PointNucleus()),
              [Configuration("1s"), Configuration("2p")], 60.0,
              [(1, 2, "1s", "2p_1/2", 0.13875), (1, 3, "1s", "2p_3/2", 0.27750)])
    examineLa("Lithium 2s - 2p", Nuclear.Model(3.),
              [Configuration("1s^2 2s"), Configuration("1s^2 2p")], 40.0,
              [(1, 2, "2s", "2p_1/2", -1.0), (1, 3, "2s", "2p_3/2", -1.0)])

elseif  false
    # Last visit:  25-Dec-2026
    # Last reproduced:  25-Dec-2026 (3 of 3 numbers on the claim line)
    # Last successful:  07-Dec-2026   # EVERY QUANTUM ACCOUNTED FOR: photons added to the pulse equal the population
    #                                 # arriving below minus the spontaneous yield, to 7.2e-14 / 2.0e-07 / 1.6e-07 at
    #                                 # 1e-4 of a pi-area, at a pi-area, and at a pi-area against a 1e13/s Auger loss;
    #                                 # yields +2.795521e-04, +9.897786e-01 and +7.709384e-01 photons per atom;
    #                                 # the field-free control gives EXACTLY -0.000e+00 photons in all three and
    #                                 # reproduces (A/(A+L))(1-exp(-(A+L)T)) to 3.0e-13 / 3.0e-13 / 1.3e-07 relative;
    #                                 # THE PULSE PULLS 0.1722 OF THE POPULATION OUT OF THE AUGER CHANNEL, 0.221262
    #                                 # reaching loss with it against 0.393469 without;
    #                                 # trace <= 3.4e-15 and the smallest eigenvalue exactly 0 in all three runs;
    #                                 # the step is bound by the pulse envelope, not the phase, in all three.
    #
    # --- Branch g: THE SCHEME, driven the way a collaborator would drive it -- through Basics.perform.
    #
    # WHAT THIS BRANCH IS FOR, AND IT IS NOT THE PHYSICS. Branches (b) to (f) each verified ONE part against something
    # exact. This one verifies the ASSEMBLY: that a `Liouville.StimulatedEmissionScheme` handed to `Basics.perform`
    # builds the level space, the couplings from the Einstein A, the relaxation, the rotating frame, a step and a window,
    # runs the evolution and its control, and returns results a caller can reach -- with no step taken by hand.
    #
    # THE QUESTION IT ANSWERS is the one a soft-X-ray FEL experiment asks: an inner-shell hole has been made by
    # something else, it will Auger-decay in femtoseconds, and a near-resonant pulse is applied to bring the population
    # down radiatively before that happens. How much does the pulse actually rescue? Here the Li 2s-2p doublet stands in
    # for the inner-shell pair -- the mechanism is identical and the SCF is seconds rather than hours -- and the Auger
    # channel is put in by hand at 1e13/s, because JAC cannot compute it from the level space alone (see
    # `Liouville.buildRelaxation`).
    #
    # TWO CHECKS THAT NEED NO REFERENCE VALUE, and they are what make the run evidence rather than output:
    #
    #   (1) EVERY QUANTUM IS ACCOUNTED FOR. The photons the pulse GAINS must equal the population that arrived in the
    #       lower level, less whatever got there by spontaneous emission -- because each coherently driven transition
    #       puts exactly one photon into the pulse and each spontaneous one does not. The two are computed by entirely
    #       separate routes: the first from the coherences through `Liouville.photonYield`, the second from the diagonal
    #       through `Liouville.channelYields`. Nothing forces them to agree.
    #
    #   (2) THE FIELD-FREE CONTROL IS ANALYTIC. With the pulse silenced the problem is pure exponential branching, so
    #       the fluorescence must be (A/(A+L))(1 - exp(-(A+L)T)) and the loss its complement -- and the stimulated
    #       photon yield must be EXACTLY zero, since a vanishing field builds no coherence for the dipole to interfere
    #       with. A control that is also a closed-form test costs nothing extra.
    #
    # AND ONE DEFECT WAS FOUND BY RUNNING IT, which is recorded because the warning alone had not been enough.
    # `Liouville.suggestTimeStep` resolves the fastest PHASE and its own docstring says it does not look at the pulse's
    # rise time. In the rotating frame, on resonance, with one pair, the diagonal spread is exactly ZERO and only the
    # Rabi frequency is left -- so at the weak field the suggested step came out at 1.0335e+03 a.u. against a
    # 2.067e+03 a.u. window: TWO Runge-Kutta steps across the whole Gaussian. The run completed and returned a smallest
    # eigenvalue of -3.41e-04, i.e. a NEGATIVE PROBABILITY, and a photon yield of +2.056e-03 -- a factor 7.4 away from
    # the converged +2.796e-04. So it was a wrong number and not a blemish. `Liouville.envelopeTimeStep` now supplies
    # the companion constraint, the scheme takes the smaller of the two, and prints which one bound it.
    grid  = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=40.0)
    configs = [Configuration("1s^2 2s"), Configuration("1s^2 2p")]
    #
    # the resonance, needed to tune the pulse, from a throw-away structure run
    mp0  = perform(Atomic.Computation(Atomic.Computation(), name="Li 2s/2p, to find the resonance", grid=grid,
                        nuclearModel=Nuclear.Model(3.), configs=configs,
                        asfSettings=AsfSettings(AsfSettings(); generateScf=true)); output=true)[ResultKeys.Multiplet]
    omAu = mp0.levels[2].energy - mp0.levels[1].energy
    omEv = Defaults.convertUnits("energy: from atomic to eV", omAu)
    #
    # A pulse of roughly pi area over its fwhm: for V*T = pi/2 with V = d_eff*E0/2, E0 = pi/(d_eff*T).  d_eff is taken
    # from the coupling matrix rather than written down, so this stays right if the M-average is ever revisited again.
    sp0   = Liouville.buildLevelSpace(mp0, LevelSelection(true, indices=[1,2]), ["2s_1/2", "2p_1/2"])
    dEff  = Liouville.buildCouplingMatrix(sp0, grid, Basics.Babushkin).dipoles[1,2]
    fwhmFs = 5.0
    tauAu  = fwhmFs * 1.0e-15 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    iPi    = (pi/(dEff*tauAu))^2 * Defaults.convertUnits("intensity: from atomic to W/cm^2", 1.0)
    @printf("\n  resonance %.8f Ha = %.6f eV;  d_eff = %.8f a.u.\n", omAu, omEv, dEff)
    @printf("  a pi-area over %.1f fs needs E0 = %.4e a.u., i.e. I = %.4e W/cm^2\n", fwhmFs, pi/(dEff*tauAu), iPi)
    #
    for  (label, intensity, lossPerSec)  in  [("1e-4 of a pi-area, no loss",      iPi*1.0e-4, 0.0),
                                              ("a pi-area, no loss",              iPi,        0.0),
                                              ("a pi-area against 1e13/s Auger",  iPi,        1.0e13)]
        println("\n", "="^112);    println("  ", label);    println("="^112)
        scheme = Liouville.StimulatedEmissionScheme(Liouville.StimulatedEmissionScheme();
                      levelSelection = LevelSelection(true, indices=[1,2]),
                      levelNotations = ["2s_1/2", "2p_1/2"],
                      initialState   = 2,
                      gauge          = Basics.Babushkin,
                      lossRates      = [0.0, lossPerSec],
                      storeEvery     = 1)
        comp = Liouville.Computation(Liouville.Computation();
                      scheme = scheme, approach = Liouville.RungeKutta4(),
                      pulses = Pulse.AbstractPulse[ Pulse.FelPulse("GaussianSimplified", omEv, intensity,
                                                                   fwhmFs, 0., 0.) ],
                      nuclearModel = Nuclear.Model(3.), grid = grid, refConfigs = configs,
                      asfSettings = AsfSettings(AsfSettings(); generateScf=true), settings = Liouville.Settings())
        out = perform(comp; output=true)
        #
        # (1) every quantum accounted for -- two separate routes through the density matrix
        space = out["level space"];    relax = out["relaxation"]
        labs, yields = Liouville.channelYields(out["evolution"], space, relax)
        popBelow = yields[ findfirst(l -> l == "left in 2s_1/2", labs) ]
        fluor    = yields[ findfirst(l -> occursin("A( 2p_1/2", l), labs) ]
        photons  = out["photon yields"][1]
        @printf("\n  CHECK 1, every quantum accounted for:  photons %.7e  vs (pop below - fluorescence) %.7e,  |diff| %.1e\n",
                photons, popBelow - fluor, abs(photons - (popBelow - fluor)))
        #
        # (2) the field-free control against closed-form branching
        aAu  = Liouville.einsteinA(space, 2, 1, grid).Babushkin
        lAu  = lossPerSec / Defaults.convertUnits("rate: from atomic to 1/s", 1.0)
        tAu  = out["evolution"].times[end] - out["evolution"].times[1]
        tot  = aAu + lAu
        offL, offY = Liouville.channelYields(out["field-free control"], space, relax)
        offF = offY[ findfirst(l -> occursin("A( 2p_1/2", l), offL) ]
        exF  = (aAu/tot) * (1.0 - exp(-tot*tAu))
        @printf("  CHECK 2, field-free control:  fluorescence %.6e vs the exact (A/(A+L))(1-exp(-(A+L)T)) %.6e, rel %.1e\n",
                offF, exF, abs(offF-exF)/exF)
        @printf("                                stimulated photons %+.3e  (must be EXACTLY zero)\n",
                out["field-free photons"][1])
    end

elseif  true
    # Last visit:  27-Dec-2026
    # Last reproduced:  27-Dec-2026 (7 of 7 numbers on the claim line)
    # Last successful:  07-Dec-2026   # Weak-probe LINESHAPE is the probe's own intensity spectrum,
    #                                 # exp(-Delta^2 fwhm^2/(8 ln 2)), to 3.14e-05 over +-0.03 eV: A/A(0) =
    #                                 # 0.02360561 / 0.18918930 / 0.65951439 / 1 against the exact 0.02360635 /
    #                                 # 0.18919153 / 0.65951613, peak exactly at the computed 1.656928 eV and
    #                                 # symmetric to the last digit.  The UNPUMPED reference is 0.000000e+00
    #                                 # EXACTLY at all seven energies, which is the right answer and not a small one.
    #                                 # Delay scan with 1e12/s loss on 2p: A/rho_2p is one constant over 200-1400 fs
    #                                 # (1.91679282e-04 then 1.91665193e-04 three times, spread 7.35e-05), and rho_2p
    #                                 # falls as exp(-Gamma t) with Gamma = 2.418980e-05 a.u. = 1.0000e+12 /s to
    #                                 # 3.51e-07.  Both frame guards fire: 1.618e-02 rad dropped for a probe on the
    #                                 # pump's own line, 5.428e-01 rad for a 10 fs pump, against a 1e-2 rad bar.
    #
    # THE TransientAbsorptionScheme: A PUMP-PROBE MAP, AND THE FIRST SCHEME WHOSE DELIVERABLE IS A SPECTRUM.
    #
    # The arrangement is the smallest honest one: lithium 2s - 2p - 3s, a CHAIN (2s and 3s are both even, so no E1
    # closes it into a loop). A pump of one pi-area on 2s - 2p puts the population in 2p; a weak probe is then scanned
    # across the 2p - 3s line, where it finds an EXCITED-STATE ABSORPTION that exists only because the pump made it.
    #
    # WHY THE PROBE IS ON A DIFFERENT LINE FROM THE PUMP, which is a limit and not a preference. A rotating frame
    # removes ONE carrier per coupled pair, so two colours on one pair cannot both be carried: the frame would assign
    # one and DROP the other at every time, and the run would return a plausible number from a Hamiltonian missing a
    # term. `Liouville.requireFrameCompleteness` measures exactly what is dropped -- as a pulse AREA in radians, which
    # is the right measure because it carries both the strength and the spectral overlap -- and refuses above 1e-2 rad.
    # So the classic ground-state bleach, read on the pump's own line, is not available here and needs a laboratory-
    # frame propagation; the bleach of a SECOND transition out of the same lower state would be, on the same footing as
    # the excited-state line below.
    #
    # THE TWO CHECKS ARE THE SAME ONE PHYSICS APPLIED TWICE, and it is worth saying so rather than counting them as
    # two independent results. In the weak-probe limit first-order perturbation theory gives the absorption on a pair
    # as the population difference across it times |E(Delta)|^2, so
    #
    #   (1)  the LINESHAPE is the probe's own intensity spectrum, exp(-Delta^2 fwhm^2 / (8 ln 2)) exactly -- no fitted
    #        width, no Lorentzian, since the 2p and 3s widths here are 1e-5 of the probe bandwidth;
    #   (2)  the DELAY DEPENDENCE is the population: A(tau) / rho_2p(tau) must be the SAME constant at every delay,
    #        and rho_2p itself must fall as exp(-Gamma tau) with the Gamma the relaxation already carries.
    #
    # Check (2) is the one that would catch a wrong map, because it compares a number read off the COHERENCES (the
    # probe's photon count) with one read off the DIAGONAL (the population) at the same instant, by two routes that
    # share no arithmetic. What NEITHER would catch is a d_eff wrong by a factor: that scales A and the exact
    # lineshape's amplitude together and cancels in both ratios -- branch (f) is what pins the magnitude.
    #
    # AND THE UNPUMPED REFERENCE IS EXACTLY ZERO HERE, which is worth watching rather than skipping: with the pump
    # silenced, rho_2p = 0, so the probe has nothing to absorb from and the 'no pump' column must read 0.000000e+00 and
    # not merely something small. A non-zero entry there would mean the probe is reaching a pair it was not assigned.
    # AND WHAT THE GUARD'S MARGIN SAYS, because it is thinner than it looks and that is correct rather than lucky.
    # The probe placed on the pump's own line drops 1.618e-02 rad -- only 1.6x the bar -- so a probe ten times weaker
    # would NOT be refused. That is the right behaviour and not a hole: the measure is the area actually discarded, so
    # a probe weak enough to discard nothing is a probe the frame may legitimately carry on the pump's pair. What the
    # guard refuses is a dropped term large enough to move a number, and it scales with the term and not with the
    # arrangement. A bare "two pulses near one transition" test would have refused both and been wrong about one.
    #
    gridH    = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=60.0)
    configsH = [Configuration("1s^2 2s"), Configuration("1s^2 2p"), Configuration("1s^2 3s")]
    #
    mpH  = perform(Atomic.Computation(Atomic.Computation(), name="Li 2s/2p/3s, the pump-probe chain", grid=gridH,
                        nuclearModel=Nuclear.Model(3.), configs=configsH,
                        asfSettings=AsfSettings(AsfSettings(); generateScf=true)); output=true)[ResultKeys.Multiplet]
    evenH = [ lev.index  for lev in mpH.levels  if  lev.parity == Basics.plus  ]
    oddH  = [ lev.index  for lev in mpH.levels  if  lev.parity == Basics.minus ]
    length(evenH) >= 2 && length(oddH) >= 1  ||
        error("example-La(h): expected at least two even and one odd level, got $(length(evenH)) and $(length(oddH)).")
    selH  = LevelSelection(true, indices=[evenH[1], oddH[1], evenH[2]])
    notH  = ["2s", "2p", "3s"]
    spH   = Liouville.buildLevelSpace(mpH, selH, notH)
    cmH   = Liouville.buildCouplingMatrix(spH, gridH, Basics.Babushkin)
    enH   = Liouville.relativeEnergies(spH)
    wPumpH = enH[2] - enH[1];      wEsaH = enH[3] - enH[2]
    dPumpH = cmH.dipoles[1,2];     dEsaH = cmH.dipoles[2,3]
    evPumpH = Defaults.convertUnits("energy: from atomic to eV", wPumpH)
    evEsaH  = Defaults.convertUnits("energy: from atomic to eV", wEsaH)
    @printf("\n  the chain:  2s  --pump %.6f eV-->  2p  --probe %.6f eV-->  3s\n", evPumpH, evEsaH)
    @printf("  d_eff(pump) = %.6e, d_eff(probe) = %.6e a.u.;  the 2s - 3s dipole is %.3e (must be 0)\n",
            dPumpH, dEsaH, cmH.dipoles[1,3])
    #
    fwhmH  = 100.0
    tauH   = fwhmH * 1.0e-15 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    iPumpH = (pi/(dPumpH*tauH))^2 * Defaults.convertUnits("intensity: from atomic to W/cm^2", 1.0)
    @printf("  a pi-area pump over %.0f fs needs %.4e W/cm^2;  probe held at 1e6 W/cm^2 (weak)\n", fwhmH, iPumpH)
    #
    function performH(energies::Array{Float64,1}, delays::Array{Float64,1}, lossH::Float64, pumpFwhm::Float64)
        schH = Liouville.TransientAbsorptionScheme(Liouville.TransientAbsorptionScheme();
                     levelSelection = selH,                levelNotations  = notH,
                     initialState   = 1,                   gauge           = Basics.Babushkin,
                     lossRates      = [0.0, lossH, 0.0],   probeEnergies   = energies,
                     probeIntensity = 1.0e6,               probeFwhm       = fwhmH,
                     probeDelays    = delays,              pointsPerPeriod = 80,
                     storeEvery     = 1)
        cpH  = Liouville.Computation(Liouville.Computation();
                     scheme = schH, approach = Liouville.RungeKutta4(),
                     pulses = Pulse.AbstractPulse[ Pulse.FelPulse("GaussianSimplified", evPumpH,
                                                        (pi/(dPumpH*pumpFwhm*1.0e-15/
                                                         Defaults.convertUnits("time: from atomic to sec", 1.0)))^2 *
                                                        Defaults.convertUnits("intensity: from atomic to W/cm^2", 1.0),
                                                        pumpFwhm, 0., 0.) ],
                     nuclearModel = Nuclear.Model(3.), grid = gridH, refConfigs = configsH,
                     asfSettings = AsfSettings(AsfSettings(); generateScf=true), settings = Liouville.Settings())
        return( perform(cpH; output=true) )
    end
    #
    println("\n", "="^112)
    println("  (1)  the LINESHAPE of the excited-state line, probe 400 fs after the pump, no loss")
    println("="^112)
    offsH = [-0.03, -0.02, -0.01, 0.0, 0.01, 0.02, 0.03]
    outH1 = performH(evEsaH .+ offsH, [400.0], 0.0, fwhmH)
    aH    = outH1["absorbed"][1, :];    rH = outH1["reference"][1, :]
    kH0   = findfirst(x -> x == 0.0, offsH)
    println(" ")
    @printf("       %-12s %-16s %-16s %-16s %s\n", "offset [eV]", "absorbed", "A/A(0)", "exact exp(..)", "rel. dev.")
    worstH = 0.
    for  k = 1:length(offsH)
        dAu  = Defaults.convertUnits("energy: from eV to atomic", offsH[k])
        exH  = exp( -dAu^2 * tauH^2 / (8*log(2.)) )
        gotH = aH[k] / aH[kH0]
        global worstH = max(worstH, abs(gotH - exH)/max(exH, 1.0e-30))
        @printf("       %+-12.3f %-16.8e %-16.8f %-16.8f %.2e\n", offsH[k], aH[k], gotH, exH, abs(gotH-exH)/exH)
    end
    @printf("\n  CHECK 1, the lineshape IS the probe's intensity spectrum:  worst relative deviation %.2e\n", worstH)
    @printf("  CHECK 2, the unpumped reference is EXACTLY zero:  worst |reference| = %.3e\n", maximum(abs.(rH)))
    #
    println("\n", "="^112)
    println("  (2)  the DELAY dependence at the line centre, with 1e12/s loss on the intermediate")
    println("="^112)
    delH  = [200.0, 600.0, 1000.0, 1400.0]
    outH2 = performH([evEsaH], delH, 1.0e12, fwhmH)
    relH  = outH2["relaxation"]
    gamH  = Liouville.totalWidth(relH, 2)
    perSH = Defaults.convertUnits("rate: from atomic to 1/s", 1.0)
    println(" ")
    @printf("       Gamma(2p) = %.6e a.u. = %.4e /s  (spontaneous + the 1e12/s loss)\n", gamH, gamH*perSH)
    @printf("\n       %-12s %-16s %-14s %-18s %s\n", "delay [fs]", "absorbed", "rho_2p", "A / rho_2p", "exp(-Gamma t)")
    ratH = Float64[];   popH = Float64[]
    for  d = 1:length(delH)
        aD = outH2["absorbed"][d, 1];    pD = outH2["populations"][d, 1, 2]
        push!(ratH, aD/pD);    push!(popH, pD)
        tAu = (delH[d] - delH[1]) * 1.0e-15 / Defaults.convertUnits("time: from atomic to sec", 1.0)
        @printf("       %-12.0f %-16.8e %-14.8f %-18.8e %.8f\n", delH[d], aD, pD, aD/pD, exp(-gamH*tAu))
    end
    spreadH = (maximum(ratH) - minimum(ratH)) / abs(ratH[1])
    @printf("\n  CHECK 3, A / rho_2p is the same constant at every delay:  spread %.2e over %d delays\n",
            spreadH, length(delH))
    worstDH = 0.
    for  d = 2:length(delH)
        tAu = (delH[d] - delH[1]) * 1.0e-15 / Defaults.convertUnits("time: from atomic to sec", 1.0)
        global worstDH = max(worstDH, abs(popH[d]/popH[1] - exp(-gamH*tAu)) / exp(-gamH*tAu))
    end
    @printf("  CHECK 4, rho_2p falls as exp(-Gamma t) with the Gamma the relaxation carries:  worst rel. dev. %.2e\n",
            worstDH)
    #
    println("\n", "="^112)
    println("  (3)  two guards that must FIRE -- both are the frame's own limit, stated out loud")
    println("="^112)
    for  (whatH, fH)  in  [ ("a probe tuned ONTO the pump's own line -- two colours on one pair",
                             () -> performH([evPumpH], [400.0], 0.0, fwhmH)),
                            ("a pump short enough (10 fs) that its BANDWIDTH reaches the probe's transition",
                             () -> performH([evEsaH], [400.0], 0.0, 10.0)) ]
        try    fH();   @printf("\n       NOT REFUSED: %s   <-- a defect\n", whatH)
        catch  e;      @printf("\n       refused -- %s:\n           %s\n", whatH,
                               first(split(sprint(showerror, e), ". ")))
        end
    end

else
    println("Unknown branch of example-La.jl; set exactly one of the eight guards to `true`.")
end
