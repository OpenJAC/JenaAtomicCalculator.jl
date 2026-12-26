
println("Pb) RAYLEIGH and RAMAN scattering of photons at atoms and ions: total and angle-differential cross sections, second order.")

setDefaults("print summary: open", "zzz-PhotonScattering.sum")
setDefaults("unit: energy", "eV")

if  true
    # Last visit:       24-Dec-2026
    # Last successful:  24-Dec-2026 ... sigma = 5.063796e-15 (Coulomb), 1.703401e-14 a.u. (Babushkin) at 1 eV; ratios 16.155 and 16.637 per
    #                   doubling of the photon energy; distribution 1.50000, 0.75000, 1.50000 at 0, 90 and 180 degrees.
    #                   The date rests on the physics: Rayleigh's omega^4 law, the absolute scale and the angular distribution agree with
    #                   closed forms. It does not cover the accuracy of the wave functions, for which the gauges differ by a factor 3.4.
    #
    # Branch a (Rayleigh's law): elastic Rayleigh scattering on the ground level of BERYLLIUM-LIKE NEON, 1s^2 2s^2 ^1S_0, at three photon
    #   energies below the 2s -> 2p excitation.
    #
    #   WHY THIS TARGET. The initial level has J = 0 and even parity, so that an E1 photon reaches only J = 1 odd intermediate levels. The
    #   configuration 1s^2 2s 2p supplies exactly two of them, ^3P_1 and ^1P_1, and the sum over the intermediate levels can be checked by
    #   hand.
    #
    #   WHAT TO EXPECT. (1) Far below the resonances, sigma = (8 pi/3) alpha^4 omega^4 alpha_d^2 with the static dipole polarizability
    #   alpha_d of the SAME intermediate levels: doubling the photon energy multiplies the cross section by slightly more than 16, and the
    #   excess grows towards the 2s -> 2p resonances at 10.8 and 25.0 eV. (2) For J = 0 -> 0 and E1, the angular distribution is exactly
    #   4 pi/sigma d sigma/d Omega = (3/4) (1 + cos^2 theta), i.e. 1.5, 0.75 and 1.5 at 0, 90 and 180 degrees, in both gauges.
    #
    #   REPORT, 24-Dec-2026:
    #
    #       omega [eV]     sigma(Coulomb)   sigma(Babushkin)
    #          1.0         5.063796e-15     1.703401e-14
    #          2.0         8.180526e-14     2.751842e-13       16.155 times the previous value
    #          4.0         1.360961e-12     4.578211e-12       16.637 times the previous value
    #
    #       the distribution is 1.50000, 1.12500, 0.75000, 1.12500, 1.50000 at all three energies and in both gauges.
    #
    #   THE TWO GAUGES DIFFER BY A FACTOR 3.4, and this measures the wave functions and not the scattering: the oscillator strengths of the
    #   two single-configuration 2s -> 2p transitions differ between the gauges as well, by 0.738 in the amplitude for the strong line and
    #   by 0.191 for the intercombination line. Correlation in both multiplets is needed to improve it. The velocity form is used here
    #   after it has been brought to the length form; see KramersHeisenberg.offShellFactor().
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, rbox = 10.0)
    nm         = Nuclear.Model(10.)

    # The intermediate levels: 1s^2 2s 2p supplies ^3P_1 and ^1P_1, the only two levels of symmetry 1^- that a
    # single E1 photon can reach from 1s^2 2s^2 ^1S_0.
    gMultiplet = SelfConsistent.performSCF([Configuration("1s^2 2s 2p")], nm, grid, AsfSettings())

    settings   = PhotonScattering.Settings(PhotonScattering.Settings();
                        process        = PhotonScattering.RayleighScattering(),
                        approximation  = PhotonScattering.SecondOrderGreen(),
                        photonEnergies = [1.0, 2.0, 4.0],           # eV, far below the 2s -> 2p excitation
                        polarThetas    = [0., pi/4, pi/2, 3pi/4, pi],
                        multipoles     = [E1],
                        gMultiplet     = gMultiplet,
                        selfTolerance  = 1.0e-6,
                        printBefore    = true )

    wa = Atomic.Computation(Atomic.Computation(), name="Rayleigh scattering on Be-like neon", grid=grid, nuclearModel=nm,
                            initialConfigs  = [Configuration("1s^2 2s^2")],
                            finalConfigs    = [Configuration("1s^2 2s^2")],
                            processSettings = settings )
    wb = perform(wa; output=true)
    #
elseif  false
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ... not yet run.
    #
    # Branch b (the guard, deliberately provoked): the same computation with an intermediate basis that does NOT
    #   span the required symmetry, to check that PhotonScattering.checkIntermediateBasis says so BEFORE any
    #   amplitude is evaluated.
    #
    #   WHY THIS DESERVES A BRANCH OF ITS OWN.  A second-order amplitude whose intermediate basis lacks the
    #   needed symmetry evaluates to exactly zero, and a column of exact zeros reads like a selection rule.
    #
    #   Here the gMultiplet is built from 1s^2 2s 3s, which carries NO level of symmetry 1^-, so every channel of
    #   the computation is starved.  The expected behaviour is a @warn naming the missing symmetry and stating
    #   that the resulting zeros are an artefact of the basis and not a selection rule -- and then a table of
    #   zeros that the reader has been told how to interpret.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, rbox = 10.0)
    nm         = Nuclear.Model(10.)
    gMultiplet = SelfConsistent.performSCF([Configuration("1s^2 2s 3s")], nm, grid, AsfSettings())

    settings   = PhotonScattering.Settings(PhotonScattering.Settings();
                        process        = PhotonScattering.RayleighScattering(),
                        approximation  = PhotonScattering.SecondOrderGreen(),
                        photonEnergies = [2.0], multipoles = [E1],
                        gMultiplet     = gMultiplet, selfTolerance = 1.0e-6, printBefore = true )

    wa = Atomic.Computation(Atomic.Computation(), name="Rayleigh with a starved intermediate basis", grid=grid, nuclearModel=nm,
                            initialConfigs  = [Configuration("1s^2 2s^2")],
                            finalConfigs    = [Configuration("1s^2 2s^2")],
                            processSettings = settings )
    wb = perform(wa; output=true)
    #
elseif  false
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ... see the report below.
    #
    # Branch c (HERMITICITY -- a check that constrains a PHASE): the Raman amplitude for i --> f is compared with
    #   the amplitude for the REVERSE process f --> i with the two photon energies exchanged.
    #
    #   WHY THIS BRANCH EXISTS.  Every other test in this enterprise constrains a MAGNITUDE -- the omega^4 law
    #   above, the Z^5 scan of example-Of.jl, the detailed-balance test of example-Pa.jl, the Lorentzian of
    #   example-Pc.jl.  All four would pass unchanged with a sign error in one of the two time orderings.  A
    #   parallel session lost an afternoon to exactly that: an anapole amplitude that passed selection rules,
    #   reality and plausible magnitudes, and was caught only by exchanging two levels and finding -3 where -1
    #   was required.  A check that constrains a phase is worth more than one that constrains a magnitude.
    #
    #   THE RELATION, derived rather than asserted.  Write the reverse process with incoming omega_out and
    #   outgoing omega_in; energy conservation makes that consistent, since omega_in - omega_out = E_f - E_i.
    #   Both denominators are then UNCHANGED,
    #
    #       E_f + omega_out - E_nu  =  E_i + omega_in  - E_nu       (AbsorbThenEmit)
    #       E_f - omega_in  - E_nu  =  E_i - omega_out - E_nu       (EmitThenAbsorb)
    #
    #   while the numerators conjugate, JAC defining Absorption as the conjugate of Emission with the levels
    #   exchanged.  Hence, term by term,
    #
    #       A(f --> i; omega_out, omega_in)  =  conj( A(i --> f; omega_in, omega_out) )
    #
    #   and EACH ORDERING MAPS TO ITSELF.  Earlier notes in this repository said the two orderings "swap into
    #   each other" under the exchange; that was wrong and is corrected here.
    #
    #   WHAT IT CATCHES, and what it does not -- stated because a test whose reach is unknown is worth little.
    #     CATCHES: a denominator built from the wrong photon energy (omega_in where omega_out belongs, or the
    #       reverse); an inconsistent operator ordering between the two time-ordering branches; a conjugation
    #       applied in one place and not the other.  These are the errors that produce a plausible magnitude.
    #     DOES NOT CATCH: a global sign on ONE ordering applied consistently in both directions -- it conjugates
    #       along with everything else.  For that, the second check below is the instrument.
    #
    #   THE SECOND CHECK, nearly free and sharper for exactly the case the first one misses.  As omega --> 0 both
    #   denominators tend to the SAME value E_i - E_nu, so the two orderings must ADD.  If one carried the wrong
    #   sign they would cancel instead, and the low-frequency amplitude would nearly vanish rather than tending
    #   to twice a single ordering.  So: |T1 + T2| must approach |T1| + |T2|, not |T1| - |T2|.
    #
    #   REPORT (22-Aug-2026).
    #
    #   TEST 1 PASSED, AND THE PASS IS WORTHLESS.  Every channel returned |rev - conj(fwd)|/|fwd| = 0.0 exactly.
    #   It also returned |Im|/|A| = 0.0: the amplitudes are PURELY REAL.  Bound-bound E1 matrix elements built
    #   from real orbitals, divided by real non-resonant denominators, give a real amplitude -- so conj is the
    #   IDENTITY and the relation A(f->i) = conj(A(i->f)) degenerates into A = A.  A perfect score on a tautology.
    #   Recorded rather than deleted because seeing 0.0 and writing "Hermiticity verified" was one step away, and
    #   a test that cannot fail is worse than no test: it manufactures confidence.
    #
    #   THE OBVIOUS REPAIR DOES NOT WORK EITHER, which is why this branch keeps two tests instead of one.  Running
    #   the exchange resonantly WOULD make the amplitude complex -- but the width breaks the relation by
    #   construction: the reverse denominator is delta + i*Gamma/2, not its conjugate, because a decaying state
    #   genuinely violates time reversal.  So the exchange test is VACUOUS where it applies and INAPPLICABLE where
    #   it would bite.  It is kept only to record that, and to print |Im|/|A| so the emptiness is visible.
    #
    #   TEST 2 PASSED, AND THIS ONE HAS TEETH.  At omega = 0.20 eV, elastic:
    #
    #       Coulomb     T1 = -1.2941e-06   T2 = -1.2758e-06   |T1+T2| = 2.5700e-06   ratio to constructive 1.0
    #       Babushkin   T1 = -3.1623e-06   T2 = -3.1176e-06   |T1+T2| = 6.2798e-06   ratio to constructive 1.0
    #
    #   The two orderings carry the SAME sign and add.  A wrong relative sign would have given 1.83e-08 instead of
    #   2.57e-06 -- a factor of 140, so this discriminates by two orders of magnitude rather than by a percent.
    #
    #   A SECOND CONFIRMATION NOT DESIGNED IN: T1 and T2 agree to 1.4 %.  At low omega both denominators tend to
    #   the same E_i - E_nu, so the orderings must become nearly EQUAL, not merely same-signed.  They do.  That is
    #   the low-frequency limit behaving correctly for a reason independent of the additivity itself.
    #
    #   WHAT IS THEREFORE NOW ESTABLISHED, and it is the one thing every magnitude test missed: the RELATIVE SIGN
    #   between the two time orderings is right.  An overall phase is not a meaningful question for a real amplitude.
    #   The numbers of TEST 2 for the Coulomb gauge are those of 22-Aug-2026, before this gauge was brought to the
    #   length form; the ratios are unaffected.
    #
    grid  = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, rbox = 10.0)
    nm    = Nuclear.Model(10.)
    # ONE multiplet for initial and final alike, so both are on a single energy scale.  Mixing two separately
    # converged SCF runs corrupts E_f - E_i and with it omega_out; that error cost a run in example-Pc.jl.
    both  = [Configuration("1s^2 2s^2"), Configuration("1s^2 2p^2")]
    mult  = SelfConsistent.performSCF(both, nm, grid, AsfSettings())
    gMult = SelfConsistent.performSCF([Configuration("1s^2 2s 2p")], nm, grid, AsfSettings())

    settings = PhotonScattering.Settings(PhotonScattering.Settings();
                    process = PhotonScattering.RamanScattering(), approximation = PhotonScattering.SecondOrderGreen(),
                    multipoles = [E1], gMultiplet = gMult, selfTolerance = 1.0e-6 )

    iLevel = mult.levels[1]
    fLevel = mult.levels[ findfirst(l -> l.parity == Basics.plus && l.index != 1, mult.levels) ]
    # omega_in is set FROM the level splitting so that omega_out is a fixed 10 eV and the channel is always OPEN.
    # Choosing omega_in blindly closes it: the first even-parity excited level here lies 36 eV up, so omega_in = 5 eV
    # gave omega_out = -31 eV and the run died in a Bessel function. A Raman channel needs omega_in > E_f - E_i.
    outOm  = Defaults.convertUnits("energy: to atomic", 10.0)
    inOm   = outOm + (fLevel.energy - iLevel.energy)
    println("\n  Raman  $(iLevel.index) --> $(fLevel.index),  omega_in = " *
            string(Defaults.convertUnits("energy: from atomic", inOm)) * " eV,  omega_out = 10.0 eV")

    println("\n  TEST 1 -- exchange:   A(f->i; w_out,w_in)  =?  conj( A(i->f; w_in,w_out) )")
    for ch in PhotonScattering.determineSecondOrderChannels(fLevel, iLevel, settings)
        fwd = PhotonScattering.rayleighAmplitude(ch, fLevel, iLevel, inOm, outOm, grid, settings; printout=false)
        rev = PhotonScattering.rayleighAmplitude(ch, iLevel, fLevel, outOm, inOm, grid, settings; printout=false)
        if  abs(fwd) > 1.0e-30
            println("    $(ch.gauge) $(ch.timeOrdering):  fwd = $fwd   |Im|/|A| = " * string(abs(imag(fwd))/abs(fwd)) *
                    "   |rev - conj(fwd)|/|fwd| = " * string(abs(rev - conj(fwd))/abs(fwd)))
        end
    end

    # TEST 2 -- the one with teeth.  As omega -> 0 both denominators tend to the SAME value E_i - E_nu, so the two
    # time orderings must ADD.  A wrong relative sign makes them cancel instead.  Run at a SMALL elastic omega, where
    # the two denominators are equal in sign; at the Raman energies above they legitimately differ in sign.
    smallOm = Defaults.convertUnits("energy: to atomic", 0.20)
    println("\n  TEST 2 -- low-frequency additivity at omega = 0.20 eV, elastic (level 1 -> level 1):")
    for gauge in [Basics.Coulomb, Basics.Babushkin]
        t1 = ComplexF64(0.);   t2 = ComplexF64(0.)
        for ch in PhotonScattering.determineSecondOrderChannels(iLevel, iLevel, settings)
            if  ch.gauge != gauge    continue    end
            a = PhotonScattering.rayleighAmplitude(ch, iLevel, iLevel, smallOm, smallOm, grid, settings; printout=false)
            if  ch.timeOrdering == PhotonScattering.AbsorbThenEmit()   t1 = t1 + a   else   t2 = t2 + a   end
        end
        constructive = abs(t1) + abs(t2);   destructive = abs(abs(t1) - abs(t2))
        println("    $gauge:  T1 = $t1   T2 = $t2")
        println("        |T1+T2| = " * string(abs(t1+t2)) * "   constructive would be " * string(constructive) *
                "   destructive would be " * string(destructive))
        println("        ratio to constructive = " * string(abs(t1+t2)/constructive) * "   (must be ~1)")
    end
    #
elseif  false
    # Last visit:  20-Oct-2026
    # Last successful:  unknown ... this branch is a CALIBRATION, not a physics result; see the report.
    #
    # Branch d (CALIBRATING THE REDUCED DIPOLE): is MultipoleMoment.dipoleAmplitude the standard reduced
    #   dipole <f||D||i>?  The question arose while trying to DERIVE the second-order cross-section prefactor,
    #   which was not derived at that time. It has been derived since from the emission rate of PhotoEmission,
    #   without any dipole amplitude; see PhotonScattering.rayleighCrossSection().
    #
    #   THE TEST.  For one E1 line the Einstein coefficient in atomic units is
    #
    #       A  =  (4/3) alpha^3 omega^3 |<l||D||u>|^2 / (2 J_u + 1)          u = upper (emitting) level
    #
    #   and PhotoEmission computes A independently, by its own route, with externally corroborated f-values.
    #   So compute both and compare.  Three transitions with DIFFERENT J_u, because two can distinguish
    #   "ratio = 1" from "ratio = constant" but only three test whether the (2J+1) sits in the right place.
    #
    #   RESULT -- THE ANSWER IS "CONDITIONALLY", WHICH ONE TRANSITION COULD NOT HAVE REVEALED:
    #
    #       transition               J_u    omega [eV]   A_PE/A_dip
    #       He-like Ne 1s2p          1        914.2       0.531582
    #       Li-like Ne 2p_3/2        3/2       16.2       0.999973
    #       Li-like Ne 2p_1/2        1/2       16.0       1.000020
    #
    #   dipoleAmplitude IS the standard reduced dipole for the Li-like pair, to 3 parts in 10^5, and is NOT
    #   for the He-like one.  A calibration on a single transition would have concluded whichever it happened
    #   to test and been wrong half the time.
    #
    #   THE MECHANISM, confirmed structurally.  PhotoEmission applies /sqrt(2 j_a + 1) * sqrt(2 J_f + 1) per
    #   spin-angular coefficient; dipoleAmplitude applies neither.  They cancel when 2J_f+1 = 2j_a+1, which is
    #   exactly the Li-like case.  Rebuilding the dipole sum WITH the factor:
    #
    #       He-like Ne 1s2p     plain 0.531582  ->  corrected 1.063163      (exactly x2, as predicted)
    #       Li-like Ne 2p_3/2   plain 0.999973  ->  corrected 0.999973      (INERT, as predicted)
    #       Be-like Ne 2s2p     plain 0.501172  ->  corrected 1.002345      (a PRE-REGISTERED prediction)
    #
    #   The Be-like row was predicted before it was run: 2J_f+1 = 1 against 2j_a+1 = 2 should also give ~0.5.
    #
    #   BUT IT OVERSHOOTS, and FOUR EXPLANATIONS WERE PROPOSED AND ALL FOUR REFUTED.  Recorded as refuted
    #   because the refutations are the durable part -- each cost one cheap run and each removed a candidate:
    #
    #     (i)   RETARDATION.  Refuted by sweeping omega at FIXED orbitals -- an isoelectronic scan cannot do
    #           this, since for He-like ions omega and (Z alpha)^2 both scale as Z^2.  The ratio
    #           MabEm/(omega*dipole) converges to 0.001680795 and sits at 0.001678975 at the true omega:
    #           0.108 % in amplitude, 0.22 % in |D|^2, at Z = 10.  Nowhere near 6.3 %.
    #     (ii)  A STATIC RELATIVISTIC OPERATOR DIFFERENCE.  Refuted: the same limiting constant 0.001680795
    #           appears at Z = 2 and Z = 10.
    #     (iii) A WRONG CONVERSION.  Refuted, in the good direction: with amp = C omega D, the Einstein-A ratio
    #           is 6 pi C^2 / alpha^2 = 1.0000.  The identity is EXACT per orbital pair.
    #     (iv)  A KAPPA-DEPENDENT C, which would mean the two routines weight mixing CSFs differently and no
    #           single factor could relate them.  Refuted: C = 0.001680795 for BOTH 1s-2p_1/2 (kappa = +1) and
    #           1s-2p_3/2 (kappa = -2), identical to nine digits.
    #
    #   SO EVERY INGREDIENT CHECKS OUT INDIVIDUALLY AND THE MANY-ELECTRON RATIO IS STILL 1.063.  The one
    #   asymmetry left unexamined: this test picks the FIRST J = 1 odd level, the intercombination ^3P_1, whose
    #   amplitude survives only by CANCELLATION between the 2p_1/2 and 2p_3/2 contributions -- and in a
    #   cancelling sum a 0.1 % difference in one term becomes several percent in the total.  That would fit the
    #   ordering (He-like 6.3 % at 914 eV, Be-like 0.23 % at 16 eV, Li-like exact with no cancellation), but it
    #   is a HYPOTHESIS and the day's record for those is 0 of 4.  The test is to repeat on the OTHER J = 1
    #   level, the strong resonance line, and see whether the residual collapses.
    #
    #   PRACTICAL STANDING: the corrected dipole route is good to 0.23 % on the actual test system, Be-like
    #   neon at 10.8 and 25 eV.  That is a stated systematic, NOT the exact-by-construction prefactor the
    #   derivation set out to obtain, and the dipole route was therefore not used for the prefactor.
    #
    #   A SEPARATE DEFECT FOUND ON THE WAY, in src/ and not repaired here: MultipoleMoment.dipoleAmplitude
    #   uses initialLevel.basis.subshells as THE subshell list and does not merge the two bases the way
    #   PhotoEmission.amplitudeAndCancellation does.  A level pair from two separate SCF runs therefore raises
    #   a BoundsError from inside SpinAngular, with nothing in the message pointing at the cause.  This branch
    #   merges the bases itself.  Fixing it belongs to a MultipoleMoment task, not to this one.
    #
    #   RE-CONFIRMED FROM A THIRD, INDEPENDENT ROUTE, 17-Oct-2026, while building
    #   SuperConfigurations.buildTransitionArray (module-SuperConfigurations.jl): a trivial one-electron
    #   test (1s vs 2p, so j_a = J_f identically, no cancellation possible) showed MultipoleMoment.
    #   dipoleAmplitude's |amplitude|^2 short of the correct line strength by EXACTLY (2*J_f+1) --
    #   2 for 2p_1/2, 4 for 2p_3/2.  This is NOT a new puzzle: it is precisely the missing sqrt(2J_f+1) that
    #   the assistant's own 22-Aug-2026 gos-module calibration (hydrogen, EXACT analytic
    #   reduced m.e., L=0..4) already established and marked "DO NOT RE-DERIVE".  The j_a=J_f cancellation
    #   this branch found for the Li-like pair belongs to PhotoEmission's OWN extra /sqrt(2j_a+1) (itself an
    #   artefact of MabEmission's normalization, not a general rule) and has no bearing on dipoleAmplitude,
    #   which never applies that factor either way and is simply missing sqrt(2J_f+1) always, for L >= 1.
    #   Still not repaired here -- same reason as above.
    #
    grid  = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, rbox = 12.0)
    alpha = Defaults.getDefaults("alpha")

    function calibrate(label, Z, lowerConf, upperConf, twoJu)
        nm = Nuclear.Model(Z)
        lo = SelfConsistent.performSCF([lowerConf], nm, grid, AsfSettings(); printout=false)
        up = SelfConsistent.performSCF([upperConf], nm, grid, AsfSettings(); printout=false)
        lL = lo.levels[1]
        idx = findfirst(l -> Basics.twice(l.J) == twoJu && l.parity != lL.parity, up.levels)
        if  idx === nothing    println("  $label: no upper level");   return    end
        uL  = up.levels[idx]
        sub = lL.basis.subshells == uL.basis.subshells ? lL.basis.subshells :
              Basics.merge(lL.basis.subshells, uL.basis.subshells)
        lM  = Level(lL, sub);   uM = Level(uL, sub)
        om  = uM.energy - lM.energy
        if  om <= 0.    return    end
        ampB = PhotoEmission.amplitude(Basics.Emission(), E1, Basics.Babushkin, om, lM, uM, grid;
                                       display=false, printout=false)
        A_pe = 8pi * alpha * om * abs2(ampB) / (Basics.twice(uM.J) + 1)
        D    = MultipoleMoment.dipoleAmplitude(lM, uM, grid; display=false)
        A_d  = 4/3 * alpha^3 * om^3 * abs2(D) / (Basics.twice(uM.J) + 1)
        println("    $label:  omega = " * string(Defaults.convertUnits("energy: from atomic", om)) *
                " eV,  A_PE/A_dip = " * string(A_pe/A_d))
    end

    println("\n  Calibration of MultipoleMoment.dipoleAmplitude against PhotoEmission's Einstein A:")
    calibrate("He-like Ne 1s2p  ", 10., Configuration("1s^2"),       Configuration("1s 2p"),      2)
    calibrate("Li-like Ne 2p_3/2", 10., Configuration("1s^2 2s"),    Configuration("1s^2 2p"),    3)
    calibrate("Li-like Ne 2p_1/2", 10., Configuration("1s^2 2s"),    Configuration("1s^2 2p"),    1)
    calibrate("Be-like Ne 2s2p  ", 10., Configuration("1s^2 2s^2"),  Configuration("1s^2 2s 2p"), 2)
    #
elseif  false
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ... new branch, not yet judged.
    #
    # Branch e (RAMAN SCATTERING, angular distributions): inelastic scattering on Be-like neon, 1s^2 2s^2 ^1S_0 --> 1s^2 2p^2, J = 0, 1, 2,
    #   at 60 eV, i.e. above all 2s -> 2p resonances and below the 2s ionization threshold.
    #
    #   WHAT TO EXPECT. For E1 photons and J_i = 0, the rank of the two-photon amplitude is K = J_f, and each rank has its own angular
    #   distribution, 4 pi/sigma d sigma/d Omega:
    #
    #       J_f = 0     (3/4)  (1  + cos^2 theta)     1.5000  at 0,   0.7500  at 90 degrees
    #       J_f = 1     (3/8)  (2  + sin^2 theta)     0.7500          1.1250
    #       J_f = 2     (3/40) (13 + cos^2 theta)     1.0500          0.9750
    #
    #   All levels come from one common mean field, so that their energies are on a common scale; separate SCF computations would shift
    #   the energy of the outgoing photon.
    #
    #   REPORT, 24-Dec-2026 (in a.u.; the distributions agree with the closed forms to all five digits printed):
    #
    #       J_f     omega_out [eV]   sigma(Coulomb)   sigma(Babushkin)
    #        0         23.91         2.436857e-14     7.702264e-15
    #        1         23.84         1.395188e-16     1.230088e-15
    #        2         23.71         3.095856e-13     1.008081e-13
    #        2         19.37         2.383714e-10     1.420700e-10       the strong line
    #        0          9.61         1.167183e-13     1.510515e-12
    #
    #   ONLY THE STRONG LINE has gauges of the same order (a factor 1.7). The weak lines are spin-forbidden or survive by cancellation of
    #   the intermediate levels; their magnitudes are not reliable with these wave functions, their angular distributions are.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, rbox = 10.0)
    nm         = Nuclear.Model(10.)
    configs    = [Configuration("1s^2 2s^2"), Configuration("1s^2 2s 2p"), Configuration("1s^2 2p^2")]
    gMultiplet = SelfConsistent.performSCF(configs, nm, grid, AsfSettings())
    finals     = [level.index  for level in gMultiplet.levels  if level.parity == Basics.plus  &&  level.index > 1]

    settings   = PhotonScattering.Settings(PhotonScattering.Settings();
                        process        = PhotonScattering.RamanScattering(),
                        approximation  = PhotonScattering.SecondOrderGreen(),
                        photonEnergies = [60.0], multipoles = [E1], gMultiplet = gMultiplet,
                        polarThetas    = [0., pi/4, pi/2, 3pi/4, pi],
                        lineSelection  = LineSelection(true, indexPairs = [(1, f)  for f in finals]) )

    wa = Atomic.Computation(Atomic.Computation(), name="Raman scattering on Be-like neon", grid=grid, nuclearModel=nm,
                            initialConfigs = configs, finalConfigs = configs, processSettings = settings )
    wb = perform(wa; output=true)
    #
elseif  false
    # Last visit:  25-Dec-2026
    # Last reproduced:  25-Dec-2026 (4 of 4 numbers on the claim line, to the digits quoted)
    # Last successful:  24-Dec-2026 ... sigma = 1.7621e-11, 1.4497e-09, 5.5166e-08 and 2.4913e-07 a.u. at 20, 60, 90 and 125 keV with
    #                   E1, M1, E2, M2, identical in both gauges.
    #                   The date rests on the physics: the gauges agree for all multipoles and angles, as they must for a complete spectrum,
    #                   and the results do not change with a finer grid or a larger box. No width is included.
    #
    # Branch f (A HEAVY ION, MULTIPOLES): Rayleigh scattering on hydrogen-like uranium, 1s, at 20, 60 and 90 keV, below the 1s -> 2p
    #   resonances near 98 and 102 keV, and at 125 keV between the n = 4 and n = 5 resonances and the threshold at 132 keV. The E1
    #   multipole alone is compared with E1, M1, E2, M2. The intermediate levels form the complete one-electron spectrum in the box, with
    #   bound, continuum and negative-energy states.
    #
    #   WHAT TO EXPECT. (1) Both gauges agree to all digits printed. This is a test of the complete spectrum, since the gauges are
    #   equivalent only if the continuum and the negative-energy states are included. (2) With E1 alone, forward and backward scattering
    #   are equal; the other multipoles interfere with E1 and break this symmetry. (3) At 20 keV, scattering at the MAGNETIC MOMENT of the
    #   1s electron is as strong as the E1 scattering. It grows with omega^2 only, against omega^4 for E1, and becomes small above 60 keV.
    #
    #   REPORT, 24-Dec-2026 (in a.u., identical in Coulomb and Babushkin gauge):
    #
    #                                                            4 pi/sigma d sigma/d Omega  at
    #       omega [keV]   multipoles        sigma               0          90         180 degrees
    #          20         E1                9.1227e-12          1.4998     0.7501     1.4998
    #                     E1, M1, E2, M2    1.7621e-11          1.0860     0.9309     1.1903
    #          60         E1                1.3737e-09          1.4958     0.7521     1.4958
    #                     E1, M1, E2, M2    1.4497e-09          1.3940     0.7734     1.5125
    #          90         E1                5.4797e-08          1.4400     0.7800     1.4400
    #                     E1, M1, E2, M2    5.5166e-08          1.3881     0.7965     1.4262
    #         125         E1                2.4385e-07          1.4355     0.7823     1.4355
    #                     E1, M1, E2, M2    2.4913e-07          1.7224     0.7322     1.3578
    #
    #   THE CONTINUUM IS NOT A SMALL CORRECTION: with bound levels up to n = 4 only, the E1 cross section is 5.648e-12 at 20 keV, 9.283e-10
    #   at 60 keV and 4.672e-08 a.u. at 90 keV. The difference between forward and backward scattering changes its sign between 90 and
    #   125 keV. No width is included, so that the photon energies must stay away from the resonances.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 1.0e-7, h = 3.0e-2, rbox = 1.5)
    nm         = Nuclear.Model(92.)
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(nm, AngularJ64(5//2), grid)
    for  multipoles in [ [E1], [E1, M1, E2, M2] ]
        scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                        process        = PhotonScattering.RayleighScattering(),
                        approximation  = PhotonScattering.SecondOrderGreen(),
                        photonEnergies = [2.0e4, 6.0e4, 9.0e4, 1.25e5], multipoles = multipoles, gMultiplet = gMultiplet,
                        polarThetas    = [0., pi/4, pi/2, 3pi/4, pi] )

        ion = Atomic.Computation(Atomic.Computation(), name="Rayleigh scattering on hydrogen-like uranium", grid=grid,
                                 nuclearModel=nm, initialConfigs = [Configuration("1s")], finalConfigs = [Configuration("1s")],
                                 processSettings = scattering )
        perform(ion; output=true)
    end
    #
elseif  false
    # Last visit:  25-Dec-2026
    # Last reproduced:  25-Dec-2026 (2 of 2 numbers on the claim line)
    # Last successful:  24-Dec-2026 ... sigma = 2.146939e-08 a.u. (1s -> 1s, 0.30 a.u.) and 5.240648e-09 a.u. (1s -> 2s, 0.42 a.u.)
    #                   The date rests on the physics: polarizabilities and Raman cross sections agree with exact non-relativistic values up
    #                   to relativistic corrections, and both gauges agree.
    #
    # Branch g (HYDROGEN, COMPLETE SPECTRUM): Rayleigh scattering 1s -> 1s and Raman scattering 1s -> 2s on hydrogen below the ionization
    #   threshold, with the complete one-electron spectrum in the box as intermediate levels.
    #
    #   WHAT TO EXPECT. The cross section is (8 pi/3) alpha^4 omega^4 alpha_d(omega)^2 with the dynamic dipole polarizability, and
    #   (8 pi/3) alpha^4 omega omega_out^3 |M|^2 for the Raman line. The exact non-relativistic references were computed independently in a
    #   Sturmian basis with 400-bit arithmetic. Relativistic corrections are of the order alpha^2 = 5e-5; they are enhanced next to a
    #   resonance, near a zero of the amplitude and for a small energy of the outgoing photon.
    #
    #   REPORT, 24-Dec-2026 (both gauges agree to 6 digits; the polarizability is derived from the cross section):
    #
    #       1s -> 1s   omega [a.u.]   sigma [a.u.]    |alpha_d(omega)|   exact, non-relativistic
    #                     0.10        5.437091e-11         4.78402             4.78430
    #                     0.20        1.341710e-09         5.94127             5.94168
    #                     0.30        2.146939e-08        10.56276            10.56389
    #                     0.40        1.722041e-07        16.82720            16.82265     between the 2p and 3p resonances
    #                     0.43        6.979848e-11         0.29315             0.29713     near a zero of the amplitude
    #
    #       1s -> 2s   omega [a.u.]   sigma [a.u.]    sigma/sigma_Thomson   exact, non-relativistic
    #                     0.38        2.352651e-10         9.9032e-03          9.9092e-03
    #                     0.40        1.608344e-09         6.7702e-02          6.7721e-02
    #                     0.42        5.240648e-09         2.2060e-01          2.2069e-01
    #                     0.43        1.177776e-08         4.9577e-01          4.9610e-01
    #                     0.46        1.408672e-09         5.9297e-02          5.9512e-02
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, hp = 6.0e-2, rbox = 60.0)
    nm         = Nuclear.Model(1., Nuclear.PointNucleus())
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(nm, AngularJ64(3//2), grid)
    atomic(omega) = Defaults.convertUnits("energy: from atomic to eV", omega)
    for  (process, final, energies) in [ (PhotonScattering.RayleighScattering(), "1s", [0.1, 0.2, 0.3, 0.4, 0.43]),
                                         (PhotonScattering.RamanScattering(),    "2s", [0.38, 0.4, 0.42, 0.43, 0.46]) ]
        scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                        process        = process,             approximation = PhotonScattering.SecondOrderGreen(),
                        photonEnergies = atomic.(energies),   multipoles    = [E1],   gMultiplet = gMultiplet )

        atom = Atomic.Computation(Atomic.Computation(), name="Photon scattering on hydrogen", grid=grid, nuclearModel=nm,
                                  initialConfigs = [Configuration("1s")], finalConfigs = [Configuration(final)],
                                  processSettings = scattering )
        perform(atom; output=true)
    end
    #
elseif  false
    # Last visit:  25-Dec-2026
    # Last reproduced:  25-Dec-2026 (3 of 3 numbers on the claim line, to the digits quoted)
    # Last successful:  24-Dec-2026 ... hydrogen at 0.75 a.u.: sigma = 4.4576e-08 (1s -> 1s) and 1.4535e-09 a.u. (1s -> 2s); uranium at
    #                   200 keV: sigma = 1.8026e-08 a.u.
    #                   The date rests on the physics: agreement with exact values for hydrogen, and with the photoionization cross sections
    #                   of uranium by the optical theorem for each multipole. It does not cover the forward direction of uranium at 300 and
    #                   500 keV, for which more multipoles are needed.
    #
    # Branch h (ABOVE THE IONIZATION THRESHOLD): Rayleigh and Raman scattering on hydrogen, and Rayleigh scattering on hydrogen-like uranium
    #   for photon energies above the 1s threshold at 13.6 eV and 132.1 keV. The amplitude has a pole in the continuum and becomes complex.
    #
    #   WHAT TO EXPECT. (1) For hydrogen, the cross sections agree with exact non-relativistic values, which were computed independently
    #   in a Sturmian basis with outgoing waves, up to relativistic and retardation corrections that grow with omega. (2) The imaginary
    #   part of the forward amplitude gives the photoionization cross section (optical theorem). (3) Both gauges agree. (4) Far above
    #   threshold, the Rayleigh cross section of hydrogen approaches the Thomson value 2.3755e-08 a.u., while that of uranium falls off and
    #   is peaked in forward direction, since the photon wavelength becomes shorter than the 1s orbital.
    #
    #   REPORT, 24-Dec-2026 (sigma in a.u., Babushkin gauge; the gauges agree to 6.0e-4 or better for hydrogen and to 5.0e-6 for uranium):
    #
    #       Hydrogen           1s -> 1s     sigma/sigma_Thomson          1s -> 2s     sigma/sigma_Thomson
    #       omega [a.u.]       sigma         JAC       exact             sigma          JAC          exact
    #          0.55          5.7224e-08     2.40877    2.40897         3.8776e-09     1.6323e-01    1.6315e-01
    #          0.60          5.2801e-08     2.22260    2.22274         2.9320e-09     1.2342e-01    1.2336e-01
    #          0.75          4.4576e-08     1.87636    1.87653         1.4535e-09     6.1185e-02    6.1187e-02
    #          1.00          3.7671e-08     1.58571    1.58594         5.8788e-10     2.4746e-02    2.4745e-02
    #          2.00          2.8954e-08     1.21877    1.21934         6.2440e-11     2.6283e-03    2.6180e-03
    #
    #       Uranium, 1s, with E1, M1, E2, M2       4 pi/sigma d sigma/d Omega  at
    #       omega [keV]        sigma               0          90         180 degrees
    #         140            2.9772e-08          1.7025     0.7480     1.3176
    #         200            1.8026e-08          2.0736     0.7265     1.0688
    #         300            1.0040e-08          2.7542     0.6691     0.7299
    #         500            4.1982e-09          4.0527     0.5212     0.3337
    #
    #   For uranium, the optical theorem returns the cross sections of the PhotoIonization module to all six digits printed, separately for
    #   each multipole; for E1, M1, E2, M2 at 200 keV: 134.1752, 1.3640, 35.2195 and 2.0672 b.
    #
    #   WHAT IS MISSING. (1) Multipoles beyond L = 2 for uranium. With all multipoles up to L = 4, the total cross section increases by
    #   0.05 % at 200 keV, 0.4 % at 300 keV and 3.3 % at 500 keV, but d sigma/d Omega in forward direction by 3 %, 14 % and 51 %; the
    #   forward direction needs more multipoles than L = 4 at 500 keV. (2) The scattering at the nucleus.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, hp = 6.0e-2, rbox = 60.0)
    nm         = Nuclear.Model(1., Nuclear.PointNucleus())
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(nm, AngularJ64(3//2), grid)
    energies   = [Defaults.convertUnits("energy: from atomic to eV", omega)  for omega in [0.55, 0.6, 0.75, 1.0, 2.0]]
    for  (process, final) in [ (PhotonScattering.RayleighScattering(), "1s"), (PhotonScattering.RamanScattering(), "2s") ]
        scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                        process        = process,    approximation = PhotonScattering.SecondOrderGreen(),
                        photonEnergies = energies,   multipoles    = [E1],   gMultiplet = gMultiplet )

        atom = Atomic.Computation(Atomic.Computation(), name="Photon scattering on hydrogen", grid=grid, nuclearModel=nm,
                                  initialConfigs = [Configuration("1s")], finalConfigs = [Configuration(final)],
                                  processSettings = scattering )
        perform(atom; output=true)
    end

    # The mesh must resolve the wave of the fast electron up to the wall of the box, and hence a linear part hp is needed.
    grid       = Radial.Grid(Radial.Grid(true), rnt = 1.0e-7, h = 3.0e-2, hp = 2.0e-3, rbox = 1.5)
    nm         = Nuclear.Model(92.)
    gMultiplet = KramersHeisenberg.oneElectronSpectrum(nm, AngularJ64(5//2), grid)
    scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                    process        = PhotonScattering.RayleighScattering(),
                    approximation  = PhotonScattering.SecondOrderGreen(),
                    photonEnergies = [1.4e5, 2.0e5, 3.0e5, 5.0e5], multipoles = [E1, M1, E2, M2], gMultiplet = gMultiplet,
                    polarThetas    = [0., pi/4, pi/2, 3pi/4, pi] )

    ion = Atomic.Computation(Atomic.Computation(), name="Rayleigh scattering on hydrogen-like uranium", grid=grid,
                             nuclearModel=nm, initialConfigs = [Configuration("1s")], finalConfigs = [Configuration("1s")],
                             processSettings = scattering )
    perform(ion; output=true)
    #
end
#
setDefaults("print summary: close", "")
