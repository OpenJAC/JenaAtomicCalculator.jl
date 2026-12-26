
println("Pc) RESONANT INELASTIC SCATTERING (RIXS): gamma + |i> --> |f> + gamma through a resonant intermediate level.")

setDefaults("print summary: open", "zzz-PhotonScattering.sum")
setDefaults("unit: energy", "eV")

if  true
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ... the Lorentzian is reproduced to 0.6 %, but Gamma was chosen rather than computed. See the report below.
    #
    # Branch a (the resonance profile): beryllium-like neon, scanning the incoming photon energy ACROSS the
    #   1s^2 2s^2 ^1S_0 --> 1s^2 2s 2p (1^-) resonance at 25.003 eV, on the resonant-ELASTIC channel.
    #
    #   WHY THIS IS THE RIGHT FIRST TEST.  On resonance the amplitude is governed by
    #   the regularised denominator E_i + omega_in - E_nu + i*Gamma/2, so the cross section traces a LORENTZIAN in
    #   the detuning delta:
    #
    #       sigma(delta) / sigma(0)  =  (Gamma^2/4) / (delta^2 + Gamma^2/4)
    #
    #   This yields one sharp, falsifiable number: the HALF MAXIMUM must fall at a detuning of exactly Gamma/2, i.e. the profile's FWHM
    #   must equal the width that was put in.  With Gamma = 0.1 eV the points at delta = +-0.05 eV must sit at half the peak.
    #
    #   THE WIDTH IS CHOSEN, NOT COMPUTED, and that is worth stating plainly.  Gamma = 0.1 eV is picked so the
    #   resonance is resolvable on a practical scan.  The PHYSICAL width of a 2s2p level in Be-like neon is set by
    #   its radiative lifetime and is many orders of magnitude smaller, which would demand a scan in micro-eV
    #   steps.  A physical Gamma would come from a PhotoEmission (or AutoIonization) lifetime calculation for the
    #   intermediate level and be fed in here; nothing in this branch should be read as a prediction of a real
    #   line shape.  What IS tested is that the code produces the Lorentzian it claims to.
    #
    #   WHAT MAKES THIS RIXS RATHER THAN RAYLEIGH.  PhotonScattering.rayleighAmplitude SKIPS any intermediate level
    #   whose denominator falls below selfTolerance, because the perturbative expression is undefined there.  That
    #   is exactly the level RIXS is tuned onto, so resonantAmplitude keeps it and lets the width regularise it.
    #   The two files therefore make OPPOSITE decisions about the same situation, deliberately.
    #
    #   The intermediate levels come from gMultiplet, as everywhere else in this module -- 1s^2 2s 2p supplies the
    #   two 1^- levels at 10.816 and 25.003 eV.  This implementation is LINE-shaped; the older ResonantInelastic
    #   module is pathway-shaped and takes its intermediates from Basics.perform's intermediateMultiplet instead.
    #
    #   TWO DESIGN ERRORS OF MINE, recorded because neither was a code fault and both are easy to repeat.
    #     (1) THE FIRST ATTEMPT SCANNED THE WRONG RESONANCE, the 1^- level at 10.816 eV, and showed NO resonance
    #         at all -- the cross section merely rose 37 % across the scan, which was almost entirely the
    #         non-resonant growth with omega^4.  That level is the INTERCOMBINATION line, amplitude 7.56e-07 against
    #         1.06e-03 for the 25.003 eV line.  The resonant numerator goes as the SQUARE of the vertex, so a weak
    #         intermediate is doubly penalised: the resonant term came to ~3e-10 while the strong level 14 eV OFF
    #         resonance contributed ~2e-06, beating it by four orders of magnitude.  The same smallness that gave
    #         this level the worst gauge agreement in example-Pb.jl is why it cannot carry a resonance -- one cause,
    #         two symptoms.
    #     (2) THE FIRST ATTEMPT ALSO MIXED ENERGY SCALES.  finalConfigs listed 1s^2 2s^2 AND 1s^2 2p^2 while
    #         initialConfigs listed only the first, so the two multiplets came from SEPARATE SCF runs and the same
    #         physical level had different absolute energies in each.  E_f - E_i was then wrong by 3.09 eV and the
    #         nominally ELASTIC line printed omega_out = 13.90 eV against omega_in = 10.82 eV.  Absolute energies
    #         from separate SCF runs are not on a common scale, so any DIFFERENCE taken across them is meaningless.
    #         Both configurations lists are now identical and omega_out = omega_in exactly, as the table shows.
    #
    #   REPORT (21-Aug-2026, after retargeting to 25.003 eV).  The ABSOLUTE values in the column sigma(Coulomb) are superseded, the cross
    #   sections being absolute only since 23-Dec-2026; at the peak they are now 1.23e-04 (Coulomb) and 4.15e-04 a.u. (Babushkin).  The
    #   ratios are unchanged:
    #
    #     detuning [eV]   sigma(Coulomb)   obs/peak   Lorentzian   Babushkin obs/peak
    #        -0.400        9.254062e-17     0.0147      0.0154          0.0147
    #        -0.200        3.625535e-16     0.0574      0.0588          0.0574
    #        -0.050        3.138101e-15     0.4970      0.5000          0.4970
    #        +0.000        6.313628e-15     1.0000      1.0000          1.0000
    #        +0.050        3.175594e-15     0.5030      0.5000          0.5030
    #        +0.200        3.803564e-16     0.0602      0.0588          0.0602
    #        +0.400        1.018614e-16     0.0161      0.0154          0.0161
    #
    #   THE HALF MAXIMUM FALLS AT delta = +-Gamma/2 TO WITHIN 0.6 % -- 0.4970 and 0.5030 against 0.5000 -- so the
    #   profile's FWHM equals the width that was put in, which is what the branch set out to test.  Peak
    #   enhancement over the far wing is 68.2x against 65.0x predicted.
    #
    #   TWO THINGS TO READ CORRECTLY.  First, BOTH GAUGES GIVE IDENTICAL PROFILE RATIOS, and that is not a bonus:
    #   the profile is set by the DENOMINATOR, which carries no gauge, so this test validates the resonance
    #   machinery and says NOTHING about the amplitude's gauge behaviour.  For that, see example-Pb.jl.  Second,
    #   the small asymmetry -- the + side high by ~9 % -- comes from the photon energies in the amplitudes, i.e. from the factor omega^4,
    #   which rises by 13.7 % across the scan; it is not a Fano asymmetry and should not be read as one.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, rbox = 10.0)
    nm         = Nuclear.Model(10.)
    gMultiplet = SelfConsistent.performSCF([Configuration("1s^2 2s 2p")], nm, grid, AsfSettings())

    settings   = PhotonScattering.Settings(PhotonScattering.Settings();
                        process        = PhotonScattering.ResonantScattering(),
                        approximation  = PhotonScattering.SecondOrderGreen(),
                        # symmetric about the 25.003 eV resonance; +-0.05 eV are the half-maximum points for Gamma = 0.1
                        photonEnergies = [24.603, 24.803, 24.953, 25.003, 25.053, 25.203, 25.403],
                        multipoles     = [E1],
                        gMultiplet     = gMultiplet,
                        width          = Defaults.convertUnits("energy: to atomic", 0.1),
                        selfTolerance  = 1.0e-6,
                        printBefore    = true )

    wa = Atomic.Computation(Atomic.Computation(), name="RIXS on Be-like neon", grid=grid, nuclearModel=nm,
                            initialConfigs  = [Configuration("1s^2 2s^2")],
                            finalConfigs    = [Configuration("1s^2 2s^2")],
                            processSettings = settings )
    wb = perform(wa; output=true)
    #
elseif  false
    # Last visit:  08-Nov-2026 (RAISED AS DESIGNED)
    # Last visit:  07-Nov-2026   (RAISED AS DESIGNED)
    # Last visit:  20-Oct-2026 (RAISED AS DESIGNED -- this branch is a guard test)
    # Last successful:  unknown ... not yet run; it is a guard test, not a physics branch.
    #
    # Branch b (the zero-width refusal): the same computation with width = 0, to check that the module REFUSES
    #   rather than quietly dividing by whatever small number the energy grid happens to supply.
    #
    #   WHY THIS DESERVES A BRANCH.  With Gamma = 0 the resonant denominator is E_i + omega_in - E_nu, and its
    #   value on or near resonance is then decided by how close a scan point lands to an intermediate level --
    #   an artefact of the chosen energy grid rather than a property of the atom.  The result would look like a
    #   number and be one, and would change completely if a scan point moved by a micro-eV.  A process that
    #   cannot be evaluated should say so, following the corePolarization.doApply pattern in
    #   module-PhotoEmission.jl: an error that explains, rather than a wrong result or a crash at a random
    #   undefined name.
    #
    #   The expected behaviour is an error naming the width, saying why it is needed, and pointing at
    #   RayleighScattering() as the thing to use if the NON-resonant amplitude was what was wanted.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, rbox = 10.0)
    nm         = Nuclear.Model(10.)
    gMultiplet = SelfConsistent.performSCF([Configuration("1s^2 2s 2p")], nm, grid, AsfSettings())

    settings   = PhotonScattering.Settings(PhotonScattering.Settings();
                        process        = PhotonScattering.ResonantScattering(),
                        # ResonantScattering is SECOND order -- two photon vertices -- so it needs a second-order
                        # approximation.  This block omitted `approximation` and took the FirstOrderVertex default,
                        # which the module rightly refuses as describing nothing.  Branch a above sets it explicitly.
                        approximation  = PhotonScattering.SecondOrderGreen(),
                        photonEnergies = [10.816], multipoles = [E1],
                        gMultiplet     = gMultiplet, width = 0., printBefore = true )

    wa = Atomic.Computation(Atomic.Computation(), name="RIXS with a zero width", grid=grid, nuclearModel=nm,
                            initialConfigs  = [Configuration("1s^2 2s^2")],
                            finalConfigs    = [Configuration("1s^2 2s^2")],
                            processSettings = settings )
    wb = perform(wa; output=true)
    #
elseif  false
    # Last visit:  25-Dec-2026
    # Last reproduced:  25-Dec-2026 (4 of 4 printed numbers on the claim line; 1.276 is a derived ratio)
    # Last successful:  24-Dec-2026 ... sigma = 1.6417e-02 (E1) and 1.6651e-02 a.u. (E1, M2); distribution 1.25000 and 1.40687 at 0 degrees,
    #                   0.87500 and 0.79656 at 90 degrees, in both gauges.
    #                   The date rests on the physics: sigma agrees with 4 pi/(alpha omega)^2, both gauges agree, and the E1-M2 interference
    #                   enhances f_2 by 1.276 as known for the Lyman-alpha_1 radiation of U^91+.
    #
    # Branch c (ANGULAR DISTRIBUTION ON RESONANCE): elastic scattering 1s -> 2p_3/2 -> 1s on hydrogen-like uranium at 102.4 keV, with the
    #   E1 multipole alone and with E1 and M2. The width of the 2p_3/2 level is computed here from its two decay rates.
    #
    #   WHAT TO EXPECT. (1) The distribution is 1 + beta P_2(cos theta) with beta = f_2^2 and the anisotropy function f_2 of the decay
    #   2p_3/2 -> 1s, since the absorption aligns the 2p_3/2 level exactly as the emission analyses it. For E1 alone, f_2 = 1/2 and beta =
    #   1/4. (2) The M2 decay has less than 1 % of the E1 rate, but the two amplitudes INTERFERE in the angular distribution: f_2 is
    #   enhanced by a factor of about 1.28 for uranium, which is well known for the angular distribution of the Lyman-alpha_1 radiation.
    #   (3) The total cross section on resonance is close to that of a two-level system, (2J+1)/(2J_i+1) lambda^2 / (2 pi) = 4 pi / (alpha
    #   omega)^2.
    #
    #   REPORT, 24-Dec-2026 (in a.u., both gauges alike):
    #
    #       width = 26.00 eV,   rate(M2)/rate(E1) = 0.00710,   4 pi / (alpha omega)^2 = 1.6651e-02 a.u.
    #
    #       multipoles     sigma            0          45         90 degrees      beta      f_2
    #       E1             1.6417e-02       1.25000    1.06250    0.87500         0.2500    0.5000
    #       E1, M2         1.6651e-02       1.40687    1.10172    0.79656         0.4069    0.6379
    #
    #       f_2 is enhanced by 1.276; PhotoEmission.computeAnisotropyFunctions() returns f_2 = 0.63786 for the same decay.
    #
    grid       = Radial.Grid(Radial.Grid(true), rnt = 1.0e-7, h = 3.0e-2, rbox = 1.5)
    nm         = Nuclear.Model(92.)
    gMultiplet = SelfConsistent.performSCF([Configuration("1s"), Configuration("2p")], nm, grid, AsfSettings())
    lower      = gMultiplet.levels[1]
    upper      = gMultiplet.levels[ findfirst(level -> level.J == AngularJ64(3//2), gMultiplet.levels) ]
    omega      = upper.energy - lower.energy
    rate(mp, gauge) = 8pi * Defaults.getDefaults("alpha") * omega / (Basics.twice(upper.J) + 1) *
                      abs2( PhotoEmission.amplitude(Basics.Emission(), mp, gauge, omega, lower, upper, grid) )
    width      = rate(E1, Basics.Babushkin) + rate(M2, Basics.Magnetic)
    println("\n  2p_3/2 --> 1s:  width = " * string(Defaults.convertUnits("energy: from atomic", width)) * " eV,  rate(M2)/rate(E1) = " *
            string(rate(M2, Basics.Magnetic) / rate(E1, Basics.Babushkin)) * ",  4 pi / (alpha omega)^2 = " *
            string(4pi / (Defaults.getDefaults("alpha") * omega)^2) * " a.u.")

    for  multipoles in [ [E1], [E1, M2] ]
        scattering = PhotonScattering.Settings(PhotonScattering.Settings();
                        process        = PhotonScattering.ResonantScattering(),
                        approximation  = PhotonScattering.SecondOrderGreen(),
                        photonEnergies = [Defaults.convertUnits("energy: from atomic", omega)], multipoles = multipoles,
                        gMultiplet     = gMultiplet, width = width, polarThetas = [0., pi/4, pi/2, 3pi/4, pi] )

        ion = Atomic.Computation(Atomic.Computation(), name="Resonant scattering on hydrogen-like uranium", grid=grid,
                                 nuclearModel=nm, initialConfigs = [Configuration("1s")], finalConfigs = [Configuration("1s")],
                                 processSettings = scattering )
        perform(ion; output=true)
    end
    #
end
#
setDefaults("print summary: close", "")
