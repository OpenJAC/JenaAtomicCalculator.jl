
"""
`TestFrames.testModule_Cascade_DielectronicCapture(; short::Bool=true)`  ... tests the Cascade module for the
    DielectronicCaptureScheme.
"""
function testModule_Cascade_DielectronicCapture(; short::Bool=true)
    # The Galerkin method is needed here: a pure Coulomb wave ignores the inner field of the ion and makes the Auger rate of
    # 1s 2p^2 2D too small by three orders of magnitude.
    Defaults.setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, Coulomb functions")
    Defaults.setDefaults("unit: energy", "eV")
    Defaults.setDefaults("print summary: open", "test-Cascade-DielectronicCapture-new.sum")
    printstyled("\n\nTest the module  Cascade for the DielectronicCaptureScheme ... \n", color=:cyan)
    # Make the tests
    # The KLL group of helium-like carbon, as in examples/example-Fm.jl.  ~1.3 s warm, the cheapest cascade
    # test in the file.

    # THIS ONE CARRIES AN EXACT INTERNAL CHECK, which is unusual here and is the reason to prefer it over a
    # plain smoke run.  Dielectronic recombination IS capture followed by radiative stabilization, so the two
    # schemes must produce the SAME resonances with the SAME Auger widths; they differ only in what happens
    # afterwards.  Both are run and the rates compared one by one, and the two reach that point along
    # genuinely different paths through the code -- the capture scheme builds three configuration groups and
    # nine Auger steps, the recombination scheme a different block set with three Auger and nine radiative
    # steps.  Agreement to the last bit therefore constrains the resonance identification, the block
    # generation and the continuum orbitals at once.

    # The approved comparison remains a photograph of this code's own output and establishes no physics; the
    # capture-against-recombination identity above is the part that could actually fail for a real reason.
    grid   = Radial.Grid(Radial.Grid(false); rnt = 2.0e-5, h = 5.0e-2, hp = 2.0e-2, rbox = 8.0)
    scheme = Cascade.DielectronicCaptureScheme(500.0, 0., 1, [Shell("1s")], [Shell("2s"), Shell("2p")],
                                                [Shell("2s"), Shell("2p")])
    wa     = Cascade.Computation(Cascade.Computation(); name="KLL dielectronic capture of He-like C", grid=grid,
                                  nuclearModel=Nuclear.Model(6.), approach=Cascade.AverageSCA(), scheme=scheme,
                                  initialConfigs=[Configuration("1s^2")] )
    println(wa)     # printing the computation is part of the test, see testModule_Cascade_PhotonIonization
    wb = perform(wa; output=true, outputToFile=false)
    drScheme = Cascade.DielectronicRecombinationScheme([E1], false, Shell("2p"), 500.0, 0., 0., 1, [Shell("1s")],
                                                       [Shell("2s"), Shell("2p")], [Shell("2s"), Shell("2p")],
                                                       [Shell("1s"), Shell("2s"), Shell("2p")])
    wc = Cascade.Computation(Cascade.Computation(); name="KLL dielectronic recombination of He-like C", grid=grid,
                              nuclearModel=Nuclear.Model(6.), approach=Cascade.AverageSCA(), scheme=drScheme,
                              initialConfigs=[Configuration("1s^2")] )
    wd = perform(wc; output=true, outputToFile=false)
    linesC = wb[ResultKeys.DielectronicCaptureLines]
    linesD = [d for d in wd[ResultKeys.CascadeData] if eltype(d.lines) == AutoIonization.Line][1].lines
    # THE LAYOUT HERE IS DICTATED BY testCompareFiles, which compares lines iold+2 ... iold+noLines: it SKIPS
    # the first line after the anchor and needs noLines lines to exist beyond it.  An anchor that carries the
    # result itself therefore has nothing to index and walks off the end of the file, which is what it did.
    # So the anchor is a bare header, a rule follows (skipped anyway, being under five characters of content),
    # and the four comparable numbers come after it.
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    nFinal = length(unique([l.finalLevel.index  for l in linesC]))
    if  length(linesC) == length(linesD)  &&  length(linesC) > 0
        rc = sort([l.totalRate for l in linesC]);   rd = sort([l.totalRate for l in linesD])
        sd = "    max |rate difference| / max rate:  $(maximum(abs.(rc .- rd)) / maximum(rd))"
    else
        sd = "    DIFFERENT COUNTS -- the two schemes disagree about which resonances exist."
    end
    for  line  in  [ "\n  Capture against recombination",
                     "  ----------------------------------------------------------",
                     "    Auger lines from the capture scheme:        $(length(linesC))",
                     "    Auger lines from the recombination scheme:  $(length(linesD))",
                     sd,
                     "    distinct final levels of the capture lines: $nFinal",
                     "    summed capture rate [a.u.]:  $(sum([l.totalRate  for l in linesC]))" ]
        println(line);   if  printSummary   println(iostream, line)   end
    end
    Defaults.setDefaults("print summary: close", "")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-Cascade-DielectronicCapture-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-Cascade-DielectronicCapture-new.sum"),
                                "Capture against recombination", 6)
    testPrint("testModule_Cascade_DielectronicCapture()::", success)

    return(success)
end


"""
`TestFrames.testModule_Cascade_EiiRateCoefficients(; short::Bool=true)`
    ... tests the Cascade.EiiRateCoefficients simulation property, i.e. the fold of the resonant ionization strengths
        with a Maxwellian.  A success::Bool is returned.
"""
function testModule_Cascade_EiiRateCoefficients(; short::Bool=true)
    Defaults.setDefaults("method: continuum, asymptotic Coulomb")
    Defaults.setDefaults("method: normalization, pure sine")
    Defaults.setDefaults("unit: energy", "eV")
    Defaults.setDefaults("print summary: open", "test-Cascade-EiiRateCoefficients-new.sum")
    printstyled("\n\nTest the module  Cascade for the EII rate coefficients of the ElectronIonizationScheme ... \n", color=:cyan)
    # Make the tests
    # The same cut-down Li-like carbon case as testModule_Cascade_ResonantIonization -- see the notes there on why
    # the shell lists are what they are -- but carried one step further: the energy-integrated strengths are folded
    # with a Maxwellian to give the plasma rate coefficient alpha^EII (T), which is the quantity an ionization
    # balance consumes and the one that can be compared with other codes.

    # WHAT THIS ADDS OVER THE STRENGTH TEST, stated narrowly because it is easy to overclaim, and this comment has
    # already been wrong twice.  It pins the Maxwellian FOLD -- the exponent, the sign of the exponential, the
    # Kelvin-to-Hartree conversion -- and it does so through the APPROVED NUMBERS, which change wholesale if any of
    # those is wrong.  That is where the regression power lives.

    # It does NOT check that the resonances were correctly identified: prediction and curve are built from the same
    # energies, so a misplaced set moves both together and passes.

    # THE SIX TEMPERATURES ARE CHOSEN, NOT ROUNDED OFF.  The printed bracket check -- is the tabulated maximum one
    # of the two grid points around kT = 2E/3? -- can only discriminate if the grid resolves the peak.  Measured on
    # this system, E = 306.6 eV and the maximum sits at 204.4 eV: with the four temperatures this test first used,
    # replacing T^(-3/2) by T^(-1/2) left the argmax at 430.9 eV, still inside the bracket, so the diagnostic
    # passed on broken arithmetic.  With 2.0e6 K added the argmax moves to 172.3 eV for the correct exponent and to
    # 861.7 eV for the wrong one, which is outside the bracket and fails.  A diagnostic that cannot fail on the grid
    # it is printed for is not worth printing.
    grid = Radial.Grid(Radial.Grid(false); rnt = 2.0e-5, h = 5.0e-2, hp = 2.0e-2, rbox = 10.0)
    scheme = Cascade.ElectronIonizationScheme(Float64[], [Shell("1s")], [Shell("2p"), Shell("3s")], collect(0:3), 1, 0.,
                                              Basics.AbstractProcess[ResonantImpactIonization.SequentialAuger(),
                                                                     ResonantImpactIonization.SimultaneousAuger()],
                                              [Shell("3s")], 0.)
    wa   = Cascade.Computation(Cascade.Computation(); name="Resonant ionization of Li-like C", grid=grid,
                                nuclearModel=Nuclear.Model(6.), approach=Cascade.AverageSCA(), scheme=scheme,
                                initialConfigs=[Configuration("1s^2 2s")] )
    wb = perform(wa; output=true, outputToFile=false)
    property = Cascade.EiiRateCoefficients(1, [3.0e5, 1.0e6, 2.0e6, 5.0e6, 1.0e7, 3.0e7], 0., 0.05)
    wc = Cascade.Simulation(Cascade.Simulation(); name="Resonant ionization of Li-like C: rate coefficients",
                            computationData=Dict{String,Any}[ Dict{String,Any}("results" => wb) ],
                            property=property, settings=Cascade.SimulationSettings(false, false, 0.) )
    wd = perform(wc; output=true)
    Defaults.setDefaults("print summary: close", "")
    # Restore the standard methods, as they apply to the whole session and all tests that follow
    Defaults.setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, Coulomb functions")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-Cascade-EiiRateCoefficients-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-Cascade-EiiRateCoefficients-new.sum"),
                                "Electron-impact ionization plasma rate coefficients", 10)
    testPrint("testModule_Cascade_EiiRateCoefficients()::", success)

    return(success)
end


"""
`TestFrames.testModule_Cascade_ExpansionOpacity(; short::Bool=true)`
    ... tests the Cascade module for the ExpansionOpacityScheme in the approach AverageSCA with the 5s - 5p resonance lines of Sr^+.
        The wavelengths and oscillator strengths are compared with measured values, and the sequence of the levels is checked. No
        approved file is used. A success::Bool is returned.
"""
function testModule_Cascade_ExpansionOpacity(; short::Bool=true)
    Defaults.setDefaults("unit: energy", "eV")
    printstyled("\n\nTest the module  Cascade for the ExpansionOpacityScheme ... \n", color=:cyan)
    printTest, iostream = Defaults.getDefaults("test flag/stream")
    success = true
    function check(sa::String, value::Float64, reference::Float64, accuracy::Float64)
        ok = abs(value / reference - 1.0) < accuracy
        sb = "    $sa:  $value   against  $reference  ... $(ok ? "OK" : "FAILED")";    println(sb)
        if  !ok   success = false;    if  printTest   println(iostream, sb)   end    end
    end

    grid   = Radial.Grid(Radial.Grid(false); rnt = 1.0e-5, h = 5.0e-2, hp = 2.0e-2, rbox = 25.0)
    scheme = Cascade.ExpansionOpacityScheme([E1], 0.02, 0.5, 1, [Shell("5s"), Shell("4d")], [Shell("4d"), Shell("5p"), Shell("6s")], false)
    wa     = Cascade.Computation(Cascade.Computation(); name="Lines of Sr^+", nuclearModel=Nuclear.Model(38.), grid=grid,
                                 approach=Cascade.AverageSCA(), scheme=scheme, initialConfigs=[Configuration("[Kr] 5s")])
    wb     = redirect_stdout(() -> perform(wa; output=true, outputToFile=false), devnull)

    # The lowest level of each configuration, in the sequence 5s, 4d, 5p, 6s. Orbitals of the bare nucleus place 5p far below 5s.
    lowest(sh::Shell) = minimum([l.energy  for  mp in wb[ResultKeys.GeneratedMultiplets]  for  l in mp.levels
                                           if  get(Basics.extractConfigurations(Basics.FromBasis(), l.basis)[1].shells, sh, 0) == 1])
    energies = [lowest(sh)  for  sh in [Shell("5s"), Shell("4d"), Shell("5p"), Shell("6s")]]
    if  !issorted(energies)
        success = false;    sb = "    Wrong sequence of the levels 5s, 4d, 5p, 6s:  $energies";    println(sb)
        if  printTest   println(iostream, sb)   end
    end

    # The measured values are 4216 and 4078 Angstrom with f = 0.34 and 0.71. A single configuration without correlation gives the lines
    # 9 % too long and the oscillator strengths 6 % too large; the limits are chosen accordingly.
    lines = [l  for  l in wb[ResultKeys.CascadeData][1].lines   
                if  l.initialLevel.energy == energies[1]  &&  l.finalLevel.parity == Basics.minus]
    if  length(lines) != 2    success = false;    println("    $(length(lines)) instead of 2 resonance lines found.")    end
    for  line in lines
        (lambda, f) = line.finalLevel.J == AngularJ64(1//2)  ?  (4216., 0.34)  :  (4078., 0.71)
        check("5s - 5p J=$(line.finalLevel.J), wavelength [Angstrom]", 
              Defaults.convertUnits("energy: from atomic to Angstrom", line.omega), lambda, 0.12)
        check("5s - 5p J=$(line.finalLevel.J), f (Coulomb)",   line.oscStrength.Coulomb,   f, 0.12)
        check("5s - 5p J=$(line.finalLevel.J), f (Babushkin)", line.oscStrength.Babushkin, f, 0.22)
    end
    testPrint("testModule_Cascade_ExpansionOpacity()::", success)

    return( success )
end


"""
`TestFrames.testModule_Cascade_PhotoAbsorption(; short::Bool=true)`
    ... tests the Cascade module for the PhotoAbsorptionScheme on Be-like carbon near its 1s -> 2p resonance, and
        exercises BOTH steps: the cascade computation and the simulation that follows it, since the resonance scale
        factor lives in the latter. Compares the absorption cross sections with
        `test-Cascade-PhotoAbsorption-approved.sum`. A success::Bool is returned.
"""
function testModule_Cascade_PhotoAbsorption(; short::Bool=true)
    Defaults.setDefaults("method: continuum, asymptotic Coulomb")    ### setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, pure sine")         ### setDefaults("method: normalization, pure Coulomb")
    Defaults.setDefaults("unit: energy", "eV");   Defaults.setDefaults("unit: cross section", "Mbarn")
    Defaults.setDefaults("print summary: open", "test-Cascade-PhotoAbsorption-new.sum")
    printstyled("\n\nTest the module  Cascade for the PhotoAbsorptionScheme ... \n", color=:cyan)
    # Make the tests
    # Beryllium-like carbon near its 1s -> 2p resonance; the same physics as examples/example-Fe.jl but on a
    # four-electron ion, which brings the computation down to ~8 s.  BOTH steps are exercised: the cascade
    # computation and the subsequent simulation, the latter because the resonance scale factor of
    # PhotoExcitation.estimateCrossSection lives there and was once wrong by 740x.  The computed results are
    # handed to the simulation in memory, wrapped exactly as JLD2.load() would return them, so that no file
    # with a run-date in its name enters the comparison.
    grid = Radial.Grid(Radial.Grid(false); rnt = 4.0e-6, h = 5.0e-2, hp = 0.6e-2, rbox = 10.0)
    wa   = Cascade.Computation(Cascade.Computation(); name="Photoabsorption of Be-like C", grid=grid,
                                nuclearModel=Nuclear.Model(6.), approach=Cascade.AverageSCA(),
                                scheme=Cascade.PhotoAbsorptionScheme([E1], [300.0], Float64[],
                                                                     [Shell("1s"), Shell("2s")], [Shell("2p")],
                                                                     LevelSelection(), [0,1], true, true, 0., 0.),
                                initialConfigs=[Configuration("1s^2 2s^2")] )
    println(wa)     # printing the computation is part of the test, see testModule_Cascade_PhotonIonization
    wb = perform(wa; output=true, outputToFile=false)
    property = Cascade.PhotoAbsorptionSpectrum(true, true, 0.2, 1.0, [en for en = 290.0:0.2:296.0],
                                               Shell[], [(1, 1.0)], Configuration[])
    wc = Cascade.Simulation(Cascade.Simulation(); name="Photoabsorption of Be-like C: Simulation",
                            computationData=Dict{String,Any}[ Dict{String,Any}("results" => wb) ],
                            property=property, settings=Cascade.SimulationSettings(false, false, 0.) )
    wd = perform(wc; output=true)
    Defaults.setDefaults("print summary: close", "")
    # Restore the standard methods and unit, as they apply to the whole session and all tests that follow
    Defaults.setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, Coulomb functions")
    Defaults.setDefaults("unit: cross section", "barn")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-Cascade-PhotoAbsorption-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-Cascade-PhotoAbsorption-new.sum"),
                                "Absorption cross sections are determined", 12)
    testPrint("testModule_Cascade-PhotoAbsorption()::", success)

    return(success)
end


# Functions in this file cover: cascade computations and simulations.
# Alphabetical order within this file.


"""
`TestFrames.testModule_Cascade_PhotonExcitation(; short::Bool=true)`
    ... tests the Cascade module for the PhotoExcitationScheme, on Ne^+ excited out of BOTH L subshells into 3s and 3p,
        and compares the resonance strengths with `test-Cascade-PhotonExcitation-approved.sum`. A success::Bool is
        returned.
"""
function testModule_Cascade_PhotonExcitation(; short::Bool=true)
    Defaults.setDefaults("method: continuum, asymptotic Coulomb")    ### setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, pure sine")         ### setDefaults("method: normalization, pure Coulomb")
    Defaults.setDefaults("unit: energy", "eV")                       # the scheme's photon window is read in this unit
    Defaults.setDefaults("print summary: open", "test-Cascade-PhotonExcitation-new.sum")
    printstyled("\n\nTest the module  Cascade for the PhotoExcitationScheme ... \n", color=:cyan)
    # Make the tests
    # This test used to have an EMPTY body and returned success = true unconditionally, which is why it did
    # not notice that every photo-excitation cascade was broken for two days.  It now runs the reference case
    # of examples/example-Fc.jl: Ne^+ excited from both L subshells into 3s and 3p, giving 2 steps and 27 E1
    # lines in ~6 s.  The comparison it once carried was disabled because the .jld filename carries a run
    # date; outputToFile=false removes that filename from the output, so a real comparison is possible again.
    name = "Ne^+ 2s,2p -> 3s,3p photo-excitation"
    grid = Radial.Grid(Radial.Grid(false); rnt = 3.0e-6, h = 2.0e-2, hp = 3.0e-2, rbox = 11.0)
    wa   = Cascade.Computation(Cascade.Computation(); name=name, nuclearModel=Nuclear.Model(10.), grid=grid,
                                approach=Cascade.AverageSCA(),
                                scheme=Cascade.PhotoExcitationScheme([E1], 1.0, 200.0, 1, [Shell("2s"), Shell("2p")],
                                                                     [Shell("3s"), Shell("3p")], LevelSelection(), [0,1], 0., 0.),
                                initialConfigs=[Configuration("1s^2 2s^2 2p^5")] )
    println(wa)     # printing the computation is part of the test: a broken Base.show for a scheme is a real defect
    wb = perform(wa; output=true, outputToFile=false)
    Defaults.setDefaults("print summary: close", "")
    # Restore the standard methods, as they apply to the whole session and all tests that follow
    Defaults.setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, Coulomb functions")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-Cascade-PhotonExcitation-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-Cascade-PhotonExcitation-new.sum"),
                                "Photoexcitation resonance strength as derived", 15)
    testPrint("testModule_Cascade-PhotonExcitation()::", success)

    return(success)
end


"""
`TestFrames.testModule_Cascade_PhotonIonization(; short::Bool=true)`
    ... tests the Cascade module for the PhotoIonizationScheme, on Ne^+ ionized out of 2p at 80 eV, and compares the
        SUMMED photoionization cross sections with `test-Cascade-PhotonIonization-approved.sum` -- summed, so that the
        total table is exercised on the cascade path as well as in `testModule_PhotoIonization`. A success::Bool is
        returned.
"""
function testModule_Cascade_PhotonIonization(; short::Bool=true)
    Defaults.setDefaults("method: continuum, asymptotic Coulomb")    ### setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, pure sine")         ### setDefaults("method: normalization, pure Coulomb")
    Defaults.setDefaults("print summary: open", "test-Cascade-PhotonIonization-new.sum")
    printstyled("\n\nTest the module  Cascade for the PhotonIonizationScheme ... \n", color=:cyan)
    # Make the tests
    # The former case was named "Photoionization of Si-" but computed neon, and it gave BOTH photonEnergies
    # = [0.5] and electronEnergies = [4.0] -- the very combination that PhotoIonizationScheme's own guard
    # forbids, and at a photon energy far below the ~40 eV needed to ionize Ne^+ at all.  It also never
    # printed the computation, which is why a broken Base.show for this scheme survived a green suite.
    # Replaced by the reference case of examples/example-Fd.jl: Ne^+ ionized out of 2p at 80 eV, ~7 s.
    Defaults.setDefaults("unit: energy", "eV")
    name = "Ne^+ 2p photo-ionization at 80 eV"
    grid = Radial.Grid(Radial.Grid(false); rnt = 3.0e-6, h = 2.0e-2, hp = 3.0e-2, rbox = 11.0)
    wa   = Cascade.Computation(Cascade.Computation(); name=name, nuclearModel=Nuclear.Model(10.), grid=grid, approach=Cascade.AverageSCA(),
                                # LevelSelection(true, indices=[1]) EXPLICITLY, since 24-Aug-2026.  This test asked for
                                # LevelSelection(), i.e. an INACTIVE selection meaning every initial level -- and its
                                # approved file records five lines, the ground level alone.  It got that only because
                                # Cascade.computeSteps ignored the field and hard-wired index 1; when the field was
                                # honoured again the test computed both levels of the 2p^5 hole, ten lines, and failed.
                                # The reference is right and the request was wrong: the ground-level computation is
                                # what has always been compared here, so it is now asked for rather than obtained by
                                # accident.  No approved file is re-approved.
                                scheme=Cascade.PhotoIonizationScheme([E1], [80.0], Float64[], [Shell("2p")], Shell[],
                                                                     LevelSelection(true, indices=[1]), [0,1,2], 0., 0.),
                                initialConfigs=[Configuration("1s^2 2s^2 2p^5")] )
    println(wa)     # printing the computation is part of the test, see above
    wb = perform(wa; output=true, outputToFile=false)
    Defaults.setDefaults("print summary: close", "")
    # Restore the standard methods, as they apply to the whole session and all tests that follow
    Defaults.setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, Coulomb functions")
    # Make the comparison with approved data; anchored on the SUMMED cross sections, so that the total table
    # is exercised on the cascade path as well as in testModule_PhotoIonization.
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-Cascade-PhotonIonization-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-Cascade-PhotonIonization-new.sum"),
                                "Total photoionization cross sections, summed", 14)
    testPrint("testModule_Cascade-PhotonIonization()::", success)

    return(success)
end


"""
`TestFrames.testModule_Cascade_RadiativeRecombination(; short::Bool=true)`
    ... tests the Cascade module for the RadiativeRecombinationScheme in the approach AverageSCA, for the capture of an electron by He-like
        carbon into 2p and 4f. No approved file is needed, since all reference values come from outside of JAC: (1) the binding energy of
        2p in C^3+ from experiment, 64.49 - 8.00 = 56.49 eV, and of 4f from the hydrogenic value for Z = 4; (2) the capture cross sections
        for 4f from non-relativistic Coulomb functions with Z = 4, by a program that also reproduces the tabulated recombination
        coefficients of hydrogen; (3) the ratio 2:1 of the captures into 2p_3/2 and 2p_1/2, which fails if a partial wave is missing; and
        (4) the independence of all level energies from the sequence in which the shells are given. A success::Bool is returned.
"""
function testModule_Cascade_RadiativeRecombination(; short::Bool=true)
    success = true
    Defaults.setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, Coulomb functions")
    printstyled("\n\nTest the module  Cascade for the RadiativeRecombinationScheme ... \n", color=:cyan)
    printTest, iostream = Defaults.getDefaults("test flag/stream")
    #
    grid     = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.5e-2, rbox = 24.0)
    eV       = Defaults.convertUnits("energy: from eV to atomic", 1.0)
    maxEn    = Defaults.convertUnits("energy: from atomic", 60.0 * eV)
    runScheme(shells) = redirect_stdout(devnull) do
        scheme = Cascade.RadiativeRecombinationScheme([E1], [0,1,2,3,4], 2, maxEn, 0., 0., shells)
        perform(Cascade.Computation(Cascade.Computation(); name="RR of He-like C", nuclearModel=Nuclear.Model(6.), grid=grid, 
                                    approach=Cascade.AverageSCA(), scheme=scheme, initialConfigs=[Configuration("1s^2")]);
                output=true, outputToFile=false)
    end
    wa       = runScheme([Shell("2p"), Shell("4f")]);    wb = runScheme([Shell("4f"), Shell("2p")])
    lines    = wa[ResultKeys.PhotoRecombinationLineData].lines
    is2p(line)    = line.finalLevel.parity == Basics.minus   &&   line.photonEnergy - line.electronEnergy > 1.0
    is4f(line)    = line.photonEnergy - line.electronEnergy < 1.0
    twoJ(line)    = Basics.twice(line.finalLevel.J)
    energies      = sort(unique([line.electronEnergy  for  line in lines]))
    sigma(select, energy) = sum( [line.crossSection  for  line in lines  if  select(line) && line.electronEnergy == energy] )
    #
    # (1) Binding energies;  hydrogenic orbitals for the bare nucleus would give 4.50 a.u. for the 2p orbital.
    for  (select, reference, accuracy, sa)  in  [(is2p, 56.49 * eV, 5.0e-3, "2p"), (is4f, 0.5, 1.0e-3, "4f")],
         line  in  filter(select, lines)
        wc = line.photonEnergy - line.electronEnergy
        if  abs(wc/reference - 1.0) > accuracy
            success = false;    if printTest   info(iostream, "The binding energy of $sa is $wc instead of $reference a.u.")    end
        end
    end
    # (2) Capture into 4f [barn] at 12.68 and 47.32 eV in both gauges. The free electron moves in a Dirac-Fock-Slater potential, while
    #     exact exchange is used for 4f;  the gauges thus differ by 7 % at 47.32 eV (2.297 and 2.154 barn, converged with hp and rbox)
    #     and enclose the reference.
    for  (energy, reference, accuracy)  in  zip(energies, [64.833, 2.2767], [0.03, 0.08])
        wc = sigma(is4f, energy);    barn = 2.8002852e7
        for  cs in (wc.Coulomb * barn, wc.Babushkin * barn)
            if  abs(cs/reference - 1.0) > accuracy
                success = false
                if printTest   info(iostream, "The capture into 4f at $energy a.u. is $cs instead of $reference barn.")    end
            end
        end
    end
    # (3) Captures into 2p_3/2 and 2p_1/2
    for  energy in energies
        wc = sigma(line -> is2p(line) && twoJ(line) == 3, energy)
        wd = sigma(line -> is2p(line) && twoJ(line) == 1, energy)
        for  ratio in (wc.Coulomb/wd.Coulomb, wc.Babushkin/wd.Babushkin)
            if  abs(ratio/2 - 1.0) > 0.01
                success = false
                if printTest   info(iostream, "The ratio 2p_3/2 : 2p_1/2 at $energy a.u. is $ratio instead of 2.")    end
            end
        end
    end
    # (4) Sequence of the shells
    levelEnergies(results) = sort( [level.energy  for  mp in results[ResultKeys.GeneratedMultiplets]  for  level in mp.levels] )
    if !testCompareValues(levelEnergies(wa), levelEnergies(wb); rtol=1.0e-10)
        success = false;    if printTest   info(iostream, "The level energies depend on the sequence of the shells.")    end
    end
    testPrint("testModule_Cascade-RadiativeRecombination()::", success)

    return(success)
end


"""
`TestFrames.testModule_Cascade_ResonantIonization(; short::Bool=true)`  ... tests the Cascade module for the RESONANT
    channels of the ElectronIonizationScheme, comparing the computed data with `test-Cascade-ResonantIonization-approved.sum`.
    A success::Bool is returned.
"""
function testModule_Cascade_ResonantIonization(; short::Bool=true)
    Defaults.setDefaults("method: continuum, asymptotic Coulomb")    ### setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, pure sine")         ### setDefaults("method: normalization, pure Coulomb")
    Defaults.setDefaults("unit: energy", "eV")
    Defaults.setDefaults("print summary: open", "test-Cascade-ResonantIonization-new.sum")
    printstyled("\n\nTest the module  Cascade for the RESONANT channels of the ElectronIonizationScheme ... \n", color=:cyan)
    # Make the tests
    # Lithium-like carbon: an incident electron is CAPTURED into a doubly-excited resonance, which then sheds two
    # electrons and leaves the ion one charge state higher.  A cut-down version of examples/example-Fl.jl -- one
    # capture shell instead of two -- which brings it to ~10 s, the same order as the photo-absorption test.

    # THIS IS A SANITY TEST, NOT A TEST OF THE PHYSICS, and the distinction matters here more than usual.  What it
    # pins down is that the scheme still runs end to end, that the resonances are still FOUND and still lie at the
    # same energies, and that the strengths and branchings do not move.  It does NOT establish that the numbers are
    # right: nothing in the suite compares them against an independent source.

    # THE SHELL LISTS ARE NOT ARBITRARY.  A resonance converges to the threshold it was built on FROM BELOW, so it
    # can never autoionize into that same threshold; capture into 2s/2p while exciting 1s -> 2p closes the
    # sequential route entirely and every strength comes out zero.  The excitation list therefore spans 2p AND 3s
    # while the capture goes into 3s, so that the resonances sit on the 1s2s3s threshold and can reach 1s2s2p,
    # which still carries the K hole and autoionizes again.  A test on the closed configuration would pass just as
    # happily on a column of zeros, which is exactly the kind of check this file should not contain.

    # Both steps are exercised, the computation and the simulation, and the results are handed over IN MEMORY,
    # wrapped as JLD2.load() would return them, so that no file with a run-date in its name enters the comparison.
    grid = Radial.Grid(Radial.Grid(false); rnt = 2.0e-5, h = 5.0e-2, hp = 2.0e-2, rbox = 10.0)
    scheme = Cascade.ElectronIonizationScheme(Float64[], [Shell("1s")], [Shell("2p"), Shell("3s")], collect(0:3), 1, 0.,
                                              Basics.AbstractProcess[ResonantImpactIonization.SequentialAuger(),
                                                                     ResonantImpactIonization.SimultaneousAuger()],
                                              [Shell("3s")], 0.)
    wa   = Cascade.Computation(Cascade.Computation(); name="Resonant ionization of Li-like C", grid=grid,
                                nuclearModel=Nuclear.Model(6.), approach=Cascade.AverageSCA(), scheme=scheme,
                                initialConfigs=[Configuration("1s^2 2s")] )
    println(wa)     # printing the computation is part of the test, see testModule_Cascade_PhotonIonization
    wb = perform(wa; output=true, outputToFile=false)
    # dblAugerProbability is set to a definite 0.05 rather than left at its 0. default, so that the simultaneous
    # column carries numbers and a regression in it would be visible; the value itself is arbitrary and the
    # property's docstring says why the cascade will not choose one for you.
    property = Cascade.ResonantIonizationStrengths(1, 0., 0.05)
    wc = Cascade.Simulation(Cascade.Simulation(); name="Resonant ionization of Li-like C: Simulation",
                            computationData=Dict{String,Any}[ Dict{String,Any}("results" => wb) ],
                            property=property, settings=Cascade.SimulationSettings(false, false, 0.) )
    wd = perform(wc; output=true)
    Defaults.setDefaults("print summary: close", "")
    # Restore the standard methods, as they apply to the whole session and all tests that follow
    Defaults.setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, Coulomb functions")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-Cascade-ResonantIonization-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-Cascade-ResonantIonization-new.sum"),
                                "Resonance strengths of the resonant electron-capture channels", 22)
    testPrint("testModule_Cascade_ResonantIonization()::", success)

    return(success)
end


"""
`TestFrames.testModule_Cascade_Simulation(; short::Bool=true)`  ... tests the Cascade module for SIMULATIONS, deriving
    the properties from stored stepwise-decay data (`test/approved/test-Cascade-StepwiseDecay-data.jld`) rather than
    recomputing the cascade. A success::Bool is returned.
"""
function testModule_Cascade_Simulation(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-Cascade-Simulation-new.sum")
    printstyled("\n\nTest the module  Cascade for Simulations ... \n", color=:cyan)
    # Make the tests
    datafile = joinpath(@__DIR__, "..", "test", "approved", "test-Cascade-StepwiseDecay-data.jld")
    data = [JLD2.load(datafile)]
    name = "Simulation of the neon 1s^-1 3p decay"

    # The initial occupations moved from Cascade.SimulationSettings onto Cascade.IonDistribution itself;
    # SimulationSettings now carries only (printTree, printLongTree, initialPhotonEnergy).  The six-argument
    # form this test used no longer exists, which is one of the three reasons it had stopped running.
    wc   = Cascade.Simulation(Cascade.Simulation(), name=name,
                                property=Cascade.IonDistribution([(1, 2.0), (2, 1.0), (3, 0.5)], Configuration[]),
                                settings=Cascade.SimulationSettings(false, false, 0.), computationData=data )
    wd = perform(wc; output=true)
    Defaults.setDefaults("print summary: close", "")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-Cascade-Simulation-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-Cascade-Simulation-new.sum"), "(Final) Ion distribution for", 8)
    testPrint("testModule_Cascade-Simulation()::", success)

    return(success)
end


"""
`TestFrames.testModule_Cascade_StepwiseDecay(; short::Bool=true)`
    ... tests the Cascade module for the StepwiseDecayScheme, on the neon 1s -> 3p excited state decaying by Auger and
        radiative channels, and compares the steps that the cascade defines with
        `test-Cascade-StepwiseDecay-approved.sum`. It also produces the stored data that
        `testModule_Cascade_Simulation` reads back. A success::Bool is returned.
"""
function testModule_Cascade_StepwiseDecay(; short::Bool=true)
    Defaults.setDefaults("method: continuum, asymptotic Coulomb")    ### setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, pure sine")         ### setDefaults("method: normalization, pure Coulomb")
    Defaults.setDefaults("print summary: open", "test-Cascade-StepwiseDecay-new.sum")
    printstyled("\n\nTest the module  Cascade for the StepwiseDecayScheme ... \n", color=:cyan)
    # Make the tests
    name = "Cascade after neon 1s --> 3p excitation"
    # THE BOX WAS ENLARGED FROM 9.5 TO 57.0 a.u. ON 06-Nov-2026 and the reference re-approved with it.  The 9.5 a.u.
    # box could not support this cascade's SLOWEST Auger electron, an f_7/2 wave at 0.1 Ha, UNDER ANY NORMALIZATION
    # CONVENTION -- which is the finding, since nothing checked before and the superseded reference encoded a
    # normalization that was never trustworthy.
    #   THE ARITHMETIC THAT DECIDES IT.  That electron's wavelength is 14.05 a.u., so `Continuum.checkMatchingRadius`
    # judges the phase over an outer window of TWO wavelengths, 28.1 a.u., which must itself lie beyond the
    # centrifugal turning point of an l = 3 wave.  A box of 9.5, 14, 18, 22 or 28 a.u. cannot give that window room
    # to exist, so all five refuse and the run time barely moves between them.  57.0 a.u. is four wavelengths and is
    # the first size with room to spare.
    #   TWO CHEAPER ROUTES WERE MEASURED AND BOTH FAILED, so they are not worth retrying.  `Coulomb functions` with
    # the box kept at 9.5 a.u.:  the inner phase spreads 1.55e-01 rad against a limit of 2.00e-03 and the constant
    # varies 10.8 %, with the guard itself reporting that neither standard cause applies -- the turning point is
    # inside the box and the mesh carries 953 points per oscillation.  `Galerkin` as well, still at 9.5 a.u.:  worse,
    # 4.33e-01 rad and 94.4 %.  The convention is NOT an independent knob here;  it is the box.
    #   THE RE-APPROVAL RESTS ON CONVERGENCE, not on one wider box.  Over all 3036 numbers of the summary file, 57.0
    # against 78.0 a.u. agree to 1.14e-04 and 52.0 against 78.0 to 2.75e-04, and the region this test compares is
    # IDENTICAL between 57.0 and 78.0, so the comparison does not sit on a knife edge.  What moved against the old
    # reference is the step ENERGY WINDOWS, by about 1 eV in 30:  holding hp at 1.5e-2 while widening the box takes
    # the basis from nsL = 130 to 544, so those energies are better converged than before.
    #   THE COST IS 63 s AGAINST ABOUT 5 s, accepted by the maintainer on 06-Nov-2026, and it is intrinsic:  this
    # cascade carries a fast electron needing a fine step AND a slow one needing a wide box, so one grid must satisfy
    # both and reaches 4100 points.
    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-5, h = 5.0e-2, hp = 1.5e-2, rbox = 57.0)
    decayShells = [Shell(1,0), Shell(2,0), Shell(2,1), Shell(3,1)]
    wa   = Cascade.Computation(Cascade.Computation(); name=name, nuclearModel=Nuclear.Model(10.), grid=grid, approach=Cascade.AverageSCA(),
                                scheme=Cascade.StepwiseDecayScheme([Auger(), Radiative()], 1, Dict{Int64,Float64}(), 0, decayShells, Shell[], Shell[]),
                                initialConfigs=[Configuration("1s^1 2s^2 2p^6 3p")] )
    println(wa)
    wb = perform(wa; output=true)
    Defaults.setDefaults("print summary: close", "")
    # Restore the standard methods, as they apply to the whole session and all tests that follow
    Defaults.setDefaults("method: continuum, Galerkin")
    Defaults.setDefaults("method: normalization, Coulomb functions")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-Cascade-StepwiseDecay-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-Cascade-StepwiseDecay-new.sum"), "Steps that are defined for the curren", 20)
    testPrint("testModule_Cascade-StepwiseDecay()::", success)

    return(success)
end
