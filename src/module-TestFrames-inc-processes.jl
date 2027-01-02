
# Functions in this file cover: atomic processes.
# Alphabetical order within this file.


"""
`TestFrames.testModule_AutoIonization(; short::Bool=true)`  ... tests on module AutoIonization.
"""
function testModule_AutoIonization(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-AutoIonization-new.sum")
    printstyled("\n\nTest the module  AutoIonization  ... \n", color=:cyan)
    ### Make the tests
    # THE MESH WAS REFINED AND THE REFERENCE RE-APPROVED ON 06-Nov-2026, by the maintainer's decision.  The previous
    # grid carried hp = 1.5e-2, i.e. only 16.1 points per oscillation of the 3.36e+02 Hartree Auger electron, and
    # Continuum.checkMatchingRadius now refuses it:  no radius in the outer two wavelengths gives a settled phase.
    # The old approved rate was NOT merely unverified but wrong -- measured by refining hp alone at fixed rbox:

    #     wavelength/hp        16.1        32.3           48.5           80.8
    #     rate [a.u.]          refused     5.399878e-04   5.402065e-04   5.402100e-04

    # The rate is converged to 0.04 % from 32 points onward, so 5.4021e-04 a.u. = 2.2333e+13 1/s is the value, and
    # the superseded reference held 2.064739e+13 1/s -- 7.5 % low.  hp = 5.0e-3 is chosen rather than the cheaper
    # 7.5e-3 so that the test also clears Continuum.gridConsistency's 40-point warning and runs silently.
    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-5, h = 5.0e-2, hp = 5.0e-3, rbox = 9.5)
    wa = Atomic.Computation(Atomic.Computation(), name="xx", grid=grid, nuclearModel=Nuclear.Model(36.),
                            initialConfigs=[Configuration("1s^2 2s^2 2p"), Configuration("1s 2s^2 2p^2")],
                            finalConfigs  =[Configuration("1s^2 2s^2"), Configuration("1s^2 2p^2")],
                            processSettings = AutoIonization.Settings(AutoIonization.Settings(), calcAnisotropy=true, printBefore=true,
                                                                      lineSelection=LineSelection(true, indexPairs=[(3,1), (4,1), (5,1), (6,1)]),
                                                                      maxKappa=2) )
    wb = perform(wa)
    ###
    Defaults.setDefaults("print summary: close", "")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-AutoIonization-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-AutoIonization-new.sum"), "Auger rates and intrinsic", 10)
    testPrint("testModule_AutoIonization()::", success)
    return(success)
end


"""
`TestFrames.testModule_AutoIonization_partialWaveDivision(; short::Bool=true)`
    ... tests how an Auger amplitude DIVIDES between partial waves, which nothing else in the suite constrains.

        WHY IT IS NEEDED.  Every validation AutoIonization.amplitude has ever had SUMS over kappa -- the total
        width Gamma_a = 2 pi Sum_kappa |A|^2, the DR resonance-strength calibration, and every approved Auger
        rate.  A reweighting between partial waves that preserved the sum would pass all of them.

        THE CASE, from an independent published FAC calculation: Li-like Z = 53, the doubly-excited 1s 2s^2 2p
        J = 1- level decaying to 1s^2 2s, with the BREIT interaction in the Auger operator.  Breit is not a
        refinement here but the whole effect: the p_3/2 capture amplitude has NO rank-0 Coulomb term at all,
        since <eps p_3/2 || C^0 || 2p_1/2> vanishes, so what remains is a small exchange residue that the
        magnetic interaction dominates.  Coulomb alone gives 0.67 for this ratio and Coulomb+Breit gives 0.25 --
        a factor of 2.6, which is what makes the test sharp.

        ON THE VALUE.  The independent FAC comparison gave 0.2458.  This ratio is basis-sensitive: measured over
        radial boxes of 6, 8, 10, 12 and 16 a.u. it spans 0.2389 to 0.2569, so 0.2458 and the value asserted
        here are the same physics on different bases rather than a discrepancy.  The grid is therefore FIXED in
        this test and the tolerance is 5 %, which cannot be reached by anything except a genuine reweighting.
        A value::Bool is returned.
"""
function testModule_AutoIonization_partialWaveDivision(; short::Bool=true)
    printstyled("\n\nTest the module  AutoIonization  ... partial-wave division of the amplitude \n", color=:cyan)
    # THE MESH WAS REFINED ON 06-Nov-2026:  hp = 1.0e-2 is 13.0 points per oscillation of this 7.2478e+02 Hartree
    # Auger electron and Continuum.checkMatchingRadius refuses it.  The ratio is nearly normalization-independent,
    # as a ratio of two amplitudes at ONE energy must be, and it converges quickly -- 0.2412 at hp = 5.0e-3, then
    # 0.2413 at both 3.0e-3 and 2.0e-3.  hp = 3.0e-3 also clears the 40-point warning, so the test runs silently.
    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 3.0e-3, rbox = 6.0)
    aSet = AutoIonization.Settings(AutoIonization.Settings(); calcAnisotropy=false, printBefore=false,
                                   maxKappa=4, lineSelection=LineSelection(), operator=CoulombBreit(0.))
    wa   = Atomic.Computation(Atomic.Computation(); name="Li-like Z=53 KLL", grid=grid,
                              nuclearModel = Nuclear.Model(53.),
                              initialConfigs = [Configuration("1s 2s^2 2p")],
                              finalConfigs   = [Configuration("1s^2 2s")],
                              initialAsfSettings = AsfSettings(AsfSettings(); eeInteractionCI=CoulombBreit(0.)),
                              finalAsfSettings   = AsfSettings(AsfSettings(); eeInteractionCI=CoulombBreit(0.)),
                              processSettings = aSet )
    wb = redirect_stdout(devnull) do;  perform(wa; output=true)  end

    ratio = 0.;   found = false
    for  lines  in  values(wb)
        isa(lines, Array)  ||  continue
        for  ln  in  lines
            isdefined(ln, :partialWaves)  ||  continue
            (string(ln.initialLevel.J) == "1"  &&  string(ln.initialLevel.parity) == "-")  ||  continue
            ln.initialLevel.index == 1  ||  continue        # the 2p_1/2 level, the lower of the two J = 1-
            d = Dict{Int64,Float64}( pw.kappa => abs(pw.amplitude)  for pw in ln.partialWaves )
            if  haskey(d, -2)  &&  haskey(d, 1)  &&  d[1] != 0.
                ratio = d[-2] / d[1];    found = true
            end
        end
    end
    success = found  &&  abs(ratio - 0.2413) / 0.2413 < 0.05
    @printf("   |A(kappa=-2)/A(kappa=+1)| = %.4f   against 0.2413 on this grid (FAC: 0.2458)   %s\n",
            ratio, success ? "" : "  <-- OUTSIDE 5 %")
    testPrint("testModule_AutoIonization_partialWaveDivision()::", success)

    return(success)
end


"""
`TestFrames.testModule_CloseCoupling(; short::Bool=true)`
    ... tests on module CloseCoupling for the photoionization of Be^+, beryllium and helium in small boxes. No approved data are used: the
        two gauges must agree for Be^+, beryllium must give the same results as the individual steps by hand, helium must agree with
        published cross sections, the mixed levels of O^+ 2p^3 must be those of the mean-field computation, the pair correlation
        of Ne^+ must arise from the right configurations, and everything that cannot be taken into account must be refused. A
        success::Bool is returned.
"""
function testModule_CloseCoupling(; short::Bool=true)
    printstyled("\n\nTest the module  CloseCoupling  ... \n", color=:cyan)
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")
    box(r)          = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = r)
    approach(; kw...) = CloseCoupling.RmatrixApproach(CloseCoupling.RmatrixApproach(); kw...)
    scheme(; kw...) = CloseCoupling.PhotoIonizationScheme(CloseCoupling.PhotoIonizationScheme(); kw...)
    comp(; kw...)   = CloseCoupling.Computation(CloseCoupling.Computation(); kw...)
    run(cp)         = redirect_stdout(() -> perform(cp; output=true), devnull)
    inUnits(energies) = [ Defaults.convertUnits("energy: from atomic", en)   for  en in energies ]
    even(J) = LevelSymmetry(AngularJ64(J), Basics.plus);    odd(J) = LevelSymmetry(AngularJ64(J), Basics.minus)

    # (1) Be^+ 1s^2 2s + photon -> 1s^2 + e^-. A single electron outside of a closed core: the two gauges must agree. The final symmetries
    #     are to be found automatically, and p_3/2 must be about twice as strong as p_1/2.
    results1 = run( comp(name="Be^+", nuclearModel=Nuclear.Model(4.), grid=box(15.0), targetConfigs=[Configuration("1s^2")],
                         approach=approach(continuumEnergyCutoff=20.0),
                         scheme=scheme(initialSymmetry=even(1//2), electronEnergies=inUnits([0.3, 1.0]))) )
    for  cs in results1[CloseCoupling.PhotoIonizationScheme]
        partials = Dict(cs.partialCs);    ratio = cs.crossSection.Coulomb / cs.crossSection.Babushkin
        if  Set(keys(partials)) != Set([odd(1//2), odd(3//2)])
            success = false
            if printTest   info(iostream, "Be^+: final symmetries $(keys(partials)), expected 1/2 - and 3/2 -")   end
            continue
        end
        branching = partials[odd(3//2)].Babushkin / partials[odd(1//2)].Babushkin
        if  abs(ratio - 1.) > 0.01   ||   abs(branching - 2.) > 0.02
            success = false
            if printTest   info(iostream, "Be^+: Coulomb over Babushkin cross section $ratio, expected 1 within 1 %; ratio of p_3/2 to " *
                                          "p_1/2 $branching, expected 2 within 1 %")   end
        end
    end

    # (2) BERYLLIUM with a polarizable core and one compact orbital for each partial wave. The result must be identical to that of
    #     PhotoIonizationRmatrix with settings written by hand, which fails if a parameter is lost on the way. The energy is given twice,
    #     as electron and as photon energy.
    corePol   = CorePolarization(true, 0.5, 0.8, [Shell("1s")]);    nm = Nuclear.Model(4.);    grid = box(20.0)
    beryllium = comp(name="Be", nuclearModel=nm, grid=grid, targetConfigs=[Configuration("1s^2 2s"), Configuration("1s^2 2p")],
                     asfSettings=AsfSettings(AsfSettings(), scField=Basics.ALField(), corePolarization=corePol),
                     approach=approach(kappaList=[-1, 1, -2], continuumEnergyCutoff=1.5, compactOrbitals=1),
                     scheme=scheme(electronEnergies=inUnits([0.05])))
    results2  = run(beryllium);    targets = results2[CloseCoupling.TargetLevels];    initial = results2[CloseCoupling.InitialLevel]
    cs2       = results2[CloseCoupling.PhotoIonizationScheme][1]
    kappas    = [-1, 1, -2]
    leading   = [ level.basis.csfs[argmax(abs.(level.mc))]   for  level in targets ]
    labels    = Set( [ targets[i].basis.subshells[findlast(csf.occupation .> 0)]   for  (i, csf) in enumerate(leading) ] )
    if  labels != union( Set([Subshell(2,-1), Subshell(2,1), Subshell(2,-2)]), Set([Subshell(3,kappa)   for  kappa in kappas]) )   ||
        !issorted([level.energy   for  level in targets])
        success = false
        if printTest   info(iostream, "Be: unexpected target levels with the outer subshells $labels")   end
    end
    if  CloseCoupling.determineKappas(targets, [even(0), odd(1)]) != [-1, 1, -2, 2, -3]
        success = false
        if printTest   info(iostream, "Be: unexpected partial waves $(CloseCoupling.determineKappas(targets, [even(0), odd(1)]))")   end
    end
    settings  = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings(), kappaList=kappas, continuumEnergyCutoff=1.5,
                                                 coreExchange=true, corePolarization=corePol )
    region    = PhotoIonizationRmatrix.generateInnerRegion(targets, even(0), nm, grid, settings)
    byHand    = PhotoIonizationRmatrix.computeCrossSectionsResolved(initial, targets, odd(1), nm, grid,
                                                                    [targets[1].energy - initial.energy + 0.05], settings)[1]
    if  abs(region.eigen.values[1] - initial.energy) > 1.0e-9   ||
        abs(byHand.photonEnergy - cs2.photonEnergy) > 1.0e-9   ||   abs(cs2.electronEnergy - 0.05) > 1.0e-9   ||
        abs(byHand.crossSection.Coulomb / cs2.crossSection.Coulomb - 1.) > 1.0e-6   ||
        abs(byHand.crossSection.Babushkin / cs2.crossSection.Babushkin - 1.) > 1.0e-6
        success = false
        if printTest   info(iostream, "Be: $cs2 differs from the computation by hand, $byHand, with the initial energies " *
                                      "$(initial.energy) and $(region.eigen.values[1]) Ha")   end
    end

    # (3) HELIUM at a photon energy of 40 eV, against the published 3.181 Mb (arXiv:1008.4165, Table 1).
    electronEnergy = 40.0 / Defaults.convertUnits("energy: from atomic to eV", 1.0) - 2.903724 + 2.0
    helium    = comp(name="He", nuclearModel=Nuclear.Model(2.), grid=box(14.0), targetConfigs=[Configuration("1s")],
                     asfSettings=AsfSettings(),
                     approach=approach(kappaList=[1, -2], continuumEnergyCutoff=5.0, correlationCutoff=3.0, correlationMaxL=1),
                     scheme=scheme(electronEnergies=inUnits([electronEnergy])))
    results3  = run(helium);    cs3 = results3[CloseCoupling.PhotoIonizationScheme][1].crossSection
    if  any( abs.(28.00285 .* [cs3.Coulomb, cs3.Babushkin] ./ 3.181 .- 1.) .> 0.04 )
        success = false
        if printTest   info(iostream, "He at 40 eV: $(28.00285*cs3.Coulomb) and $(28.00285*cs3.Babushkin) Mb, expected 3.181 Mb " *
                                      "within 4 %")   end
    end

    # (4) MIXED LEVELS OF THE ION. The five levels of O^+ 2p^3 are superpositions of several jj-coupled configurations and must agree with
    #     those of the mean-field computation; without mixing, two levels with J = 3/2 are wrong by several eV. With compact orbitals, the
    #     k-th level of each symmetry must not increase, since the basis is only extended, and the core 1s^2 2s^2 must remain closed. The
    #     compact d orbital is excluded by correlationMaxL.
    oxygen    = comp(name="O", nuclearModel=Nuclear.Model(8.), grid=box(10.0), targetConfigs=[Configuration("1s^2 2s^2 2p^3")],
                     approach=approach(continuumEnergyCutoff=1.0, compactOrbitals=1, correlationMaxL=1))
    levels4   = redirect_stdout(() -> CloseCoupling.generateTargetLevels(oxygen), devnull)
    multiplet = redirect_stdout(() -> SelfConsistent.performSCF(oxygen.targetConfigs, oxygen.nuclearModel, oxygen.grid,
                                                                oxygen.asfSettings; printout=false), devnull)
    expected  = Base.sort( [level.energy   for  level in multiplet.levels] );    energies = [level.energy   for  level in levels4]
    if  length(levels4) != 5   ||   length(expected) != 5   ||   maximum(abs.(energies .- expected)) > 1.0e-7   ||
        maximum( abs2.(levels4[1].mc) ) > 0.9
        success = false
        if printTest   info(iostream, "O^+ 2p^3: target energies $energies with the coefficients $(levels4[1].mc), expected " *
                                      "$expected")   end
    end
    compact4  = CloseCoupling.includeCompactOrbitals(oxygen.approach, oxygen, levels4, [-1, 1, -2, -3])
    sameKey(la, lb) = la.J == lb.J  &&  la.parity == lb.parity  &&  la.index == lb.index
    lowered   = [ level.energy - filter(cl -> sameKey(cl, level), compact4)[1].energy   for  level in levels4 ]
    if  length(compact4) <= 5   ||   minimum(lowered) < -1.0e-9   ||
        CloseCoupling.closedSubshells(compact4) != [Subshell(1,-1), Subshell(2,-1)]   ||
        maximum( [Basics.subshell_l(sh)   for  sh in compact4[1].basis.subshells] ) != 1
        success = false
        if printTest   info(iostream, "O^+ 2p^3 with compact orbitals: $(length(compact4)) levels, lowered by $lowered Ha, core " *
                                      "$(CloseCoupling.closedSubshells(compact4))")   end
    end

    # (5) PAIR CORRELATION OF THE ION. For Ne^+ with one compact s orbital, the levels must be those of a list of configurations written by
    #     hand:  electrons are replaced in 2p only, one in both target configurations but two in 2p^5 only.
    neConfigs = [Configuration("1s^2 2s^2 2p^5"), Configuration("1s^2 2s 2p^6")]
    neon      = comp(name="Ne", nuclearModel=Nuclear.Model(10.), grid=box(8.0), targetConfigs=neConfigs,
                     approach=approach(compactOrbitals=1, correlationMaxL=0, compactShells=[Shell("2p")], ionCorrelation=neConfigs[1:1]))
    CloseCoupling.checkComputation(neon)
    levels5   = redirect_stdout(() -> CloseCoupling.generateTargetLevels(neon), devnull)
    orbitals5 = merge( CloseCoupling.generateCompactOrbitals(neon.approach, neon, levels5, [-1]), levels5[1].basis.orbitals )
    configs5  = vcat( neConfigs, Configuration.(["1s^2 2s^2 2p^4 3s", "1s^2 2s 2p^5 3s", "1s^2 2s^2 2p^3 3s^2"]) )
    byHand5   = CloseCoupling.generateLevels(CloseCoupling.relativisticConfigurations(configs5), orbitals5, neon)
    correlated  = CloseCoupling.includeCompactOrbitals(neon.approach, neon, levels5, [-1])
    neOneOnly = CloseCoupling.RmatrixApproach(neon.approach, ionCorrelation=Configuration[])
    oneOnly   = CloseCoupling.includeCompactOrbitals(neOneOnly, neon, levels5, [-1])
    if  length(correlated) != length(byHand5)   ||   length(correlated) != length(oneOnly) + 5   ||
        maximum( abs.([level.energy   for  level in correlated] .- [level.energy   for  level in byHand5]) ) > 1.0e-8   ||
        correlated[1].energy > oneOnly[1].energy - 1.0e-4
        success = false
        if printTest   info(iostream, "Ne^+ with pair correlation: $(length(correlated)) levels from $(correlated[1].energy) Ha, " *
                                      "expected $(length(byHand5)) from $(byHand5[1].energy) Ha; $(length(oneOnly)) from " *
                                      "$(oneOnly[1].energy) Ha without")   end
    end

    # (6) REFUSALS, each with the word that its message must contain. An energy below the threshold is refused as well.
    al(; kw...)     = AsfSettings(AsfSettings(); scField=Basics.ALField(), kw...)
    modified(; kw...) = CloseCoupling.Computation(beryllium; kw...)
    function closedTarget()
        cp     = comp(nuclearModel=Nuclear.Model(4.), grid=grid, targetConfigs=[Configuration("1s^2")],
                      approach=approach(compactOrbitals=1))
        levels = redirect_stdout(() -> CloseCoupling.generateTargetLevels(cp), devnull)
        return( CloseCoupling.includeCompactOrbitals(cp.approach, cp, levels, [-1]) )
    end
    cases = [ ("eeInteractionCI",   () -> CloseCoupling.checkComputation( modified(asfSettings=al(eeInteractionCI=CoulombBreit(0.))) )),
              ("qedModel",          () -> CloseCoupling.checkComputation( modified(asfSettings=al(qedModel=QedPetersburg())) )),
              ("scField",           () -> CloseCoupling.checkComputation( modified(asfSettings=AsfSettings()) )),
              ("positive ion",      () -> CloseCoupling.checkComputation( modified(nuclearModel=Nuclear.Model(3.)) )),
              ("same number",       () -> CloseCoupling.checkComputation( modified(targetConfigs=Configuration.(["1s^2", "1s"])) )),
              ("correlationCutoff", () -> CloseCoupling.checkComputation( modified(approach=approach(correlationCutoff=1.0)) )),
              ("have no effect",    () -> CloseCoupling.checkComputation(
                                              modified(approach=approach(ionCorrelation=beryllium.targetConfigs)) )),
              ("not occupied",      () -> CloseCoupling.checkComputation( modified(approach=approach(compactOrbitals=1,
                                                                                                     compactShells=[Shell("3d")])) )),
              ("does not belong",   () -> CloseCoupling.checkComputation( modified(approach=approach(compactOrbitals=1,
                                                                                                     ionCorrelation=neConfigs)) )),
              ("two electrons",     () -> CloseCoupling.includeCompactOrbitals( approach(compactOrbitals=1,
                                              ionCorrelation=beryllium.targetConfigs[1:1]), beryllium, targets[1:1], [-1] )),
              ("neither",           () -> run( modified(scheme=scheme()) )),
              ("closed core",       closedTarget) ]
    for  (word, f) in cases
        message = "";    try    f()    catch err    message = sprint(showerror, err)    end
        if  !occursin(word, message)
            success = false
            if printTest   info(iostream, "a computation that must be refused because of '$word' gave the message: $message")   end
        end
    end

    testPrint("testModule_CloseCoupling()::", success)
    return( success )
end


"""
`TestFrames.testModule_CoulombExcitation(; short::Bool=true)`  ... tests on module CoulombExcitation.
"""
function testModule_CoulombExcitation(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-CoulombExcitation-new.sum")
    printstyled("\n\nTest the module  CoulombExcitation  ... \n", color=:cyan)
    ### Make the tests
    # THIS TEST USED TO ASSERT NOTHING (rewritten 08-Aug-2026). Its body between the two markers was EMPTY, its
    # file comparison was commented out -- and pointed at the AutoIonization approved file, a copy-paste
    # artifact -- and it returned success = true unconditionally. It therefore reported a pass for a module
    # that was never exercised, in every run of the suite.

    # WHAT IS CHECKED NOW is the SCAFFOLD, not the physics: that the settings construct, copy-construct and
    # print. That is a deliberately modest bar, and it is not nothing -- three bug classes met this month would
    # have been caught by exactly these lines: a `Base.show` declared without its `io` argument while using it
    # (six methods at once in MultiPhotonTransition), a Settings field commented out while still referenced,
    # and a copy-constructor that silently fails to carry a value through. The last of those was found HERE:
    # the ionEnergies guard assigned the parameter instead of the local, so every copy-construction that did
    # not pass ionEnergies explicitly raised an UndefVarError.

    # NOT COVERED: any Coulomb-excitation amplitude, cross section or alignment parameter. When an approved
    # reference exists, it belongs here.
    success = true
    settings = CoulombExcitation.Settings()
    if  length(sprint(show, settings)) == 0     success = false;   println("** empty show for CoulombExcitation.Settings")   end
    # the copy-constructor must carry a changed value through AND leave the others intact
    newSettings = CoulombExcitation.Settings(settings; printBefore=true, zerosGL=7)
    if  !newSettings.printBefore                success = false;   println("** printBefore not carried by the copy-constructor")   end
    if  newSettings.zerosGL != 7                success = false;   println("** zerosGL not carried by the copy-constructor")       end
    if  newSettings.calcAlignment != settings.calcAlignment
                                                success = false;   println("** calcAlignment altered by an unrelated keyword")     end

    # THE PHYSICS CHECK, added 09-Aug-2026: sigma(Mi,Mf) = sigma(-Mi,-Mf), EXACTLY.

    # This is the very symmetry whose violation exposed the root-cause bug of the July work on this module --
    # computeAmplitude's magnetic term was missing the -i prefactor that RATIP's coulex_pure_matrix() applies
    # to every magnetic contribution but which Eq. (8) of Surzhykov et al., PRA 77, 042722 (2008) does not show.
    # With the factor restored the equality holds to the last bit; without it, it fails visibly. It is
    # parameter-free, needs no reference data, and is precisely the guard that would catch a reintroduction.

    # COST: about 50 s, dominated by the Z = 92 self-consistent field, not by the Coulomb-excitation quadrature
    # (verified -- shrinking the grid and halving zerosGL changed nothing). One impact energy is used.
    ceSettings = CoulombExcitation.Settings(CoulombExcitation.Settings(); ionEnergies=[100.], calcAlignment=true,
                                            printBefore=false, zerosGL=4)
    wa = Atomic.Computation(Atomic.Computation(), name="U90+ K-L Coulomb excitation",
                            grid = Radial.Grid(Radial.Grid(false), rnt=2.0e-5, h=5.0e-2, hp=1.5e-2, rbox=6.0),
                            nuclearModel = Nuclear.Model(92.),
                            initialConfigs = [Configuration("1s^2")], finalConfigs = [Configuration("1s 2p")],
                            processSettings = ceSettings )
    ceLines = perform(wa; output=true)[CoulombExcitation.Settings]
    if  length(ceLines) == 0    success = false;   println("** no Coulomb-excitation lines were computed")   end
    for  line in ceLines
        partial = Dict( (mL.Mi, mL.Mf) => mL.partialCs   for mL in line.mLines )
        for  ((Mi, Mf), cs) in partial
            mMi = AngularM64(-Basics.twice(Mi)//2);    mMf = AngularM64(-Basics.twice(Mf)//2)
            if  haskey(partial, (mMi, mMf))  &&  cs != 0.
                if  abs(partial[(mMi, mMf)] - cs) / abs(cs) > 1.0e-10
                    success = false
                    println("** sigma(Mi,Mf) != sigma(-Mi,-Mf) for ($Mi,$Mf): " *
                            "$(cs) vs $(partial[(mMi, mMf)]) -- the magnetic-term phase is the first suspect")
                end
            end
        end
    end
    ###
    Defaults.setDefaults("print summary: close", "")
    printTest, iostream = Defaults.getDefaults("test flag/stream")
    println(iostream, "CoulombExcitation: scaffold checks plus the exact sigma(Mi,Mf) = sigma(-Mi,-Mf) symmetry; " *
                      "no cross section is compared against approved data.")
    testPrint("testModule_CoulombExcitation()::", success)
    return(success)
end


"""
`TestFrames.testModule_DielectronicRecombination(; short::Bool=true)`  ... tests on module DielectronicRecombination.
"""
function testModule_DielectronicRecombination(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-DielectronicRecombination-new.sum")
    printstyled("\n\nTest the module  DielectronicRecombination  ... \n", color=:cyan)
    ### Make the tests
    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-5, h = 5.0e-2, hp = 2.0e-2, rbox = 7.0)
    wa = Atomic.Computation(Atomic.Computation(), name="xx", grid=grid,
                            nuclearModel=Nuclear.Model(26.),
                            initialConfigs=[Configuration("1s^2 2s"), Configuration("1s^2 2p")],
                            intermediateConfigs=[Configuration("1s 2s^2 2p"), Configuration("1s 2s 2p^2") ],
                            finalConfigs  =[Configuration("1s^2 2s^2"), Configuration("1s^2 2s 2p") ],
                            processSettings=DielectronicRecombination.Settings(DielectronicRecombination.Settings(), multipoles=[E1, M1], gauges=[UseCoulomb, UseBabushkin],
                                                                  pathwaySelection=PathwaySelection(true, indexTriples=[(1,1,0)]) )
)
    wb = perform(wa)
    ###
    Defaults.setDefaults("print summary: close", "")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-DielectronicRecombination-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-DielectronicRecombination-new.sum"),
                            "Total Auger rates", 7)
    testPrint("testModule_DielectronicRecombination()::", success)
    return(success)
end


"""
`TestFrames.testModule_DoubleAutoIonization(; short::Bool=true)`
    ... tests the double-Auger decay of Be-like carbon, 1s 2s^2 2p ^1P_1 --> 1s^2. (1) The rate and the rate for a single electron are
        compared with the values of 30-Dec-2026; the latter agreed within 5.0e-4 with module AutoIonization for the same orbitals in B-like
        carbon and neon. (2) The rates for the energy sharings (epsilon1, epsilon2) and (epsilon2, epsilon1) must agree, although both
        electrons are treated differently, and (3) so must those for all substates M of the initial level. (4) Settings that are not
        supported and a decay in two steps must be refused. The number of partial waves is too small for a converged rate. A
        success::Bool is returned.
"""
function testModule_DoubleAutoIonization(; short::Bool=true)
    printstyled("\n\nTest the module  DoubleAutoIonization  ... \n", color=:cyan)
    nm   = Nuclear.Model(6.);    initialConfigs = [Configuration("1s 2s^2 2p"), Configuration("1s 2p^3")]
    grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 10.0);    finalConfigs = [Configuration("1s^2")]
    potential, initial, final = redirect_stdout(devnull) do
        wa = SelfConsistent.performSCF(finalConfigs, nm, grid, AsfSettings())
        wb = SelfConsistent.performSCF(initialConfigs, nm, grid, AsfSettings())
        ( Basics.add(Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, wa.levels[1])), wb, wa )
    end
    # The second level with J = 1 and odd parity is the ^1P_1 level of 1s 2s^2 2p
    index    = [level.index  for level in initial.levels  if level.J == AngularJ64(1)  &&  level.parity == Basics.minus][2]
    settings = DoubleAutoIonization.Settings(DoubleAutoIonization.Settings(); potential=potential, NoEnergySharings=2, maxKappa=2,
                                             lineSelection=LineSelection(true, indexPairs=[(index,1)]))
    #
    # (1) Rates in comparison with previous values
    line = redirect_stdout(devnull) do
        perform( Atomic.Computation(Atomic.Computation(), name="Double Auger", grid=grid, nuclearModel=nm, initialConfigs=initialConfigs,
                                    finalConfigs=finalConfigs, processSettings=settings); output=true )[DoubleAutoIonization.Settings][1]
    end
    println("   total rate $(line.totalRate) a.u.,   rate for a single electron $(line.singleRate) a.u.")
    success = abs(line.totalRate / 1.0039413e-5 - 1.0) < 1.0e-3  &&  abs(line.singleRate / 2.0763008e-3 - 1.0) < 1.0e-3
    #
    # (2), (3) Exchanged energies, and the substates M = 0, 1 of the initial level
    ws          = DoubleAutoIonization.Workspace(DoubleAutoIonization.activeSubshells(final, initial), potential, nm, grid, 5)
    iLevel      = DoubleAutoIonization.modelLevels(ws, initial)[index];    fLevel = DoubleAutoIonization.modelLevels(ws, final)[1]
    occupations = DoubleAutoIonization.intermediateOccupations(ws, DoubleAutoIonization.shellNumbers(initial),
                                                               DoubleAutoIonization.shellNumbers(final))
    epsilon1    = line.sharings[1].epsilon1;    epsilon2 = line.sharings[1].epsilon2
    rate(e1, e2, twoM) = sum(ch.rate  for ch in DoubleAutoIonization.computeSharing(ws, occupations, iLevel, fLevel, e1, e2, 1; twoM=twoM))
    rates       = [rate(epsilon1, epsilon2, 2), rate(epsilon2, epsilon1, 2), rate(epsilon1, epsilon2, 0)]
    println("   differential rates for both orders of the sharing and for M = 0:  $rates")
    success     = success  &&  abs(rates[2] / rates[1] - 1.0) < 1.0e-5  &&  abs(rates[3] / rates[1] - 1.0) < 1.0e-3
    #
    # (4) Refusals
    function isRefused(f, text)
        try    f()    catch err    return( err isa ErrorException  &&  occursin(text, err.msg) )    end
        return( false )
    end
    check(; args...) = DoubleAutoIonization.checkSettings(DoubleAutoIonization.Settings(settings; args...), grid)
    # With a lower energy of the final level, the levels 1s^2 2l are not bound any more, and the decay can proceed via them.
    lower    = DoubleAutoIonization.ModelLevel(fLevel.twoJ, fLevel.parity, fLevel.energy - 5.0, fLevel.states)
    refusals = [ isRefused(() -> DoubleAutoIonization.Settings(settings; green=1), "green"),
                 isRefused(() -> DoubleAutoIonization.Settings(settings; continuumExchange=true), "continuumExchange"),
                 isRefused(() -> check(potential=Radial.Potential()), "potential is required"),
                 isRefused(() -> check(operator=CoulombBreit(0.)), "CoulombInteraction"),
                 isRefused(() -> check(maxKappa=0), "maxKappa"),
                 isRefused(() -> DoubleAutoIonization.checkIntermediateLevels(ws, occupations, iLevel, lower), "two steps") ]
    println("   refused settings:  $refusals")
    success  = success  &&  all(refusals)  &&  isnothing( DoubleAutoIonization.checkIntermediateLevels(ws, occupations, iLevel, fLevel) )
    testPrint("testModule_DoubleAutoIonization()::", success)
    return( success )
end


"""
`TestFrames.testModule_ElectronCapture(; short::Bool=true)`  ... tests on module ElectronCapture; a success::Bool is returned.
"""
function testModule_ElectronCapture(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-ElectronCapture-new.sum")
    printstyled("\n\nTest the module  ElectronCapture  ... \n", color=:cyan)
    # Two EXACT statements, so neither needs a stored reference and neither can drift.

    # (1) DETAILED BALANCE.  The capture is the time reverse of an Auger transition, so the rate this module
    #     computes and the rate AutoIonization computes for the REVERSED pair must satisfy
    #         P_cap(0 -> d) = (2J_d + 1) / (2 (2J_0 + 1)) * P_A(d -> 0)
    #     level by level (Fritzsche, Kabachnik & Surzhykov, PRA 78, 032703 (2008), Eq. 3).  This is the strongest
    #     check available here because it ties TWO modules together: it fails if either normalization is wrong,
    #     and it is what caught a missing (2J_d+1) on 02-Sep-2026.

    # (2) THE ALIGNMENT SELECTION RULES.  A_k0 exists only for EVEN k with k <= 2J_d, and not at all for J_d < 1.
    #     An unpolarized electron on an unpolarized ion can ALIGN the resonance but never ORIENT it.
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")
    grid     = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 12.0)
    ionConf  = [Configuration("1s")]
    resConfs = [Configuration("2s^2"), Configuration("2s 2p")]
    wcap = redirect_stdout(devnull) do
        perform( Atomic.Computation(Atomic.Computation(); name = "capture", grid = grid, nuclearModel = Nuclear.Model(6.),
                 initialConfigs = ionConf, finalConfigs = resConfs,
                 processSettings = ElectronCapture.Settings(ElectronCapture.Settings(); maxKappa = 4,
                                                            calcAlignment = true) ); output = true )
    end
    waug = redirect_stdout(devnull) do
        perform( Atomic.Computation(Atomic.Computation(); name = "Auger", grid = grid, nuclearModel = Nuclear.Model(6.),
                 initialConfigs = resConfs, finalConfigs = ionConf,
                 processSettings = AutoIonization.Settings(AutoIonization.Settings(); maxKappa = 4) ); output = true )
    end
    capLines = wcap[ElectronCapture.Settings];    augLines = waug[AutoIonization.Settings]
    if  length(capLines) == 0
        success = false
        if printTest   info(iostream, "no electron-capture line was built at all")   end
    end

    # (1) detailed balance, on every pair that both computations share
    nChecked = 0
    for  cl in capLines,  al in augLines
        if  cl.initialLevel.index != al.finalLevel.index  ||  cl.finalLevel.index != al.initialLevel.index   continue   end
        if  al.totalRate <= 0.                                                                               continue   end
        expected = (Basics.twice(cl.finalLevel.J) + 1) / (2 * (Basics.twice(cl.initialLevel.J) + 1))
        ratio    = (cl.totalRate / al.totalRate) / expected
        nChecked = nChecked + 1
        if  abs(ratio - 1.0) > 1.0e-8
            success = false
            if printTest   info(iostream, "detailed balance fails for d = $(cl.finalLevel.index): P_cap/P_A = " *
                                          "$(cl.totalRate/al.totalRate) against an expected $expected")   end
        end
    end
    if  nChecked == 0
        success = false
        if printTest   info(iostream, "no capture/Auger pair could be matched, so detailed balance was never tested")   end
    end

    # (2) the alignment selection rules, and that an aligned case actually occurs
    sawAligned = false
    for  cl in capLines
        Jd = Basics.twice(cl.finalLevel.J) / 2.0
        if      Jd < 1.0  &&  length(cl.alignment) != 0
            success = false
            if printTest   info(iostream, "the J_d = $Jd resonance carries $(length(cl.alignment)) alignment " *
                                          "parameters, but a level with J_d < 1 cannot be aligned")   end
        elseif  Jd >= 1.0
            if  length(cl.alignment) != Int(floor(Jd))
                success = false
                if printTest   info(iostream, "the J_d = $Jd resonance carries $(length(cl.alignment)) alignment " *
                                              "parameters; the even ranks k <= 2J_d give $(Int(floor(Jd)))")   end
            end
            if  any(a -> !isfinite(a), cl.alignment)
                success = false
                if printTest   info(iostream, "a non-finite alignment parameter for d = $(cl.finalLevel.index)")   end
            end
            if  length(cl.alignment) > 0  &&  cl.alignment[1] != 0.    sawAligned = true    end
        end
    end
    if  !sawAligned
        success = false
        if printTest   info(iostream, "no resonance came out aligned, so the selection-rule checks above are vacuous")   end
    end

    println(iostream, "ElectronCapture: detailed balance against AutoIonization for the reversed pair, " *
                      "P_cap/P_A = (2J_d+1)/(2(2J_0+1)), on $nChecked pairs; and the alignment parameters exist " *
                      "only for even k <= 2J_d. No approved data is used.")
    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_ElectronCapture()::", success)
    return( success )
end


"""
`TestFrames.testModule_GeneralizedOscillatorStrength(; short::Bool=true)`  ... tests on module
    GeneralizedOscillatorStrength; a success::Bool is returned.
"""
function testModule_GeneralizedOscillatorStrength(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-GeneralizedOscillatorStrength-new.sum")
    printstyled("\n\nTest the module  GeneralizedOscillatorStrength  ... \n", color=:cyan)
    # A SANITY test, deliberately not a comparison against a stored .sum.  Both checks below are absolute --
    # one against a closed-form result and one against a statistical weight -- so neither can pass on a stale
    # reference, which is the failure mode a file comparison cannot rule out.  Atomic hydrogen is used because
    # Inokuti (1971) gives its GOS in closed form, Eq. (4.2):  f_2p(q) = 2^13 3^-9 [1 + (4/9) q]^-6.
    # Basics.NuclearField() is essential rather than a detail: with the default DFS field a ONE-electron system
    # acquires a spurious self-interaction, and the initial and final orbitals then solve different one-body
    # operators.  See examples/example-Dw.jl, branch a, for the full acceptance test this is cut down from.
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")
    f2pExact(q) = 2.0^13 * 3.0^-9 * (1 + (4/9)*q)^-6
    grid   = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 1.2e-1, hp = 3.0e-2, rbox = 30.0)
    Defaults.setDefaults("standard grid", grid)
    nModel = Nuclear.Model(1., UniformNucleus(), 1., 0.8783, AngularJ64(1//2), 2.7928473, 0.0, 0.0)
    asfH   = AsfSettings(AsfSettings(); scField = Basics.NuclearField())
    Ks     = [1.0]
    gosSettings = GeneralizedOscillatorStrength.Settings(GeneralizedOscillatorStrength.Settings();
                      qValues = Ks, calcOpticalLimit = false, printBefore = false)
    wa = Atomic.Computation(Atomic.Computation(), name="GOS sanity: H 1s -> 2p", grid=grid, nuclearModel=nModel,
             initialConfigs = [Configuration("1s")],   initialAsfSettings = asfH,
             finalConfigs   = [Configuration("2p")],   finalAsfSettings   = asfH,
             processSettings = gosSettings)
    lines = perform(wa; output=true)[GeneralizedOscillatorStrength.Settings]

    f2p = zeros(length(Ks));    fsSplit = Dict{String,Vector{Float64}}()
    for  line in lines
        f2p .+= line.gosValues
        fsSplit[string(LevelSymmetry(line.finalLevel.J, line.finalLevel.parity))] = line.gosValues
    end
    # (1) the summed GOS against the closed form; 2e-5 is reached, and 1e-3 leaves room for the grid
    ratio = f2p[1] / f2pExact(Ks[1]^2)
    if  abs(ratio - 1.0) > 1.0e-3
        success = false
        if printTest   info(iostream, "f_2p(q=1) = $(f2p[1]) against the exact $(f2pExact(Ks[1]^2)), ratio $ratio")   end
    end
    # (2) the two spin-orbit partners carry the GOS in the ratio of their statistical weights.  That ratio is
    #     2 only in the NON-RELATIVISTIC limit -- 2p_1/2 and 2p_3/2 are different radial functions -- so the
    #     measured 1.999967 is not an error but the O((alpha Z)^2) = 5e-5 correction at Z = 1.  The tolerance is
    #     set at 1e-3, which still catches what this check is for: a module that mishandled the fine-structure
    #     sum would be wrong by a FACTOR, not by two parts in 1e5, and would look perfectly healthy otherwise.
    if  haskey(fsSplit, "3/2 -")  &&  haskey(fsSplit, "1/2 -")
        wRatio = fsSplit["3/2 -"][1] / fsSplit["1/2 -"][1]
        if  abs(wRatio - 2.0) > 1.0e-3
            success = false
            if printTest   info(iostream, "f(2p_3/2)/f(2p_1/2) = $wRatio, must be 2 by statistical weight")   end
        end
    else
        success = false
        if printTest   info(iostream, "the two 2p levels were not both returned: $(keys(fsSplit))")   end
    end

    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_GeneralizedOscillatorStrength()::", success)
    return(success)
end


"""
`TestFrames.testModule_HighHarmonics(; short::Bool=true)`
    ... tests module HighHarmonics on a small, cheap, REAL hydrogen-like krypton (Ip = 14 eV) 1s SCF, the
        same test case as examples/example-Ih.jl: (i)-(iv) each of the four explicit guards `perform()` raises
        for a setting the module's no-saddle-point collapse does not actually support (multipoles != [E1],
        gauges != [UseCoulomb], volkov != PlaneWaveVolkov, epsilon != 0) must raise an `ErrorException` rather
        than run silently past it; (v) the decidable, literature-free half-cycle antisymmetry v(t+T/2) = -v(t)
        (linear polarization, a parity-eigenstate bound orbital), checked at one (t, t+T/2) pair with loose
        quadrature tolerances to keep this cheap -- the same fact example-Ih.jl/Ii.jl/Ij.jl already check at
        four pairs each; (vi) `Settings.tauLookback` -- an explicit `Inf` must give v(t) BYTE-IDENTICAL to
        the (also `Inf`) default, and a deliberately restrictive 1-cycle lookback must give a DIFFERENT but
        still close value at this cheap, mid-pulse point. A success::Bool is returned.
"""
function testModule_HighHarmonics(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-HighHarmonics-new.sum")
    printstyled("\n\nTest the module  HighHarmonics  ... the four explicit guards and the half-cycle antisymmetry \n", color=:cyan)
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")

    Ip_au = 14.0 / Defaults.convertUnits("energy: from atomic to eV", 1.0);   Zeff = sqrt(2*Ip_au)
    nm    = Nuclear.Model(Zeff, Nuclear.PointNucleus())
    grid  = Basics.recommendedGrid([Configuration("1s")], nm; printout=false)
    wa    = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV, HighHarmonics suite test",
                      grid=grid, nuclearModel=nm, configs=[Configuration("1s")],
                      asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mp    = redirect_stdout(devnull) do;   perform(wa; output=true)[ResultKeys.Multiplet]   end
    orb   = mp.levels[1].basis.orbitals[Subshell("1s_1/2")]

    omega = 0.057
    iAu   = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 1.0e13)
    beam  = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu, omega), omega, 0.0)
    env   = Pulse.SinSquaredEnvelope(4)

    # (i)-(iv) THE FOUR EXPLICIT GUARDS, closed 09-Dec-2026: a setting perform() cannot honour must raise,
    #          not run silently past it (a silently ignored setting is a defect).
    function raisesErrorException(set::HighHarmonics.Settings)
        comp = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), nm, grid, orb, beam, env, set)
        try
            HighHarmonics.perform(comp);   return( false )
        catch e
            return( e isa ErrorException )
        end
    end
    guardCases = ( ("multipoles", HighHarmonics.Settings(HighHarmonics.Settings(); multipoles=[Basics.M1],            times=[1.0])),
                   ("gauges",     HighHarmonics.Settings(HighHarmonics.Settings(); gauges=[Basics.UseBabushkin],      times=[1.0])),
                   ("volkov",     HighHarmonics.Settings(HighHarmonics.Settings(); volkov=Volkov.CoulombVolkov(1.0),  times=[1.0])),
                   ("epsilon",    HighHarmonics.Settings(HighHarmonics.Settings(); epsilon=0.5,                      times=[1.0])) )
    okGuards = true
    for  (label, set) in guardCases
        ok = raisesErrorException(set)
        ok  ||  ( if printTest   info(iostream, "HighHarmonics: the $(label) guard did not raise ErrorException")   end )
        okGuards = okGuards && ok
    end
    okGuards  ||  (success = false)
    @printf("   (i-iv) the four explicit guards (multipoles/gauges/volkov/epsilon) each raise    %s\n", okGuards ? "OK" : "FAILED")

    # (v) THE HALF-CYCLE ANTISYMMETRY v(t+T/2) = -v(t), one pair only and loose tolerances, to keep this cheap;
    #     see example-Ih.jl's own header comment for why a 3-17 % residual on a short pulse is expected, not a defect.
    Tcycle = 2*pi/omega;   Tp = 2*pi*4/omega;   t1 = 0.48*Tp
    set5   = HighHarmonics.Settings(HighHarmonics.Settings(); times=[t1, t1+Tcycle/2], pMax=12.0,
                      radialTolerance=1.0e-3, tauTolerance=1.0e-2)
    comp5  = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), nm, grid, orb, beam, env, set5)
    v      = HighHarmonics.perform(comp5)
    resid  = abs(v[1]+v[2]) / abs(v[1])
    okV    = resid < 0.25
    okV  ||  (success = false)
    okV  ||  ( if printTest   info(iostream, "HighHarmonics: half-cycle residual = $resid, expected below 0.25")   end )
    @printf("   (v) half-cycle antisymmetry v(t+T/2) = -v(t), one pair, loose tolerance    %s\n", okV ? "OK" : "FAILED")

    # (vi) Settings.tauLookback, added 12-Dec-2026 (challenges-list item S48's lookback-window mitigation),
    #      reusing (v)'s own cheap orbital/beam/envelope at t1 alone (mid-pulse, away from the pulse's own
    #      end, where this module's docstring measures the mitigation as converging). Two things, neither of
    #      which "it merely ran" would catch: (a) at the default tauLookback=Inf, max(t0,t-Inf)=t0 EXACTLY,
    #      so an explicit tauLookback=Inf must give v(t) BYTE-IDENTICAL to the plain default -- a setting a
    #      caller never touched must not silently change anything; (b) a deliberately restrictive
    #      tauLookback=1 cycle must give a DIFFERENT, but still CLOSE (here <5%, looser than the module
    #      docstring's own <1% at t=400 since t1 here sits at a different fraction of the pulse), value --
    #      proving the field has a real numerical effect rather than being silently ignored (a silently
    #      ignored setting is a defect), while confirming it stays physically sane at a cheap, mid-pulse point.
    set6Default  = HighHarmonics.Settings(set5; times=[t1])
    set6Explicit = HighHarmonics.Settings(set6Default; tauLookback=Inf)
    set6Short    = HighHarmonics.Settings(set6Default; tauLookback=Tcycle)
    comp6Default  = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), nm, grid, orb, beam, env, set6Default)
    comp6Explicit = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), nm, grid, orb, beam, env, set6Explicit)
    comp6Short    = HighHarmonics.Computation(HighHarmonics.HighHarmonicGenerationScheme(), nm, grid, orb, beam, env, set6Short)
    v6Default = HighHarmonics.perform(comp6Default)
    v6Explicit = HighHarmonics.perform(comp6Explicit)
    v6Short    = HighHarmonics.perform(comp6Short)
    okVIa = v6Default == v6Explicit
    okVIb = v6Short != v6Default  &&  abs(v6Short[1]-v6Default[1])/abs(v6Default[1]) < 0.05
    okVI  = okVIa && okVIb
    okVI  ||  (success = false)
    okVI  ||  ( if printTest   info(iostream, "HighHarmonics: tauLookback check failed, default=$v6Default " *
                                               "explicitInf=$v6Explicit short=$v6Short")   end )
    @printf("   (vi) tauLookback: default byte-identical to explicit Inf, 1-cycle differs but stays close    %s\n", okVI ? "OK" : "FAILED")

    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_HighHarmonics()::", success)
    return(success)
end


"""
`TestFrames.testModule_HyperfineInduced(; short::Bool=true)`  ... tests on module HyperfineInduced.
"""
function testModule_HyperfineInduced(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-HyperfineInduced-new.sum")
    printstyled("\n\nTest the module  HyperfineInduced  ... \n", color=:cyan)
    ### Make the tests
    # NUCLEAR HYPERFINE MIXING in H-like 229Th89+ -- deliberately the smallest system that exercises the whole
    # chain: two nuclear states in one hyperfine basis, the mixing that follows, both terms of the amplitude
    # (nuclear radiation and the borrowed electronic one), and the level lifetimes. One electron, one electronic
    # level, four hyperfine levels, five lines -- it runs in seconds.

    # Basics.NuclearField() rather than the default DFS: a DFS potential self-interacts badly on a one-electron
    # system (H 1s comes out at -0.194 instead of -0.5 a.u.) and would corrupt exactly the hyperfine matrix
    # elements under test.
    elemM = Nuclear.reducedTransitionAmplitude(M1, 0.008, 229, AngularJ64(3//2))
    gsTh  = Nuclear.Isomer(Nuclear.Isomer(); spinI = AngularJ64(5//2), parity = Basics.plus, energy = 0.0,
                           mu =  0.360, multipoleM = [M1], elementM = [elemM])
    isTh  = Nuclear.Isomer(Nuclear.Isomer(); spinI = AngularJ64(3//2), parity = Basics.plus, energy = 8.356,
                           mu = -0.378, multipoleM = [M1], elementM = [elemM])
    asfTh = AsfSettings(AsfSettings(); scField = Basics.NuclearField())
    grid  = Radial.Grid(Radial.Grid(false), rnt = 1.0e-7, h = 3.0e-2, hp = 1.0e-2, rbox = 6.0)
    wa = Atomic.Computation(Atomic.Computation(), name="xx", grid=grid,
                            nuclearModel   = Nuclear.Model(90.0, FermiNucleus()),
                            initialConfigs = [Configuration("1s")],
                            finalConfigs   = [Configuration("1s")],
                            initialAsfSettings = asfTh, finalAsfSettings = asfTh,
                            processSettings = HyperfineInduced.Settings(HyperfineInduced.Settings();
                                multipoles = [M1], hfMultipoles = [M1], gauges = [UseCoulomb],
                                isomers = Nuclear.Isomer[gsTh, isTh], calcOverview = false,
                                lineSelection = LineSelection(), printBefore = false, calcLifetimes = true ) )
    wb = perform(wa)
    ###
    Defaults.setDefaults("print summary: close", "")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-HyperfineInduced-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-HyperfineInduced-new.sum"),
                                "Hyperfine-induced transition rates", 11)
    # THE RELATIVE PHASE OF THE NUCLEAR AND ELECTRONIC PART, tested without any reference value. The total angular momentum F = I + J
    # cannot connect two levels with different F, so that the recoupled reduced matrix elements of I and J must cancel for F_a != F_b,
    # and must add up to sqrt(F(F+1)(2F+1)) otherwise. A wrong phase of either recoupling function violates this at once.
    printTest, iostream = Defaults.getDefaults("test flag/stream")
    reduced(j) = sqrt( Float64(j*(j+1)*(2j+1)) )
    for  spinI in (1//2, 3//2, 5//2, 7//2, 1//1, 3//1),   J in (1//2, 1//1, 3//2, 2//1, 5//2)
        for  Fa in abs(spinI-J):(spinI+J),   Fb in abs(spinI-J):(spinI+J)
            if  abs(Fa-Fb) > 1   ||   Fa + Fb < 1     continue    end
            aI = AngularJ64(spinI);    aJ = AngularJ64(J)
            wx = Hfs.recouplingElectronicOperator(aI, aJ, AngularJ64(Fa), aJ, AngularJ64(Fb), 1) * reduced(J) +
                 Hfs.recouplingNuclearOperator(aJ, aI, AngularJ64(Fa), aI, AngularJ64(Fb), 1)    * reduced(spinI)
            if  abs(wx - (Fa == Fb  ?  reduced(Fa)  :  0.)) > 1.0e-10
                success = false
                if printTest   info(iostream, "<F_a||I+J||F_b> = $wx is wrong for I = $spinI, J = $J, F_a = $Fa, F_b = $Fb")   end
            end
        end
    end
    testPrint("testModule_HyperfineInduced()::", success)
    return(success)
end


"""
`TestFrames.testModule_ImpactExcitation(; short::Bool=true)`  ... tests on module ImpactExcitation; a
    success::Bool is returned.
"""
function testModule_ImpactExcitation(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-ImpactExcitation-new.sum")
    printstyled("\n\nTest the module  ImpactExcitation  ... \n", color=:cyan)
    # THE SYSTEM IS H-LIKE C5+, and the choice is deliberate. The survey of 04-Aug-2026 found this module solid
    # for compact, highly charged ions -- C5+ and C V reproduce the analytic Bethe limit to 0.5-0.7 % -- and
    # questionable for near-neutral ones, where Mg II misses it by 45 %. A test belongs where the module is known
    # to work; the Mg II shortfall is a separate open question and must NOT be wired into the suite, or the test
    # would fail for a reason that is not its business.

    # NOTHING BELOW IS COMPARED WITH A STORED NUMBER. Both statements are exact.
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")
    grid = Radial.Grid(Radial.Grid(false); rnt = 2.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 12.0)
    nm   = Nuclear.Model(6.)
    asf  = AsfSettings(AsfSettings(); scField = Basics.NuclearField())

    function collisionStrengths(iConf::Configuration, fConf::Configuration, energy::Float64)
        ieS = ImpactExcitation.Settings(ImpactExcitation.Settings(); electronEnergies = [energy],
                                       calcRateCoefficient = false, maxKappa = 5, printBefore = false)
        wa  = Atomic.Computation(Atomic.Computation(), name = "C5+", grid = grid, nuclearModel = nm,
                  initialConfigs = [iConf], initialAsfSettings = asf,
                  finalConfigs   = [fConf], finalAsfSettings   = asf, processSettings = ieS)
        return( redirect_stdout(devnull) do;  perform(wa; output = true)[ImpactExcitation.Settings]  end )
    end

    # (1) Omega(i -> f) = Omega(f -> i), EXACTLY. The collision strength is symmetric under exchange of the two
    #     states by detailed balance, while the CROSS SECTION is not -- sigma carries the statistical weight and
    #     the incident momentum, so the two directions differ by a factor of about 4 here. That is what makes this
    #     a real test rather than a tautology: the same amplitudes enter both runs, but the bookkeeping around
    #     them -- weights, momenta, which electron is incident -- is different and must cancel exactly.
    #     THE COMPARISON MUST BE AT THE SAME COLLISION, not at the same incident energy: the de-excitation starts
    #     where the excitation ended, so E_in(reverse) = E_out(forward), channel by channel.
    fwd = collisionStrengths(Configuration("1s"), Configuration("2p"), 500.)
    for  l  in  fwd
        eBack = Defaults.convertUnits("energy: from atomic to eV", l.finalElectronEnergy)
        rev   = collisionStrengths(Configuration("2p"), Configuration("1s"), eBack)
        # pick the reverse line whose initial J matches this forward line's final J
        wa = filter(x -> x.initialLevel.J == l.finalLevel.J, rev)
        if  length(wa) == 0
            success = false
            if printTest   info(iostream, "ImpactExcitation: no reverse line for J = $(l.finalLevel.J)")   end
            continue
        end
        if  abs( wa[1].collisionStrength / l.collisionStrength - 1.0 ) > 1.0e-3
            success = false
            if printTest   info(iostream, "ImpactExcitation: Omega(i->f) = $(l.collisionStrength) against " *
                                          "Omega(f->i) = $(wa[1].collisionStrength) for J = $(l.finalLevel.J)")  end
        end
    end

    # (2) THE FINE-STRUCTURE RATIO, free from the same runs. For 1s -> 2p the two spin-orbit partners are
    #     populated in the ratio of their statistical weights, Omega(2p_3/2)/Omega(2p_1/2) = 2, exactly in the
    #     non-relativistic limit; the residue is the O((alpha Z)^2) correction, which at Z = 6 is small. A wrong
    #     angular factor or a mis-assigned kappa breaks this while leaving the sum of the two unchanged, so it
    #     sees what a check on the total cannot.
    o12 = 0.;   o32 = 0.
    for  l  in  fwd
        if      Basics.twice(l.finalLevel.J) == 1    o12 = l.collisionStrength
        elseif  Basics.twice(l.finalLevel.J) == 3    o32 = l.collisionStrength     end
    end
    if  o12 == 0.  ||  o32 == 0.
        success = false
        if printTest   info(iostream, "ImpactExcitation: the 2p_1/2 or 2p_3/2 channel is missing")   end
    elseif  abs( o32/o12 - 2.0 ) > 2.0e-2
        success = false
        if printTest   info(iostream, "ImpactExcitation: Omega(2p_3/2)/Omega(2p_1/2) = $(o32/o12), not 2")   end
    end

    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_ImpactExcitation()::", success)
    return( success )
end


"""
`TestFrames.testModule_MultiPhotonIonization(; short::Bool=true)`  ... tests on module MultiPhotonIonization;
    a success::Bool is returned.
"""
function testModule_MultiPhotonIonization(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-MultiPhotonIonization-new.sum")
    printstyled("\n\nTest the module  MultiPhotonIonization  ... \n", color=:cyan)
    # WHAT IS **NOT** ASSERTED HERE, and the reason belongs in the file rather than in a list: GAUGE EQUALITY.
    # For a one-photon amplitude the length and velocity forms agree at the physical photon energy and that makes
    # a powerful test (see testModule_PhotoIonization). A SECOND-ORDER amplitude is different: every intermediate
    # step is evaluated OFF SHELL -- the operator carries the driving frequency omega, not the level difference --
    # and the two forms are then equivalent only through CLOSURE over a COMPLETE intermediate set. This module
    # sums bound states, so the set is incomplete and the gauges are EXPECTED to differ, by a lot. Asserting their
    # equality here would produce a test that fails for a correct code.

    # The three statements below hold regardless of that, and none needs a stored reference.
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")

    function setup(Z::Float64)
        # everything scales as 1/Z, so the grids are scaled copies and the Z-law below is exact, not approximate
        grid = Radial.Grid(Radial.Grid(false); rnt = 2.0e-6/Z, h = 5.0e-2, hp = 1.0e-2/Z, rbox = 90.0/Z)
        nm   = Nuclear.Model(Z, Nuclear.PointNucleus(), 0., 0., AngularJ64(0), 0., 0., 0.)
        prim = Bsplines.generatePrimitives(grid)
        shs  = Subshell[]
        for  n = 1:8
            push!(shs, Subshell(n,-1))
            if n >= 2   push!(shs, Subshell(n,1));   push!(shs, Subshell(n,-2))   end
            if n >= 3   push!(shs, Subshell(n,2));   push!(shs, Subshell(n,-3))   end
        end
        orbs = redirect_stdout(devnull) do;  Bsplines.generateOrbitalsHydrogenic(shs, nm, prim; printout=false)  end
        return( (orbs, Nuclear.nuclearPotential(nm, grid)) )
    end

    # (1) THE HYDROGENIC Z^-6 LAW, which is an ABSOLUTE statement and the strongest thing available here.
    #     sigma^(2) is not an area: it has units of cm^4 s, because a two-photon rate goes as the flux SQUARED.
    #     In atomic units that is length^4 x time, and under Z-scaling length -> 1/Z and time -> 1/Z^2, so at a
    #     FIXED omega/I every hydrogen-like ion must give exactly Z^-6 times the hydrogen value. No wrong power of
    #     omega, of Z, or of the flux normalisation can satisfy that, and it needs no reference data at all.
    ref = 0.
    for  Z  in [1.0, 2.0]
        orbs, pot = setup(Z)
        iOrb  = orbs[Subshell("1s_1/2")]
        omega = 0.30 * Z^2                      # the same fraction of the threshold for every Z
        cs, _ = redirect_stdout(devnull) do
            MultiPhotonIonization.crossSection2pOneElectron(:linear, iOrb, omega, omega, [E1],
                                                            Basics.Babushkin, orbs, pot)   end
        if  Z == 1.0    ref = cs
        elseif  abs( cs * Z^6 / ref - 1.0 ) > 2.0e-2
            success = false
            if printTest   info(iostream, "MultiPhotonIonization, Z = $Z: Z^6 sigma2 = $(cs*Z^6) against " *
                                          "$(ref) at Z = 1, a departure of $(abs(cs*Z^6/ref - 1.0)) from Z^-6")  end
        end
    end

    # (2) THE MONOCHROMATIC AND BICHROMATIC CONVENTIONS MUST MEET as omega_1 -> omega_2. The single-beam factor is
    #     a CONVENTION, and the module pins it by requiring exactly this; a mismatched factor of 2 between the two
    #     is the classic error in two-photon work and would show up here as a factor of 2.
    orbs, pot = setup(1.0)
    iOrb = orbs[Subshell("1s_1/2")]
    csMono, _ = redirect_stdout(devnull) do
        MultiPhotonIonization.crossSection2pOneElectron(:linear, iOrb, 0.30, 0.30, [E1], Basics.Babushkin, orbs, pot)  end
    csBi, _   = redirect_stdout(devnull) do
        MultiPhotonIonization.crossSection2pOneElectron(:linear, iOrb, 0.30 - 1.0e-6, 0.30 + 1.0e-6, [E1],
                                                        Basics.Babushkin, orbs, pot)  end
    if  abs(csMono/csBi - 1.0) > 1.0e-3
        success = false
        if printTest   info(iostream, "MultiPhotonIonization: monochromatic $csMono and bichromatic $csBi do not " *
                                      "meet as omega_1 -> omega_2; ratio $(csMono/csBi)")   end
    end

    # (3) THE RESONANCE GUARD REFUSES RATHER THAN RETURNING A NUMBER, and it is RELATIVE for a reason worth
    #     keeping: an ABSOLUTE tolerance of 1e-6 a.u. did NOT trip on hydrogen's own 1s -> 2p resonance, whose
    #     computed position is 0.3750046, leaving a denominator of 4.6e-6 that looked "safe" while inflating that
    #     one term by 2e5. Dropping the term instead of refusing would remove most of the amplitude and hand back
    #     a small number in place of no number.
    try
        redirect_stdout(devnull) do
            MultiPhotonIonization.crossSection2pOneElectron(:linear, iOrb, 0.3750046, 0.3750046, [E1],
                                                            Basics.Babushkin, orbs, pot)   end
        success = false
        if printTest   info(iostream, "MultiPhotonIonization: the 1s -> 2p resonance at omega = 0.3750046 was " *
                                      "not refused")   end
    catch                                                                                              end

    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_MultiPhotonIonization()::", success)
    return( success )
end


"""
`TestFrames.testModule_MultiPhotonTransition(; short::Bool=true)`  ... tests on module MultiPhotonTransition.
"""
function testModule_MultiPhotonTransition(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-MultiPhotonTransition-new.sum")
    printstyled("\n\nTest the module  MultiPhotonTransition  ... \n", color=:cyan)
    ### Make the tests
    # THIS TEST USED TO COMPUTE NOTHING. It set `success = true`, had its file comparison commented out, and
    # contained no computation at all between the two setDefaults calls -- so the suite counted a pass for a
    # module that had never been exercised. What follows are three real checks of the scaffold; the PHYSICS
    # check (H 2s -> 1s = 8.2206 /s) belongs here once the amplitudes are verified.
    success = true
    # (1) every scheme must construct, copy-construct and print.
    for  scheme in [MultiPhotonTransition.TwoPhotonEmissionScheme(), MultiPhotonTransition.TwoPhotonAbsorptionScheme(),
                    MultiPhotonTransition.TwoPhotonAbsorptionBichromaticScheme(),
                    MultiPhotonTransition.ThreePhotonEmissionScheme(), MultiPhotonTransition.ThreePhotonAbsorptionScheme()]
        set = MultiPhotonTransition.Settings(MultiPhotonTransition.Settings(); scheme=scheme)
        if  typeof(set.scheme) != typeof(scheme)    success = false;   println("** scheme not carried: $scheme")   end
        sprint(show, scheme)      # must not raise
    end
    # (2) every property must be printable. All six of these once declared Base.show WITHOUT an io argument
    #     while using `io` in the body, so each raised an UndefVarError; that is what this guards against.
    for  property in [MultiPhotonTransition.EnergyDiffCs(), MultiPhotonTransition.TotalAlpha0(),
                      MultiPhotonTransition.TotalCsLinear(), MultiPhotonTransition.TotalCsRightCircular(),
                      MultiPhotonTransition.TotalCsUnpolarized(), MultiPhotonTransition.TotalCsDensityMatrix()]
        if  length(sprint(show, property)) == 0    success = false;   println("** empty show: $property")    end
    end
    # (3) three-photon EMISSION must still FAIL, and fail informatively rather than in a bare MethodError.
    #     ABSORPTION was in this list until 08-Aug-2026 and has been REMOVED because it now runs: the two halves
    #     are deliberately in different states, since absorption fixes the three photon energies and needs no
    #     sharings, while emission fixes only their sum and needs the simplex. A test asserting that a working
    #     scheme raises would be a test of the wrong thing.
    for  scheme in [MultiPhotonTransition.ThreePhotonEmissionScheme()]
        set  = MultiPhotonTransition.Settings(MultiPhotonTransition.Settings(); scheme=scheme)
        threw = false
        try   MultiPhotonTransition.computeLines(scheme, Multiplet(), Multiplet(), Radial.Grid(true), set)
        catch e
            threw = true
            if  !occursin("not yet implemented", sprint(showerror, e))
                success = false;   println("** three-photon error is not informative: $e")
            end
        end
        if  !threw    success = false;   println("** three-photon scheme did not raise: $scheme")    end
    end
    # (4) the three-photon SHARINGS must reproduce the exact simplex moments; this is the sum rule that makes
    #     them a finished piece rather than plausible code. Four points per direction suffice for all four.
    for  (name, exact, quad, err) in MultiPhotonTransition.checkSharings_3p(0.5, 4)
        if  err > 1.0e-12    success = false;   println("** three-photon simplex moment '$name' off by $err")    end
    end
    # (5) the three-photon ABSORPTION scheme must carry its two photon energies through Settings, and its
    #     monochromatic sentinel must split the transition energy into three equal parts.
    scheme3 = MultiPhotonTransition.ThreePhotonAbsorptionScheme(
                  MultiPhotonTransition.AbstractMultiPhotonProperty[MultiPhotonTransition.TotalCsUnpolarized()], 0., 0.)
    omegas  = MultiPhotonTransition.determineOmegas_3pAbsorption(0.6, scheme3)
    if  !(omegas[1] ≈ 0.2  &&  omegas[2] ≈ 0.2  &&  omegas[3] ≈ 0.2)
        success = false;   println("** three-photon monochromatic sentinel gave $omegas, not three times 0.2")
    end
    ###
    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_MultiPhotonTransition()::", success)
    return(success)
end


"""
`TestFrames.testModule_PhotonScattering(; short::Bool=true)`
    ... tests on the second-order amplitudes of module KramersHeisenberg and the Rayleigh, Raman and resonant cross sections of module
        PhotonScattering. All references but one are closed forms: the explicit sum over the magnetic quantum numbers, Rayleigh's law with
        the static polarizability, the Breit-Wigner formula with the rates of PhotoEmission, detailed balance, the agreement of the two
        gauges for a hydrogen-like target, the integral and the resonant anisotropy of the angular distribution, the magnetic scattering
        at the spin of a 1s electron, exact values for the Compton scattering at hydrogen, and two independent electrons in a Coulomb
        field. The forward scattering on neon is compared with tabulated X-ray data. A success::Bool is returned.
"""
function testModule_PhotonScattering(; short::Bool=true)
    printstyled("\n\nTest the module  PhotonScattering  ... \n", color=:cyan)
    success = true
    alpha   = Defaults.getDefaults("alpha")
    check(sa, value, reference, accuracy) = begin
        if  !(abs(value/reference - 1) < accuracy)
            success = false;   println("** PhotonScattering, $sa:  $value  instead of  $reference")
        end
    end

    # Test 1: the rank-K amplitudes against the explicit sum over all magnetic quantum numbers; the channel amplitudes are arbitrary.
    wigner(ja, jb, jc, ma, mb, mc) = AngularMomentum.Wigner_3j(AngularJ64(ja), AngularJ64(jb), AngularJ64(jc),
                                                               AngularM64(ma), AngularM64(mb), AngularM64(mc))
    aLevel(J) = Level(AngularJ64(J), AngularM64(J), Basics.plus, 1, 0., 0., false, ManyElectron.Basis(), Float64[])
    for  (Ji, Jf) in [(0//1, 0//1), (1//2, 3//2), (1//1, 1//1), (3//2, 3//2)]
        channels = KramersHeisenberg.determineChannels(aLevel(Jf), aLevel(Ji), [E1], [UseCoulomb])
        channels = [KramersHeisenberg.Channel(ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.symmetry,
                                              cis(1.7n) * (1 + 0.3n))
                    for (n, ch) in enumerate(channels)]
        direct   = 0.
        for  Mi = -Ji:Ji,  Mf = -Jf:Jf,  M1 = -1:1,  M2 = -1:1
            wa = 0.0im
            for  ch in channels
                J = Basics.twice(ch.symmetry.J) // 2
                if  ch.timeOrdering == KramersHeisenberg.AbsorbThenEmit()
                    m = Mi - M1;    if  abs(m) > J  ||  Mf - M2 != m    continue    end
                    wa = wa + (iseven(Int(Jf - Mf + Ji - Mi)) ? 1 : -1) * wigner(Jf, 1//1, J, -Mf, M2, m) *
                              wigner(Ji, 1//1, J, -Mi, M1, m) * ch.amplitude
                else
                    m = Mi + M2;    if  abs(m) > J  ||  Mf + M1 != m    continue    end
                    wa = wa + wigner(J, 1//1, Jf, -m, M1, Mf) * wigner(J, 1//1, Ji, -m, M2, Mi) * ch.amplitude
                end
            end
            direct = direct + abs2(wa)
        end
        reduced = KramersHeisenberg.reducedAmplitudes(channels, aLevel(Jf), aLevel(Ji))
        check("recoupling for J_i = $Ji, J_f = $Jf", sum((Basics.twice(r.K) + 1) * abs2(r.amplitude)  for r in reduced), direct, 1.0e-12)
    end

    # All further tests use hydrogen-like neon, for which length and velocity form agree. No two of the shells 1s, 2p, 3s and 4p are
    # degenerate, as it is needed for the velocity form.
    grid  = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, rbox = 12.0)
    multiplet = redirect_stdout(devnull) do
        SelfConsistent.performSCF([Configuration("1s"), Configuration("2p"), Configuration("3s"), Configuration("4p")],
                                  Nuclear.Model(10.), grid, AsfSettings())
    end
    levels(J, parity) = filter(lev -> lev.J == AngularJ64(J)  &&  lev.parity == parity, multiplet.levels)
    ground, excited   = levels(1//2, Basics.plus)
    rate(final, initial) = 8pi * alpha * (initial.energy - final.energy) / (Basics.twice(initial.J) + 1) *
                           abs2( PhotoEmission.amplitude(Basics.Emission(), E1, Basics.Babushkin, initial.energy - final.energy,
                                                         final, initial, grid) )
    function sigma(final, initial, omega, intermediates; width=0.)
        settings = PhotonScattering.Settings(PhotonScattering.Settings(); multipoles=[E1], gauges=[UseCoulomb, UseBabushkin],
                                             gMultiplet=intermediates, width=width)
        line     = PhotonScattering.Line(initial, final, omega, omega - final.energy + initial.energy, 0., EmProperty(0., 0.),
                                         PhotonScattering.Channel[], PhotonScattering.Observables[])
        compute  = width > 0. ? PhotonScattering.computeResonantAmplitudesProperties : PhotonScattering.computeRayleighAmplitudesProperties
        return( compute(line, Nuclear.Model(10.), grid, settings; printout=false).crossSection )
    end

    # Test 2: Rayleigh's law at a small frequency, with the polarizability from the same intermediate levels; the line strengths are taken
    # at this frequency since the rates at the transition energies include retardation.
    omega  = 0.02;    polarizability = 0.
    for  level in vcat( levels(1//2, Basics.minus), levels(3//2, Basics.minus) )
        energy         = level.energy - ground.energy
        lineStrength   = 6pi * abs2( PhotoEmission.amplitude(Basics.Emission(), E1, Basics.Babushkin, omega, ground, level, grid) ) /
                         (alpha * omega)^2
        polarizability = polarizability + 2/3 * lineStrength / energy / (Basics.twice(ground.J) + 1)
    end
    check("Rayleigh's law", sigma(ground, ground, omega, multiplet).Babushkin, 8pi/3 * (alpha * omega)^4 * polarizability^2, 1.0e-4)

    # Test 3: the Breit-Wigner formula on top of an isolated resonance, 1s -> 4p_3/2 -> 1s and 3s.
    resonance = levels(3//2, Basics.minus)[2];    width = 1.0e-5;    omega = resonance.energy - ground.energy
    single    = Multiplet("single resonance", [resonance])
    for  final in [ground, excited]
        reference = pi / (alpha * omega)^2 * (Basics.twice(resonance.J) + 1) / (2 * (Basics.twice(ground.J) + 1)) *
                    rate(ground, resonance) * rate(final, resonance) / (width^2 / 4)
        check("Breit-Wigner formula", sigma(final, ground, omega, single, width=width).Babushkin, reference, 1.0e-6)
    end

    # Test 4: Raman scattering 1s -> 3s with intermediate levels below (2p) and above (4p) the final one: detailed balance and the gauges.
    omegaOut = 7.0;    omegaIn = omegaOut + excited.energy - ground.energy
    forward  = sigma(excited, ground, omegaIn, multiplet);    backward = sigma(ground, excited, omegaOut, multiplet)
    check("detailed balance", omegaIn^2 * forward.Babushkin, omegaOut^2 * backward.Babushkin, 1.0e-10)
    check("gauge agreement of Raman scattering", forward.Coulomb, forward.Babushkin, 2.0e-2)

    # Test 5: the angular distribution. Its integral must return the total cross section if all multipoles interfere, here with arbitrary
    # amplitudes; the integrand is a polynomial of degree 4 in cos(theta), for which the three-point Gauss rule is exact.
    for  (Ji, Jf) in [(1//2, 1//2), (3//2, 1//2), (1//1, 2//1)],  parity in [Basics.plus, Basics.minus]
        iLevel    = aLevel(Ji)
        fLevel    = Level(AngularJ64(Jf), AngularM64(Jf), parity, 1, 0., 0., false, ManyElectron.Basis(), Float64[])
        channels  = [PhotonScattering.Channel(0, ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.symmetry,
                                              cis(1.7n) * (1 + 0.03n))
                     for (n, ch) in enumerate( KramersHeisenberg.determineChannels(fLevel, iLevel, [E1, M1, E2], [UseCoulomb]) )]
        reference = PhotonScattering.rayleighCrossSection(channels, fLevel, iLevel, 1., 1.).Coulomb
        integral  = 2pi * sum( wt * PhotonScattering.differentialCrossSection(channels, fLevel, iLevel, 1., 1., acos(x)).Coulomb
                               for (x, wt) in [(-sqrt(0.6), 5/9), (0., 8/9), (sqrt(0.6), 5/9)] )
        check("integral of the angular distribution", integral, reference, 1.0e-12)
    end

    # Test 6: an isolated resonance 1/2 -> 3/2 -> 1/2 with two multipoles of arbitrary amplitudes. The distribution is 1 + f_2^2 P_2 with
    # the anisotropy function f_2 of PhotoEmission. The relative phases of the multipoles enter by their interference; the factor i^(L+p)
    # matters only for the pair M1, E2 and the helicity factor for both pairs.
    for  (mpa, mpb, parity) in [(E1, M2, Basics.minus), (M1, E2, Basics.plus)]
        values   = Dict(mpa => 0.8, mpb => 0.3)
        ionLevel = aLevel(1//2);    symmetry = LevelSymmetry(AngularJ64(3//2), parity)
        upper    = Level(AngularJ64(3//2), AngularM64(3//2), parity, 1, 1., 0., false, ManyElectron.Basis(), Float64[])
        decay    = [PhotoEmission.MultipoleAmplitude(mp, EmPropertyC(ComplexF64(values[mp])))  for mp in [mpa, mpb]]
        f2, f4   = PhotoEmission.computeAnisotropyFunctions(
                        PhotoEmission.Line(upper, ionLevel, 1., EmProperty(0., 0.), EmProperty(0., 0.), decay) )
        a2       = abs2(f2.Coulomb)
        channels = [PhotonScattering.Channel(0, mpIn, mpOut, Basics.Coulomb, KramersHeisenberg.AbsorbThenEmit(), symmetry,
                                             ComplexF64(values[mpIn] * values[mpOut]))
                    for mpIn in [mpa, mpb]  for mpOut in [mpa, mpb]]
        dcs(th)  = PhotonScattering.differentialCrossSection(channels, ionLevel, ionLevel, 1., 1., th).Coulomb
        check("anisotropy on resonance with $mpa and $mpb", dcs(0.) / dcs(pi/2), (1 + a2) / (1 - a2/2), 1.0e-10)
    end

    # Test 7: magnetic (M1) scattering at the spin of the 1s electron, sigma = (pi/12) alpha^8 omega^2 g^4 with the bound-electron g-factor.
    omega    = 10.;    gFactor = 2/3 * (1 + 2 * sqrt(1 - (10. * alpha)^2))
    settings = PhotonScattering.Settings(PhotonScattering.Settings(); multipoles=[M1], gMultiplet=Multiplet("ground level", [ground]))
    line     = PhotonScattering.Line(ground, ground, omega, omega, 0., EmProperty(0., 0.), PhotonScattering.Channel[],
                                     PhotonScattering.Observables[])
    line     = PhotonScattering.computeRayleighAmplitudesProperties(line, Nuclear.Model(10.), grid, settings; printout=false)
    check("magnetic scattering at the electron spin", line.crossSection.Babushkin, pi/12 * alpha^8 * omega^2 * gFactor^4, 1.0e-3)

    # Test 8: the complete spectrum of hydrogen with the continuum and the negative-energy states. References: the exact non-relativistic
    # polarizability at omega = 0.3 and the Raman cross section 1s -> 2s at omega = 0.42 in units of the Thomson cross section (Sturmian
    # basis); the diamagnetic susceptibility -alpha^2 <r^2>/6 from the scalar M1 amplitude; both gauges for E1, M1 and E2.
    nm       = Nuclear.Model(1., Nuclear.PointNucleus());    thomson = 8pi/3 * alpha^4
    grid     = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6, h = 5.0e-2, hp = 6.0e-2, rbox = 40.0)
    spectrum = KramersHeisenberg.oneElectronSpectrum(nm, AngularJ64(5//2), grid)
    s1, s2   = filter(lev -> lev.J == AngularJ64(1//2)  &&  lev.parity == Basics.plus  &&  -1. < lev.energy, spectrum.levels)[1:2]
    function scatter(final, omega, multipoles)
        local settings, line
        settings = PhotonScattering.Settings(PhotonScattering.Settings(); multipoles=multipoles, gauges=[UseCoulomb, UseBabushkin],
                                             gMultiplet=spectrum)
        line     = PhotonScattering.Line(s1, final, omega, omega - final.energy + s1.energy, 0., EmProperty(0., 0.),
                                         PhotonScattering.Channel[], PhotonScattering.Observables[])
        return( PhotonScattering.computeRayleighAmplitudesProperties(line, nm, grid, settings; printout=false) )
    end
    sigma1s  = scatter(s1, 0.3,  [E1]).crossSection
    sigma2s  = scatter(s2, 0.42, [E1]).crossSection
    check("polarizability of hydrogen",     sqrt(sigma1s.Babushkin / thomson) / 0.3^2, 10.563889, 3.0e-4)
    check("Raman scattering of hydrogen",   sigma2s.Babushkin / thomson, 0.2206875, 2.0e-3)
    check("gauge agreement of Raman scattering, complete spectrum", sigma2s.Coulomb, sigma2s.Babushkin, 1.0e-5)
    line     = scatter(s1, 0.01, [E1, M1, E2])
    check("gauge agreement of Rayleigh scattering, complete spectrum", line.crossSection.Coulomb, line.crossSection.Babushkin, 1.0e-5)
    channels = [KramersHeisenberg.Channel(ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.totalSymmetry, ch.amplitude)
                for ch in line.channels]
    reduced  = KramersHeisenberg.reducedAmplitudes(channels, s1, s1)
    scalar(mp, gauge) = first( red.amplitude  for red in reduced
                               if  red.K == AngularJ64(0)  &&  red.inMultipole == red.outMultipole == mp  &&  red.gauge == gauge )
    check("diamagnetic susceptibility", real(scalar(M1, Basics.Magnetic) / scalar(E1, Basics.Babushkin)), -alpha^2/2 / 4.5, 2.0e-3)

    # Test 9: hydrogen above the ionization threshold. References: the exact non-relativistic Rayleigh and Raman cross sections at
    # omega = 0.75 in units of the Thomson cross section (Sturmian basis with outgoing waves), and the photoionization cross section of
    # Stobbe, which follows from the imaginary part of the scalar amplitude by the optical theorem.
    omega    = 0.75;    line = scatter(s1, omega, [E1])
    check("Rayleigh scattering above threshold", line.crossSection.Babushkin / thomson, 1.8765274, 1.0e-3)
    check("gauge agreement above threshold", line.crossSection.Coulomb, line.crossSection.Babushkin, 1.0e-3)
    check("Raman scattering above threshold", scatter(s2, omega, [E1]).crossSection.Babushkin / thomson, 6.118667e-2, 2.0e-3)
    channels = [KramersHeisenberg.Channel(ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.totalSymmetry, ch.amplitude)
                for ch in line.channels]
    reduced  = KramersHeisenberg.reducedAmplitudes(channels, s1, s1);    n = 1 / sqrt(2*omega - 1)
    stobbe   = 2^9 * pi^2 / 3 * alpha * (2*omega)^(-4) * exp(-4n * atan(1/n)) / (1 - exp(-2pi * n))
    for  gauge in [Basics.Coulomb, Basics.Babushkin]
        amplitude = first( red.amplitude  for red in reduced  if  red.K == AngularJ64(0)  &&  red.gauge == gauge )
        check("optical theorem in $gauge gauge", 8pi^2 * sqrt(3/2) / (alpha * omega) * abs(imag(amplitude)), stobbe, 1.0e-3)
    end

    # Test 10: Compton scattering of 1 a.u. photons at hydrogen with an ejected electron. References in dipole approximation: the exact
    # non-relativistic d sigma/d omega_out at omega_out = 0.4 and its integral from 0.3 to 0.5, in units of the Thomson cross section, as
    # well as the angular distributions 1 + cos^2 theta for ejected s and 13 + cos^2 theta for ejected d electrons with the exact share
    # of the s electrons. With E1, M1 and E2, the integral over all angles must reproduce the angle-integrated cross section.
    inUnit(energy) = Defaults.convertUnits("energy: from atomic", energy)
    function compton(; kw...)
        local settings
        settings = PhotonScattering.Settings(PhotonScattering.Settings(); process=PhotonScattering.ComptonScattering(),
                                             approximation=PhotonScattering.SecondOrderGreen(), photonEnergies=[inUnit(1.0)],
                                             gauges=[UseCoulomb, UseBabushkin], gMultiplet=spectrum, kw...)
        return( redirect_stdout(() -> PhotonScattering.computeLines(Multiplet(), Multiplet("1s", [s1]), nm, grid, settings), devnull)[1] )
    end
    sharing  = compton(multipoles=[E1], minPhotonEnergy=inUnit(0.3), NoEnergySharings=1, polarThetas=[0., pi/2]).sharings[1]
    sigma    = compton(multipoles=[E1], minPhotonEnergy=inUnit(0.3), NoEnergySharings=4).crossSection
    share    = 0.8141536
    for  gauge in [:Coulomb, :Babushkin]
        value = getfield(sharing.differentialCs, gauge)
        check("Compton scattering, energy-differential, $gauge", value / thomson, 0.2881597, 2.0e-3)
        check("Compton scattering, integrated, $gauge", getfield(sigma, gauge) / thomson, 0.05891050, 2.0e-3)
        check("Compton scattering, theta =  0, $gauge", getfield(sharing.observables[1].dcs, gauge) / value,
              share * 3/(8pi)  + (1 - share) * 42/(160pi), 1.0e-3)
        check("Compton scattering, theta = 90, $gauge", getfield(sharing.observables[2].dcs, gauge) / value,
              share * 3/(16pi) + (1 - share) * 39/(160pi), 1.0e-3)
    end
    sharing  = compton(multipoles=[E1, M1, E2], minPhotonEnergy=inUnit(0.3), NoEnergySharings=1, maxKappa=5,
                       polarThetas=acos.([-sqrt(0.6), 0., sqrt(0.6)])).sharings[1]
    integral = 2pi * sum( wt * obs.dcs.Babushkin  for (wt, obs) in zip([5/9, 8/9, 5/9], sharing.observables) )
    check("integral over the Compton angular distribution", integral, sharing.differentialCs.Babushkin, 1.0e-10)
    refused  = try   compton(multipoles=[E1]);   false   catch err   err isa ErrorException   end
    if  !refused   success = false;   println("** PhotonScattering, Compton scattering without a lower photon energy is not refused.")   end

    # Test 11: Rayleigh scattering on closed shells. (a) Two independent electrons 1s^2 in the Coulomb field of Z = 1 scatter with exactly
    # twice the amplitude of hydrogen; the references are those of the tests 8 and 9. (b) For neon in its Dirac-Fock-Slater potential, the
    # forward scattering factor |f1 + i f2| at 2025.2 eV is compared with the tabulated X-ray data f1 = 10.3926 and f2 = 1.1641 of Henke
    # et al. (1993); all four occupied subshells contribute, and both gauges must agree. (c) The open shell 2p^5 with J = 3/2 -> 1/2: the
    # hole in 2p_3/2 is filled by a 2p_1/2 electron, so that SUM_K (2K+1) |U^K|^2 must be equal to that of a single electron 2p_1/2 ->
    # 2p_3/2, which is obtained from the channel amplitudes. The integral over all angles must return the total cross section, and resonant
    # scattering be refused.
    function closedShellLevel(config, nm, grid)
        return( redirect_stdout(() -> SelfConsistent.performSCF([Configuration(config)], nm, grid, AsfSettings()), devnull).levels[1] )
    end
    function rayleigh(level, omega, multipoles, spectrum, nm, grid)
        local settings, multiplet
        settings  = PhotonScattering.Settings(PhotonScattering.Settings(); process=PhotonScattering.RayleighScattering(),
                                              approximation=PhotonScattering.SecondOrderGreen(), photonEnergies=[inUnit(omega)],
                                              multipoles=multipoles, gauges=[UseCoulomb, UseBabushkin], gMultiplet=spectrum,
                                              polarThetas=[0.])
        multiplet = Multiplet("closed shell", [level])
        return( redirect_stdout(() -> PhotonScattering.computeLines(multiplet, multiplet, nm, grid, settings), devnull)[1] )
    end
    helium   = closedShellLevel("1s^2", Nuclear.Model(2.), grid)
    settings = PhotonScattering.Settings(PhotonScattering.Settings(); multipoles=[E1], gauges=[UseCoulomb, UseBabushkin],
                                         gMultiplet=spectrum)
    for  (omega, reference, accuracy) in [(0.3, (2 * 10.563889 * 0.3^2)^2, 6.0e-4), (0.75, 4 * 1.8765274, 1.0e-3)]
        line = PhotonScattering.Line(helium, helium, omega, omega, 0., EmProperty(0., 0.), PhotonScattering.Channel[],
                                     PhotonScattering.Observables[])
        line = PhotonScattering.computeRayleighAmplitudesProperties(line, nm, grid, settings; printout=false)
        check("two independent electrons, omega = $omega, Coulomb",   line.crossSection.Coulomb   / thomson, reference, accuracy)
        check("two independent electrons, omega = $omega, Babushkin", line.crossSection.Babushkin / thomson, reference, accuracy)
    end
    # Test 11e: Compton scattering with an ejected electron on the same two electrons; the references are twice those of test 10.
    # The potential is required and must be the one of the spectrum, and the mesh must resolve the electron wave.
    twoElectrons(; kw...) = redirect_stdout(devnull) do
        PhotonScattering.computeLines(Multiplet(), Multiplet("1s^2", [helium]), nm, grid,
            PhotonScattering.Settings(PhotonScattering.Settings(); process=PhotonScattering.ComptonScattering(),
                                      approximation=PhotonScattering.SecondOrderGreen(), photonEnergies=[inUnit(1.0)], multipoles=[E1],
                                      gauges=[UseCoulomb, UseBabushkin], gMultiplet=spectrum, minPhotonEnergy=inUnit(0.3),
                                      NoEnergySharings=4, kw...))[1]    end
    coulomb  = Nuclear.nuclearPotential(nm, grid);    line = twoElectrons(potential=coulomb, polarThetas=[pi/2])
    single   = compton(multipoles=[E1], minPhotonEnergy=inUnit(0.3), NoEnergySharings=4, polarThetas=[pi/2])
    check("Compton scattering on two electrons, Coulomb",   line.crossSection.Coulomb   / thomson, 2 * 0.05891050, 2.0e-3)
    check("Compton scattering on two electrons, Babushkin", line.crossSection.Babushkin / thomson, 2 * 0.05891050, 2.0e-3)
    check("Compton scattering on two electrons, 90 degrees", line.observables[1].dcs.Babushkin,
          2 * single.observables[1].dcs.Babushkin, 1.0e-6)
    check("occupation of 1s^2", line.subshellLines[1].occupation, 2.0, 1.0e-10)
    # The spectrum of all electrons, at the energies of the sharings and between them.
    check("spectrum of the photons scattered on two electrons", line.sharings[2].observables[1].dcs.Babushkin,
          2 * single.sharings[2].observables[1].dcs.Babushkin, 1.0e-6)
    middle   = (single.sharings[2].outPhotonEnergy + single.sharings[3].outPhotonEnergy) / 2
    direct   = compton(multipoles=[E1], minPhotonEnergy=inUnit(2*middle - 0.5), NoEnergySharings=1, polarThetas=[pi/2])
    check("spectrum between the energy sharings", PhotonScattering.comptonSharing(line, middle).differentialCs.Babushkin,
          2 * direct.sharings[1].differentialCs.Babushkin, 5.0e-3)
    # A level that mixes 1s^2 and 1s 2s is refused, since the amplitudes of both subshells interfere.
    basis    = redirect_stdout(devnull) do
        SelfConsistent.performSCF([Configuration("1s^2"), Configuration("1s 2s")], Nuclear.Model(2.), grid, AsfSettings())
    end.levels[1].basis
    weights  = [any(==(2), csf.occupation)  ?  0.8  :  csf.J == AngularJ64(0)  ?  0.6  :  0.  for csf in basis.csfs]
    mixed    = Level(AngularJ64(0), AngularM64(0), Basics.plus, 1, 0., 0., true, basis, weights)
    refused  = try   PhotonScattering.occupiedElectrons(mixed, PhotonScattering.Settings(PhotonScattering.Settings(); gMultiplet=spectrum))
                     false
               catch err   occursin("interfere", sprint(showerror, err))   end
    if  !refused   success = false;   println("** PhotonScattering, the mixing of 1s^2 and 1s 2s is not refused.")   end
    another  = Nuclear.nuclearPotential(Nuclear.Model(1.1, Nuclear.PointNucleus()), grid)
    for  (sa, kw) in [("without a potential", (;)),  ("in another potential", (; potential=another)),
                      ("on a mesh that is too wide", (; potential=coulomb, photonEnergies=[inUnit(300.)]))]
        refused = try   twoElectrons(; kw...);    false   catch err   err isa ErrorException   end
        if  !refused   success = false;   println("** PhotonScattering, Compton scattering $sa is not refused.")   end
    end
    nm       = Nuclear.Model(10.);    grid = Radial.Grid(Radial.Grid(true), rnt = 4.0e-7, h = 5.0e-2, hp = 2.0e-2, rbox = 8.0)
    neon     = closedShellLevel("1s^2 2s^2 2p^6", nm, grid)
    field    = Basics.add(Nuclear.nuclearPotential(nm, grid), Basics.computePotential(Basics.DFSField(1.0), grid, neon))
    complete = KramersHeisenberg.oneElectronSpectrum(field, AngularJ64(7//2), grid)
    omega    = Defaults.convertUnits("energy: from eV to atomic", 2025.2)
    line     = rayleigh(neon, omega, [E1, M1, E2, M2], complete, nm, grid)
    dcs      = line.observables[1].dcs
    check("forward scattering factor of neon", sqrt(dcs.Babushkin) / alpha^2, sqrt(10.3926^2 + 1.1641^2), 1.0e-2)
    check("gauge agreement for neon, forward", dcs.Coulomb, dcs.Babushkin, 1.0e-5)
    check("gauge agreement for neon, total", line.crossSection.Coulomb, line.crossSection.Babushkin, 1.0e-5)
    fluorine = redirect_stdout(() -> SelfConsistent.performSCF([Configuration("1s^2 2s^2 2p^5")], nm, grid, AsfSettings()), devnull).levels
    p12, p32 = [complete.levels[ findfirst(lev -> lev.basis.subshells[1] == Subshell(sh), complete.levels) ]
                for sh in ["2p_1/2", "2p_3/2"]]
    settings = PhotonScattering.Settings(PhotonScattering.Settings(); process=PhotonScattering.RamanScattering(),
                                         approximation=PhotonScattering.SecondOrderGreen(), multipoles=[E1, M1],
                                         gauges=[UseCoulomb, UseBabushkin], gMultiplet=complete,
                                         polarThetas=acos.([-sqrt(0.6), 0., sqrt(0.6)]))
    raman(final, initial, settings) = PhotonScattering.computeRayleighAmplitudesProperties(
            PhotonScattering.Line(initial, final, omega, omega - final.energy + initial.energy, 0., EmProperty(0., 0.),
                                  PhotonScattering.Channel[], PhotonScattering.Observables[]), nm, grid, settings; printout=false)
    strength(line, gauge) = sum( (Basics.twice(red.K) + 1) * abs2(red.amplitude)  for red in line.reducedAmplitudes
                                 if red.gauge in [gauge, Basics.Magnetic] )
    line     = raman(fluorine[2], fluorine[1], settings);    electron = raman(p32, p12, settings)
    for  gauge in [Basics.Coulomb, Basics.Babushkin]
        check("Raman scattering on 2p^5 in $gauge gauge", strength(line, gauge), strength(electron, gauge), 1.0e-6)
    end
    check("gauge agreement of Raman scattering on 2p^5", line.crossSection.Coulomb, line.crossSection.Babushkin, 1.0e-4)
    integral = 2pi * sum( wt * obs.dcs.Babushkin  for (wt, obs) in zip([5/9, 8/9, 5/9], line.observables) )
    check("integral over the angular distribution for 2p^5", integral, line.crossSection.Babushkin, 1.0e-10)
    resonant = PhotonScattering.Settings(settings; process=PhotonScattering.ResonantScattering(), width=0.01,
                                         photonEnergies=[inUnit(omega)])
    refused  = try   redirect_stdout(() -> PhotonScattering.computeLines(Multiplet("2p^5", fluorine), Multiplet("2p^5", fluorine), nm, grid,
                                                                         resonant), devnull);    false
               catch err   err isa ErrorException   end
    if  !refused   success = false;   println("** PhotonScattering, resonant scattering of independent electrons is not refused.")   end

    # Test 11d: a free electron in the potential of neon. A state of the box has the same orbital at its own energy E_n but is normalized to
    # one, so that  P_n^2 = P_E^2 dE/dn .  This does not rely on the Coulomb functions by which P_E is normalized. The free orbital has also
    # to be orthogonal to the bound ones, which fails if it is generated in the potential of the nucleus alone.
    primitives = Bsplines.generatePrimitives(grid);    storage = Dict{String,Array{Float64,2}}()
    radial(lev)    = lev.basis.orbitals[lev.basis.subshells[1]]
    overlap(a, b)  = sum( (a.P[i] * b.P[i] + a.Q[i] * b.Q[i]) * grid.wr[i]  for i = 1:min(length(a.P), length(b.P)) )
    freeElectron(energy, kappa, pot) = radial( redirect_stdout(devnull) do
            KramersHeisenberg.continuumLevel(energy, kappa, pot, grid; primitives=primitives, storage=storage)    end )
    for  (kappa, bound) in [(-1, "1s_1/2"), (1, "2p_1/2"), (-3, "")]
        states = filter(lev -> lev.basis.subshells[1].kappa == kappa  &&  lev.energy > 0., complete.levels)
        ns     = findfirst(lev -> lev.energy > 5., states);    box = radial(states[ns]);    free = freeElectron(box.energy, kappa, field)
        inner  = findall(r -> r < 3., grid.r)
        ratio  = sum(box.P[inner].^2 .* grid.wr[inner]) / sum(free.P[inner].^2 .* grid.wr[inner])
        check("free electron in neon, kappa = $kappa", ratio, (states[ns+1].energy - states[ns-1].energy) / 2, 1.0e-3)
        if  bound != ""
            boundOrbital = radial(complete.levels[ findfirst(lev -> lev.basis.subshells[1] == Subshell(bound), complete.levels) ])
            check("orthogonality to $bound of neon", 1. + overlap(free, boundOrbital), 1., 1.0e-6)
        end
    end

    # Test 12: the polarization of the scattered photon. (a) E1 scattering of unpolarized light with a pure rank K = 0, 1 or 2; P1 follows
    # in closed form from the scalar, vector and tensor product of the two polarization vectors. For K = 0, circularly polarized light keeps
    # P3 = 2 cos(theta) / (1 + cos^2 theta). (b) Polarized light and several interfering multipoles, 1s -> 2s in the field of Z = 60 via the
    # levels 2p_1/2, 3p_3/2 and 3d_5/2 at 1500 a.u. The references are from a direct three-dimensional integration of alpha.e exp(ikr) with
    # Dirac spinors, i.e. without a multipole expansion. (c) Polarized light is refused if it has no effect.
    theta    = 1.1;    s2 = sin(theta)^2
    for  (K, reference) in [(0, -s2/(2 - s2)), (1, s2/(2 + s2)), (2, -s2/(14 - s2))],  P3 in [0., 1.]
        settings = PhotonScattering.Settings(PhotonScattering.Settings(); polarThetas=[theta], incidentStokes=ExpStokes(0., 0., P3))
        reduced  = [KramersHeisenberg.ReducedAmplitude(AngularJ64(K), E1, E1, gauge, ComplexF64(0.3, 0.4))
                    for gauge in [Basics.Coulomb, Basics.Babushkin]]
        obs      = PhotonScattering.secondOrderObservables(reduced, aLevel(0//1), 1., 1., settings)[1]
        check("polarization P1 for K = $K, P3 = $P3 of the incident light", obs.P1.Babushkin, reference, 1.0e-12)
        if  K == 0  &&  P3 == 1.
            check("circular polarization for K = 0", obs.P3.Coulomb, 2 * cos(theta) / (1 + cos(theta)^2), 1.0e-12)
        end
    end
    nm       = Nuclear.Model(60., Nuclear.PointNucleus())
    grid     = Radial.Grid(Radial.Grid(true), rnt = 4.0e-6 / 60, h = 5.0e-2, hp = 1.0e-2, rbox = 25 / 60)
    spectrum = KramersHeisenberg.oneElectronSpectrum(nm, AngularJ64(5//2), grid)
    orbital(sh) = spectrum.levels[ findfirst(lev -> lev.basis.subshells[1] == Subshell(sh), spectrum.levels) ]
    s1, s2   = orbital("1s_1/2"), orbital("2s_1/2");    omega = 1500.;    omegaOut = omega - (s2.energy - s1.energy)
    single   = Multiplet("three levels", orbital.(["2p_1/2", "3p_3/2", "3d_5/2"]))
    channels = [KramersHeisenberg.Channel(ch.inMultipole, ch.outMultipole, ch.gauge, ch.timeOrdering, ch.symmetry,
                                          KramersHeisenberg.amplitude(ch, s2, s1, omega, omegaOut, single, grid; velocityAsLength=false))
                for ch in KramersHeisenberg.determineChannels(s2, s1, [E1, M1, E2, M2, E3, M3], [UseCoulomb])]
    reduced  = KramersHeisenberg.reducedAmplitudes(channels, s2, s1);    dcs = Float64[]
    for  (theta, phi, P1, P2, P3) in [(1.1, 0.7, -0.498880645, -0.227209575, 0.358226779),
                                      (1.9, 2.3, -0.403262507, -0.201502001, -0.324298461)]
        settings = PhotonScattering.Settings(PhotonScattering.Settings(); polarThetas=[theta], polarPhis=[phi],
                                             incidentStokes=ExpStokes(0.5, -0.3, 0.6))
        obs      = PhotonScattering.secondOrderObservables(reduced, s1, omega, omegaOut, settings)[1];    push!(dcs, obs.dcs.Coulomb)
        check("polarization P1 at theta = $theta", obs.P1.Coulomb, P1, 1.0e-6)
        check("polarization P2 at theta = $theta", obs.P2.Coulomb, P2, 1.0e-6)
        check("polarization P3 at theta = $theta", obs.P3.Coulomb, P3, 1.0e-6)
    end
    check("cross section for polarized light", dcs[2] / dcs[1], 0.777440528, 1.0e-6)
    settings = PhotonScattering.Settings(PhotonScattering.Settings(); process=PhotonScattering.RayleighScattering(),
                                         approximation=PhotonScattering.FormFactorApproximation(), incidentStokes=ExpStokes(1., 0., 0.))
    refused  = try   PhotonScattering.checkCombination(settings);    false   catch err   err isa ErrorException   end
    if  !refused   success = false;   println("** PhotonScattering, polarized light is not refused for form factors.")   end

    testPrint("testModule_PhotonScattering()::", success)

    return( success )
end


"""
`TestFrames.testModule_ParticleScattering(; short::Bool=true)`  ... tests on module ParticleScattering.
"""
function testModule_ParticleScattering(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-ParticleScattering-new.sum")
    printstyled("\n\nTest the module  ParticleScattering  ... \n", color=:cyan)
    # The module was rebuilt onto Dirac partial waves on 17-Aug-2026; before that its only coverage was a
    # ParticleScattering.Settings() entry in testStructConstructors, i.e. a test that could not fail. The checks below
    # are cheap and each of them was verified to FAIL under a matching perturbation of the source.
    success = true
    oldEnergyUnit = Defaults.getDefaults("unit: energy")
    Defaults.setDefaults("unit: energy", "eV")

    # Test 1: kappa is the only quantum number stored in a PartialWave, and l and j must follow from it.
    for  kappa in [-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5]
        sh = Subshell(101, kappa)
        l  = (kappa < 0) ? -kappa - 1 : kappa
        success = success && Basics.subshell_l(sh) == l
        success = success && Basics.subshell_j(sh) == AngularJ64( (2*abs(kappa) - 1)//2 )
    end

    # Test 2: e-He elastic scattering at 300 eV, plane wave, static field with local exchange.
    grid   = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.5e-2, rbox = 10.0)
    thetas = [0.3, 1.0, 2.0, 3.0]
    # 100 eV rather than 300: the assertions below are identities and bounds, none of which needs a high energy, and
    # the partial-wave series is much shorter there. Keeping this test cheap matters -- it is one of ~50 in the suite.
    psSet  = ParticleScattering.Settings(ParticleScattering.Settings(), impactEnergies=[100.0], polarThetas=thetas,
                                         polarPhis=[0.0], printBefore=false, epsPartialWave=1.0e-6, maxL=60)
    wc     = Atomic.Computation(Atomic.Computation(), name="e-He elastic", grid=grid, nuclearModel=Nuclear.Model(2.0),
                                initialConfigs = [Configuration("1s^2")], finalConfigs = [Configuration("1s^2")],
                                processSettings = psSet )
    wd     = redirect_stdout(devnull) do
        perform(wc, output=true)
    end
    event  = wd[ParticleScattering.Settings][1]
    pws    = event.partialWaves

    # Test 3: the series must have converged well inside maxL, i.e. the epsPartialWave criterion ended it, not the
    #   backstop. This is the check the earlier hard-coded l = 0:30 loop made impossible.
    lMax    = maximum( Basics.subshell_l(Subshell(101, pw.kappa)) for pw in pws )
    success = success && 0 < lMax < 60
    # ... and BOTH spin-orbit partners must be present for every l >= 1; a single-kappa treatment carries no spin.
    success = success && length(pws) == 2*lMax + 1

    # Test 4: the total elastic cross section computed two independent ways -- by Gauss-Legendre quadrature of
    #   |f|^2 + |g|^2 over the scattering angle, and from the partial-wave sum of sin^2(delta) -- must agree.
    sigmaQuad  = event.integrated.sigmaElastic
    sigmaPhase = ParticleScattering.elasticCrossSectionFromPhases(pws, event.impactEnergy)
    success = success && sigmaQuad > 0.  &&  abs(sigmaQuad/sigmaPhase - 1.0) < 1.0e-8

    # Test 5: the transport cross sections are positive and ordered sigma_1 < sigma_el for forward-peaked scattering.
    success = success && event.integrated.sigmaMomentumTransfer > 0.
    success = success && event.integrated.sigmaViscosity        > 0.
    success = success && event.integrated.sigmaMomentumTransfer < event.integrated.sigmaElastic

    # Test 6: the Sherman function is bounded by unity at every angle, and it is NOT identically zero -- a non-zero S
    #   is only possible because the two kappa branches carry different phase shifts.
    success = success && all( abs(obs.sherman) <= 1.0 + 1.0e-10  for obs in event.angular )
    success = success && any( abs(obs.sherman) >  1.0e-12        for obs in event.angular )
    # ... and it vanishes in the forward direction, where the spin-flip amplitude has no P_l^1 to build on.
    success = success && abs( ParticleScattering.angularObservables(pws, event.impactEnergy, 0., 0.).sherman ) < 1.0e-10

    # Test 7: the f/g projection must REFUSE a target that it does not describe. It rests on a spinless target, so an
    #   initial level with J /= 0 has to raise rather than return a plausible-looking number.
    psErr = 0
    badEvent = ParticleScattering.Event(ParticleScattering.Electron(), ParticleScattering.ElasticScattering(),
                                        ParticleScattering.StaticFieldFurnessMcCarthy(), Beam.PlaneWave(),
                                        Level(AngularJ64(1), AngularM64(0), Basics.plus, 0, 0., 0., false, Basis(), Float64[]),
                                        Level(), 1.0, pws, ParticleScattering.ScatteringChannel[],
                                        ParticleScattering.AngularObservables[], ParticleScattering.IntegratedObservables())
    try     ParticleScattering.assertSpinlessTarget(badEvent)
    catch;  psErr = psErr + 1
    end
    # ... and a twisted beam must raise too, rather than fall back on the plane-wave superposition.
    try     ParticleScattering.beamObservables(Beam.BesselBeam(), pws, event.impactEnergy, 1.0, 0.)
    catch;  psErr = psErr + 1
    end
    success = success && psErr == 2

    # Test 8: an ABSOLUTE check against PUBLISHED values, and the only assertion here that is not internal.
    #   Jablonski, Salvat & Powell, J. Phys. Chem. Ref. Data 33, 409 (2004), Table 3 give the transport cross section
    #   of helium at 100 eV as 0.928 a0^2 from their Dirac-Hartree-Fock potential and 0.834 from Thomas-Fermi-Dirac,
    #   against 0.754 derived from measurement. Their sigma_tr is our sigma_1 and is the same integral (their Eq. (15)
    #   of NSRDS-64), so this is like-for-like. With the Furness-McCarthy exchange that ELSEPA also uses -- the default
    #   model, hence the main run above -- we get 0.9432, i.e. 1.6 % from DHF. The window below is about 4 % wide and
    #   pins the absolute normalisation of the amplitudes, the phase-shift convention, the transport integral and the
    #   exchange term together; no internal identity can do that. It costs NOTHING, reusing the run already made.
    #   (The high-energy Rutherford limit is the other absolute check and lives in examples/example-Ob.jl, where it
    #   can afford the energies it needs.)
    success = success && 0.90 < event.integrated.sigmaMomentumTransfer < 1.00
    # Test 10: the static field holds ALL electrons of the target. At large distance, the field of neutral carbon must vanish and that of
    #   He^+ must be the one of a unit charge. Until 28-Dec-2026 only the closed inner subshells were taken, so that carbon looked like a
    #   twofold charge and He^+ raised an error.
    for  (Z, conf, zAsymptotic)  in  [(6.0, "1s^2 2s^2 2p^2", 0.0), (2.0, "1s", 1.0)]
        wcs    = Atomic.Computation(Atomic.Computation(), name="static field", grid=grid, nuclearModel=Nuclear.Model(Z),
                                    configs=[Configuration(conf)], asfSettings=AsfSettings())
        wds    = redirect_stdout(devnull) do;    perform(wcs, output=true)    end
        stPot  = ParticleScattering.scatteringPotential(ParticleScattering.Electron(), ParticleScattering.StaticField(),
                                                        wds[ResultKeys.Multiplet].levels[1], 1.0, Nuclear.Model(Z), grid)
        success = success && abs(stPot.Zr[end-5] - zAsymptotic) < 1.0e-3
    end

    # Test 9: the POSITRON path, which shares every piece of machinery with the electron one and differs only in the
    #   potential -- the electrostatic interaction changes sign and no exchange term applies. Two consequences are
    #   checked, and both are textbook rather than conventional: the s-wave phase shift must change SIGN, an attractive
    #   potential advancing the phase and a repulsive core retarding it; and the positron, kept away from the nucleus,
    #   must scatter LESS than an electron in the same static field, most of all backwards. Cheap: at 100 eV the
    #   positron series is as short as the electron one.
    posSet = ParticleScattering.Settings(ParticleScattering.Settings(), projectile=ParticleScattering.Positron(),
                                         interaction=ParticleScattering.StaticField(), impactEnergies=[100.0],
                                         polarThetas=[Float64(pi)], polarPhis=[0.0], printBefore=false,
                                         epsPartialWave=1.0e-4, maxL=40)   # signs and orderings only: precision not needed
    eSet   = ParticleScattering.Settings(posSet, projectile=ParticleScattering.Electron())
    posEv, eEv = map( (posSet, eSet) ) do  st
        wcx = Atomic.Computation(Atomic.Computation(), name="positron/electron", grid=grid,
                                 nuclearModel=Nuclear.Model(2.0), initialConfigs=[Configuration("1s^2")],
                                 finalConfigs=[Configuration("1s^2")], processSettings=st )
        (redirect_stdout(devnull) do;  perform(wcx, output=true);  end)[ParticleScattering.Settings][1]
    end
    dPos = ParticleScattering.phaseShift(posEv.partialWaves, -1)
    dEle = ParticleScattering.phaseShift(eEv.partialWaves,   -1)
    success = success && dPos < 0.  &&  dEle > 0.
    success = success && posEv.integrated.sigmaElastic < eEv.integrated.sigmaElastic
    success = success && posEv.angular[1].dcs          < eEv.angular[1].dcs

    # Test 10: the exchange model must MATTER and must be energy-dependent. The Furness-McCarthy term used by ELSEPA
    #   deepens the well relative to the pure static field, so it must raise the elastic cross section; and it is not
    #   the Slater term of JAC's DFS field, which is built for a bound electron and (measured against Jablonski,
    #   Salvat & Powell 2004, Table 3) overshoots -- see examples/example-Od.jl.
    #   No extra computation is needed: the main run above already uses the default Furness-McCarthy model, at the same
    #   energy and on the same grid as eSet, so `event` IS the FM case and eEv the static one.
    success = success && event.integrated.sigmaElastic > eEv.integrated.sigmaElastic
    success = success && ParticleScattering.phaseShift(event.partialWaves, -1) > dEle

    Defaults.setDefaults("unit: energy", oldEnergyUnit)
    Defaults.setDefaults("print summary: close", "")
    _, iostream = Defaults.getDefaults("test flag/stream")
    println(iostream, "ParticleScattering: kappa bookkeeping, partial-wave convergence, the two routes to sigma_el, " *
                      "the transport cross sections, the Sherman function, and the two guards.")
    testPrint("testModule_ParticleScattering()::", success)
    return(success)
end


"""
`TestFrames.testModule_PhotoDoubleIonization(; short::Bool=true)`  ... tests on module PhotoDoubleIonization;
    a success::Bool is returned.
"""
function testModule_PhotoDoubleIonization(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-PhotoDoubleIonization-new.sum")
    printstyled("\n\nTest the module  PhotoDoubleIonization  ... \n", color=:cyan)
    # THE ABSOLUTE SCALE OF THE SECOND-ORDER SUM IS NOT TRUSTED, so the tests (1)-(3) assert nothing
    # about the VALUE of a cross section.  What it does assert are three invariants that hold whatever the scale
    # turns out to be, and each of them has already been broken once:

    #   (1) THE OUTPUT PATH RUNS.  displayResults was CALLED by computeLines and never written, and displayLines'
    #       second table read a `channels` field that the 15-Aug rebuild had moved onto the PartialWavePair.  Both
    #       were repaired on 15-Sep-2026; a module whose display routines raise cannot be used at all, and nothing
    #       else in the suite would notice.
    #   (2) MIRROR SYMMETRY OF THE SHARING DISTRIBUTION.  Exchanging the two electrons' energies must give the same
    #       differential cross section, because the pair set is exchange-closed by construction.  This tests the
    #       pair bookkeeping and the continuum orbitals, and it is independent of any prefactor.
    #   (3) THE QUADRATURE ADDS UP.  The total must equal 1/2 SUM_k weight_k * (dsigma/d eps_1)_k, which is how
    #       computeAmplitudesProperties forms it; a mismatch means the weights and the integrand have parted company.  The
    #       1/2 is the identical-particle factor, supplied there since 03-Nov-2026 because the sharing integral runs over
    #       the FULL range and so counts every final state twice; `Basics.determineEnergySharings` deliberately omits it.

    # WHAT IS DELIBERATELY **NOT** ASSERTED: gauge equality.  As for MultiPhotonIonization above, a second-order
    # amplitude is evaluated off shell at every intermediate step and the two gauge forms agree only through
    # closure over a COMPLETE intermediate set.  This module sums a handful of states, so the gauges are EXPECTED
    # to differ, by a lot; asserting their equality would produce a test that fails for a correct code.
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")

    # Helium, the cheapest case that has two electrons to remove; maxKappa = 2 and three sharings keep it seconds.
    grid = Radial.generateGrid(Basics.recommendedGrid(Dict(Shell("1s") => 2), 2.0);
                               maximumFreeElectronEnergy = 42.0)
    nm   = Nuclear.Model(2.0)
    asf  = AsfSettings(AsfSettings(); scField = Basics.DFSField())
    mult(c, n) = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(); name=n, grid=grid, nuclearModel=nm,
                configs=c, asfSettings=asf); output=true)[ResultKeys.Multiplet]
    end
    mi = mult([Configuration("1s^2")], "He");    mf = mult([Configuration("1s^0")], "He2+")
    gm = mult([Configuration("1s")],   "He+")
    set = PhotoDoubleIonization.Settings(PhotoDoubleIonization.Settings();
              multipoles=[Basics.E1], photonEnergies=[200.0], NoEnergySharings=3, printBefore=false,
              approach=PhotoDoubleIonization.SecondOrderSum(PhotoDoubleIonization.SecondOrderSum(); maxKappa=2, gMultiplet=gm))

    newLine = nothing
    try
        lines = PhotoDoubleIonization.determineLines(mf, mi, set)
        ln    = lines[1]
        mE    = maximum(max(sh.epsilon1, sh.epsilon2) for sh in ln.sharings)
        newLine = redirect_stdout(devnull) do
            PhotoDoubleIonization.computeAmplitudesProperties(ln, nm, grid,
                Continuum.gridConsistency(mE, grid), set;
                nuclearPot=Nuclear.nuclearPotential(nm, grid), primitives=Bsplines.generatePrimitives(grid))
        end
        # (1) both display routines must run to completion on a real line
        redirect_stdout(devnull) do
            PhotoDoubleIonization.displayLines(stdout, lines)
            PhotoDoubleIonization.displayResults(stdout, [newLine], set)
        end
    catch  err
        success = false
        if printTest   info(iostream, "PhotoDoubleIonization raised: $(first(sprint(showerror, err), 200))")   end
    end

    if  success  &&  newLine !== nothing
        shs = newLine.sharings
        # (2) mirror symmetry: sharing k and sharing (end+1-k) exchange the two electrons
        for  k = 1:div(length(shs), 2)
            a = shs[k].differentialCs.Coulomb;    b = shs[end+1-k].differentialCs.Coulomb
            if  abs(a) < 1.0e-30  ||  abs(a-b)/abs(a) > 1.0e-2
                success = false
                if printTest   info(iostream, "mirror symmetry of the sharing distribution is broken: " *
                                              "$a against $b at sharing $k")   end
            end
        end
        # (3) the total is the weighted sum of the integrand, halved for the two identical electrons
        tot = 0.5 * sum(sh.weight * sh.differentialCs.Coulomb for sh in shs)
        if  abs(newLine.crossSection.Coulomb) < 1.0e-30  ||
            abs(tot - newLine.crossSection.Coulomb)/abs(newLine.crossSection.Coulomb) > 1.0e-8
            success = false
            if printTest   info(iostream, "the quadrature does not add up: SUM w*dsigma = $tot against " *
                                          "crossSection = $(newLine.crossSection.Coulomb)")   end
        end
    end

    # The approach TwoActiveElectrons is complete, so that here the values can be tested as well.
    # (4) Helium at 100 eV: length and velocity agree, the total cross section is near the measured 8.76 kb at 99 eV (Samson et al.), and
    #     the energy sharing is mirror-symmetric.
    twoSet(app; kwargs...) = PhotoDoubleIonization.Settings(PhotoDoubleIonization.Settings(); photonEnergies=[100.0], NoEnergySharings=4,
                                                            approach=app, kwargs...)
    compute(mfx, mix, nmx, setx) = redirect_stdout(devnull) do
        PhotoDoubleIonization.computeLines(mfx, mix, nmx, grid, setx)
    end
    app   = PhotoDoubleIonization.TwoActiveElectrons(maxL=2, boxRadius=20.0)
    line  = compute(mf, mi, nm, twoSet(app))[1]
    toKb  = Defaults.convertUnits("cross section: from atomic to barn", 1.0) * 1.0e-3
    cs    = line.crossSection;     ratio = cs.Babushkin / line.singleCrossSection.Babushkin
    if  abs(cs.Coulomb / cs.Babushkin - 1) > 0.03   ||   abs(cs.Babushkin * toKb - 8.8) > 0.5   ||   abs(ratio - 0.0222) > 0.0015   ||
        abs(line.sharings[1].differentialCs.Babushkin / line.sharings[end].differentialCs.Babushkin - 1) > 1.0e-8
        success = false
        if printTest   info(iostream, "TwoActiveElectrons for helium: $(cs.Coulomb*toKb) and $(cs.Babushkin*toKb) kb, ratio $ratio")   end
    end
    # (5) Closed core with exchange: the Hartree-Fock energy of Mg^2+ is -198.8308 a.u., and the 3s electron of Mg^+ is bound by 14.7 eV.
    core  = [Shell("1s"), Shell("2s"), Shell("2p")]
    space = PhotoDoubleIonization.generateRadialSpace(12.0, 2.0, 1, 25.0, 0.5)
    hamiltonian, _, coreEnergy = PhotoDoubleIonization.generateActiveHamiltonian(core, 12.0, app, space)
    e3s   = PhotoDoubleIonization.lowestStates(hamiltonian.free[1], 1)[1][1]
    if  abs(coreEnergy + 198.8308) > 1.0e-3   ||   abs(e3s + 0.5405) > 1.0e-3
        success = false
        if printTest   info(iostream, "TwoActiveElectrons for magnesium: core energy $coreEnergy, 3s energy $e3s a.u.")   end
    end
    # (6) Settings outside the domain of the approach must be refused
    refused(f) = try  f();  false   catch err   err isa ErrorException   end
    if  !( refused(() -> compute(mf, mi, nm, PhotoDoubleIonization.Settings(twoSet(app), gauges=[Basics.UseCoulomb])))              &&
           refused(() -> compute(mf, mi, nm, twoSet(app, multipoles=[Basics.E1, Basics.M1])))                                      &&
           refused(() -> compute(mf, mi, Nuclear.Model(36.0), twoSet(app)))                                                       &&
           refused(() -> compute(gm, mi, nm, twoSet(app)))                                                                         &&
           refused(() -> compute(mf, mi, nm, PhotoDoubleIonization.Settings())) )
        success = false
        if printTest   info(iostream, "PhotoDoubleIonization: settings outside the domain of the approach were not refused.")   end
    end

    if printTest   info(iostream, "PhotoDoubleIonization: the output path runs, the sharing distribution is " *
                                  "mirror-symmetric and the quadrature adds up. NOTHING is asserted about the " *
                                  "absolute scale of the second-order sum, nor about its gauge equality. For " *
                                  "TwoActiveElectrons also the values for He and the core of Mg are tested. " *
                                  "No approved data is used.")   end
    Defaults.setDefaults("print summary: close", "")
    # (6) Slow and fast electrons are computed on different grids, but all lines are returned in the given sequence; a computation that
    #     needs more memory than available is stopped before it starts.
    app      = PhotoDoubleIonization.TwoActiveElectrons()
    energies = [620.0, 6.0, 120.0, 21.0] ./ 27.2114
    groups   = PhotoDoubleIonization.groupEnergies(app, 2.0, 2.0, energies)
    isStopped(approach) = try   PhotoDoubleIonization.checkMemory(approach, 12.0, 8.0);   false
                          catch err   occursin("STOPPED before the computation", sprint(showerror, err))   end
    small    = PhotoDoubleIonization.TwoActiveElectrons(maxL=1, boxRadius=20.0)
    omegas   = [700.0, 200.0, 100.0]
    lines    = compute(mf, mi, nm, twoSet(small; photonEnergies=omegas))
    found    = [Defaults.convertUnits("energy: from atomic", line.photonEnergy)  for line in lines]
    if  groups != [[2, 4], [3], [1]]   ||
        !isStopped(app)   ||   isStopped(PhotoDoubleIonization.TwoActiveElectrons(checkMemory=false))   ||
        length(found) != 3   ||   maximum(abs.(found .- omegas)) > 1.0e-6
        success = false
        if printTest   info(iostream, "TwoActiveElectrons: groups of energies $groups, photon energies $found")   end
    end

    testPrint("testModule_PhotoDoubleIonization()::", success)
    return( success )
end


"""
`TestFrames.testModule_PhotoEmission(; short::Bool=true)`  ... tests on module PhotoEmission.
"""
function testModule_PhotoEmission(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-PhotoEmission-new.sum")
    printstyled("\n\nTest the module  PhotoEmission  ... \n", color=:cyan)
    ### Make the tests
    wa = Atomic.Computation(Atomic.Computation(), name="xx", grid=Radial.Grid(true), nuclearModel=Nuclear.Model(36.),
                            initialConfigs=[Configuration("1s 2s^2"), Configuration("1s 2s 2p"), Configuration("1s 2p^2")],
                            finalConfigs  =[Configuration("1s 2s^2"), Configuration("1s 2s 2p"), Configuration("1s 2p^2")],
                            processSettings=PhotoEmission.Settings([E1, M1, E2, M2], [UseCoulomb, UseBabushkin], true, true, CorePolarization(),
                                LineSelection(true, indexPairs=[(5,0), (7,0), (10,0), (11,0), (12,0), (13,0), (14,0), (15,0), (16,0)]), 0., 0., 10000., false ) )
    wb = perform(wa)
    ###
    Defaults.setDefaults("print summary: close", "")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-PhotoEmission-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-PhotoEmission-new.sum"), "Einstein coefficients, t", 100)
    # The comparison above does not reach the quality table. Test the verdicts for all combinations of sound and poor gauges, and that
    # those of the lines computed above follow from their worst multipole.
    for  (cfC, cfB, ratio, verdict)  in  [(1.000, 1.000, 1.05, "ok"),                   (1.0, 1.0, NaN, "gauge n/a"),
                                          (0.002, 1.000, 3.0e10, "CF critical (Cou)"),  (0.052, 0.709, 3.6e4, "CF low (Cou)"),
                                          (1.000, 0.004, 0.86, "CF critical"),          (0.170, 0.083, 0.55, "CF low"),
                                          (0.026, 0.080, 1.60, "CF critical"),          (0.002, 0.002, NaN, "CF critical"),
                                          (0.115, 0.228, 21.3, "gauges x10+"),          (0.100, 0.100, 1.05, "ok")]
        success = success  &&  PhotoEmission.qualityVerdict(EmProperty(cfC, cfB), ratio) == verdict
    end
    flags   = PhotoEmission.lastQualityFlags()
    success = success  &&  any(fl -> endswith(fl.verdict, " (Cou)"), flags)  &&  any(fl -> fl.verdict == "CF critical", flags)
    for  fl in flags,  (mp, cfC, cfB) in fl.cancellations
        if  mp == fl.worstMultipole  &&  fl.worstCancellation < 0.10
            success = success  &&  endswith(fl.verdict, " (Cou)") == (cfB >= 0.10)
        end
    end
    testPrint("testModule_PhotoEmission()::", success)
    return(success)
end


"""
`TestFrames.testModule_PhotoExcitation(; short::Bool=true)`  ... tests on module PhotoExcitation.
"""
function testModule_PhotoExcitation(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-PhotoExcitation-new.sum")
    printstyled("\n\nTest the module  PhotoExcitation  ... \n", color=:cyan)
    ### Make the tests
    wa = Atomic.Computation(Atomic.Computation(), name="xx", grid=Radial.Grid(true),
                            nuclearModel=Nuclear.Model(36.),
                            initialConfigs=[Configuration("1s 2s^2"), Configuration("1s 2s 2p"), Configuration("1s 2p^2")],
                            finalConfigs  =[Configuration("1s 2s^2"), Configuration("1s 2s 2p"), Configuration("1s 2p^2")],
                            processSettings=PhotoExcitation.Settings([E1, M1], [UseCoulomb, UseBabushkin], true, true, true, false, true,
                                                                        LineSelection(), 0., 0., 1.0e6, Basics.ExpStokes(0., 0., 0.) ) )
    wb = perform(wa)
    ###
    Defaults.setDefaults("print summary: close", "")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-PhotoExcitation-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-PhotoExcitation-new.sum"),
                            "Photoexcitation integrated cross sections", 200)
    # The comparison above does not reach the statistical tensors. They are tested here with arbitrary amplitudes of two multipoles: for
    # unpolarized light, the alignment A_20 and A_40 of the excited level equal the anisotropy functions f_2 and f_4 of the decay to
    # the same lower level, and the multipoles do not interfere in the total population 2/(2J_i+1) SUM_L |A_L|^2.
    aLevel(J, parity) = Level(AngularJ64(J), AngularM64(J), parity, 1, 0., 0., false, ManyElectron.Basis(), Float64[])
    for  (Ji, Jf, mpa, mpb, parity) in [(1//2, 3//2, E1, M2, Basics.minus), (1//2, 3//2, M1, E2, Basics.plus),
                                        (1//1, 2//1, E1, M2, Basics.minus), (3//2, 5//2, M1, E2, Basics.plus)]
        values     = Dict(mpa => 0.8, mpb => 0.3)
        amplitudes = [PhotoEmission.MultipoleAmplitude(mp, EmPropertyC(ComplexF64(values[mp])))  for mp in [mpa, mpb]]
        f2, f4     = PhotoEmission.computeAnisotropyFunctions( PhotoEmission.Line(aLevel(Jf, parity), aLevel(Ji, Basics.plus), 1.,
                                                                                  EmProperty(0., 0.), EmProperty(0., 0.), amplitudes) )
        key        = Basics.LevelKey(LevelSymmetry(AngularJ64(Jf), parity), 1, 0., 1.)
        tensors    = PhotoExcitation.computeExcitedLevelTensors(4, AngularJ64(Ji), key, amplitudes, Basics.ExpStokes(0., 0., 0.),
                                                                Basics.Coulomb)
        rho(k)     = real( Statistical.tensorValue(k, 0, tensors; withZeros=true) )
        population = sqrt(Basics.twice(AngularJ64(Jf)) + 1) * rho(0)
        for  (sa, value, reference) in [("A_20", rho(2)/rho(0), real(f2.Coulomb)), ("A_40", rho(4)/rho(0), real(f4.Coulomb)),
                                        ("population", population, 2 / (2Ji + 1) * (0.8^2 + 0.3^2))]
            if  abs(value - reference) > 1.0e-10
                success = false;   println("** PhotoExcitation, $sa for J = $Ji -> $Jf with $mpa and $mpb:  $value  instead of  $reference")
            end
        end
    end
    testPrint("testModule_PhotoExcitation()::", success)
    return(success)
end


"""
`TestFrames.testModule_PhotoIonization(; short::Bool=true)`  ... tests on module PhotoIonization.
"""
function testModule_PhotoIonization(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-PhotoIonization-new.sum")
    printstyled("\n\nTest the module  PhotoIonization  ... \n", color=:cyan)
    ### Make the tests
    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-5, h = 5.0e-2, hp = 2.0e-2, rbox = 10.0)
    wa = Atomic.Computation(Atomic.Computation(), name="xx", grid=grid, nuclearModel=Nuclear.Model(36.),
                            initialConfigs=[Configuration("1s^2 2s^2 2p^6")],
                            finalConfigs  =[Configuration("1s^2 2s^2 2p^5"), Configuration("1s^2 2s 2p^6") ],
                            processSettings=PhotoIonization.Settings(PhotoIonization.Settings(), multipoles=[E1, M1], photonEnergies=[3000., 4000.],
                                                                     calcAnisotropy=true, printBefore=true,
                                                                     lineSelection=LineSelection(true, indexPairs=[(1,1), (1,2)])) )
    wb = perform(wa; output=true)
    piLines = wb[PhotoIonization.Settings]
    ###
    Defaults.setDefaults("print summary: close", "")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-PhotoIonization-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-PhotoIonization-new.sum"), "Total photoionization c", 10)
    # Check the summed (grand-total) cross sections separately: they must stay consistent with the
    # line-resolved table above, of which they are the sum over all final levels.
    success = success  &&
              testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-PhotoIonization-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-PhotoIonization-new.sum"),
                                "Total photoionization cross sections, summed", 15)
    # ----------------------------------------------------------------------------------------------------------
    # TWO EXACT INVARIANTS, added 01-Sep-2026, and they test something the comparison above CANNOT.

    # `testCompareFiles` is a REGRESSION check: it asks whether today's numbers match a stored .sum file. That
    # file was produced by this same code, so a systematically wrong NORMALISATION agrees with it forever. This
    # module had exactly such a fault -- until 28-Aug-2026 one route used 4 pi^2 alpha omega |d|^2, the textbook
    # expression for a DIPOLE matrix element, while JAC's amplitude is built on j_L(alpha omega r) and already
    # carries a power of alpha omega, so the prefactor must go as 1/(alpha omega). A correct formula applied to
    # the wrong object, invisible to any stored reference.

    # Every check below is a statement that must hold exactly, so none needs a reference and none can drift.
    # Checks (1) and (2) test the TOTAL cross section; (3) tests the M_f-resolved PARTIAL ones, which became
    # testable on 03-Sep-2026 when they were rebuilt as sigma_total * p(M_f) from the statistical tensor.
    function hydrogenicCs(Z::Float64, x::Float64)
        # x = omega/omega_threshold, so every Z is the SAME physical point on the cross-section curve.
        # NuclearField is asked for explicitly: a one-electron system in a field built from its own density is
        # repelled by itself, which is what put these two gauges 24-30 % apart for weeks.
        omega = x * Z^2/2                                                # threshold = Z^2/2 Hartree for 1s
        # THE GRID IS A SCALED COPY, and it is NOT Basics.recommendedGrid. That function sizes the box from the
        # BOUND orbitals alone and returns rbox = 18.09 a.u. for H 1s -- too short to hold the outgoing
        # photoelectron, on which these same two gauges come out 1.090, 1.073 and 0.840 at x = 1.5, 2, 3 instead
        # of 1, and the cross section is 1.4 % low. Nothing warns: Continuum.gridConsistency checks the STEP
        # against the electron's wavelength and Bsplines.checkGridRepresentation checks BOUND orbitals, so a box
        # too short for the continuum falls between them. Measured 01-Sep-2026; carried as its own item.
        # Everything scales as 1/Z, so the three charges below are the same calculation in scaled units and the
        # 1/Z^2 law is exact rather than approximate.
        grid  = Radial.Grid(Radial.Grid(false); rnt = 2.0e-6/Z, h = 5.0e-2, hp = 1.0e-2/Z, rbox = 30.0/Z)
        asf   = AsfSettings(AsfSettings(); scField = Basics.NuclearField())
        piS   = PhotoIonization.Settings(PhotoIonization.Settings(); multipoles = [E1],
                        gauges = [UseCoulomb, UseBabushkin], printBefore = false,
                        photonEnergies = [Defaults.convertUnits("energy: from atomic to eV", omega)])
        wc = Atomic.Computation(Atomic.Computation(), name = "H-like", grid = grid,
                 nuclearModel   = Nuclear.Model(Z, PointNucleus()),
                 initialConfigs = [Configuration("1s")],   initialAsfSettings = asf,
                 finalConfigs   = [Configuration("1s^0")], finalAsfSettings   = asf, processSettings = piS)
        wd = redirect_stdout(devnull) do;  perform(wc; output = true)[PhotoIonization.Settings]  end
        return( wd[1].crossSection )
    end

    printTest, iostream = Defaults.getDefaults("test flag/stream")

    # (1) THE TWO GAUGES AGREE ON A ONE-ELECTRON SYSTEM. For an exact hydrogenic wavefunction the length and
    #     velocity forms of the dipole are equivalent, so Coulomb/Babushkin is 1 exactly. This ratio sat at
    #     1.24-1.30 for weeks and was blamed on the continuum machinery; the cause was the self-interaction above.
    for  Z  in [1.0, 2.0]
        cs = hydrogenicCs(Z, 2.0)
        if  abs(cs.Coulomb / cs.Babushkin - 1.0) > 1.0e-3
            success = false
            if printTest   info(iostream, "PhotoIonization, Z = $Z: gauges give Cou/Bab = " *
                                          "$(cs.Coulomb/cs.Babushkin), not 1")   end
        end
    end

    # (2) THE HYDROGENIC Z-SCALING, an absolute statement about the whole curve rather than one point. At fixed
    #     x = omega/omega_threshold every H-like ion is a scaled copy of hydrogen and the 1s cross section goes
    #     exactly as 1/Z^2; departures are the O((alpha Z)^2) relativistic terms. A wrong power of omega or of Z
    #     anywhere in the prefactor cannot satisfy this.
    csRef = hydrogenicCs(1.0, 2.0).Babushkin
    for  Z  in [2.0, 3.0]
        cs = hydrogenicCs(Z, 2.0).Babushkin
        if  abs( cs * Z^2 / csRef - 1.0 ) > 2.0e-2
            success = false
            if printTest   info(iostream, "PhotoIonization, Z = $Z: Z^2 sigma = $(cs*Z^2) against sigma(Z=1) = " *
                                          "$csRef, a departure of $(abs(cs*Z^2/csRef - 1.0)) from the 1/Z^2 law")  end
        end
    end

    # (3) THE PARTIAL CROSS SECTIONS SUM TO THE TOTAL, AND DO SO NON-TRIVIALLY. sigma(M_f) is built as
    #     sigma_total * p(M_f), with p(M_f) the normalised sublevel population taken from the statistical tensor,
    #     so the sum rule is an identity rather than a coincidence -- see computePartialCrossSectionUnpolarized.
    #     Three statements are checked together, and the third is what stops the first passing vacuously:
    #       (a) SUM_{M_f} sigma(M_f) = sigma_total exactly, in BOTH gauges;
    #       (b) sigma(M_f) = sigma(-M_f), since unpolarized light carries alignment but no orientation;
    #       (c) a J_f = 1/2 level is exactly isotropic, a rank-2 alignment being impossible below J = 1, while a
    #           J_f >= 3/2 level here is NOT isotropic -- so the sum rule is not being satisfied by giving every
    #           sublevel an equal share.
    #     This is the invariant that four earlier attempts on the partials would each have failed: the residue ran
    #     from 3.10 to 9.00 times alpha^2 and differed between two levels of the SAME J_i and J_f.
    isotropicSeen = false;   anisotropicSeen = false
    for  line in piLines
        Jf = line.finalLevel.J;   MfList = Basics.projections(Jf)
        sC = 0.;   sB = 0.;   fractions = Float64[]
        for  Mf in MfList
            wa2 = PhotoIonization.computePartialCrossSectionUnpolarized(Mf, line)
            sC  = sC + wa2.Coulomb;   sB = sB + wa2.Babushkin
            push!(fractions, wa2.Babushkin)
        end
        for  (cs, sm, gauge)  in ((line.crossSection.Coulomb, sC, "Coulomb"), (line.crossSection.Babushkin, sB, "Babushkin"))
            if  cs != 0.  &&  abs(sm/cs - 1.0) > 1.0e-8
                success = false
                if printTest   info(iostream, "PhotoIonization, J_f = $(string(Jf)), $gauge: the partial cross " *
                                              "sections sum to $sm against a total of $cs, a ratio of $(sm/cs)")   end
            end
        end
        # (b) M_f and -M_f must carry the same cross section; the list is ordered -J_f ... +J_f.
        for  i = 1:length(fractions)
            if  abs(fractions[i] - fractions[end+1-i]) > 1.0e-8 * max(abs(fractions[i]), 1.0e-30)
                success = false
                if printTest   info(iostream, "PhotoIonization, J_f = $(string(Jf)): sigma(M_f) and sigma(-M_f) " *
                                              "differ, $(fractions[i]) against $(fractions[end+1-i])")   end
            end
        end
        # (c) isotropic exactly at J_f = 1/2, and NOT isotropic above it.
        spread = maximum(fractions) - minimum(fractions)
        if      Basics.twice(Jf) == 1   &&  spread > 1.0e-8 * max(maximum(fractions), 1.0e-30)
            success = false
            if printTest   info(iostream, "PhotoIonization: a J_f = 1/2 level cannot be aligned, yet its " *
                                          "partial cross sections spread by $spread")   end
        elseif  Basics.twice(Jf) == 1   isotropicSeen   = true
        elseif  Basics.twice(Jf) >= 3   &&  spread > 1.0e-8 * maximum(fractions)   anisotropicSeen = true
        end
    end
    if  !isotropicSeen  ||  !anisotropicSeen
        success = false
        if printTest   info(iostream, "PhotoIonization: the partial-cross-section invariant is vacuous -- an " *
                                      "isotropic J_f = 1/2 level and an anisotropic J_f >= 3/2 level are both " *
                                      "needed, seen = ($isotropicSeen, $anisotropicSeen)")   end
    end

    testPrint("testModule_PhotoIonization()::", success)
    return(success)
end


"""
`TestFrames.testModule_PhotoIonizationInterference(; short::Bool=true)`  ... tests on module
    PhotoIonizationInterference; a success::Bool is returned.
"""
function testModule_PhotoIonizationInterference(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-PhotoIonizationInterference-new.sum")
    printstyled("\n\nTest the module  PhotoIonizationInterference  ... \n", color=:cyan)
    # A SANITY test on the module's own internal consistency, needing no stored reference, the time-reversed
    # counterpart of TestFrames.testModule_PhotoRecombinationInterference's own check. With includeResonance =
    # false the coherent sum must collapse to plain photoionization, so the module has to reproduce
    # PhotoIonization exactly -- not approximately, since it is then evaluating the same amplitude -- and both
    # the resonant and the interference term must be identically zero. Be-like Fe22+ is the TIME REVERSE of
    # example-Dx.jl branch a's own Li-like Fe23+ system: the SAME three configurations, with initial and final
    # swapped relative to the recombination picture.
    success  = true;   printTest, iostream = Defaults.getDefaults("test flag/stream")
    grid     = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 4.0)
    Defaults.setDefaults("standard grid", grid)
    nModel   = Nuclear.Model(26.)
    photonEnergies = [2200.0]   # ionization threshold (f-i) measured at 1944.6 eV; this clears it with margin
    iConfigs = [Configuration("1s^2 2s^2")];   mConfigs = [Configuration("1s 2s^2 2p")]
    fConfigs = [Configuration("1s^2 2s")]

    piSet   = PhotoIonization.Settings(PhotoIonization.Settings(); multipoles=[E1], gauges=[UseCoulomb],
                  photonEnergies=photonEnergies, calcAnisotropy=false, printBefore=false)
    piLines = perform( Atomic.Computation(Atomic.Computation(), name="PI reference", grid=grid, nuclearModel=nModel,
                  initialConfigs=iConfigs, finalConfigs=fConfigs, processSettings=piSet);
                  output=true )[PhotoIonization.Settings]
    priiSet  = PhotoIonizationInterference.Settings(PhotoIonizationInterference.Settings();
                  multipoles=[E1], gauges=[UseCoulomb], photonEnergies=photonEnergies,
                  includePI=true, includeResonance=false, calcAnisotropy=false, printBefore=false)
    priiPaths = perform( Atomic.Computation(Atomic.Computation(), name="PI limit of the interference module",
                  grid=grid, nuclearModel=nModel, initialConfigs=iConfigs, intermediateConfigs=mConfigs,
                  finalConfigs=fConfigs, processSettings=priiSet);
                  output=true )[PhotoIonizationInterference.Settings]

    if  length(priiPaths) == 0
        success = false
        if printTest   info(iostream, "no interference pathways were returned")   end
    end
    for  p  in  priiPaths
        # (1) the resonant and interference terms must vanish IDENTICALLY when the resonance is switched off
        if  p.crossSectionResonant.Coulomb != 0.0   ||   p.interference.Coulomb != 0.0
            success = false
            if printTest   info(iostream, "with includeResonance = false, sigma_resonant = " *
                                "$(p.crossSectionResonant.Coulomb) and interference = $(p.interference.Coulomb); " *
                                "both must be identically zero")   end
        end
        # (2) what remains must BE photoionization, evaluated by the other module
        for  l  in  piLines
            if  abs(l.photonEnergy - p.photonEnergy) < 1.0e-10  &&  l.finalLevel.index == p.finalLevel.index
                ratio = p.crossSectionPI.Coulomb / l.crossSection.Coulomb
                if  abs(ratio - 1.0) > 1.0e-8
                    success = false
                    if printTest   info(iostream, "the PI limit gives $(p.crossSectionPI.Coulomb) against " *
                                        "PhotoIonization's $(l.crossSection.Coulomb), ratio $ratio")   end
                end
            end
        end
    end

    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_PhotoIonizationInterference()::", success)
    return(success)
end


"""
`TestFrames.testModule_PhotonPair(; short::Bool=true)`
    ... tests module PhotonPair -- the joint polarization density matrix of an emitted photon pair and the
        entanglement observables read off it -- together with the ONE thing the MultiPhotonTransition side of that
        feature adds, namely that a pair request a scheme cannot honour is REFUSED rather than ignored.

        WHY IDENTITIES AND CLOSED FORMS, AND NOT A STORED NUMBER. Every check here is satisfiable only by the right
        formula and needs no reference file, no grid and no SCF, so the test runs in milliseconds and cannot go stale
        against an orbital set. The Werner state `p |Bell> + (1-p) I/4` pins FOUR routines at once against closed
        forms that disagree with each other away from p = 1, which is what makes it sharp: concurrence (3p-1)/2,
        fidelity (1+3p)/4, CHSH 2 sqrt(2) p and purity p^2 + (1-p^2)/4. The purity-concurrence-Stokes identity
        C = sqrt(1 - r^2) then links three INDEPENDENT code paths -- the Wootters eigenvalues of rho rho-tilde, the
        partial trace, and the Stokes projection -- so an index slip in any one of them breaks it. Azimuthal
        invariance tests the two Wigner D-functions: an unpolarized atom is isotropic about z, and a common
        rotation of both detectors multiplies every amplitude of one (M_i, M_f) term by the SAME phase, which
        cancels in the Gram matrix, so rho must be EXACTLY unchanged.

        WHAT THIS TEST WOULD NOT SEE, which matters more than what it does. It is blind to the RADIAL amplitudes
        entirely -- they are supplied throughout as arbitrary complex numbers, so nothing here says a computed
        amplitude is right. Checks (1) to (6) are built on a single rank K, or on a matrix written down directly, and
        so are blind to the relative weight between the ranks; check (7) is not, and the difference is worth stating
        exactly. It asserts that the two consumers of one assembly AGREE on that weight -- measured 04-Dec-2026, a
        (2K+1) re-weighting of the rate shows up there as an 11.4 % discrepancy against a 1e-12 tolerance. It does
        NOT assert that the flat weight is the physically correct one; whether the angle-integrated rate owes a
        (2K+1) is the open clause of challenge S22, a physics judgement, and this test neither settles it nor should
        be read as settling it.

        ONE CALIBRATION IS BUILT INTO CHECK (7) AND MUST NOT BE UNDONE: its synthetic amplitudes depend on the
        channel's own omega, not on its index. An index-only fill gives the two time orderings equal amplitudes, the
        exchange phase (-1)^(L1+L2-K) then cancels K = 1 exactly for E1E1, and the check silently degenerates to
        K = 0 alone -- where (2K+1) = 1 and the re-weighting above becomes invisible. That is how it was first
        written, and the blindness was found by calibrating rather than by its failing. A value::Bool is returned.
"""
function testModule_PhotonPair(; short::Bool=true)
    printstyled("\n\nTest the module  PhotonPair  ... density matrix, observables, and the refusal guard \n", color=:cyan)
    success = true

    # (1) THE WERNER STATE: four closed forms at once, and they disagree with each other away from p = 1
    bell = zeros(ComplexF64, 4, 4);    bell[1,1] = 0.5;  bell[1,4] = 0.5;  bell[4,1] = 0.5;  bell[4,4] = 0.5
    for  p  in  (0., 0.2, 1/3, 0.5, 0.8, 1.0)
        # the identity is written out rather than taken from LinearAlgebra, which TestFrames does not import
        rho  = p * bell
        for  i = 1:4    rho[i,i] = rho[i,i] + (1. - p) / 4.    end
        obs  = PhotonPair.computeObservables( PhotonPair.DensityMatrix(PhotonPair.Geometry(), rho, rho) )
        want = ( max(0., (3p - 1.)/2.), (1. + 3p)/4., 2sqrt(2.) * p, p^2 + (1. - p^2)/4. )
        got  = ( obs.concurrence.Coulomb, obs.fidelity.Coulomb, obs.bellCHSH.Coulomb, obs.purity.Coulomb )
        for  (nm, w, g)  in  zip(("concurrence", "fidelity", "CHSH", "purity"), want, got)
            ok = abs(w - g) < 1.0e-10
            ok || (success = false)
            ok || @printf("   ** Werner p = %.4f:  %s = %+.12f, must be %+.12f\n", p, nm, g, w)
        end
    end
    @printf("   (1) Werner closed forms at six p, four observables each      %s\n", success ? "OK" : "FAILED")

    # (2) A REAL 2E1 PAIR: one K = 0 E1E1 channel, an arbitrary complex reduced amplitude, J = 1/2 -> 1/2.
    #     Its two geometric limits ARE the claim this module exists to make.
    Ji   = AngularJ64(1//2);    Jf = AngularJ64(1//2)
    chs  = [ PhotonPair.Channel(AngularJ64(0), E1, E1, Basics.Coulomb,    0.37 - 0.11im),
             PhotonPair.Channel(AngularJ64(0), E1, E1, Basics.Babushkin, -0.52 + 0.29im) ]
    limits = [ (PhotonPair.Geometry(),      1.0, 2sqrt(2.), "back-to-back: maximally entangled"),
               (PhotonPair.Geometry(pi/2),  0.0, 2.0,       "90 degrees:   separable, on the classical bound") ]
    ok2 = true
    for  (geo, wantC, wantS, label)  in  limits
        obs = PhotonPair.computeObservables( PhotonPair.computeDensityMatrix(chs, Ji, Jf, geo) )
        for  (gn, wc, ws)  in  (("Coulomb", obs.concurrence.Coulomb, obs.bellCHSH.Coulomb),
                                ("Babushkin", obs.concurrence.Babushkin, obs.bellCHSH.Babushkin))
            if  abs(wc - wantC) > 1.0e-7  ||  abs(ws - wantS) > 1.0e-7
                ok2 = false;   success = false
                @printf("   ** %s [%s]:  C = %+.9f (want %+.9f),  S = %+.9f (want %+.9f)\n",
                        label, gn, wc, wantC, ws, wantS)
            end
        end
    end
    @printf("   (2) 2E1 limits: C = 1, S = 2 sqrt(2) at 180 deg;  C = 0, S = 2 at 90 deg   %s\n", ok2 ? "OK" : "FAILED")

    # (3) C = sqrt(1 - r^2) FOR A PURE PAIR, r being the length of one photon's Stokes vector. Three independent
    #     code paths must agree; the purity is asserted first, since the identity holds for a PURE state only.
    ok3 = true
    for  theta  in  (1.0pi, 3pi/4, 2pi/3, pi/4)   # Float64, the one-argument Geometry taking ::Float64
        dm  = PhotonPair.computeDensityMatrix(chs, Ji, Jf, PhotonPair.Geometry(theta))
        obs = PhotonPair.computeObservables(dm)
        for  (gn, pu, cc, st)  in  (("Coulomb",   obs.purity.Coulomb,   obs.concurrence.Coulomb,   obs.stokes1),
                                    ("Babushkin", obs.purity.Babushkin, obs.concurrence.Babushkin, obs.stokes2))
            isC = (gn == "Coulomb")
            r2  = sum( (isC ? [st.P1.Coulomb, st.P2.Coulomb, st.P3.Coulomb]
                            : [st.P1.Babushkin, st.P2.Babushkin, st.P3.Babushkin]).^2 )
            if  abs(pu - 1.0) > 1.0e-7
                ok3 = false;   success = false
                @printf("   ** theta = %.4f [%s]: purity %.9f, so the pure-state identity does not apply\n", theta, gn, pu)
            elseif  abs(cc - sqrt(max(0., 1. - r2))) > 1.0e-6
                ok3 = false;   success = false
                @printf("   ** theta = %.4f [%s]: C = %.9f but sqrt(1 - r^2) = %.9f\n",
                        theta, gn, cc, sqrt(max(0., 1. - r2)))
            end
        end
    end
    @printf("   (3) purity = 1 and C = sqrt(1 - r^2) at four angles, both gauges         %s\n", ok3 ? "OK" : "FAILED")

    # (4) AZIMUTHAL INVARIANCE: rotating BOTH detectors about z changes nothing, exactly
    ok4 = true
    for  dphi  in  (0.3, 1.7, -2.4)
        a = PhotonPair.computeDensityMatrix(chs, Ji, Jf, PhotonPair.Geometry(0., 0.,        2pi/3, 0.))
        b = PhotonPair.computeDensityMatrix(chs, Ji, Jf, PhotonPair.Geometry(0., dphi, 2pi/3, dphi))
        wa = maximum( abs.(a.Coulomb - b.Coulomb) );   wb = maximum( abs.(a.Babushkin - b.Babushkin) )
        if  max(wa, wb) > 1.0e-12
            ok4 = false;   success = false
            @printf("   ** common rotation by %.3f moved rho by %.3e (Coulomb) / %.3e (Babushkin)\n", dphi, wa, wb)
        end
    end
    @printf("   (4) rho invariant under a common azimuthal rotation of both detectors    %s\n", ok4 ? "OK" : "FAILED")

    # (5) PHOTON EXCHANGE: with equal multipoles and K = 0 the pair is symmetric, so swapping the two detection
    #     directions must permute the basis states |+-> and |-+> and leave everything else alone.
    swap = [1, 3, 2, 4]
    a    = PhotonPair.computeDensityMatrix(chs, Ji, Jf, PhotonPair.Geometry(0.4, 0.9, 2.1, 0.3))
    b    = PhotonPair.computeDensityMatrix(chs, Ji, Jf, PhotonPair.Geometry(2.1, 0.3, 0.4, 0.9))
    wa   = maximum( abs(a.Coulomb[i,j] - b.Coulomb[swap[i],swap[j]])  for i = 1:4, j = 1:4 )
    ok5  = wa < 1.0e-12
    ok5 || (success = false)
    ok5 || @printf("   ** exchanging the two photons moved rho by %.3e\n", wa)
    @printf("   (5) photon-exchange symmetry of the K = 0 E1E1 pair                      %s\n", ok5 ? "OK" : "FAILED")

    # (6) THE REFUSAL GUARD of the MultiPhotonTransition side: a pair request must RAISE where it cannot be met,
    #     never be silently dropped. Three cases that must refuse and one that must be allowed.
    pp   = PhotonPair.Settings(PhotonPair.Settings(); geometries=[PhotonPair.Geometry()], calcConcurrence=true)
    set  = MultiPhotonTransition.Settings(MultiPhotonTransition.Settings(); photonPair=pp)
    noGeo = MultiPhotonTransition.Settings(MultiPhotonTransition.Settings();
                photonPair=PhotonPair.Settings(PhotonPair.Settings(); calcConcurrence=true))
    mustRefuse = [ (MultiPhotonTransition.TwoPhotonAbsorptionScheme(),            set,   "absorption scheme"),
                   (MultiPhotonTransition.TwoPhotonAbsorptionBichromaticScheme(), set,   "bichromatic scheme"),
                   (MultiPhotonTransition.ThreePhotonEmissionScheme(),            set,   "three-photon scheme"),
                   (MultiPhotonTransition.TwoPhotonEmissionScheme(),              noGeo, "flags but no geometry") ]
    ok6 = true
    for  (scheme, st, label)  in  mustRefuse
        try    MultiPhotonTransition.checkPhotonPairIsHonoured(scheme, st)
               ok6 = false;   success = false
               println("   ** $label was NOT refused -- a pair request would be silently ignored")
        catch  ;   end
    end
    try    MultiPhotonTransition.checkPhotonPairIsHonoured(MultiPhotonTransition.TwoPhotonEmissionScheme(), set)
    catch  e;  ok6 = false;   success = false
               println("   ** the emission scheme REFUSED a legitimate pair request:  $e")
    end
    @printf("   (6) guard refuses 4 impossible requests and allows the legitimate one    %s\n", ok6 ? "OK" : "FAILED")

    # (7) THE MultiPhotonTransition SIDE, on a hand-built line so that no SCF and no grid is needed: the rate and
    #     the pair state must come from ONE assembly. This is the check that would catch a future edit changing
    #     the K-weight in only one of the two consumers -- the thing the extraction was done to make impossible.
    iLevel = Level(AngularJ64(1//2), AngularM64(0), Basics.plus, 1, 0.375, 0., false, Basis(), Float64[])
    fLevel = Level(AngularJ64(1//2), AngularM64(0), Basics.plus, 1, 0.,    0., false, Basis(), Float64[])
    mpSet  = MultiPhotonTransition.Settings(MultiPhotonTransition.Settings();
                  scheme = MultiPhotonTransition.TwoPhotonEmissionScheme(
                               MultiPhotonTransition.AbstractMultiPhotonProperty[MultiPhotonTransition.EnergyDiffCs()], 2),
                  multipoles = [E1], gauges = [UseCoulomb, UseBabushkin],
                  photonPair = PhotonPair.Settings(PhotonPair.Settings();
                                   geometries = [PhotonPair.Geometry(), PhotonPair.Geometry(pi/3)],
                                   calcConcurrence = true, calcBellCHSH = true, calcStokes = true, printMatrix = true) )
    # the channel SKELETON comes from the module's own generator, so every lookup key matches by construction;
    # the amplitudes are then arbitrary, since nothing below depends on their values
    shs = MultiPhotonTransition.Sharing_2pEmission[]
    for  sh  in  MultiPhotonTransition.determineSharingsAndChannels(fLevel, iLevel, 0.375, mpSet)
        chx = MultiPhotonTransition.ReducedChannel_2pEmission[]
        for  (n, ch)  in  enumerate(sh.channels)
            # THE AMPLITUDE MUST DEPEND ON THE CHANNEL'S OWN omega, not on its index alone.  An index-only fill
            # gives the two time orderings EQUAL amplitudes, and for E1E1 the exchange phase (-1)^(L1+L2-K) is
            # then -1 at K = 1, so the K = 1 coupled amplitude cancels EXACTLY -- leaving only K = 0 and making
            # the sum below blind to any K-dependent re-weighting.  Measured: |U(K=1)| = 0.0000 with such a fill.
            amp = (0.11n + 0.3 + 1.7ch.omega1) - (0.07n - 0.2 + 0.9ch.omega2)im
            push!(chx, MultiPhotonTransition.ReducedChannel_2pEmission(ch.K, ch.omega1, ch.omega2, ch.multipole1,
                              ch.multipole2, ch.gauge, ch.Jsym, amp) )
        end
        push!(shs, MultiPhotonTransition.Sharing_2pEmission(sh.omega1, sh.omega2, sh.weight, EmProperty(0.), chx))
    end
    line = MultiPhotonTransition.Line_2pEmission(iLevel, fLevel, EmProperty(0.), shs)
    ok7  = true
    for  sharing  in  line.sharings,  g  in  (Basics.Coulomb, Basics.Babushkin)
        cps = MultiPhotonTransition.computeCoupledAmplitudes_2pEmission(sharing, line, g, mpSet)
        # J = 1/2 -> 1/2 with E1E1 gives K = {0, 1}, hence exactly two coupled amplitudes
        if  length(cps) != 2
            ok7 = false;  success = false
            println("   ** the assembly gave $(length(cps)) coupled amplitudes for E1E1, J = 1/2 -> 1/2, not 2")
        end
        wa = 0.;   for ch in cps    wa = wa + abs(ch.amplitude)^2    end
        wa = wa * 32pi * Defaults.getDefaults("alpha")^2 / (Basics.twice(iLevel.J) + 1) * sharing.omega1 * sharing.omega2
        wb = MultiPhotonTransition.computeEnergyDiffCs(sharing, line, g, mpSet)
        if  abs(wa - wb) > 1.0e-12 * max(abs(wa), 1.0e-300)
            ok7 = false;  success = false
            @printf("   ** the rate %.17e is not the incoherent sum %.17e over the assembly's amplitudes\n", wb, wa)
        end
    end
    # and the display path itself must run;  it is reached by nothing else in the suite
    try    MultiPhotonTransition.displayPhotonPairObservables(devnull, [line], mpSet)
    catch  e;   ok7 = false;   success = false
                println("   ** displayPhotonPairObservables raised:  $e")
    end
    @printf("   (7) one assembly feeds both the rate and the pair state;  display path runs   %s\n", ok7 ? "OK" : "FAILED")

    testPrint("testModule_PhotonPair()::", success)

    return( success )
end


"""
`TestFrames.testModule_PhotoRecombination(; short::Bool=true)`  ... tests on module PhotoRecombination.
"""
function testModule_PhotoRecombination(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-PhotoRecombination-new.sum")
    printstyled("\n\nTest the module  PhotoRecombination  ... \n", color=:cyan)
    ### Make the tests
    grid = Radial.Grid(Radial.Grid(true), rnt = 2.0e-5,h = 5.0e-2, hp = 1.0e-2, rbox = 6.5)
    wa = Atomic.Computation(Atomic.Computation(), name="xx", grid=grid, nuclearModel=Nuclear.Model(12.),
                            initialConfigs=[Configuration("1s^2")],
                            finalConfigs  =[Configuration("1s^2 2s"), Configuration("1s^2 3s"), Configuration("1s^2 3p"), Configuration("1s^2 3d")],
                            processSettings=PhotoRecombination.Settings([E1, M1], [UseCoulomb, UseBabushkin], [10.],
                                                    [2.18, 21.8, 218.0], false, false, false, false, true, 4, LineSelection(), nothing ) )
    wb = perform(wa)
    ###
    Defaults.setDefaults("print summary: close", "")
    # Make the comparison with approved data
    success = testCompareFiles( joinpath(@__DIR__, "..", "test", "approved", "test-PhotoRecombination-approved.sum"),
                                joinpath(@__DIR__, "..", "test", "test-PhotoRecombination-new.sum"), "Photorecombination cross sections", 10)
    testPrint("testModule_PhotoRecombination()::", success)
    return(success)
end


"""
`TestFrames.testModule_PhotoRecombination_anisotropyNormalization(; short::Bool=true)`
    ... tests the NORMALIZATION of PhotoRecombination.computeAnisotropyParameter through its own nu = 0 sum rule.

        WHY A SUM RULE AND NOT A STORED NUMBER.  W(theta) = (sigma/4pi) [1 + Sum_nu beta_nu P_nu(cos theta)] is
        normalized by beta_0 = 1, and at nu = 0 every Clebsch-Gordan and 6j in the expression collapses to a
        Kronecker delta, so the identity holds for ANY amplitudes whatever -- no physics case, no reference file,
        no grid.  That is exactly what was missing: the routine returned precisely half of every beta_nu from the
        day it was written until 09-Sep-2026 and the suite stayed green throughout, because
        test-PhotoRecombination-approved.sum carries no beta column and the interference test runs with
        calcAnisotropy = false.  A factor of two is invisible to every test that never evaluates the quantity.

        The test uses ARBITRARY complex amplitudes and two unrelated (J_i, J_f) couplings, so it constrains the
        normalization alone and cannot be satisfied by a lucky case.  A value::Bool is returned.
"""
function testModule_PhotoRecombination_anisotropyNormalization(; short::Bool=true)
    printstyled("\n\nTest the module  PhotoRecombination  ... anisotropy normalization (nu = 0 sum rule) \n", color=:cyan)
    success = true

    # Two unrelated couplings, and amplitudes chosen to be irregular on purpose: the identity must not depend on them.
    cases = [ (AngularJ64(1//2), AngularJ64(0),   [-1,  1, -2],  "J_i = 1/2 -> J_f = 0"),
              (AngularJ64(1),    AngularJ64(3//2),[ 1, -2,  2],  "J_i = 1   -> J_f = 3/2") ]
    for  (Ji, Jf, kappas, label)  in  cases
        iLevel = Level(Ji, AngularM64(0), Basics.plus,  1, 0., 0., false, Basis(), Float64[])
        fLevel = Level(Jf, AngularM64(0), Basics.minus, 1, 0., 0., false, Basis(), Float64[])
        pws    = PhotoRecombination.PartialWave[]
        for  (n, kappa)  in  enumerate(kappas)
            # THE COMPOUND SYMMETRY IS  initial ion (x) free electron,  and it must then reach the FINAL level
            # through the photon multipole: the nu = 0 sum rule contains a 6j {J Jp 0; Lp L Jf} that enforces
            # triangle(J, L, Jf) exactly, so a channel violating it contributes nothing and a test built from
            # such channels measures nothing.  (Built from the FINAL level first, which is wrong here and
            # returned beta_0 = 0 for every case.)
            j    = AngularMomentum.kappa_j(kappa)
            syms = LevelSymmetry[]
            for  Jt  in  AngularMomentum.allowedTotalSymmetries(LevelSymmetry(Ji, Basics.plus), kappa)
                if  AngularMomentum.isTriangle(Jt.J, AngularJ64(1), Jf)    push!(syms, Jt)    end
            end
            chs = PhotoRecombination.Channel[]
            for  (m, sym)  in  enumerate(syms)
                amp = EmPropertyC( (0.3n + 0.7m) + (0.2n - 0.5m)im, (0.4n - 0.1m) + (0.6n + 0.3m)im )
                push!(chs, PhotoRecombination.Channel(sym, [MultipoleAmplitude(E1, amp)]) )
            end
            isempty(chs)  &&  continue
            push!(pws, PhotoRecombination.PartialWave(kappa, 1.0, 0.0, chs))
        end
        line  = PhotoRecombination.Line(iLevel, fLevel, 1.0, 2.0, 0., 1., EmProperty(0.), pws)
        beta0 = PhotoRecombination.computeAnisotropyParameter(0, line)
        for  (gauge, value)  in  (("Coulomb", beta0.Coulomb), ("Babushkin", beta0.Babushkin))
            ok = abs(value - 1.0) < 1.0e-10
            ok || (success = false)
            @printf("   %-24s  %-10s  beta_0 = %+.12f   %s\n", label, gauge, value, ok ? "" : "  <-- MUST BE 1")
        end
    end
    testPrint("testModule_PhotoRecombination_anisotropyNormalization()::", success)

    return(success)
end


"""
`TestFrames.testModule_PhotoRecombinationInterference(; short::Bool=true)`  ... tests on module
    PhotoRecombinationInterference; a success::Bool is returned.
"""
function testModule_PhotoRecombinationInterference(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-PhotoRecombinationInterference-new.sum")
    printstyled("\n\nTest the module  PhotoRecombinationInterference  ... \n", color=:cyan)
    # A SANITY test on the module's own internal consistency, needing no stored reference.  With includeDR =
    # false the coherent sum must collapse to plain radiative recombination, so the module has to reproduce
    # PhotoRecombination exactly -- not approximately, since it is then evaluating the same amplitude -- and
    # both the resonant and the interference term must be identically zero.  Li-like Fe23+ is used because it
    # is the case of examples/example-Dx.jl, branch a, and is cheap at maxKappa = 2 and one energy.
    success  = true;   printTest, iostream = Defaults.getDefaults("test flag/stream")
    grid     = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 4.0)
    Defaults.setDefaults("standard grid", grid)
    nModel   = Nuclear.Model(26.)
    energies = [2000.0]
    iConfigs = [Configuration("1s^2 2s")];   mConfigs = [Configuration("1s 2s^2 2p")]
    fConfigs = [Configuration("1s^2 2s^2")]

    prSet   = PhotoRecombination.Settings(PhotoRecombination.Settings(); multipoles=[E1], gauges=[UseCoulomb],
                  electronEnergies=energies, maxKappa=2, calcAnisotropy=false, printBefore=false)
    rrLines = perform( Atomic.Computation(Atomic.Computation(), name="RR reference", grid=grid, nuclearModel=nModel,
                  initialConfigs=iConfigs, finalConfigs=fConfigs, processSettings=prSet);
                  output=true )[PhotoRecombination.Settings]
    priSet   = PhotoRecombinationInterference.Settings(PhotoRecombinationInterference.Settings();
                  multipoles=[E1], gauges=[UseCoulomb], electronEnergies=energies, maxKappa=2,
                  includeRR=true, includeDR=false, calcAnisotropy=false, calcPolarization=false, printBefore=false)
    priPaths = perform( Atomic.Computation(Atomic.Computation(), name="RR limit of the interference module",
                  grid=grid, nuclearModel=nModel, initialConfigs=iConfigs, intermediateConfigs=mConfigs,
                  finalConfigs=fConfigs, processSettings=priSet);
                  output=true )[PhotoRecombinationInterference.Settings]

    if  length(priPaths) == 0
        success = false
        if printTest   info(iostream, "no interference pathways were returned")   end
    end
    for  p  in  priPaths
        # (1) the resonant and interference terms must vanish IDENTICALLY when DR is switched off
        if  p.crossSectionDR.Coulomb != 0.0   ||   p.interference.Coulomb != 0.0
            success = false
            if printTest   info(iostream, "with includeDR = false, sigma_DR = $(p.crossSectionDR.Coulomb) and " *
                                "interference = $(p.interference.Coulomb); both must be identically zero")   end
        end
        # (2) what remains must BE radiative recombination, evaluated by the other module
        for  l  in  rrLines
            if  abs(l.electronEnergy - p.electronEnergy) < 1.0e-10  &&  l.finalLevel.index == p.finalLevel.index
                ratio = p.crossSectionRR.Coulomb / l.crossSection.Coulomb
                if  abs(ratio - 1.0) > 1.0e-8
                    success = false
                    if printTest   info(iostream, "the RR limit gives $(p.crossSectionRR.Coulomb) against " *
                                        "PhotoRecombination's $(l.crossSection.Coulomb), ratio $ratio")   end
                end
            end
        end
    end

    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_PhotoRecombinationInterference()::", success)
    return(success)
end


"""
`TestFrames.testModule_RadiativeAuger(; short::Bool=true)`  
    ... tests the `RadiativeAuger` module on the K-LL radiative Auger decay of 1s-photoionized neon, in which one photon and
        one electron share the transition energy continuously. Needs no reference data: the four assertions are exact
        invariants of the computation rather than tabulated numbers, which is what makes them worth having while the
        absolute rates are still unvalidated.

        (1) ENERGY CONSERVATION, sharing by sharing: `omega + epsilon` must equal `E_i - E_f` to machine precision. A
            bookkeeping error anywhere between `determineEnergySharings` and the `Sharing` struct breaks this and nothing
            else in the suite would notice.
        (2) THE TWO TABLES MUST AGREE: the total rate this module prints is the Gauss-Legendre sum of the differential
            rates it prints beside it, so `totalRate == sum(weight * differentialRate)` is a consistency check between
            `displayTotalRates` and `displayDifferentialRates`. It is also what fails if the evaluated line list is ever
            again replaced by the unevaluated one, which is the defect repaired on 15-Dec-2026.
        (3) THE RATES ARE FINITE AND POSITIVE in both gauges -- a second-order sum over a Green expansion returns NaN as
            readily as a number when an energy denominator is mishandled.
        (4) THE PHOTON BAND LIES BELOW THE DIAGRAM LINE, which is the defining signature of the process: the largest
            `omega` must be smaller than the Ne K-alpha energy of 848.6 eV, since the electron always carries some of
            the transition energy away. Equivalently, the band's upper edge sits at the K-LL AUGER electron energy.

        WHAT THIS TEST CANNOT SEE: whether the rates are RIGHT. Every assertion above holds for an amplitude that is
        wrong by any constant factor, and the Coulomb and Babushkin totals of this very case disagree by a factor of
        about 30, which is not asserted here because it is not yet understood. The published target for validation is
        Kostroun and Baptista's 1976 second-order K-MM rate for free argon, 4 % of the Kbeta_1,3 rate. Returns success::Bool.
"""
function testModule_RadiativeAuger(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-RadiativeAuger-new.sum")
    printstyled("\n\nTest the RadiativeAuger module with ASF from an internally generated initial- and final-state multiplet: \n",
                color=:light_green)
    printstyled(  "------------------------------------------------------------------------------------------------------- \n",
                color=:light_green)
    success = true
    # NO setDefaults for the continuum method or its normalization here.  Those are GLOBAL and would leak into every test
    # that follows this one in runtests.jl:  on 15-Dec-2026 a "pure sine" set here and not restored made
    # testModule_ParticleScattering raise in its own normalization guard eleven tests later.  JAC's defaults -- the
    # B-spline Galerkin solution with Coulomb-function normalization -- are what this test runs on, and the four
    # assertions below are invariants rather than numbers, so they do not depend on that choice.
    grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 8.0)

    # The Green expansion must carry BOTH J = 1/2 parities: the two time orderings of the amplitude need the symmetry of
    # the scattering state and the symmetry of the initial level respectively (see RadiativeAuger.amplitude).
    refConfigs      = [Configuration("1s 2s^2 2p^6")]
    levelSymmetries = [LevelSymmetry(1//2, Basics.minus), LevelSymmetry(1//2, Basics.plus)]
    greenSettings   = GreenSettings(2, [0, 1], 0.01, true, LevelSelection())
    greenRep        = Representation("radiative Auger decay of 1s photoionized neon", Nuclear.Model(10.), Radial.Grid(true),
                                     refConfigs, GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(),
                                                                 levelSymmetries, 2, greenSettings) )
    raGreen         = generate(greenRep, output=true)[ResultKeys.GreenChannels]

    raSettings = RadiativeAuger.Settings([E1], [Basics.UseCoulomb, Basics.UseBabushkin], raGreen, 2, 2.0, false,
                                         CoulombInteraction(), LineSelection(true, indexPairs=[(1,1)]))
    wa = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger", grid=grid, nuclearModel=Nuclear.Model(10.),
                            initialConfigs=[Configuration("1s 2s^2 2p^6")],
                            finalConfigs  =[Configuration("1s^2 2s^2 2p^4")], processSettings = raSettings )
    lines = perform(wa, output=true)[RadiativeAuger.Settings]

    if  length(lines) == 0
        success = false
        println("  *** No radiative-Auger line was computed at all;  the remaining assertions have nothing to test.")
        testPrint("testModule_RadiativeAuger()::", success)
        Defaults.setDefaults("print summary: close", "")
        return( success )
    end

    for  line  in  lines
        energy   = line.initialLevel.energy - line.finalLevel.energy
        worstDev = 0.;    sumC = 0.;    sumB = 0.;    maxOmega = 0.
        for  sharing  in  line.sharings
            worstDev = max( worstDev, abs(sharing.omega + sharing.epsilon - energy) )
            sumC     = sumC + sharing.weight * sharing.differentialRate.Coulomb
            sumB     = sumB + sharing.weight * sharing.differentialRate.Babushkin
            maxOmega = max( maxOmega, sharing.omega )
            if  !isfinite(sharing.differentialRate.Coulomb)  ||  !isfinite(sharing.differentialRate.Babushkin)  ||
                sharing.differentialRate.Coulomb <= 0.       ||  sharing.differentialRate.Babushkin <= 0.
                success = false
                println("  *** A differential rate is not finite and positive:  omega = $(sharing.omega), " *
                        "rate = $(sharing.differentialRate) ")
            end
        end
        # (1) energy conservation
        println("  (1) worst |omega + epsilon - (E_i - E_f)| over $(length(line.sharings)) sharings:  $worstDev ")
        if  worstDev > 1.0e-10
            success = false
            println("  *** The photon and the electron do not share exactly the transition energy. ")
        end
        # (2) the printed total is the Gauss-Legendre sum of the printed differential rates
        devC = abs(line.totalRate.Coulomb   - sumC) / max(abs(line.totalRate.Coulomb),   1.0e-30)
        devB = abs(line.totalRate.Babushkin - sumB) / max(abs(line.totalRate.Babushkin), 1.0e-30)
        println("  (2) total rate against the weighted sum of the differential rates:  Coulomb $devC,  Babushkin $devB ")
        if  devC > 1.0e-12  ||  devB > 1.0e-12
            success = false
            println("  *** The total rate is not the weighted sum of the differential rates;  the two printed tables " *
                    "describe different quantities. ")
        end
        # (3) and (4)
        println("  (3) total rate:  Coulomb $(line.totalRate.Coulomb),  Babushkin $(line.totalRate.Babushkin)  [a.u.] ")
        kAlpha = Defaults.convertUnits("energy: to atomic", 848.6)
        println("  (4) largest omega:  " *
                "$(Defaults.convertUnits("energy: from atomic", maxOmega)) eV,  against the Ne K-alpha line at 848.6 eV ")
        if  maxOmega >= kAlpha
            success = false
            println("  *** A radiative-Auger photon carries at least the full diagram-line energy, which leaves the " *
                    "electron with none;  the energy sharing is not being applied. ")
        end
    end

    testPrint("testModule_RadiativeAuger()::", success)
    Defaults.setDefaults("print summary: close", "")
    return( success )
end


"""
`TestFrames.testModule_ResonantImpactIonization(; short::Bool=true)`  ... tests on module ResonantImpactIonization;
    a success::Bool is returned.
"""
function testModule_ResonantImpactIonization(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-ResonantImpactIonization-new.sum")
    printstyled("\n\nTest the module  ResonantImpactIonization  ... \n", color=:cyan)
    # The module's own example, example-Fl.jl, is a cascade that takes 72-88 s -- far too heavy for the suite, and
    # its headline check (the 158 branching sums coming out at exactly 1) is one its own comment warns about: it
    # tests the ARITHMETIC and never the completeness, so a decay route left out of the configuration lists is
    # missing from the denominator too and the sum is 1 regardless.

    # What IS checked here are the SCALING LAWS and BOUNDS of the strength formulas, which are exact, which no
    # implementation can satisfy by accident, and which need no computation at all:
    #     S_0 = pi^2/k^2 * A_capture * (2J_d + 1)/(2J_i + 1)
    # is linear in the capture rate, proportional to the statistical-weight ratio, and falls as 1/k^2; while the
    # sequential and simultaneous strengths are S_0 times branchings that cannot exceed 1, so neither may ever
    # exceed S_0 -- more strength into one route than was captured in the first place would be a defect that no
    # comparison against a literature total would necessarily reveal.
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")
    E = 1.0;    A = 1.0e13;    RII = ResonantImpactIonization

    # (1) exact linearity in the capture rate
    s1 = RII.resonanceStrength(E, A, 3, 1);    s2 = RII.resonanceStrength(E, 2A, 3, 1)
    if  abs(s2 - 2*s1) > 1.0e-12 * abs(s2)
        success = false
        if printTest   info(iostream, "resonanceStrength is not linear in the capture rate: $s1 and $s2")   end
    end
    # (2) the statistical-weight ratio (2J_d+1)/(2J_i+1), exactly
    for  (jd2, ji2)  in  [(1,1), (3,1), (5,3), (7,1), (0,4)]
        wa = RII.resonanceStrength(E, A, jd2, ji2);    wb = RII.resonanceStrength(E, A, ji2, ji2)
        if  abs(wa/wb - (jd2 + 1.)/(ji2 + 1.)) > 1.0e-12
            success = false
            if printTest   info(iostream, "weight ratio for 2Jd,2Ji = $jd2,$ji2 is $(wa/wb), must be " *
                                          "$((jd2+1.)/(ji2+1.))")   end
        end
    end
    # (3) the 1/k^2 fall-off. At these energies k^2 = 2E to within the relativistic correction, so the strength
    #     ratio between E and 2E must be 2 to better than a part in 1e3.
    r = RII.resonanceStrength(0.5, A, 3, 1) / RII.resonanceStrength(1.0, A, 3, 1)
    if  abs(r - 2.0) > 1.0e-3
        success = false
        if printTest   info(iostream, "the strength ratio between E and 2E is $r, must be 2 to O(alpha^2 E)")   end
    end
    # (4) a non-positive resonance energy and a vanishing width both give EXACTLY zero
    if  RII.resonanceStrength(0., A, 3, 1) != 0.  ||  RII.resonanceStrength(-1., A, 3, 1) != 0.
        success = false
        if printTest   info(iostream, "resonanceStrength must be exactly 0 at non-positive energy")   end
    end
    if  RII.sequentialStrength(E, A, 3, 1, A, 0., A, A) != 0.  ||  RII.simultaneousStrength(E, A, 3, 1, A, 0.) != 0.
        success = false
        if printTest   info(iostream, "a vanishing total width must give exactly 0")   end
    end
    # (5) NEITHER route may exceed the formation strength, and both saturate it when the branchings are 1
    s0 = RII.resonanceStrength(E, A, 3, 1)
    for  (aToN, gD, aN, gN)  in  [(0.3A, A, 0.5A, A), (A, A, A, A), (0.1A, A, 0.9A, A)]
        wa = RII.sequentialStrength(E, A, 3, 1, aToN, gD, aN, gN)
        if  wa > s0 * (1.0 + 1.0e-12)
            success = false
            if printTest   info(iostream, "sequentialStrength $wa exceeds the formation strength $s0")   end
        end
        if  aToN == gD  &&  aN == gN  &&  abs(wa - s0) > 1.0e-12 * s0
            success = false
            if printTest   info(iostream, "with both branchings 1, sequentialStrength $wa must equal $s0")   end
        end
    end
    for  (aDouble, gD)  in  [(0.25A, A), (A, A), (0.75A, A)]
        wa = RII.simultaneousStrength(E, A, 3, 1, aDouble, gD)
        if  wa > s0 * (1.0 + 1.0e-12)
            success = false
            if printTest   info(iostream, "simultaneousStrength $wa exceeds the formation strength $s0")   end
        end
        if  aDouble == gD  &&  abs(wa - s0) > 1.0e-12 * s0
            success = false
            if printTest   info(iostream, "with a branching of 1, simultaneousStrength $wa must equal $s0")   end
        end
    end
    # (6) shakeProbability is a probability, and it is EXACTLY zero when the electron's own orbital is among the
    #     final ones -- the projection is then complete and nothing can be shaken off.
    grid  = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 20.0)
    orb10 = HydrogenicIon.orbital(Subshell("1s_1/2"), Nuclear.Model(10.), grid)
    orb12 = HydrogenicIon.orbital(Subshell("1s_1/2"), Nuclear.Model(12.), grid)
    p0    = RII.shakeProbability(orb10, Radial.Orbital[orb10], grid)
    if  abs(p0) > 1.0e-6
        success = false
        if printTest   info(iostream, "shakeProbability against the electron's own orbital is $p0, must be 0")   end
    end
    p1 = RII.shakeProbability(orb10, Radial.Orbital[orb12], grid)
    if  !(0. <= p1 <= 1.)
        success = false
        if printTest   info(iostream, "shakeProbability = $p1 is outside [0,1]")   end
    end

    println(iostream, "ResonantImpactIonization: the strength formulas by their exact scaling laws -- linearity " *
                      "in the capture rate, the statistical-weight ratio, 1/k^2 -- and the bound that neither "   *
                      "route may exceed the formation strength. No cascade and no literature value.")
    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_ResonantImpactIonization()::", success)
    return( success )
end


"""
`TestFrames.testModule_StarkBroadening(; short::Bool=true)`
    ... tests module StarkBroadening on a small, cheap, REAL He-like C V (Z=6) 1s2p/1s^2 system: (i) of
        1s2p's four odd-parity levels, only the J=1- pair is E1-connected to the J=0+ ground (J=0- and
        J=2- are dipole-forbidden), so `StarkBroadening.computeLines` must return EXACTLY as many lines
        as `PhotoExcitation` independently finds nonzero oscillator strength for -- a forbidden (u,l) pair
        is not a spectral line and must not appear, and the full `Atomic.Computation`/`perform()` route
        must agree with the direct call; (ii) EVERY perturber found for a given reference level must
        carry the SAME oscillator strength `PhotoExcitation.computeLines` gives directly for that same
        (upper,lower) pair -- the faithfulness check that matters most here, since
        `StarkBroadening.gatherPerturbers` is a thin wrapper around that trusted machinery and must not
        silently diverge from it; (iii) a line's own two endpoints are themselves a legitimate dipole-
        connected pair, so u must appear among the perturbers found for l and vice versa -- the line's
        own transition is one of the channels that dephases it, not something excluded; (iv) with NO
        `method` given, `electronWidth`, `electronShift` and `profile` must all be `nothing`; (v)
        `Basics.SimplifiedModifiedSemiempiricalMethod`, on a REAL single-valence-electron case (Li-like
        C IV, 2s-2p, the physical scope this method assumes) must return a finite, positive
        `electronWidth` for every line and a `profile` that actually peaks near 1; (vi)
        `StarkBroadening.activeSubshell` must RAISE for the earlier He-like 1s2p case, which has TWO
        partially-occupied subshells (1s and 2p both open) -- the method's own scope boundary enforced
        rather than silently misapplied. A success::Bool is returned.
"""
function testModule_StarkBroadening(; short::Bool=true)
    printstyled("\n\nTest the module  StarkBroadening  ... \n", color=:cyan)
    success = true

    ni   = Nuclear.Model(6.)
    grid = Radial.Grid(true)
    asfSettings = AsfSettings()
    pxSettings  = PhotoExcitation.Settings(PhotoExcitation.Settings(); multipoles=[E1], gauges=[UseCoulomb, UseBabushkin])

    wbU      = SelfConsistent.performSCF([Configuration("1s 2p")], ni, grid, asfSettings; printout=false)
    wbL      = SelfConsistent.performSCF([Configuration("1s^2")],  ni, grid, asfSettings; printout=false)
    upperMp  = Hamiltonian.performCI(wbU.levels[1].basis, ni, grid, asfSettings; printout=false)
    lowerMp  = Hamiltonian.performCI(wbL.levels[1].basis, ni, grid, asfSettings; printout=false)

    sbSettings = StarkBroadening.Settings(StarkBroadening.Settings(); multipoles=[E1], gauges=[UseCoulomb, UseBabushkin],
                                             electronDensity=1.0e14, electronTemperature=10000.0)
    lines = StarkBroadening.computeLines(lowerMp, upperMp, grid, sbSettings; output=true)

    # (i) one line per (u,l) pair that PhotoExcitation itself finds a REAL (nonzero-oscillator-strength)
    # line for -- of the 4 odd-parity levels of 1s2p, only the J=1- pair is E1-connected to the J=0+
    # ground (J=0- and J=2- are dipole-forbidden), so exactly 2 lines are expected here.
    pxAll = PhotoExcitation.computeLines(upperMp, lowerMp, grid, pxSettings; output=true)
    nReal = length([pl for pl in pxAll if pl.oscStrength.Coulomb != 0.  ||  pl.oscStrength.Babushkin != 0.])
    if  length(lines) != nReal
        success = false;   println("  ** expected $(nReal) real (E1-allowed) lines, got $(length(lines))")
    end

    # ALSO exercise the full Atomic.Computation/perform() route once, end to end, and check it agrees.
    comp = Atomic.Computation(Atomic.Computation();
               name            = "test StarkBroadening", grid = grid, nuclearModel = ni,
               initialConfigs  = [Configuration("1s 2p")],   finalConfigs = [Configuration("1s^2")],
               processSettings = sbSettings )
    wb = perform(comp; output=true)
    if  length(wb[StarkBroadening.Settings]) != length(lines)
        success = false;   println("  ** perform() gave a different number of lines than the direct call")
    end

    # (ii) faithfulness: every perturber's stored oscillator strength must match PhotoExcitation's own,
    # computed independently for the SAME pair.
    checked = 0
    for  line in lines
        for  pc  in  vcat(line.perturbersUpper, line.perturbersLower)
            upperLev, lowerLev = pc.level.energy >= line.initialLevel.energy ?
                                     (pc.level, line.initialLevel) : (line.initialLevel, pc.level)
            # re-derive which of (initialLevel,finalLevel,pc.level) this contribution actually paired against
            reference = pc  in  line.perturbersUpper ? line.initialLevel : line.finalLevel
            upperLev, lowerLev = pc.level.energy >= reference.energy ? (pc.level, reference) : (reference, pc.level)
            pxLines = PhotoExcitation.computeLines( Multiplet("u", [upperLev]), Multiplet("l", [lowerLev]), grid, pxSettings; output=true)
            if  isempty(pxLines)   ||   abs(pxLines[1].oscStrength.Coulomb - pc.oscStrength.Coulomb) > 1.0e-10
                success = false;   println("  ** a stored perturber oscillator strength does not match PhotoExcitation's own")
            end
            checked += 1
        end
    end
    if  checked == 0
        success = false;   println("  ** no perturbers were found at all -- the search is empty")
    end

    # (iii) a line's OWN two endpoints are themselves a legitimate dipole-connected pair, so each line's
    # upper level u must appear among the perturbers found FOR l, and l among those found for u -- the
    # line's own transition is one of the channels that dephases it, not something to be excluded.
    for  line  in  lines
        if  !any( pc.level === line.finalLevel    for pc in line.perturbersUpper )
            success = false;   println("  ** the line's own lower level does not appear as a perturber of its upper level")
        end
        if  !any( pc.level === line.initialLevel   for pc in line.perturbersLower )
            success = false;   println("  ** the line's own upper level does not appear as a perturber of its lower level")
        end
    end

    # (iv) with NO method given (as above), no line may carry a computed width/shift/profile.
    if  any( !isnothing(line.electronWidth)  ||  !isnothing(line.electronShift)  ||  !isnothing(line.profile)  for line in lines )
        success = false
        println("  ** a line carries a non-nothing electronWidth/electronShift/profile with no method given")
    end

    # (v) SimplifiedModifiedSemiempiricalMethod (SMSE), on a REAL single-valence-electron case (Li-like C IV,
    # 2s-2p) -- the physical scope this method and StarkBroadening.activeSubshell assume.
    wbU2  = SelfConsistent.performSCF([Configuration("1s^2 2p")], ni, grid, asfSettings; printout=false)
    wbL2  = SelfConsistent.performSCF([Configuration("1s^2 2s")], ni, grid, asfSettings; printout=false)
    upperMp2 = Hamiltonian.performCI(wbU2.levels[1].basis, ni, grid, asfSettings; printout=false)
    lowerMp2 = Hamiltonian.performCI(wbL2.levels[1].basis, ni, grid, asfSettings; printout=false)
    ev_to_au = 1.0/Defaults.convertUnits("energy: from atomic to eV", 1.0)
    ionizationEnergy = lowerMp2.levels[1].energy + 64.49*ev_to_au     # NIST: C IV 2s ionization energy ~64.49 eV
    method = Basics.SimplifiedModifiedSemiempiricalMethod(ionizationEnergy, 4.0)
    sbSettings2 = StarkBroadening.Settings(StarkBroadening.Settings(); multipoles=[E1], gauges=[UseCoulomb],
                      electronDensity=1.0e17, electronTemperature=20000.0, method=method)
    lines2 = StarkBroadening.computeLines(lowerMp2, upperMp2, grid, sbSettings2; output=true)
    if  isempty(lines2)
        success = false;   println("  ** SMSE test case (Li-like C IV 2s-2p) found no lines at all")
    elseif  any( isnothing(ln.electronWidth)  ||  !isfinite(ln.electronWidth)  ||  ln.electronWidth <= 0.  for ln in lines2 )
        success = false;   println("  ** SMSE did not return a finite, positive electronWidth for every line")
    elseif  any( isnothing(ln.profile)  ||  maximum(ln.profile.intensity) < 0.999  for ln in lines2 )
        success = false;   println("  ** the Lorentzian profile built from the SMSE width does not peak near 1")
    end

    # (vi) activeSubshell's OWN scope guard: the earlier He-like 1s2p case has TWO partially-occupied
    # subshells (1s and 2p both open) and must RAISE rather than silently pick one.
    try
        StarkBroadening.activeSubshell(upperMp.levels[1])
        success = false;   println("  ** activeSubshell did not raise for a level with more than one open subshell")
    catch e
        !(e isa ErrorException)   &&   ( success = false;   println("  ** activeSubshell raised the wrong exception type") )
    end

    testPrint("testModule_StarkBroadening()::", success)
    return(success)
end


"""
`TestFrames.testModule_StrongField(; short::Bool=true)`
    ... tests module StrongField: (i) `uqComponent`'s own closed form (Eq. 22) -- the polarization vector is
        normalized at every (lambda,epsilon) and collapses to a single pure helicity component at epsilon=1;
        (ii) `volkovPhase` against its own closed form for a rectangular pulse (Eq. B1), the identity the
        module docstring records as checked to 1e-16; (iii) the 08-Dec-2026 regression, pinned directly:
        `pulseShapeIntegral1` must use the BOUND orbital's energy eps_i, not the detector energy eps_p, caught
        by an INDEPENDENT reconstruction of F_1[+omega] from the bare integral definition rather than by
        re-running a whole spectrum; (iv) the dispatch guard closed 09-Dec-2026 -- `CoulombVolkov`/`AtomVolkov`
        must raise `MethodError`, not silently reuse the plane-wave Volkov phase; (v) the ATI comb itself, on a
        small, cheap, REAL hydrogen-like krypton (Ip = 14 eV) 1s SCF (the case of example-Ie.jl, cut down to 19
        energy points): above-threshold peaks must be spaced by one photon energy omega, the energy-
        conservation consequence that holds for ANY correctly-implemented SFA amplitude; (vi) the
        `NonsequentialDoubleIonizationScheme` hybrid's classical return trajectory, against the textbook
        3.17*Up maximum return energy (a bare classical-mechanics check, no orbital or SCF needed); (vii) its
        Mott knock-out cross section's two algebraic properties -- exact symmetry under theta -> pi-theta, and
        exact vanishing when the return energy does not exceed `settings.ip2`; (viii)
        `QuantumFluctuationAtiScheme`'s sampler `squeezedQuadratureSample`, at large N and independent of any
        orbital/SCF -- an isotropic noise disk at squeezingR=0, and the expected exp(4*r) variance ratio
        between its two orthogonal axes at squeezingR>0; (ix) the scheme's physics wrapper, reusing (v)'s own
        orbital/beam -- exact reduction to the plain deterministic ATI spectrum at zero noise, and that
        `nSamples<1`/`vacuumNoiseLevel<0` both raise; (x) `HighOrderAboveThresholdIonizationScheme` (HATI)'s
        zero-potential regression, also reusing (v)'s own orbital/beam -- at `potential=Radial.Potential()`
        the rescattering term T1 is identically zero and T0+T1 must be BYTE-IDENTICAL to the plain T0-only
        spectrum. A genuinely nonzero potential is NOT exercised here -- see example-Ip.jl. A success::Bool
        is returned.
"""
function testModule_StrongField(; short::Bool=true)
    printstyled("\n\nTest the module  StrongField  ... closed forms, the eps_i regression, the Volkov guard, and the ATI comb \n", color=:cyan)
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")

    # (i) uqComponent (Eq. 22): normalized at every (lambda,epsilon); a single pure helicity component at
    #     epsilon=1 (circular polarization), the sign set by lambda.
    okI = true
    for  lambda in (1, -1),  epsilon in (0.0, 0.3, 0.7, 1.0)
        u1, um1 = StrongField.uqComponent(1, lambda, epsilon), StrongField.uqComponent(-1, lambda, epsilon)
        nrm = u1^2 + um1^2
        if  abs(nrm - 1.0) > 1.0e-12
            okI = false
            if printTest   info(iostream, "StrongField: lambda=$lambda epsilon=$epsilon, |u1|^2+|u-1|^2=$nrm, must be 1")   end
        end
    end
    for  lambda in (1, -1)
        u1, um1 = StrongField.uqComponent(1, lambda, 1.0), StrongField.uqComponent(-1, lambda, 1.0)
        want1, wantm1 = lambda == 1 ? (-1.0, 0.0) : (0.0, 1.0)
        if  abs(u1-want1) > 1.0e-12  ||  abs(um1-wantm1) > 1.0e-12
            okI = false
            if printTest   info(iostream, "StrongField: lambda=$lambda at epsilon=1, u1=$u1 u-1=$um1, want $want1/$wantm1")   end
        end
    end
    okI  ||  (success = false)
    @printf("   (i) uqComponent: normalized at 4 ellipticities, pure helicity at epsilon=1    %s\n", okI ? "OK" : "FAILED")

    # (ii) volkovPhase (Eq. B1) against its own closed form for a RECTANGULAR pulse.
    env2  = Pulse.RectangularEnvelope(3);   omega2 = 0.06
    okII  = true
    for  (p, thetap, t, cep) in ((0.8, pi/3, 15.0, 0.0), (1.2, pi/4, 40.0, pi/2), (0.5, pi/2, 80.0, pi))
        beam2 = Pulse.PlaneWaveBeam(0.35, omega2, cep)
        got   = StrongField.volkovPhase(t, p, thetap, 0.0, beam2, env2, 1, 0.3)
        Up    = beam2.A0^2/4;   epsp = p^2/2;   a = beam2.A0*p*sin(thetap)/(sqrt(2)*omega2);   xi = cep
        want  = (epsp+Up)*t + a*(sin(omega2*t+xi) - sin(xi))
        if  abs(got-want) > 1.0e-10
            okII = false
            if printTest   info(iostream, "StrongField: p=$p thetap=$thetap t=$t, volkovPhase=$got, closed form=$want")   end
        end
    end
    okII  ||  (success = false)
    @printf("   (ii) volkovPhase vs its own closed form (rectangular pulse, Eq. B1)    %s\n", okII ? "OK" : "FAILED")

    # (iii) THE 08-Dec-2026 REGRESSION, pinned directly: pulseShapeIntegral1 must use eps_i, not eps_p -- using
    #       eps_p a second time here erases the only tau-linear phase that survives and silently kills the
    #       entire ATI comb. An INDEPENDENT reconstruction of F1[+omega] from the bare integral definition,
    #       built here from scratch rather than by calling pulseShapeIntegral1's own machinery, catches either
    #       direction of this bug immediately -- no SCF, no spectrum, no eyeballing a comb.
    okIII = true
    for  (p, thetap, epsi) in ((0.9, pi/3, -0.5), (1.3, 2pi/5, -0.3))
        beam3 = Pulse.PlaneWaveBeam(0.3, omega2, pi/4)
        got   = StrongField.pulseShapeIntegral1(1, epsi, p, thetap, 0.0, beam3, env2, Volkov.PlaneWaveVolkov(), 1, 0.4)
        Tp    = 2pi*env2.cycles/omega2
        Up    = beam3.A0^2/4;   epsp = p^2/2;   a = beam3.A0*p*sin(thetap)/(sqrt(2)*omega2);   xi = beam3.cep
        SV(tau)        = (epsp+Up)*tau + a*(sin(omega2*tau+xi) - sin(xi))
        integrand(tau) = cis( -(epsi+omega2)*tau + SV(tau) )
        I     = QuadGK.quadgk(integrand, 0.0, Tp)[1]
        want  = beam3.A0 * cis(-beam3.cep) * I
        if  abs(got-want) > 1.0e-9
            okIII = false
            if printTest   info(iostream, "StrongField: p=$p, F1[+omega]=$got, independent reconstruction=$want")   end
        end
    end
    okIII  ||  (success = false)
    @printf("   (iii) pulseShapeIntegral1 uses eps_i not eps_p -- the 08-Dec-2026 regression, pinned    %s\n", okIII ? "OK" : "FAILED")

    # (iv) THE DISPATCH GUARD closed 09-Dec-2026: CoulombVolkov/AtomVolkov must raise MethodError, not silently
    #      reuse the plane-wave Volkov phase.
    okIV  = true
    beam4 = Pulse.PlaneWaveBeam(0.3, omega2, pi/4)
    for  volk in (Volkov.CoulombVolkov(1.0), Volkov.AtomVolkov())
        try
            StrongField.pulseShapeIntegral1(1, -0.5, 0.8, pi/3, 0.0, beam4, env2, volk, 1, 0.0)
            okIV = false
            if printTest   info(iostream, "StrongField: pulseShapeIntegral1 with $(typeof(volk)) did not raise")   end
        catch e
            if  !(e isa MethodError)
                okIV = false
                if printTest   info(iostream, "StrongField: wrong exception type $(typeof(e)) for $(typeof(volk))")   end
            end
        end
    end
    okIV  ||  (success = false)
    @printf("   (iv) pulseShapeIntegral1/2 refuse CoulombVolkov/AtomVolkov via MethodError    %s\n", okIV ? "OK" : "FAILED")

    # (v) THE ATI COMB: above-threshold peaks are spaced by exactly one photon energy omega -- see
    #     example-Ie.jl for the full energy-conservation argument. H-like 1s (Ip=14 eV), 19 energy points,
    #     calibrated 09-Dec-2026 against example-Ie.jl's own full 30-point run (dominant peaks at eps_p/omega
    #     = 3.06, 4.08, 4.93 here -- the SAME positions, cut down from the same comb) to land on a window and
    #     a dominant-peak threshold that resolve the comb's first two spacings (1.02, 0.85) without also
    #     picking up the ~0.5*omega sub-structure (order 1e-8, see example-Ie.jl's own header comment); the
    #     0.85 spacing is a real feature of the comb here, not grid noise, so the tolerance below must cover it.
    Defaults.setDefaults("print summary: open", "test-StrongField-new.sum")
    Ip_au  = 14.0 / Defaults.convertUnits("energy: from atomic to eV", 1.0);   Zeff = sqrt(2*Ip_au)
    nm5    = Nuclear.Model(Zeff, Nuclear.PointNucleus())
    grid5  = Basics.recommendedGrid([Configuration("1s")], nm5; printout=false)
    wa5    = Atomic.Computation(Atomic.Computation(), name="H-like 1s, Ip=14 eV, StrongField suite test",
                       grid=grid5, nuclearModel=nm5, configs=[Configuration("1s")],
                       asfSettings=AsfSettings(AsfSettings(); scField=Basics.NuclearField(), generateScf=true))
    mp5    = redirect_stdout(devnull) do;   perform(wa5; output=true)[ResultKeys.Multiplet]   end
    orb5   = mp5.levels[1].basis.orbitals[Subshell("1s_1/2")]

    omega5    = 0.057
    iAu5      = Defaults.convertUnits("intensity: from W/cm^2 to atomic", 5.0e13)
    beam5     = Pulse.PlaneWaveBeam(Pulse.computeFieldAmplitude(iAu5, omega5), omega5, Float64(pi))
    env5      = Pulse.SinSquaredEnvelope(2)
    energies5 = [ k*0.17*omega5  for k = 15:33 ]     # eps_p/omega ~ 2.55 .. 5.61, 19 points
    set5      = StrongField.Settings(StrongField.Settings(); lambda=1, epsilon=1.0,
                       thetas=[pi/2], phis=[0.0], energies=energies5, lpMax=1)
    comp5     = StrongField.Computation(StrongField.AboveThresholdIonizationScheme(), nm5, grid5, orb5, beam5, env5, set5)
    vals5     = StrongField.perform(comp5)[(pi/2, 0.0)]

    # keep only the DOMINANT peaks (order 1e-7, per example-Ie.jl's own reading) -- the ~0.5*omega sub-structure
    # (order 1e-8) is real but not this check's business
    maxp     = maximum(vals5)
    domPeaks = [ energies5[ie]/omega5  for ie = 2:length(vals5)-1
                     if  vals5[ie] > vals5[ie-1] && vals5[ie] > vals5[ie+1] && vals5[ie] > 0.3*maxp ]
    okV = length(domPeaks) >= 2
    if  okV
        spacings5 = [ domPeaks[i+1]-domPeaks[i]  for i = 1:length(domPeaks)-1 ]
        okV = all( abs(s-1.0) < 0.2  for s in spacings5 )
        okV  ||  ( if printTest   info(iostream, "StrongField: dominant-peak spacings=$spacings5, each must be ~1.0")   end )
    else
        if printTest   info(iostream, "StrongField: fewer than two dominant peaks resolved")   end
    end
    okV  ||  (success = false)
    @printf("   (v) ATI comb: dominant peaks spaced by one photon energy omega    %s\n", okV ? "OK" : "FAILED")

    # (vi) NSDI hybrid: the classical return trajectory's maximum return energy must approach the textbook
    #      3.17*Up as the pulse lengthens -- a bare classical-mechanics check (no orbital/SCF needed), reusing
    #      beam5's own A0/omega. The approach is MONOTONIC but slow (measured 11-Dec-2026 on this exact
    #      omega/A0: 0.23*Up at 2 cycles, 2.19*Up at 6, 3.07*Up at 20 -- the short-pulse envelope-curvature
    #      pattern already accepted elsewhere in this module, e.g. example-Ih.jl's own residuals), so a
    #      20-cycle pulse and a loose 0.2*Up tolerance are both needed here, not merely convenient; the root-
    #      finding itself is cheap regardless of cycle count (a closed-form alpha(t,tau), no quadrature).
    env6   = Pulse.SinSquaredEnvelope(20)
    Up6    = beam5.A0^2/4;   Tcycle6 = 2*pi/omega5;   Tp6 = 2*pi*20/omega5
    tau06  = Tp6/2
    bestE6 = 0.0
    for  tau in range(tau06, tau06+Tcycle6, length=60)
        tr, eret = StrongField.classicalReturnTrajectory(beam5, env6, omega5, tau)
        !isnan(eret)  &&  eret > bestE6  &&  (bestE6 = eret)
    end
    okVI = abs(bestE6/Up6 - 3.17) < 0.2
    okVI  ||  ( if printTest   info(iostream, "StrongField: NSDI classical cutoff = $(bestE6/Up6)*Up, want ~3.17*Up")   end )
    okVI  ||  (success = false)
    @printf("   (vi) NSDI classical return-energy cutoff ~ 3.17*Up    %s\n", okVI ? "OK" : "FAILED")

    # (vii) NSDI hybrid: the Mott knock-out cross section's two algebraic properties, independent of orbitals
    #       or pulses entirely.
    xs1 = StrongField.mottKnockoutCrossSection(0.5, 0.9);   xs2 = StrongField.mottKnockoutCrossSection(0.5, pi-0.9)
    okVIIa = abs(xs1-xs2) < 1.0e-10 * max(abs(xs1), 1.0)
    okVIIb = StrongField.mottKnockoutCrossSection(-0.3, 0.9) == 0.0
    okVII  = okVIIa && okVIIb
    okVII  ||  ( if printTest   info(iostream, "StrongField: Mott symmetry/threshold check failed, xs1=$xs1 xs2=$xs2")   end )
    okVII  ||  (success = false)
    @printf("   (vii) NSDI Mott cross section: exchange symmetry and exact below-threshold zero    %s\n", okVII ? "OK" : "FAILED")

    # (viii) QuantumFluctuationAtiScheme's sampler, at large N and independent of any orbital/SCF: an
    #        isotropic noise disk at squeezingR=0 (no preferred quadrature), and the expected exp(4*r)
    #        variance ratio between the two orthogonal quadrature axes at squeezingR=1 -- 200,000 draws keep
    #        the sample-variance statistical error under ~0.3%, far inside the tolerances used here.
    n8 = 200_000
    rngA8 = Random.MersenneTwister(99);   varA0_iso = 0.0;   varCep_iso = 0.0
    for  _ = 1:n8
        dA0, dCep = StrongField.squeezedQuadratureSample(rngA8, 0.0, 0.0, 0.03)
        varA0_iso  += dA0^2;   varCep_iso += dCep^2
    end
    varA0_iso /= n8;   varCep_iso /= n8
    okVIIIa = abs(varA0_iso/varCep_iso - 1.0) < 0.05

    rngB8 = Random.MersenneTwister(99);   varA0_sq = 0.0;   varCep_sq = 0.0
    for  _ = 1:n8
        dA0, dCep = StrongField.squeezedQuadratureSample(rngB8, 1.0, 0.0, 0.03)
        varA0_sq  += dA0^2;   varCep_sq += dCep^2
    end
    varA0_sq /= n8;   varCep_sq /= n8
    okVIIIb = abs(varA0_sq/varCep_sq / exp(4.0) - 1.0) < 0.05
    okVIII  = okVIIIa && okVIIIb
    okVIII  ||  ( if printTest   info(iostream, "StrongField: squeezedQuadratureSample isotropy/anisotropy ratios " *
                                                 "$(varA0_iso/varCep_iso)/$(varA0_sq/varCep_sq), want 1.0/$(exp(4.0))")   end )
    okVIII  ||  (success = false)
    @printf("   (viii) QuantumFluctuationAtiScheme sampler: isotropic at r=0, exp(4r) anisotropy at r=1    %s\n", okVIII ? "OK" : "FAILED")

    # (ix) QuantumFluctuationAtiScheme's physics wrapper, reusing (v)'s own orbital/beam/envelope: at zero
    #      noise it must reduce EXACTLY to the plain deterministic ATI spectrum already computed as vals5 --
    #      a regression check against code already trusted elsewhere in this module -- and both settings this
    #      scheme cannot honour (nSamples<1, vacuumNoiseLevel<0) must raise rather than run silently past it.
    set9  = StrongField.Settings(set5; energies=energies5[1:5], squeezingR=0.0, vacuumNoiseLevel=0.0, nSamples=15, seed=5)
    comp9 = StrongField.Computation(StrongField.QuantumFluctuationAtiScheme(), nm5, grid5, orb5, beam5, env5, set9)
    res9  = StrongField.perform(comp9)
    meanS9 = res9.spectra[(pi/2, 0.0)].mean
    okIXa  = maximum(abs.(meanS9 .- vals5[1:5]) ./ vals5[1:5]) < 1.0e-10

    okIXb = true
    try
        StrongField.perform(StrongField.Computation(StrongField.QuantumFluctuationAtiScheme(), nm5, grid5, orb5, beam5, env5,
                             StrongField.Settings(set9; nSamples=0)))
        okIXb = false
    catch e
        !(e isa ErrorException)   &&   (okIXb = false)
    end

    okIXc = true
    try
        StrongField.perform(StrongField.Computation(StrongField.QuantumFluctuationAtiScheme(), nm5, grid5, orb5, beam5, env5,
                             StrongField.Settings(set9; vacuumNoiseLevel=-0.1)))
        okIXc = false
    catch e
        !(e isa ErrorException)   &&   (okIXc = false)
    end

    okIX = okIXa && okIXb && okIXc
    okIX  ||  ( if printTest   info(iostream, "StrongField: QuantumFluctuationAtiScheme wrapper check failed, " *
                                               "zero-noise reldev=$(maximum(abs.(meanS9 .- vals5[1:5]) ./ vals5[1:5])), " *
                                               "nSamples guard=$okIXb, vacuumNoiseLevel guard=$okIXc")   end )
    okIX  ||  (success = false)
    @printf("   (ix) QuantumFluctuationAtiScheme wrapper: exact zero-noise reduction, both guards raise    %s\n", okIX ? "OK" : "FAILED")

    # (x) HighOrderAboveThresholdIonizationScheme (HATI): the zero-potential regression, reusing (v)'s own
    #     orbital/beam/envelope/spectrum. At `potential = Radial.Potential()` (the default), `Volkov.
    #     potentialMomentumSpace` returns exactly 0.0 at every (p',Omega_p') node, so `computeHighOrderAmplitude`
    #     short-circuits its own interpolant-building entirely (`if Vq != 0.0`) and T1 is identically zero --
    #     this check costs essentially nothing beyond (v)'s own already-paid SCF, and must give T0+T1 BYTE-
    #     IDENTICAL to the plain T0-only spectrum vals5. A genuinely nonzero potential is NOT exercised here --
    #     it needs a `pPrimeMax` tuned close to p (example-Ip.jl's own finding) and costs ~70s per point even
    #     at a coarse quadrature, which is example-branch territory, not suite territory.
    setXhati  = StrongField.Settings(set5; potential=Radial.Potential())
    compXhati = StrongField.Computation(StrongField.HighOrderAboveThresholdIonizationScheme(), nm5, grid5, orb5, beam5, env5, setXhati)
    specXhati = StrongField.perform(compXhati)[(pi/2, 0.0)]
    okX = maximum(abs.(specXhati .- vals5)) == 0.0
    okX  ||  ( if printTest   info(iostream, "StrongField: HATI zero-potential regression failed, max abs diff = " *
                                              "$(maximum(abs.(specXhati .- vals5)))")   end )
    okX  ||  (success = false)
    @printf("   (x) HATI zero-potential regression: T0+T1 byte-identical to T0-only    %s\n", okX ? "OK" : "FAILED")

    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_StrongField()::", success)
    return(success)
end


"""
`TestFrames.testModule_ThreeBodyRecombination(; short::Bool=true)`
    ... tests module ThreeBodyRecombination on a small, cheap, REAL Li-like/Be-like carbon (Z=6) pair,
        1s^2 2s (3 electrons) capturing into 1s^2 2s^2 (4 electrons): (i) the direct `computeLines` call
        and the full `Atomic.Computation`/`perform()` route must agree on the number of lines and on every
        line's own `rateCoefficient`; (ii) the Saha/Milne formula itself must be reproduced EXACTLY by
        hand from the line's own stored `eiiRateCoefficient`, `bindingEnergy` and the two levels' own
        statistical weights -- a regression check on the arithmetic and the unit conversion, not a
        physics validation; (iii) the Maxwellian rate integral must be numerically CONVERGED: an
        independently reduced (16-point) quadrature must agree with the module's own (32-point) default to
        a tight relative tolerance; (iv) `alpha^TBR` must DECREASE as `T_e` increases, the qualitative
        signature every three-body-recombination rate must show (favored at LOW temperature, the opposite
        trend from its own inverse ionization process); (v) `ThreeBodyRecombination.capturedSubshell` must
        RAISE for a pair not related by a single capture (here, TWO subshells changing occupation at once);
        (vi) `computeLines` must SKIP (not raise on) a pair with the SAME electron count, since no capture
        at all connects them. A success::Bool is returned.
"""
function testModule_ThreeBodyRecombination(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-ThreeBodyRecombination-new.sum")
    printstyled("\n\nTest the module  ThreeBodyRecombination  ... \n", color=:cyan)
    success = true

    ni   = Nuclear.Model(6.)
    grid = Radial.Grid(true)
    asfSettings = AsfSettings()

    wbI = SelfConsistent.performSCF([Configuration("1s^2 2s")],   ni, grid, asfSettings; printout=false)
    wbF = SelfConsistent.performSCF([Configuration("1s^2 2s^2")], ni, grid, asfSettings; printout=false)
    initialMp = Hamiltonian.performCI(wbI.levels[1].basis, ni, grid, asfSettings; printout=false)
    finalMp   = Hamiltonian.performCI(wbF.levels[1].basis, ni, grid, asfSettings; printout=false)

    tbrSettings = ThreeBodyRecombination.Settings(ThreeBodyRecombination.Settings();
                      eiiModel=ImpactIonization.BEBmodel(), electronTemperature=20000.0)
    lines = ThreeBodyRecombination.computeLines(finalMp, initialMp, ni, grid, tbrSettings; output=true)

    if  isempty(lines)
        success = false;   println("  ** no lines found at all for a genuine single-electron-capture pair")
    end

    # ALSO exercise the full Atomic.Computation/perform() route once, end to end, and check it agrees.
    comp = Atomic.Computation(Atomic.Computation();
               name            = "test ThreeBodyRecombination", grid = grid, nuclearModel = ni,
               initialConfigs  = [Configuration("1s^2 2s")],   finalConfigs = [Configuration("1s^2 2s^2")],
               processSettings = tbrSettings )
    wb = perform(comp; output=true)
    if  length(wb[ThreeBodyRecombination.Settings]) != length(lines)
        success = false;   println("  ** perform() gave a different number of lines than the direct call")
    elseif  any( abs(wb[ThreeBodyRecombination.Settings][k].rateCoefficient - lines[k].rateCoefficient) >
                 1.0e-10*abs(lines[k].rateCoefficient)   for k = 1:length(lines) )
        success = false;   println("  ** perform() gave a different rateCoefficient than the direct call")
    end

    # (ii) the Saha/Milne formula, reproduced BY HAND from the line's own stored ingredients -- a
    # regression check on the arithmetic and the unit conversion, not a physics validation.
    toCm3 = Defaults.convertUnits("length: from atomic to cm", 1.0)^3 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    toCm6 = Defaults.convertUnits("length: from atomic to cm", 1.0)^6 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    Te_au = Defaults.convertUnits("temperature: from Kelvin to (Hartree) units", tbrSettings.electronTemperature)
    for  ln  in  lines
        gRatio   = (Basics.twice(ln.finalLevel.J) + 1) / (2*(Basics.twice(ln.initialLevel.J) + 1))
        kEII_au  = ln.eiiRateCoefficient / toCm3
        expected = kEII_au * gRatio * (2*pi/Te_au)^1.5 * exp(ln.bindingEnergy/Te_au) * toCm6
        if  abs(expected - ln.rateCoefficient) > 1.0e-8*abs(ln.rateCoefficient)
            success = false;   println("  ** the Saha/Milne formula was not reproduced from the line's own stored quantities")
        end
    end

    # (iii) quadrature convergence: an independently reduced (16-point) rule must agree with the module's
    # own 32-point default to a tight relative tolerance.
    for  ln  in  lines
        k16 = ThreeBodyRecombination.eiiRateCoefficient(ln.capturedSubshell, finalMp.levels[1], ni, grid, tbrSettings; nPoints=16)
        k32 = ThreeBodyRecombination.eiiRateCoefficient(ln.capturedSubshell, finalMp.levels[1], ni, grid, tbrSettings; nPoints=32)
        if  abs(k16 - k32) > 1.0e-3*abs(k32)
            success = false;   println("  ** the Maxwellian rate integral has not converged between 16 and 32 quadrature points")
        end
    end

    # (iv) alpha^TBR must DECREASE as T_e increases -- the qualitative signature of three-body
    # recombination, the opposite trend from its own inverse (electron-impact ionization).
    hotSettings = ThreeBodyRecombination.Settings(tbrSettings; electronTemperature=40000.0)
    hotLines    = ThreeBodyRecombination.computeLines(finalMp, initialMp, ni, grid, hotSettings; output=true)
    if  length(hotLines) != length(lines)
        success = false;   println("  ** the hotter run found a different number of lines")
    elseif  any( hotLines[k].rateCoefficient >= lines[k].rateCoefficient   for k = 1:length(lines) )
        success = false;   println("  ** alpha^TBR did not decrease when T_e was raised")
    end

    # (v) capturedSubshell's OWN scope guard: a pair with TWO subshells changing occupation at once (here,
    # 2s emptied while 2p^2 fills) is not a single capture and must RAISE.
    wbF2     = SelfConsistent.performSCF([Configuration("1s^2 2p^2")], ni, grid, asfSettings; printout=false)
    finalMp2 = Hamiltonian.performCI(wbF2.levels[1].basis, ni, grid, asfSettings; printout=false)
    try
        ThreeBodyRecombination.capturedSubshell(initialMp.levels[1], finalMp2.levels[1])
        success = false;   println("  ** capturedSubshell did not raise for a pair not related by a single capture")
    catch e
        !(e isa ErrorException)   &&   ( success = false;   println("  ** capturedSubshell raised the wrong exception type") )
    end

    # (vi) computeLines must SKIP (not raise on) a pair with the SAME electron count -- no capture at all
    # connects "1s^2 2s" to itself.
    sameLines = ThreeBodyRecombination.computeLines(initialMp, initialMp, ni, grid, tbrSettings; output=true)
    if  !isempty(sameLines)
        success = false;   println("  ** computeLines returned a line for a pair with no capture between them")
    end

    testPrint("testModule_ThreeBodyRecombination()::", success)
    return(success)
end


"""
`TestFrames.testModule_TwoElectronOnePhoton(; short::Bool=true)`  ... tests on module TwoElectronOnePhoton;
    a success::Bool is returned.
"""
function testModule_TwoElectronOnePhoton(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-TwoElectronOnePhoton-new.sum")
    printstyled("\n\nTest the module  TwoElectronOnePhoton  ... \n", color=:cyan)
    # A TWO-ROUTE test, cut down from example-Dn.jl branch a). The same physical rate for He-like Ne is reached in
    # two independent ways, and to leading order in the configuration mixing they must agree:

    #   (ii) EXPLICIT second-order perturbation theory -- this module. The reference state is the PURE 2s2p
    #        configuration and the coupling to the one-hole intermediates is carried by an explicit sum over a
    #        Green-function multiplet, with the energy denominators written out.
    #   (i)  IMPLICIT, through ordinary CI mixing -- a plain PhotoEmission computation whose initial multiplet
    #        already contains 1s2p beside 2s2p, so the one-body E1 operator connects the small 1s2p admixture to
    #        the ground state.

    # The agreement is not a coincidence to be tuned: the CI coefficient of route (i) IS c_n = <n|H-E|i>/(E_i - E_n),
    # the very ratio route (ii) forms inside its second-order sum, and <n|H-E|i> is literally the off-diagonal
    # element of JAC's own CI matrix -- measured 01-Nov-2026 as equal to ManyElectron.matrixElement_HminusE to all
    # eleven printed digits over eight CSF pairs. So this is a known-answer test in which the answer is supplied by
    # a different part of the code, and neither route can be fixed to match the other by adjusting a stored number,
    # because there is none.

    # THE TEST IS BUILT ON ONE FROZEN ORBITAL SET AND ON DISJOINT CONFIGURATION SPACES, AND THAT IS THE POINT OF IT
    # RATHER THAN A CONVENIENCE. Both are CONDITIONS for a second-order amplitude to mean what it says -- see
    # TwoElectronOnePhoton.checkSecondOrderConditions, whose docstring carries the derivation -- and until
    # 01-Nov-2026 this test violated BOTH, which is how it read 1.05 while each route was wrong:

    #        route (ii) / route (i)      Green space shares 1s2s      spaces disjoint
    #        separate SCF sets                   3.700                     0.108
    #        one frozen orbital set              6.095                     0.997

    # (a) the Green space [1s2p, 1s2s] shared 1s2s with the final space [1s^2, 1s2s, 2p^2], so the second-order sum
    #     counted an admixture the final CI state already carried -- a factor 6.1, on the time ordering that carries
    #     160-400x the other; and (b) the three multiplets each had their own SCF orbitals, so
    #     ManyElectron.matrixElement_HminusE dropped a -E<r|s> term that is NOT small there -- the one-body integral
    #     came out +0.1143 where the single-set value must be -0.1856, the WRONG SIGN. The two errors partly cancel,
    #     which is exactly why neither was visible. Route (ii) therefore takes the final space [1s^2, 2p^2] and
    #     leaves 1s2s to the Green multiplet, while route (i) keeps the full [1s^2, 1s2s, 2p^2]: the SAME physics,
    #     with the correlation partitioned differently, which is what makes the comparison worth making.

    # calcBiorthogonal IS NOW false, AND THAT REMOVES A SUSPECT RATHER THAN HIDING ONE. One orbital set needs no
    # transformation between the two multiplets, so BiOrthogonal.computeTransformation -- independently confirmed
    # broken for the N-vs-(N-1) case -- is no longer part of what this test depends on.

    # IT GOES THROUGH Hamiltonian.performCIwithFrozenOrbitals RATHER THAN Atomic.Computation + perform, because
    # perform cannot express "these three multiplets share one orbital set". That is a gap in src/ and not a
    # property of the physics; where it is closed, this test should move back onto the perform route.

    # The COULOMB gauge is compared. Babushkin is deliberately not asserted: these amplitudes are small and
    # near-cancelling, the two routes truncate the cancellation differently, and the length form is the more
    # sensitive of the two -- the Babushkin ratio for the very comparison below is 0.526 where Coulomb gives 0.9967.
    # A tolerance loose enough to admit that would test nothing.
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")
    # hp = 1.2e-2 where example-Dn.jl uses 0.6e-2, and the coarser grid costs nothing: MEASURED 01-Nov-2026 at
    # hp = 0.6e-2 / 1.2e-2 / 2.0e-2 (1967 / 1134 / 798 points) the ratio asserted below comes out
    # 0.996749 / 0.996749 / 0.996748 -- six figures unchanged over a factor 2.5 in grid size. Grid-insensitivity on
    # that scale is itself evidence the comparison is converged rather than balanced on a resolution.
    grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.2e-2, rbox = 10.0)
    nm   = Nuclear.Model(10.);              asf  = AsfSettings()
    cRef = [Configuration("2s 2p")]
    cG   = [Configuration("1s 2p"), Configuration("1s 2s")]
    c2nd = [Configuration("1s^2"), Configuration("2p^2")]                                       # disjoint from cG
    cCIi = [Configuration("2s 2p"), Configuration("1s 2p")]
    cCIf = [Configuration("1s^2"), Configuration("1s 2s"), Configuration("2p^2")]

    # ONE self-consistent field over the union, and every multiplet below is a CI on those frozen orbitals
    orbitals = SelfConsistent.performSCF(vcat(cRef, cG, cCIf), nm, grid, asf; printout=false).levels[1].basis.orbitals
    iMp  = Hamiltonian.performCIwithFrozenOrbitals(cRef, orbitals, nm, grid, asf; printout=false)
    gMp  = Hamiltonian.performCIwithFrozenOrbitals(cG,   orbitals, nm, grid, asf; printout=false)
    fMp  = Hamiltonian.performCIwithFrozenOrbitals(c2nd, orbitals, nm, grid, asf; printout=false)
    ciMp = Hamiltonian.performCIwithFrozenOrbitals(cCIi, orbitals, nm, grid, asf; printout=false)
    cfMp = Hamiltonian.performCIwithFrozenOrbitals(cCIf, orbitals, nm, grid, asf; printout=false)

    # route (ii): the module itself
    teopSettings = TwoElectronOnePhoton.Settings([E1], [UseCoulomb,UseBabushkin], false,
                                                 LineSelection(true, indexPairs=[(i,1) for i = 1:4]), 0.,
                                                 CoulombInteraction(), gMp)
    teopLines = TwoElectronOnePhoton.computeLines(fMp, iMp, nm, grid, teopSettings; output=true)

    # route (i): CI mixing, on the same orbitals and so without any biorthogonal transformation
    photoSettings = PhotoEmission.Settings(PhotoEmission.Settings(), multipoles=[E1], gauges=[UseCoulomb,UseBabushkin],
                        printBefore=false, calcBiorthogonal=false,
                        lineSelection=LineSelection(true, indexPairs=[(i,1) for i = 1:8]) )
    photoLines = PhotoEmission.computeLines(cfMp, ciMp, grid, photoSettings; output=true)

    # THE TWO CONDITIONS ARE ASSERTED, NOT MERELY ARRANGED. The module's own check must find nothing; it reports
    # both violations on the geometry this test used until 01-Nov-2026, so it is calibrated in both directions.
    conditions = TwoElectronOnePhoton.checkSecondOrderConditions(fMp, iMp, gMp, grid)
    if  !isempty(conditions)
        success = false
        if printTest   info(iostream, "the second-order validity conditions are not met: $(conditions)")   end
    end

    # THE TWO ROUTES ARE MATCHED BY PHOTON ENERGY, NOT BY SIZE, and that is the one subtlety of this test. Route
    # (i)'s multiplet contains the 1s2p levels as well as the 2s2p ones, so it also produces the ORDINARY Kalpha
    # lines -- at ~0.92 keV and A ~ 1.0e13 1/s, three orders above anything TEOP. Taking the largest rate finds
    # those, compares an allowed one-electron transition against a second-order one, and fails by a factor of 600.
    # The TEOP counterpart sits near 1.93 keV instead, and the two routes describe the SAME transition, so their
    # photon energies must very nearly coincide -- which is asserted here before the rates are compared at all.
    # AND THE MATCH IS NARROWER THAN IT LOOKS: the two 2s2p J=1- levels lie 1910.5 and 1926.2 eV apart, i.e. 0.8 %,
    # while their rates differ by a factor 4000, so a tolerance of 1 % is as loose as this may ever be.
    if  length(teopLines) == 0  ||  length(photoLines) == 0
        success = false
        if printTest   info(iostream, "one of the two routes returned no line at all: $(length(teopLines)) and " *
                                      "$(length(photoLines))")   end
    else
        teopLine = teopLines[argmax([line.teopRate.Coulomb  for line in teopLines])]
        toGround = [line  for line in photoLines  if line.finalLevel.index == 1]
        photoLine = toGround[argmin([abs(line.omega - teopLine.omega)  for line in toGround])]
        dOmega    = abs(photoLine.omega - teopLine.omega) / teopLine.omega
        if  dOmega > 0.01
            success = false
            if printTest   info(iostream, "no route-(i) line matches the TEOP photon energy $(teopLine.omega); " *
                                          "closest is $(photoLine.omega), off by $dOmega")   end
        end
        aTeop  = teopLine.teopRate.Coulomb
        aPhoto = photoLine.photonRate.Coulomb
        ratio  = aTeop / aPhoto
        # (1) the two routes agree. 2 % where this was 15 % before 01-Nov-2026, because the comparison is now
        #     between two evaluations of one number on one basis and it MEASURES 0.996749, stable to six figures
        #     over a factor 2.5 in grid size. The margin is 6x the observed departure, which leaves room for a
        #     rebuild to perturb the result while still excluding everything this test is for -- a wrong
        #     second-order denominator, a missing time ordering, a lost factor, or either validity condition
        #     silently returning: those read 3.70, 6.10 or 0.108, not 1.02.
        if  !(0.98 < ratio < 1.02)
            success = false
            if printTest   info(iostream, "second order gives $aTeop 1/s, CI route $aPhoto 1/s, " *
                                          "ratio $ratio; the two routes must agree to leading order")   end
        end
        # (2) and it really is a SECOND-order rate: an allowed one-electron E1 line at Z = 10 runs at 1e13-1e14
        #     per second, so a TEOP rate anywhere near that would mean the amplitude is not the one intended.
        #     NOTE THE UNITS. `teopRate` and `photonRate` are stored in ATOMIC UNITS; the 1/s figures in the
        #     printed tables and in example-Dn.jl are converted on the way out. 1 a.u. of rate is 4.1341e16 /s,
        #     so the 3.5003e-7 a.u. measured here is 1.4471e10 /s. The ratio in check (1) is unaffected, being
        #     a ratio; this bound is not, and was written in 1/s at first, which is what the restored diagnostic
        #     caught in one line.
        aTeopPerSec = Defaults.convertUnits("rate: from atomic to 1/s", aTeop)
        if  !(1.0e6 < aTeopPerSec < 1.0e12)
            success = false
            if printTest   info(iostream, "the TEOP rate $aTeopPerSec 1/s is outside the range of a " *
                                          "second-order process at Z = 10")   end
        end
    end

    println(iostream, "TwoElectronOnePhoton: the same He-like Ne rate by explicit second-order perturbation "    *
                      "theory and by CI mixing, both on ONE frozen orbital set and with the Green space disjoint " *
                      "from the reference spaces; the two must agree to leading order in the mixing, and the "     *
                      "module's own validity conditions are asserted alongside. Coulomb gauge only. No approved "  *
                      "data is used.")
    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_TwoElectronOnePhoton()::", success)
    return( success )
end


"""
`TestFrames.testModule_PhotoIonizationRmatrix(; short::Bool=true)`  ... tests on module PhotoIonizationRmatrix.
    No approved reference is used -- every check below is an exact identity or a loose physical sanity bound,
    following the same discipline `testModule_TwoElectronOnePhoton` and `testModule_PhotoIonization`'s own
    two-exact-invariants block already use.
"""
function testModule_PhotoIonizationRmatrix(; short::Bool=true)
    Defaults.setDefaults("print summary: open", "test-PhotoIonizationRmatrix-new.sum")
    printstyled("\n\nTest the module  PhotoIonizationRmatrix  ... \n", color=:cyan)
    success = true;    printTest, iostream = Defaults.getDefaults("test flag/stream")

    # The bound (N+1)-electron system (Be^+, 1s^2 2s) IS the orbital source for both the initial level and the
    # hand-built target below -- deliberately, so the two share IDENTICAL 1s orbitals with no BiOrthogonal step
    # needed, exactly the frozen-core simplification the module's own docstring states.
    grid9 = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 20.0)
    nm9   = Nuclear.Model(4.)
    initialMultiplet9 = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(), name="PhotoIonizationRmatrix test", grid=grid9, nuclearModel=nm9,
                configs=[Configuration("1s^2 2s")]); output=true)[ResultKeys.Multiplet]
    end
    initialLevel9 = initialMultiplet9.levels[1]

    sh1s9           = Subshell(1,-1)
    targetCsfs9     = filter( csf -> csf.J==AngularJ64(0) && csf.parity==Basics.plus,
                               Basics.generateCsfRs( ConfigurationR(Dict(sh1s9 => 2), 2), [sh1s9] ) )
    targetBasis9    = Basis(true, 2, [sh1s9], targetCsfs9, Subshell[], Dict(sh1s9 => initialLevel9.basis.orbitals[sh1s9]))
    targetEnergy9   = Hamiltonian.setupMatrix(LevelSymmetry(AngularJ64(0), Basics.plus), targetBasis9, nm9, grid9,
                                              AsfSettings(), InteractionStrength.XLCache())[1,1]
    targetLevel9    = Level(AngularJ64(0), AngularM64(0), Basics.plus, 1, targetEnergy9, 0., true, targetBasis9, [1.0])

    finalSymmetry9 = LevelSymmetry(AngularJ64(1//2), Basics.minus)
    settings9      = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings(), kappaList=[1], continuumEnergyCutoff=5.0 )
    results9       = PhotoIonizationRmatrix.computeCrossSections(initialLevel9, [targetLevel9], finalSymmetry9, nm9, grid9, settings9)

    # (1) structural: enough poles, strictly increasing photon energy, every cross section finite and positive.
    if  length(results9) < 10
        success = false
        if printTest   info(iostream, "computeCrossSections returned $(length(results9)) results, expected " *
                                      "at least 10 over a 5 Ha continuumEnergyCutoff")   end
    end
    photonEnergies9 = [r.photonEnergy   for  r  in  results9]
    if  !issorted(photonEnergies9)   ||   any(x -> x <= 0., photonEnergies9)
        success = false
        if printTest   info(iostream, "computeCrossSections's photon energies are not strictly increasing " *
                                      "and positive: $photonEnergies9")   end
    end
    if  any( r -> !isfinite(r.crossSection.Coulomb)    ||  !isfinite(r.crossSection.Babushkin)  ||
                  r.crossSection.Coulomb <= 0.         ||  r.crossSection.Babushkin <= 0.,       results9 )
        success = false
        if printTest   info(iostream, "computeCrossSections gave a non-finite or non-positive cross section")   end
    end

    # (2) physical: the threshold (target energy minus initial level's own) must be a positive few-eV-scale
    #     quantity -- a bound (N+1)-electron system's outermost electron, not some unrelated large number --
    #     and the cross section must fall off with photon energy overall (checked loosely: the last point well
    #     below the first, not a strict monotonicity which a sparse ladder need not satisfy pointwise).
    threshold9 = targetEnergy9 - initialLevel9.energy
    if  !(0.1 < threshold9 < 2.0)
        success = false
        if printTest   info(iostream, "the Be^+ -> Be^2+ (1s^2) threshold came out $threshold9 Ha, expected " *
                                      "a few-eV-scale (0.1-2.0 Ha) bound-electron ionization energy")   end
    end
    if  results9[end].crossSection.Coulomb > 0.5 * results9[1].crossSection.Coulomb
        success = false
        if printTest   info(iostream, "the cross section did not fall off with photon energy: " *
                                      "$(results9[1].crossSection.Coulomb) at $(results9[1].photonEnergy) Ha " *
                                      "vs. $(results9[end].crossSection.Coulomb) at $(results9[end].photonEnergy) Ha")   end
    end

    # (3) SELF-CONSISTENCY of the density-of-states formula, derived from `results9`'s own PUBLIC fields
    #     alone (no internal Rmatrix access): dividing out cs's own documented csFactor = 8pi^3/alpha/omega/gi
    #     and its own documented 1/deltaE, where deltaE is reconstructed from the NEIGHBOURING photon energies
    #     exactly as computeCrossSections' own docstring says, must leave something proportional to a squared
    #     dipole amplitude -- smoothly varying with energy, not wildly jumping, for a system with no resonance
    #     in this range. This would catch a slipped sign or factor in deltaE without re-deriving the physics.
    gi9       = Basics.twice(initialLevel9.J) + 1.0
    impliedAmpSq9 = Float64[]
    for  i = 2:length(results9)-1
        deltaE_i = (photonEnergies9[i+1] - photonEnergies9[i-1]) / 2
        csFactor_i = 8 * pi^3 / Defaults.getDefaults("alpha") / photonEnergies9[i] / gi9
        push!(impliedAmpSq9, results9[i].crossSection.Coulomb * deltaE_i / csFactor_i)
    end
    if  any(x -> x <= 0., impliedAmpSq9)
        success = false
        if printTest   info(iostream, "the implied squared dipole amplitude, reconstructed from results9's " *
                                      "own public fields, is non-positive somewhere -- not a valid squared " *
                                      "amplitude")   end
    elseif  any( abs(log(impliedAmpSq9[i+1]/impliedAmpSq9[i])) > log(3.0)   for  i = 1:length(impliedAmpSq9)-1 )
        success = false
        if printTest   info(iostream, "the implied squared dipole amplitude jumps by more than a factor 3 " *
                                      "between neighbouring poles: $impliedAmpSq9 -- unexpected for a smooth, " *
                                      "non-resonant energy range")   end
    end

    # (4) gauge agreement, LOOSELY: a single-CSF frozen-core target and a modest box are not expected to
    #     reach the ~1e-11 agreement a fully converged calculation would (see reference_gauge_identity_test),
    #     but Coulomb and Babushkin must still agree to within 30% near threshold, or something is wrong
    #     beyond the deliberate simplifications this module's docstring already names.
    for  r  in  results9[1:min(3,end)]
        gaugeRatio9 = r.crossSection.Coulomb / r.crossSection.Babushkin
        if  !(0.7 < gaugeRatio9 < 1.3)
            success = false
            if printTest   info(iostream, "Coulomb/Babushkin cross-section ratio $gaugeRatio9 at omega = " *
                                          "$(r.photonEnergy) Ha is outside the loose 0.7-1.3 sanity band")   end
            break
        end
    end

    # (5) refusal: too few poles above threshold must REFUSE, not silently compute a density from 1-2 points.
    #     continuumEnergyCutoff bounds the SINGLE-PARTICLE continuum basis energy (Rmatrix.generateContinuumBasis),
    #     not the many-electron pole energy directly, so a small absolute value (not threshold-relative) is what
    #     actually starves the many-electron pole count -- confirmed directly: 0.05 Ha here leaves only 2 poles.
    raised9 = false
    try
        PhotoIonizationRmatrix.computeCrossSections(initialLevel9, [targetLevel9], finalSymmetry9, nm9, grid9,
                                                     PhotoIonizationRmatrix.Settings(settings9, continuumEnergyCutoff=0.05))
    catch
        raised9 = true
    end
    if  !raised9
        success = false
        if printTest   info(iostream, "computeCrossSections accepted a continuumEnergyCutoff leaving too few " *
                                      "usable poles instead of refusing")   end
    end

    # (6) computeCrossSectionsResolved ACROSS TWO WHOLE POLE GAPS. A photoionization background without resonances must fall
    #     monotonically, agree midway between two poles with the logarithmic interpolation of computeCrossSections, and be
    #     the same in both gauges. The test points must lie BETWEEN the poles: an error of the exterior matching or of the
    #     truncated pole sum vanishes at the poles and gives an oscillation with the pole spacing.
    settings10 = PhotoIonizationRmatrix.Settings( settings9, continuumEnergyCutoff=40.0 )
    results10  = PhotoIonizationRmatrix.computeCrossSections(initialLevel9, [targetLevel9], finalSymmetry9, nm9, grid9, settings10)
    om10       = [ r.photonEnergy              for  r in results10[10:12] ]
    dos10      = [ r.crossSection.Coulomb      for  r in results10[10:12] ]
    omegas10   = vcat( [ om10[i] .+ [0.02, 0.25, 0.5, 0.75, 0.98] .* (om10[i+1] - om10[i])   for  i = 1:2 ]... )
    resolved10 = PhotoIonizationRmatrix.computeCrossSectionsResolved(initialLevel9, [targetLevel9], finalSymmetry9,
                                                                     nm9, grid9, omegas10, settings10)
    csC10      = [ r.crossSection.Coulomb      for  r in resolved10 ]
    csB10      = [ r.crossSection.Babushkin    for  r in resolved10 ]
    if  [ r.photonEnergy   for  r in resolved10 ] != omegas10   ||   !all(isfinite, csC10)   ||   any(csC10 .<= 0.)
        success = false
        if printTest   info(iostream, "computeCrossSectionsResolved gave wrong energies or non-positive values: $csC10")   end
    end
    if  any( csC10[2:end] .>= csC10[1:end-1] )
        success = false
        if printTest   info(iostream, "the resolved cross section does not fall monotonically between the poles: $csC10")   end
    end
    ratios10   = [ csC10[3] / sqrt(dos10[1]*dos10[2]),  csC10[8] / sqrt(dos10[2]*dos10[3]) ]
    if  any( abs.(ratios10 .- 1.) .> 0.02 )
        success = false
        if printTest   info(iostream, "resolved over interpolated density-of-states cross section midway between two poles is " *
                                      "$ratios10, expected 1 within 2 %")   end
    end
    if  any( abs.(csC10 ./ csB10 .- 1.) .> 0.03 )
        success = false
        if printTest   info(iostream, "Coulomb over Babushkin cross section is $(csC10 ./ csB10), expected 1 within 3 %")   end
    end

    # (6a) ORDINARY PHOTOIONIZATION WITH EXACT EXCHANGE must give the same cross section, as the free electron then moves in the field of
    #      the same frozen core. The two share neither the continuum orbital nor its normalization. A local exchange potential in
    #      addition to the exact exchange (Continuum.meanFieldOf) would lower the cross section by 13 % (Coulomb) and 21 % (Babushkin).
    energy10   = omegas10[3] - (targetEnergy9 - initialLevel9.energy)
    amplitude0 = PhotoIonization.MultipoleAmplitude(E1, EmPropertyC(0.0im, 0.0im))
    wave10     = PhotoIonization.PartialWave(1, energy10, 0., [PhotoIonization.Channel(finalSymmetry9, [amplitude0])])
    line10     = PhotoIonization.Line(initialLevel9, targetLevel9, energy10, omegas10[3], EmProperty(0.), EmProperty(0.), EmProperty(0.),
                                      EmProperty(0.), [wave10])
    line10     = redirect_stdout(devnull) do
        PhotoIonization.computeAmplitudesProperties(line10, nm9, grid9, Continuum.gridConsistency(energy10, grid9),
                                                    PhotoIonization.Settings(PhotoIonization.Settings(), continuumExchange=true))
    end
    ratios10a  = [ line10.crossSection.Coulomb / csC10[3],  line10.crossSection.Babushkin / csB10[3] ]
    if  any( abs.(ratios10a .- 1.) .> 0.01 )
        success = false
        if printTest   info(iostream, "PhotoIonization with exact exchange over the R-matrix cross section is $ratios10a " *
                                      "(Coulomb, Babushkin), expected 1 within 1 %")   end
    end

    # (6b) PSEUDOSTATES WITH EXACT EXCHANGE. In the field of the frozen core, the free-electron functions diagonalize the Hamiltonian of
    #      this single channel already, so that the energies of the configuration interaction are those of the functions, and the cross
    #      sections are those of the R-matrix. An additional local exchange potential shifts the energies by up to 0.05 Ha.
    settings10b = PhotoIonizationPseudostates.Settings(PhotoIonizationPseudostates.Settings(); multipoles=[E1], lValues=[1],
                                                       pseudostateWindow=(0.2, 6.0), continuumExchange=true, printBefore=false)
    spectrum10, ladder10 = redirect_stdout(devnull) do
        PhotoIonizationPseudostates.computeSpectrum(initialLevel9, targetLevel9, [1], finalSymmetry9, nm9, grid9, settings10b),
        PhotoIonizationPseudostates.buildPseudostateLadder(1, targetLevel9, nm9, grid9, grid9, settings10b)
    end
    shift10    = maximum( abs.( [ st.energy - targetEnergy9   for  st in spectrum10.states ] .-
                                Base.sort([ st[1]   for  st in values(ladder10.states) ]) ) )
    states10   = spectrum10.states[[4, 9, 13]]
    # The energies are taken slightly away from those of the states, which can be close to the poles of the R-matrix.
    compare10  = PhotoIonizationRmatrix.computeCrossSectionsResolved(initialLevel9, [targetLevel9], finalSymmetry9, nm9, grid9,
                                             [ st.energy - initialLevel9.energy + 1.0e-4   for  st in states10 ], settings10)
    ratios10b  = vcat( [ [ st.dipoleStrength.Coulomb   / st.localSpacing / r.crossSection.Coulomb,
                           st.dipoleStrength.Babushkin / st.localSpacing / r.crossSection.Babushkin ]
                         for  (st, r) in zip(states10, compare10) ]... )
    if  shift10 > 1.0e-4   ||   any( abs.(ratios10b .- 1.) .> 0.01 )
        success = false
        if printTest   info(iostream, "pseudostates with exact exchange: the configuration interaction shifts the energies by up to " *
                                      "$shift10 Ha, expected 0; ratios to the R-matrix cross sections are $ratios10b, expected 1 " *
                                      "within 1 %")   end
    end

    # (6c) THE EXCHANGE WITH THE FROZEN CORE IN THE COULOMB GAUGE. If the 2s orbital is generated with exact exchange as well, the two
    #      gauges differ by 6-12 % without settings.coreExchange and by 0.3 % with it. The Babushkin gauge must not change at all, and
    #      a magnetic multipole, for which the setting has no meaning, must be refused.
    level10c   = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(), name="PhotoIonizationRmatrix test", grid=grid9, nuclearModel=nm9,
                                   configs=[Configuration("1s^2 2s")], asfSettings=AsfSettings(AsfSettings(), scField=Basics.ALField()));
                output=true)[ResultKeys.Multiplet].levels[1]
    end
    basis10c   = Basis(true, 2, [sh1s9], targetCsfs9, Subshell[], Dict(sh1s9 => level10c.basis.orbitals[sh1s9]))
    energy10c  = Hamiltonian.setupMatrix(LevelSymmetry(AngularJ64(0), Basics.plus), basis10c, nm9, grid9,
                                         AsfSettings(), InteractionStrength.XLCache())[1,1]
    target10c  = Level(AngularJ64(0), AngularM64(0), Basics.plus, 1, energy10c, 0., true, basis10c, [1.0])
    omegas10c  = energy10c - level10c.energy .+ [0.3, 1.0, 5.0]
    resolved10c(set) = PhotoIonizationRmatrix.computeCrossSectionsResolved(level10c, [target10c], finalSymmetry9, nm9, grid9,
                                                                           omegas10c, set)
    poles10c(set)    = PhotoIonizationRmatrix.computeCrossSections(level10c, [target10c], finalSymmetry9, nm9, grid9, set)[1:3]
    settings10c = PhotoIonizationRmatrix.Settings(settings10, coreExchange=true)
    without10c  = [ r.crossSection   for  r in vcat(resolved10c(settings10),  poles10c(settings10)) ]
    with10c     = [ r.crossSection   for  r in vcat(resolved10c(settings10c), poles10c(settings10c)) ]
    ratios10c   = [ cs.Coulomb / cs.Babushkin   for  cs in without10c ],  [ cs.Coulomb / cs.Babushkin   for  cs in with10c ]
    if  any( ratios10c[1] .> 0.96 )   ||   any( abs.(ratios10c[2] .- 1.) .> 0.01 )
        success = false
        if printTest   info(iostream, "Coulomb over Babushkin cross section of Be^+ with a 2s orbital of exact exchange: $(ratios10c[1]) " *
                                      "without the exchange with the core, expected below 0.96; $(ratios10c[2]) with it, expected 1 " *
                                      "within 1 %")   end
    end
    if  [ cs.Babushkin   for  cs in without10c ] != [ cs.Babushkin   for  cs in with10c ]
        success = false
        if printTest   info(iostream, "settings.coreExchange changes the Babushkin cross section of Be^+")   end
    end
    message10c = ""
    try     resolved10c( PhotoIonizationRmatrix.Settings(settings10c, multipole=M1, kappaList=[1, -2]) )
    catch err    message10c = sprint(showerror, err)
    end
    if  !occursin("electric multipoles only", message10c)
        success = false
        if printTest   info(iostream, "settings.coreExchange was not refused for M1; message: $message10c")   end
    end

    # (7) A CORRELATED GROUND STATE OF HELIUM. generateCorrelatedLevel is variational, and the absolute cross section must agree in both
    #     gauges with published values (arXiv:1008.4165, Table 1) at 40 and 50 eV above the exact ground state, -2.903724 Ha. A
    #     fault in the shared labels or signs of the orbitals destroys the gauge agreement. No resonance lies in this range.
    grid11    = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 14.0)
    nm11      = Nuclear.Model(2.)
    targets11 = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(), name="He^+ 1s", grid=grid11, nuclearModel=nm11,
                configs=[Configuration("1s")]); output=true)[ResultKeys.Multiplet].levels
    end
    settings11 = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings(), kappaList=[1, -2], continuumEnergyCutoff=5.0,
                                                  correlationCutoff=3.0, correlationMaxL=1 )
    even11     = LevelSymmetry(AngularJ64(0), Basics.plus);    odd11 = LevelSymmetry(AngularJ64(1), Basics.minus)
    level11    = PhotoIonizationRmatrix.generateCorrelatedLevel(even11, targets11, nm11, grid11, settings11)
    if  !(-2.9039 < level11.energy < -2.87)
        success = false
        if printTest   info(iostream, "the correlated ground state of helium has the energy $(level11.energy) Ha, expected slightly " *
                                      "above -2.9037 Ha")   end
    end
    omegas11   = [40.0, 50.0] ./ Defaults.convertUnits("energy: from atomic to eV", 1.0) .- 2.903724 .- level11.energy
    results11  = PhotoIonizationRmatrix.computeCrossSectionsResolved(level11, targets11, odd11, nm11, grid11, omegas11, settings11)
    ratios11   = [ 28.00285 * cs / ref   for  (r, ref) in zip(results11, [3.181, 2.043])
                                         for  cs in (r.crossSection.Coulomb, r.crossSection.Babushkin) ]
    if  any( abs.(ratios11 .- 1.) .> 0.04 )
        success = false
        if printTest   info(iostream, "photoionization of helium at 40 and 50 eV: ratios to the published cross section are $ratios11 " *
                                      "(Coulomb, Babushkin), expected 1 within 4 %")   end
    end

    # (8) refusals: an initial level whose orbitals differ from those of the final states, and correlation CSF for a two-electron target.
    screened11 = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(), name="He 1s^2", grid=grid11, nuclearModel=nm11,
                configs=[Configuration("1s^2")]); output=true)[ResultKeys.Multiplet].levels[1]
    end
    refused11 = [ try    f();   false    catch;    true    end   for  f in (
        () -> PhotoIonizationRmatrix.checkSharedOrbitals(screened11, level11.basis, grid11),
        () -> PhotoIonizationRmatrix.generateInnerRegion([targetLevel9], finalSymmetry9, nm9, grid9,
                                                         PhotoIonizationRmatrix.Settings(settings9, correlationCutoff=1.0)) ) ]
    if  !all(refused11)
        success = false
        if printTest   info(iostream, "differing orbitals, or correlation CSF for a two-electron target, were not refused: $refused11")   end
    end
    success   ||   println(iostream, "helium ratios: $ratios11,  ground-state energy: $(level11.energy)")

    println(iostream, "PhotoIonizationRmatrix: a Be^+ (1s^2 2s) -> Be^2+ (1s^2) + e-(p1/2) cross section, " *
                      "checked structurally (pole count, increasing photon energy, finite positive cross " *
                      "sections), physically (threshold magnitude, overall fall-off with energy, loose " *
                      "gauge agreement), against its own documented csFactor formula, and against a " *
                      "too-few-poles refusal; and computeCrossSectionsResolved across two pole gaps, " *
                      "which must fall monotonically, agree midway with the interpolated density-of-states " *
                      "result, and be gauge-independent. PhotoIonization and PhotoIonizationPseudostates with exact exchange must agree " *
                      "within 1 %, and so must the two gauges for a 2s orbital of exact exchange if the exchange with the core is " *
                      "included. Helium with a correlated ground state is compared with published " *
                      "cross sections at two energies. No approved data is used -- see the module's own docstring " *
                      "for the density-of-states approximation computeCrossSections is deliberately built on.")
    Defaults.setDefaults("print summary: close", "")
    testPrint("testModule_PhotoIonizationRmatrix()::", success)
    return( success )
end
