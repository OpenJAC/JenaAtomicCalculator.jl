
println("Ff) Cascade.DielectronicRecombinationScheme: KLL dielectronic recombination of helium-like carbon.")

using JLD2, Printf
#
setDefaults("method: continuum, Galerkin")              # NOT "asymptotic Coulomb" -- see the note below
setDefaults("method: normalization, Coulomb functions")
setDefaults("unit: energy", "eV")

grid = Radial.Grid(Radial.Grid(false); rnt = 2.0e-5, h = 5.0e-2, hp = 2.0e-2, rbox = 8.0)


# REWRITTEN 06-Aug-2026, first file of Stage 2 of the cascade-scheme series.
#
# THE F-FILES WERE SHIFTED BY ONE against the plan, and this was corrected here rather than left to
# archaeology later: the previous example-Ff.jl held RADIATIVE recombination (RrRateCoefficients for Li-like
# iron), which the plan assigns to Fg, and example-Fg.jl held EXPANSION OPACITY, which belongs to Fk. Both
# were copied on to their planned files before this one was overwritten, so nothing was lost:
#     old Ff (radiative recombination)  ->  example-Fg.jl
#     old Fg (expansion opacity)        ->  example-Fk.jl   (a new file)
# Neither copy has been repaired or run; they are raw material for Stages 2 and 5.
#
# WHAT DIELECTRONIC RECOMBINATION IS HERE. A free electron is captured by the ion while a bound electron is
# simultaneously excited -- the inverse of autoionization -- forming a doubly-excited resonance, which then
# stabilizes by emitting a photon. The cascade therefore has two kinds of step, and both appear in the step
# table: Auger steps connecting the captured blocks back to the initial ones (the capture amplitudes, which
# by detailed balance are the autoionization amplitudes), and Radiative steps connecting the captured blocks
# to the singly-excited decay blocks (the stabilization). The reference case below is the classic KLL
# resonance group: He-like C (1s^2) captures an electron into 1s 2l 2l', which stabilizes to 1s^2 2l.
#
# ONE REAL BUG, FIXED 06-Aug-2026 while writing this file, and it is the THIRD instance of the same pattern.
# Cascade.determineSteps built the stabilization step as
#     settings = PhotoEmission.Settings(PhotoEmission.Settings(), gauges=[UseCoulomb, UseBabushkin])
# without ever passing scheme.multipoles -- which was read NOWHERE in
# module-Cascade-inc-dielectronic-recombination.jl. Since PhotoEmission.Settings() defaults to [E1], the
# radiative stabilization was always computed in E1 alone, while generateBlocks() printed
#     "+ all requested multipoles are considered for the stabilization."
# The claim was simply false. Branch b below measures the difference: 57 radiative lines with [E1] against
# 63 with [E1, M1, E2]; before the fix both gave 57. Compare example-Fc.jl (hard-wired [E1] in the
# photo-excitation scheme) and example-Fd.jl (four dead fields in the photo-ionization scheme) -- schemes
# declaring parameters they never read is a recurring defect in this module, and worth checking first for
# every scheme still to come.
#
# Six leftover "@show" statements were removed from the same file at the same time (they dumped the full
# configuration lists and the energy window on every run). One more survives in
# module-Cascade-inc-stepwise-decay.jl:256 and is left alone here, being a different file.  SIX more sit in
# module-Cascade-inc-simulations.jl (lines 1365, 1396, 1424, 1495, 2046, 2075); the one at 1495 fires once per
# resonance inside simulateDrRateCoefficients, i.e. on the very path branches c and e use.  That file is being
# worked on in a parallel session, so it was left untouched -- worth a dedicated cleanup pass.
#
# STILL OPEN in this scheme, recorded but not changed:
#   + Cascade.perform(::DielectronicRecombinationScheme, ...) takes outputToFile and outputDirectory and uses
#     neither; the .jld file always lands in the working directory.
#   + The Auger steps hard-code maxKappa = 7 rather than taking it from the scheme or the settings.
#   + scheme.electronEnergyShift is applied to blocks, but the branch that would shift the energies of
#     user-supplied initialMultiplets is commented out, so the shift is silently ignored on that path.
#
# TWO CORRECTIONS OF 27-Dec-2026, which change all rates of this file:
#   + ORBITALS. In the approach AverageSCA, only the first configuration had a self-consistent field; the shells missing in it were
#     taken from the bare nucleus. The KLL resonances then extended to 255 eV. A single outermost electron is now taken in the frozen
#     field of the remaining ion, incl. exchange, and all other configurations have their own field.
#   + CONTINUUM. This file used "asymptotic Coulomb" functions, which ignore the inner field of the ion. The Auger rate of
#     1s 2p^2 2D is then 1e11 /s instead of 1e14 /s; the Galerkin method has to be used.
#
# PHYSICS CHECKS:
#   + RESONANCE ENERGIES. The KLL resonances lie at 229 - 244 eV, and at 229 - 246 eV with configuration mixing (SCA). The mean
#     energies of 1s2p4f and 1s2p5g are 290.86 and 295.78 eV, against 290.88 and 295.78 eV from hydrogenic binding energies for the
#     charge 4 of the ion.
#   + AUGER WIDTHS. With SCA, 1s2s(3S)2p 2P has 0.036 eV, 1s2s(1S)2p 2P 0.0040 eV and 1s2p^2 2D 0.064 eV, against 0.036, 0.0040 and
#     0.055 eV from R-matrix calculations (Hasoglu et al., arXiv:1003.3639). Only 1s2s^2 2S is too narrow, 0.039 against 0.070 eV;
#     the mixing with 1s2p^2 is missing in both approaches.
#   + RATE COEFFICIENT. Branch e compares with the rate that was derived from measured resonance strengths.
#   + GRID. The rates of KLL do not change in four digits for boxes of 8 - 40 a.u. and steps of 0.01 - 0.03 a.u.


if  true
    # Last visit:  27-Dec-2026
    # Last successful:  27-Dec-2026 ... 12 steps, 16 Auger and 57 radiative lines.
    #
    # Branch a: REFERENCE AND SMOKE CASE -- the KLL resonance group of He-like carbon, E1 stabilization only.
    #   A 1s electron is excited to n = 2 while the free electron is captured into n = 2, giving the
    #   1s 2l 2l' doubly-excited states of Li-like C, which stabilize to 1s^2 2l. At ~1.5 s warm this is by
    #   far the cheapest reference case of the series so far and is the branch intended for runtests.jl.
    setDefaults("print summary: open", "zzz-Cascade-Ff-reference.sum")

    name   = "KLL dielectronic recombination of He-like C"
    scheme = Cascade.DielectronicRecombinationScheme([E1], false, Shell("2p"), 500.0, 0., 0., 1,
                                                     [Shell("1s")], [Shell("2s"), Shell("2p")],
                                                     [Shell("2s"), Shell("2p")],
                                                     [Shell("1s"), Shell("2s"), Shell("2p")])
    wa     = Cascade.Computation(Cascade.Computation(); name=name, nuclearModel=Nuclear.Model(6.), grid=grid,
                                 approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s^2")] )
    println(wa)
    wb = perform(wa; output=true, outputToFile=false)
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  27-Dec-2026
    # Last successful:  27-Dec-2026 ... 57 radiative lines with [E1] and 63 with [E1, M1, E2],
    #                  while the Auger lines stay at 16: a photon multipole cannot change a capture amplitude.
    #
    # Branch b: THE MULTIPOLES OF THE STABILIZATION -- branch a repeated with [E1, M1, E2]. Only the
    #   RADIATIVE steps can change; the Auger steps are independent of the photon multipole and must give
    #   the same number of lines. This is the branch that exposed the hard-wired [E1] described above, and
    #   it is the check that the fix works.
    setDefaults("print summary: open", "zzz-Cascade-Ff-multipoles.sum")

    for  mp  in  [[E1], [E1, M1, E2]]
        println("\n>>> stabilization multipoles: $mp")
        scheme = Cascade.DielectronicRecombinationScheme(mp, false, Shell("2p"), 500.0, 0., 0., 1,
                                                         [Shell("1s")], [Shell("2s"), Shell("2p")],
                                                         [Shell("2s"), Shell("2p")],
                                                         [Shell("1s"), Shell("2s"), Shell("2p")])
        wa = Cascade.Computation(Cascade.Computation(); name="KLL DR, multipoles $mp",
                                 nuclearModel=Nuclear.Model(6.), grid=grid,
                                 approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s^2")] )
        wb = perform(wa; output=true, outputToFile=false)
        nR = sum(length(d.lines) for d in wb[ResultKeys.CascadeData] if eltype(d.lines) == PhotoEmission.Line)
        nA = sum(length(d.lines) for d in wb[ResultKeys.CascadeData] if eltype(d.lines) == AutoIonization.Line)
        println(">>> multipoles $mp :  $nR radiative lines,  $nA Auger lines")
    end
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  27-Dec-2026
    # Last successful:  27-Dec-2026 ... alpha^DR of KLL (Coulomb) in cm^3/s:
    #                      1e4 K  4.63e-127     1e5 K  9.05e-23     1e6 K  1.944e-13     1e7 K  7.504e-14     1e8 K  3.048e-15
    #                  The gauges agree within 2 %. From 1e7 to 1e8 K, the rate drops by a factor 24.6 (31.6 for T^(-3/2)).
    #
    # Branch c: DR PLASMA RATE COEFFICIENTS -- the observable that this scheme exists for. The cascade
    #   computation of branch a is fed straight into a Cascade.DrRateCoefficients simulation, which sums the
    #   resonance strengths against a Maxwellian electron distribution at the given temperatures. The results
    #   are handed over in memory (wrapped exactly as JLD2.load would return them), so that no run-dated file
    #   name is involved.
    setDefaults("print summary: open", "zzz-Cascade-Ff-rates.sum")

    scheme = Cascade.DielectronicRecombinationScheme([E1], false, Shell("2p"), 500.0, 0., 0., 1,
                                                     [Shell("1s")], [Shell("2s"), Shell("2p")],
                                                     [Shell("2s"), Shell("2p")],
                                                     [Shell("1s"), Shell("2s"), Shell("2p")])
    wa     = Cascade.Computation(Cascade.Computation(); name="KLL DR of He-like C", nuclearModel=Nuclear.Model(6.),
                                 grid=grid, approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s^2")] )
    wb     = perform(wa; output=true, outputToFile=false)
    #
    temps  = [1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8]
    prop   = Cascade.DrRateCoefficients(1, 0., temps, 0, 0, DielectronicRecombination.ResonanceSelection())
    simu   = Cascade.Simulation(Cascade.Simulation(); name="DR rate coefficients for He-like C",
                                computationData=Dict{String,Any}[ Dict{String,Any}("results" => wb) ],
                                property=prop, settings=Cascade.SimulationSettings(false, false, 0.) )
    println(simu)
    wd = perform(simu; output=true)
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  27-Dec-2026
    # Last successful:  27-Dec-2026 ... Adding n = 3 to the capture shells:
    #                      KLL         12 steps,  16 Auger lines,   57 radiative lines
    #                      KLL + KLM   90 steps,  82 Auger lines,  540 radiative lines
    #                  Branch e shows how much the shells n = 3 ... 8 contribute to the rate coefficient.
    #
    # Branch d: THE RESONANCE SERIES -- branch a extended so that the free electron may also be captured into
    #   n = 3, i.e. the KLM group in addition to KLL. The KLM resonances lie HIGHER in electron energy (the
    #   captured electron is less bound) but carry smaller strengths, so this branch shows how the resonance
    #   spectrum extends and what each additional n costs. In a real DR calculation the series has to be
    #   followed to much higher n and then extrapolated; this branch exists to show the first step of that,
    #   and to measure the cost before anyone tries n = 10.
    setDefaults("print summary: open", "zzz-Cascade-Ff-series.sum")

    for  (sa, intoShells)  in  [("n = 2 only (KLL)",  [Shell("2s"), Shell("2p")]),
                                ("n = 2 and 3 (KLL + KLM)", [Shell("2s"), Shell("2p"),
                                                             Shell("3s"), Shell("3p"), Shell("3d")])]
        println("\n>>> capture into: $sa")
        scheme = Cascade.DielectronicRecombinationScheme([E1], false, Shell("3d"), 500.0, 0., 0., 1,
                                                         [Shell("1s")], [Shell("2s"), Shell("2p")], intoShells,
                                                         [Shell("1s"), Shell("2s"), Shell("2p")])
        wa = Cascade.Computation(Cascade.Computation(); name="DR of He-like C, capture into $sa",
                                 nuclearModel=Nuclear.Model(6.), grid=grid,
                                 approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s^2")] )
        wb = perform(wa; output=true, outputToFile=false)
    end
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  27-Dec-2026
    # Last successful:  unknown ... to be judged again after the corrections above. ~2 min. In cm^3/s:
    #                      T [K]     n = 2       n = 2-3     n = 2-8     experiment  empirical   n=2-8 / exp.
    #                      1.0e6     1.944e-13   4.968e-13   1.164e-12   7.378e-13   9.802e-13   1.58
    #                      2.0e6     2.759e-13   8.166e-13   2.135e-12   1.367e-12   1.976e-12   1.56
    #                      5.0e6     1.607e-13   5.225e-13   1.459e-12   9.401e-13   1.421e-12   1.55
    #                      1.0e7     7.504e-14   2.519e-13   7.193e-13   4.643e-13   7.114e-13   1.55
    #                  The temperature dependence is right, but the rate is 55 % too large, as AverageSCA has no configuration mixing.
    #                  SCA() gives 1.21 - 1.24 times the measured rate for the same shells (~8 min). Shells n > 8 add to both.
    #
    # Branch e: COMPARISON WITH EXPERIMENT. Savin (1999), arXiv:astro-ph/9904258, derived the rate coefficient of
    #   He-like carbon from resonance strengths measured at storage rings, with an uncertainty of 25 %, and fitted it by two terms
    #   c_i exp(-E_i/kT) / T^(3/2). The capture is summed here over n = 2 ... 8 with l <= 3. The empirical formula of Arnaud & Rothenflug,
    #   A&AS 60, 425 (1985), is shown in addition; it lies itself 33 - 53 % above the measured rate.
    setDefaults("print summary: open", "zzz-Cascade-Ff-experiment.sum")
    setDefaults("nuclear: charge", 6.)

    # A larger box than above is needed for the shells up to n = 8.
    gridn  = Radial.Grid(Radial.Grid(false); rnt = 2.0e-5, h = 5.0e-2, hp = 3.0e-2, rbox = 40.0)
    temps  = [1.0e6, 2.0e6, 5.0e6, 1.0e7]
    function drAlphas(intoShells)
        scheme = Cascade.DielectronicRecombinationScheme([E1], false, Shell("3d"), 500.0, 0., 0., 1,
                                                         [Shell("1s")], [Shell("2s"), Shell("2p")], intoShells,
                                                         [Shell("1s"), Shell("2s"), Shell("2p")])
        wa   = Cascade.Computation(Cascade.Computation(); name="DR of He-like C", nuclearModel=Nuclear.Model(6.),
                                   grid=gridn, approach=Cascade.AverageSCA(), scheme=scheme,
                                   initialConfigs=[Configuration("1s^2")] )
        wb   = perform(wa; output=true, outputToFile=false)
        prop = Cascade.DrRateCoefficients(1, 0., temps, 0, 0, DielectronicRecombination.ResonanceSelection())
        simu = Cascade.Simulation(Cascade.Simulation(); name="DR rate coefficients",
                                  computationData=Dict{String,Any}[ Dict{String,Any}("results" => wb) ],
                                  property=prop, settings=Cascade.SimulationSettings(false, false, 0.) )
        wd   = perform(simu; output=true)
        return( [em.Coulomb  for  em in wd[ResultKeys.SimulationData]] )      # already in cm^3/s
    end
    alphas = [drAlphas([Shell(n,l)  for  l = 0:min(n-1,3)])  for  n = 2:8]
    #
    # Empirical.dielectronicRecombinationPlasmaAlpha returns atomic units, in contrast to the cascade simulation.
    fac     = Defaults.convertUnits("length: from atomic to cm", 1.0)^3 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    savin(T) = (3.02e-3 * exp(-246. / (8.617333e-5*T)) + 1.75e-2 * exp(-296. / (8.617333e-5*T))) / T^1.5
    println("\n  Dielectronic recombination of He-like C [cm^3/s]")
    println("  --------------------------------------------------------------------------------------------")
    println("      T [K]       n = 2         n = 2-3       n = 2-8       experiment    empirical    n=2-8 / exp.")
    for  (i, T)  in  enumerate(temps)
        Tau  = Defaults.convertUnits("temperature: from Kelvin to (Hartree) units", T)
        aEmp = Empirical.dielectronicRecombinationPlasmaAlpha(Distribution.ElectronMaxwell(Tau), Configuration("1s^2")) * fac
        aSum = cumsum([a[i]  for  a in alphas])
        println("    ", @sprintf("%.1e     %.3e     %.3e     %.3e     %.3e     %.3e      %.2f",
                                 T, aSum[1], aSum[2], aSum[end], savin(T), aEmp, aSum[end] / savin(T)))
    end
    println("  --------------------------------------------------------------------------------------------")
    setDefaults("print summary: close", "")
    #
end
