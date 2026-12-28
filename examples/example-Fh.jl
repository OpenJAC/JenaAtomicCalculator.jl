
println("Fh) Cascade.ImpactExcitationScheme: electron-impact excitation of hydrogen-like carbon.")

using JLD2, Printf
#
## The settings below are those of example-Dl.jl, which is the VALIDATED electron-impact example (its branch a
## approaches the analytic Bethe limit to 2.4%). They are not interchangeable with the defaults used elsewhere
## in the F-series -- see the note on the continuum treatment further down.
setDefaults("method: continuum, Galerkin")              ## NOT "asymptotic Coulomb"
setDefaults("method: normalization, Coulomb functions")              ## NOT "pure sine"
setDefaults("unit: energy", "eV")

grid = Radial.Grid(Radial.Grid(true); rnt = 4.0e-6, h = 5.0e-2, hp = 0.8e-2, rbox = 30.0)


# REWRITTEN 07-Aug-2026, Stage 3 of the cascade-scheme series. The previous example-Fh.jl was a second
# photoabsorption file (Fd and Fh were duplicates of each other); photoabsorption now lives in example-Fe.jl,
# so nothing was kept.
#
# THE DIRECT PATH WAS DEAD IN SIX INDEPENDENT WAYS, each hidden behind the one before it. All are fixed:
#   1. ImpactExcitation.computeLinesCascade was CALLED by Cascade.computeSteps and never DEFINED anywhere.
#      Written here, modelled on PhotoExcitation.computeLinesCascade.
#   2. That call omitted comp.nuclearModel, which the continuum orbital of the scattered electron needs.
#   3. Cascade.determineSteps built ImpactExcitation.Settings(false, false, false, false, LineSelection()) --
#      five positional arguments of the wrong types against a ten-field struct, i.e. a MethodError before any
#      physics, and it passed no electron energies at all.
#   4. Basics.extractNonrelativisticConfigurations no longer exists; the FromBasis theme of
#      Basics.extractConfigurations replaces it.
#   5. SelfConsistent.performSCF returns a Multiplet, but generateBlocks still used it as a Basis.
#   6. Cascade.Step's `settings` field is a Union that did not list ImpactExcitation.Settings, so a Step for
#      this scheme could not be constructed however it was built.
# A seventh was recorded here as harmless and left alone, with the blame on perform() for storing under
# "impact-exited lines:".  THAT WAS BACKWARDS, corrected 29-Aug-2026: perform() stores "impact-excitation
# lines:", which is also what example-Fl.jl:183 reads; the typo was in THIS file, at the one place that read
# the key.  Nor was it harmless -- it killed the branch with a KeyError, which is how the random branch sweep
# of 28/29-Aug found it.
#
# COMPUTATION versus SIMULATION -- the point this file had to be corrected on. A cascade COMPUTATION produces
# LINES and nothing else; making physics out of lines is the job of a cascade SIMULATION. That is the split of
# Symmetry 13, 520 (2021) and Eur. Phys. J. D 78, 75 (2024), and it was briefly broken here: the rate
# coefficients were first obtained by switching ImpactExcitation's own calcRateCoefficient on INSIDE the
# computation, which put physics in the wrong stage. That is reverted. The chain is now the same as for
# dielectronic and radiative recombination:
#     branch a   COMPUTATION   -> ImpactExcitation.Line's (sigma, Omega, convergence per level pair and energy)
#                              -> written to a .jld file
#     branch c   SIMULATION    -> Cascade.EieRateCoefficients reads those lines and forms the effective
#                                 collision strengths Upsilon(T) and rate coefficients alpha(T)
# Cascade.EieRateCoefficients was added for this (07-Aug-2026); it mirrors Cascade.DrRateCoefficients and
# Cascade.RrRateCoefficients and simply calls the aggregation that ImpactExcitation already provides. Because
# the effective collision strength is obtained by INTERPOLATING the collision strengths over energy, the
# computation must supply three or more well-spread electron energies; the simulation raises an informative
# error if it is handed fewer.
#
# Basics.Eimex() was renamed to Basics.ImpactExc() at the same time, to pair with the existing
# Basics.ImpactExcAuto() for the resonant channel and to match Auger(), Radiative(), PhotoExc() and the rest.
#
# THE NUMERICAL SETTINGS ARE NOT NEGOTIABLE HERE, and this is the main practical lesson of the file:
#   + CONTINUUM METHOD. Use Galerkin. "asymptotic Coulomb", which the rest of the F-series inherited from the
#     old example headers, gives erratic continuum orbitals for valence transitions in low-charge ions; see
#     the extended note in example-Fg.jl, where it produced a temperature-independent recombination rate.
#   + NORMALIZATION. Use "Coulomb functions", as example-Dl.jl does -- but NOT for the reason this note gave
#     until 03-Nov-2026, because that reason was a DEFECT and it has since been repaired.  It read: "pure sine
#     normalizes on the LAST 300 GRID POINTS, and on a fine grid those span much less than one de Broglie
#     wavelength, so a node there inflates the normalization constant and JAC aborts with 'enlarge box-size'
#     even when the box is perfectly adequate.  Enlarging rbox from 10 to 22 made it worse, not better."  That
#     diagnosis was exactly right on both counts, and both are now fixed:  the asymptotic amplitude comes from a
#     least-squares FIT to the known asymptotic form instead of a maximum over a fixed 300-point window, and the
#     scale-dependent "enlarge box-size" refusal -- which grew more likely the LARGER the box, hence 10 to 22
#     making it worse -- has been deleted.  "pure sine" is usable here now.  The reason to prefer "Coulomb
#     functions" is now simply that it assumes no asymptotic expansion at all.
#   + BOX. rbox must hold several wavelengths of the SLOWEST electron; 20 eV needs ~30 a.u.
#   + THE SYSTEM ITSELF is a numerical choice here, not only a physical one. This file first used the
#     2s -> 2p transition of LI-like C, a valence dipole line in a low-charge ion -- exactly the regime
#     example-Dl.jl records as the slowly-converging and expensive one (its near-neutral Mg II case saturates
#     45% BELOW the Bethe limit even when converged). Combining that with low incident energies, which need a
#     large box and hence many grid points per continuum orbital, made a maxKappa of 60 time out after ten
#     minutes. The file now uses H-like C^5+ 1s -> 2p at 1470 and 5878 eV, i.e. the system and the energy
#     regime of example-Dl.jl branch a, which approaches the analytic Bethe limit to 2.4%.
#   + PARTIAL WAVES. This is the expensive one. example-Dl.jl records that at maxKappa = 30 the collision
#     strength came out FLAT and 19% low "while looking perfectly smooth and well-behaved", because the Bethe
#     logarithm is built from large impact parameters, i.e. from high partial waves; it uses maxKappa = 120.
#     The first run for this file used maxKappa = 3 and gave a cross section ~500x below a Bethe estimate,
#     with the module's own `convergence` field reporting 10.7%. ALWAYS read that column: JAC flags any line
#     whose convergence exceeds 1e-5, and the failure is silent otherwise.
#
# THE RESONANT HALF WAS UNBLOCKED on 16-Aug-2026 (commit 97dde0b) and is exercised by branch e below. The
# description of the blockage is kept because this file carried it for nine days and it explains the shape of
# the fix: perform() read scheme.calcDirect, scheme.calcResonant and scheme.multipoles, none of which were
# fields of Cascade.ElectronExcitationScheme, so it raised on its very first line. The decision was to add NO
# fields. The two channels are selected from the scheme's own `processes` list -- Basics.ImpactExc() for the
# direct part and Basics.ImpactExcAuto() for the resonant one -- and `multipoles` is not needed at all, since
# a capture-only cascade has no radiative step to select multipoles for. The separately deferred
# ElectronCaptureScheme turned out never to be required either: a dielectronic capture is the time reverse of
# an Auger transition, so the resonant channel delegates to Cascade.DielectronicCaptureScheme and collects
# AutoIonization.Line's, and no ElectronCapture module is involved.


if  true
    # Last visit:  27-Dec-2026
    # Last successful: 07-Aug-2026 ... 893 s at maxKappa = 40; 8 lines (4 energies x 2 final levels), written
    #                  to zzz-cascade-impact-excitation-computations-<date>.jld.  Collision strengths, summed
    #                  over the two 2p levels (values of 27-Dec-2026, see below):
    #                      E_in [eV]    735      1470     2939     5878
    #                      Omega       0.1255   0.1954   0.2743   0.3263     (convergence 2.6e-7 .. 2.3e-3)
    #                  Omega RISES with energy, as a dipole-allowed transition must.  The first two values agree with
    #                  those of example-Dl.jl branch a (maxKappa = 120) to all digits; the last two are 0.8% and 9.3%
    #                  lower, since the partial-wave sum is cut at maxKappa = 40.  The slope over the last interval
    #                  is 0.075 against the analytic 0.1233 for this reason.  Dated as a deliberately SEMI-CONVERGED
    #                  reference: the trend and the magnitude are right and the residual is understood and quantified.
    #
    #                  THE VALUES OF AUGUST WERE 2.8 TO 4.7% LARGER (0.1291, 0.2032, 0.2868, 0.3417).  Until 48c4a2b3
    #                  (31-Aug-2026) the single electron was solved in a field that contained its own charge; the
    #                  excitation energies now agree with the Dirac formula, see example-Dl.jl branch a.  The numbers
    #                  of branches b, c and d below were renewed for the same reason.
    #
    # Branch a: REFERENCE CASE -- the 1s -> 2p excitation of H-like C^5+ by electron impact, in the energy
    #   regime of example-Dl.jl branch a. This is a strong dipole-allowed transition, so its collision strength
    #   must rise logarithmically with the incident energy in the Bethe fashion; Dl branch a reproduces that
    #   slope to 2.4% for exactly this system, which is what makes it the right reference here.
    #   This branch WRITES ITS LINES TO A .jld FILE, which branches c and d then read; it is the computation
    #   half of the chain described above and has to be run before them.
    setDefaults("print summary: open", "zzz-Cascade-Fh-reference.sum")

    name   = "Electron-impact 1s -> 2p excitation of H-like C"
    scheme = Cascade.ImpactExcitationScheme([Shell("1s")], [Shell("2p")],
                                            [735.0, 1470.0, 2939.0, 5878.0], collect(0:39), 0, 0., 0.)
    wa     = Cascade.Computation(Cascade.Computation(); name=name, nuclearModel=Nuclear.Model(6.), grid=grid,
                                 approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s")] )
    println(wa)
    wb = perform(wa; output=true, outputToFile=true)
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  27-Dec-2026
    # Last visit:  08-Nov-2026 (TIMED OUT at 500 s)
    # Last visit:  07-Nov-2026   (TIMED OUT at 500 s)
    # Last successful: 07-Aug-2026 ... the Bethe slope reproduced to 5%; see below.
    #
    #   RESULT (maxKappa = 10, 20, 40, 80; two 2p levels listed separately; 2 energies):
    #       maxKappa   cost     Omega(1470 eV)      Omega(5878 eV)      convergence
    #          10      180 s    0.0542  0.1083      0.0280  0.0560      3e-2 .. 1.3e-1
    #          20      306 s    0.0646  0.1291      0.0741  0.1481      8e-4 .. 2.3e-2
    #          40      590 s    0.0651  0.1302      0.1088  0.2175      1.5e-6 .. 2.3e-3
    #          80      872 s    0.0651  0.1302      0.1193  0.2386      1.5e-6 .. 7.4e-5
    #   Two things to read off it. First, at maxKappa = 10 the collision strength FALLS with energy, which a
    #   dipole-allowed transition must never do -- truncation does not merely lower Omega, it inverts its
    #   energy dependence, and it does so without any error message. Second, convergence is reached at very
    #   different maxKappa for the two energies: 1470 eV is converged by maxKappa = 40 (1.5e-6) and does not
    #   move thereafter, whereas 5878 eV is still creeping at maxKappa = 80 (7.4e-5, just above the 1e-5
    #   criterion). The faster the electron, the more partial waves -- so maxKappa has to be chosen for the
    #   HIGHEST energy in the run, not the typical one.
    #
    #   THE BETHE CHECK, which is what makes this branch "Last successful". For an optically allowed
    #   transition the collision strength rises logarithmically, Omega -> a*ln(E), with the analytic slope
    #       a = 4 * g_i * f / DeltaE[Ry] = 4 * 2 * 0.4162 / 27 = 0.1233   per unit ln(E)
    #   using f(1s-2p) = 0.4162 and DeltaE = 367.5 eV = 27 Ry for H-like carbon.  Summing the two 2p levels at
    #   maxKappa = 80,
    #       Omega(1470 eV) = 0.0651 + 0.1302 = 0.1954 ,   Omega(5878 eV) = 0.1193 + 0.2386 = 0.3579
    #       slope = (0.3579 - 0.1954) / ln(5878/1470) = 0.1626 / 1.3859 = 0.1173
    #   against the predicted 0.1233, i.e. 5% below.  example-Dl.jl branch a obtains 0.1187 from the same two
    #   energies by the direct route with maxKappa = 120, and there the slope still rises with the energy, as it
    #   must for a high-energy limit.  The cascade route therefore agrees with the direct one, and both approach
    #   the analytic limit from below.  NB the 5878 eV point is 0.5% below its value for maxKappa = 120.
    #
    # Branch b: THE PARTIAL-WAVE SUM -- the branch that decides whether anything else in this file is worth
    #   quoting. The same transition is recomputed with a growing maxKappa, and BOTH the collision strength
    #   and the reported `convergence` are tracked against the cost. Per example-Dl.jl the sum converges only
    #   slowly for a dipole-allowed transition, and a truncated sum fails silently -- it returns a smooth,
    #   plausible, and badly low collision strength.
    setDefaults("print summary: open", "zzz-Cascade-Fh-partialwaves.sum")

    for  mk  in  [10, 20, 40, 80]
        println("\n>>> maxKappa = $mk")
        scheme = Cascade.ImpactExcitationScheme([Shell("1s")], [Shell("2p")],
                                                [1470.0, 5878.0], collect(0:mk-1), 0, 0., 0.)
        wa = Cascade.Computation(Cascade.Computation(); name="EIE, maxKappa = $mk",
                                 nuclearModel=Nuclear.Model(6.), grid=grid,
                                 approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s")] )
        t  = @elapsed (wb = perform(wa; output=true, outputToFile=false))
        ls = wb[ImpactExcitation.Settings]
        for  l  in  ls
            println(">>>   E = ", round(Defaults.convertUnits("energy: from atomic", l.initialElectronEnergy), digits=1),
                    " eV   Omega = ", round(l.collisionStrength, sigdigits=5),
                    "   convergence = ", round(l.convergence, sigdigits=2))
        end
        println(">>>   cost: $(round(t, digits=1)) s")
    end
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  27-Dec-2026 (run after the earlier branch it needs)
    # Last successful: 07-Aug-2026 ... seconds, since no amplitude is recomputed.  For 1s -> 2p_1/2:
    #                      T [K]      5.0e5      1.0e6      2.0e6      5.0e6      1.0e7
    #                      Upsilon   0.04187    0.04191    0.04250    0.04704    0.05590
    #                      alpha     5.05e-14   2.54e-12   1.54e-11   3.87e-11   4.98e-11   cm^3/s
    #                  THREE internal checks pass:
    #                    (i)   the 2p_3/2 values are twice the 2p_1/2 ones to 0.1% (0.08367 against 0.04187),
    #                          i.e. the (2J+1) statistical ratio;
    #                    (ii)  Upsilon is bracketed by the sampled Omega, 0.0419 .. 0.1088 -- a thermal average
    #                          cannot lie outside the range of what is averaged (the free check of Dl branch c);
    #                    (iii) alpha turns on as exp(-DeltaE/kT): at 5e5 K, kT = 43 eV against DeltaE = 367 eV,
    #                          and alpha is suppressed by ~1e-4 relative to its high-temperature value.
    #                  CAVEAT, and it must be read before quoting the low-temperature numbers: Upsilon(5e5 K)
    #                  equals Omega(735 eV) to all digits.  That is not physics, it is the constant
    #                  extrapolation below the sampled energy range (see the note on interpolateCS above).  The
    #                  lowest sampled energy sits 367 eV ABOVE threshold, so at kT = 43 eV almost every
    #                  Gauss-Laguerre node falls below the data and Upsilon is pinned at that floor.  Only the
    #                  two highest temperatures here carry real information about Omega.  Sample from near
    #                  threshold if the low-temperature end matters.
    #
    # Branch c: THE SIMULATION -- Cascade.EieRateCoefficients turns the lines of branch a into effective
    #   collision strengths Upsilon(T) and plasma rate coefficients alpha(T). No amplitude is recomputed here;
    #   the branch reads the .jld written by branch a, which is exactly the two-stage pattern of example-Ff.jl
    #   (dielectronic) and example-Fg.jl (radiative recombination).
    setDefaults("print summary: open", "zzz-Cascade-Fh-rates.sum")

    # The sibling cascade files -- Fb, Fe and Fi -- test for an empty list here and say what to do.
    # This line indexed it with [end] instead, so a missing cascade file surfaced as
    # `BoundsError: attempt to access 0-element Vector{String} at index [0]`, which names neither the
    # cause nor the remedy. Index [0] is never valid in Julia, so the message was doubly misleading.
    fnList     = sort(filter(f -> startswith(f, "zzz-cascade-impact-excitation-"), readdir()), by = f -> stat(f).mtime)
    if  isempty(fnList)   error("Run branch a of this file first; no zzz-cascade-impact-excitation-* file found in the " *
                                "working directory.")   end
    fn    = fnList[end]
    println(">>> reading the cascade data from  $fn")
    data  = [JLD2.load(fn)]
    temps = [5.0e5, 1.0e6, 2.0e6, 5.0e6, 1.0e7]
    prop  = Cascade.EieRateCoefficients(1, temps, LevelSelection())
    simu  = Cascade.Simulation(Cascade.Simulation(); name="EIE rate coefficients for H-like C",
                               computationData=data, property=prop,
                               settings=Cascade.SimulationSettings(false, false, 0.) )
    println(simu)
    wd = perform(simu; output=true)
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  25-Dec-2026 (run after the earlier branch it needs)
    # Last visit:  07-Nov-2026   (NEEDS AN EARLIER BRANCH OF THIS FILE)
    # Last visit:      07-Aug-2026
    # Last successful: 07-Aug-2026 ... 1s -> 2p summed over both fine-structure components [cm^3/s]:
    #                      T [K]      kT [eV]    cascade      Van Regemorter    ratio
    #                      5.0e+05      43.1     1.5117e-13   5.5414e-13        0.273
    #                      1.0e+06      86.2     7.6167e-12   2.7829e-11        0.274
    #                      2.0e+06     172.3     4.6079e-11   1.6636e-10        0.277
    #                      5.0e+06     430.9     1.1599e-10   4.1234e-10        0.281
    #                      1.0e+07     861.7     1.4931e-10   5.5935e-10        0.267
    #                  The ratio is constant to +-2.6% over 1.3 decades in temperature, so the two agree on the
    #                  SHAPE of alpha(T) and differ by a near-constant factor 3.6, the cascade being lower.
    #                  Two things to keep in mind before reading too much into either number.  The constancy is
    #                  partly structural: both expressions carry the same exp(-DeltaE/kT), so this confirms the
    #                  thermal averaging more strongly than it tests Omega itself.  And the offset has at least
    #                  two plausible sources that are not separated here -- the partial-wave sum of branch a is
    #                  up to 9% low at maxKappa = 40, and Van Regemorter's effective Gaunt factor is calibrated on
    #                  neutral and near-neutral atoms and is known to overestimate for highly charged ions
    #                  (JAC also warns that it falls back on Slater-screened hydrogenic binding energies here).
    #                  A factor 3.6 is larger than Van Regemorter's own ~30-50% accuracy claim, so this is a
    #                  consistency check on the trend, not a validation of the absolute rate.
    #
    # Branch d: COMPARISON WITH VAN REGEMORTER -- the external check. Empirical.impactExcitationPlasmaAlpha
    #   with a VanRegemorter1962() approximation gives the rate coefficient of an optically allowed transition
    #   from its oscillator strength and an effective Gaunt factor, which is precisely the regime of the
    #   1s -> 2p line used here. Van Regemorter is itself only a ~30-50% estimate, so agreement within a
    #   factor of about two is the most that should be expected -- but a factor of ten, or a wrong slope in
    #   temperature, would point at the partial-wave truncation of branch b rather than at the formula.
    setDefaults("print summary: open", "zzz-Cascade-Fh-vanregemorter.sum")
    setDefaults("nuclear: charge", 6.)

    # The sibling cascade files -- Fb, Fe and Fi -- test for an empty list here and say what to do.
    # This line indexed it with [end] instead, so a missing cascade file surfaced as
    # `BoundsError: attempt to access 0-element Vector{String} at index [0]`, which names neither the
    # cause nor the remedy. Index [0] is never valid in Julia, so the message was doubly misleading.
    fnList     = sort(filter(f -> startswith(f, "zzz-cascade-impact-excitation-"), readdir()), by = f -> stat(f).mtime)
    if  isempty(fnList)   error("Run branch a of this file first; no zzz-cascade-impact-excitation-* file found in the " *
                                "working directory.")   end
    fn    = fnList[end]
    data  = [JLD2.load(fn)]
    temps = [5.0e5, 1.0e6, 2.0e6, 5.0e6, 1.0e7]
    prop  = Cascade.EieRateCoefficients(1, temps, LevelSelection())
    simu  = Cascade.Simulation(Cascade.Simulation(); name="EIE rates", computationData=data, property=prop,
                               settings=Cascade.SimulationSettings(false, false, 0.) )
    rates = redirect_stdout(devnull) do;  perform(simu; output=true)  end
    cascadeAlphas = rates[ResultKeys.SimulationData]        ## one RateCoefficients entry per transition
    #
    ## Van Regemorter gives the rate for the whole 1s -> 2p line, so the two fine-structure components of the
    ## cascade have to be summed before comparing.
    fac = Defaults.convertUnits("length: from atomic to cm", 1.0)^3 / Defaults.convertUnits("time: from atomic to sec", 1.0)
    println("\n  Electron-impact 1s -> 2p excitation of H-like C: cascade versus Van Regemorter [cm^3/s]")
    println("  ---------------------------------------------------------------------------------")
    println("      T [K]         kT [eV]        cascade        Van Regemorter      ratio")
    for  (i, T)  in  enumerate(temps)
        aCas = sum(r.alphas[i]  for r in cascadeAlphas)
        Tau  = Defaults.convertUnits("temperature: from Kelvin to (Hartree) units", T)
        aEmp = Empirical.impactExcitationPlasmaAlpha(Distribution.ElectronMaxwell(Tau),
                                                     Configuration("1s"), Configuration("2p");
                                                     approx=Empirical.VanRegemorter1962()) * fac
        println("   ", @sprintf("%9.1e     %8.1f     %12.4e     %12.4e     %7.3f",
                                T, T*8.617333e-5, aCas, aEmp, aCas/aEmp))
    end
    println("  ---------------------------------------------------------------------------------")
    setDefaults("print summary: close", "")
    #
elseif  false
    # Last visit:  27-Dec-2026
    # Last successful: 18-Aug-2026 ... 75 s; 35 capture resonances from 6 of the 24 defined steps.
    #                      E_res         389.7 ... 396.6 eV        (predicted window 367.4 ... 435.4 eV)
    #                      A_a           5.27e+03 ... 1.02e+13 1/s,  summing to 5.03e+13 1/s
    #                  THREE INTERNAL CHECKS, there being no external reference for this system -- the same
    #                  standard example-Ff.jl is dated on, where the KLL energies are argued from the ion.
    #                  + THE RESONANCE POSITION was predicted BEFORE the run and from two hydrogenic numbers.
    #                    E(1s) = -Z^2/2 = -489.8 eV against the computed -490.0, and 3l3l' at 2 x (-Z^2/18)
    #                    = -108.8 eV before the electron-electron repulsion, which pushes it to the computed
    #                    -98.3 ... -93.3 eV. That puts E_res at 381 eV bare and ~391 eV with repulsion; the
    #                    computation gives 389.7 ... 396.6 eV, and every one of the 35 lies inside the
    #                    367.4 ... 435.4 eV window the two thresholds define.
    #                  + THE OPEN/CLOSED PATTERN is the same physics reached independently, and it is the
    #                    check worth trusting most because JAC decides it per step without being told. Of the
    #                    24 steps the code defines, the 6 ending on 1s^1 carry 390 ... 397 eV and are computed;
    #                    the 18 ending on 1s^0 3l^1 carry -39 ... -46 eV and are rejected with "No transition
    #                    with positive energy". That is exactly right: 3l3l' at -98 eV lies ABOVE the n = 2
    #                    threshold (-122.4 eV) and so is open to it, but BELOW the n = 3 threshold (-54.4 eV)
    #                    and so is closed there.
    #                  + THE RATE MAGNITUDE. The strongest channels reach 1.0e+13 1/s, the ordinary scale for
    #                    an allowed KMM-type Auger transition. The nine-order spread down to 5.3e+03 1/s is
    #                    not suspicious: those are the high-J levels of 3p3d and 3d^2 whose coupling to the
    #                    single 1s eps-l continuum is weak.
    #                  WHAT THIS BRANCH DOES NOT DO, and it is a real gap rather than a formality: it does not
    #                  add the resonant contribution to the direct cross section of branch a. It cannot, as
    #                  the two do not overlap -- these resonances sit at ~392 eV while branch a starts at
    #                  735 eV, twice the 367.4 eV threshold. That is the physically interesting part rather
    #                  than an inconvenience: resonant excitation matters exactly near threshold, where the
    #                  direct cross section is still small, and branch a is deliberately placed in the Bethe
    #                  regime where the direct term dominates. Assembling a total would mean re-running
    #                  branch a down to ~380 eV and convolving these strengths with the electron distribution.
    #
    # Branch e: THE RESONANT HALF -- dielectronic capture as the resonant contribution to 1s -> 2p excitation.
    #   Branches a-d are the DIRECT channel throughout. This one exercises Cascade.ElectronExcitationScheme
    #   with Basics.ImpactExcAuto() alone, i.e. the path unblocked on 16-Aug-2026, on the same C^5+ system.
    #
    #   WHY n = 3 AND NOT n = 2, which is the choice that makes this a resonant EXCITATION rather than a
    #   dielectronic recombination. A captured electron forms a doubly excited state that contributes to
    #   1s -> 2p excitation only if it can AUTOIONIZE INTO THE n = 2 CHANNEL, i.e. only if it lies ABOVE the
    #   2p threshold. For H-like carbon those thresholds are hydrogenic to better than a percent:
    #       1s -> n=2   13.606 * 36 * (1 - 1/4) = 367.4 eV      1s -> n=3   13.606 * 36 * (1 - 1/9) = 435.4 eV
    #   The 2l n'l' series converges to 367.4 eV FROM BELOW, so every one of its members is closed to the
    #   n = 2 continuum and can only stabilize radiatively -- that is dielectronic recombination, and it is
    #   what example-Ff.jl computes (KLL, He-like C, 229-255 eV). The 3l3l' resonances instead sit BETWEEN
    #   the two thresholds and are open to n = 2. So excitationToShells and intoShells are both n = 3 here,
    #   and the resonance energies are the check: they must fall inside 367.4 - 435.4 eV.
    #
    #   WHAT IS AND IS NOT COMPUTED. The scheme computes the CAPTURE only. Assembling a total cross section
    #   means adding these resonant strengths to the direct result of branch a, which this branch does not do.
    #   The known approximation is stated in the module docstring rather than left implicit: with no radiative
    #   rates available Gamma_r defaults to zero, which OVERESTIMATES every branching ratio, increasingly so
    #   with nuclear charge. For C^5+ 3l3l' the autoionization rate dominates anyway, so the overestimate is
    #   small here; it would not be for a heavy ion.
    setDefaults("print summary: open", "zzz-Cascade-Fh-resonant.sum")

    name   = "Resonant contribution to electron-impact excitation of H-like C"
    scheme = Cascade.ElectronExcitationScheme([Basics.ImpactExcAuto()], Shell[], Shell[], Float64[], Int64[],
                                              0, 0., 0., 500.0, 1,
                                              [Shell("1s")], [Shell("3s"), Shell("3p"), Shell("3d")],
                                              [Shell("3s"), Shell("3p"), Shell("3d")] )
    wa     = Cascade.Computation(Cascade.Computation(); name=name, nuclearModel=Nuclear.Model(6.), grid=grid,
                                 approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs=[Configuration("1s")] )
    println(wa)
    wb = perform(wa; output=true, outputToFile=false)
    setDefaults("print summary: close", "")
    #
end
