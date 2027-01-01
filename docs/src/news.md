

# Recently implemented features and up-dates



# 2027

## Version 0.10.0

**In short:** computations with a free electron in the field of an ion have become much more complete (close-coupling photoionization with
resonances, double ionization, double Auger decay), photon scattering is new, and first schemes for strong laser fields are available.
This version also **corrects several earlier results**; please read the next section if you have used JAC for recombination, plasma or
empirical rates.

### Corrections of earlier results

* **IMPORTANT CORRECTION: cross sections for photorecombination.** In all releases up to 0.9.0, the module `PhotoRecombination` divided
    the cross section by the statistical weight of the final level, $2J_f+1$, instead of the initial level of the ion, $2J_i+1$. All
    lines with $J_i \ne J_f$ were therefore wrong by a constant factor, independent of the electron energy, while lines with $J_i = J_f$
    are not affected. **Earlier cross sections can be corrected by multiplying them with $(2J_f+1)/(2J_i+1)$**; for the
    capture of an electron into the $1s$ shell of a bare nucleus, for example, the correct cross section is twice as large. The same
    holds for all rate coefficients that were derived from these cross sections, e.g. in cascade and plasma computations; if several
    lines were summed, each line needs its own factor, and such computations should be repeated.
    The module `PhotoRecombinationInterference` is affected as well: its resonant term was right, but the direct term and the
    interference with it were not, so that also the line profiles change for $J_i \ne J_f$ and need to be computed again.
    The error was found by a comparison with the photoionization of the same levels: the corrected cross sections fulfill the
    detailed balance for all 14 lines tested in bare, H-, He- and Li-like neon, in both gauges. *(December'26)*
* **Empirical cross sections and rates of ions** (electron-impact ionization, three-body recombination, photoionization,
    photorecombination, tunnel ionization) used the binding energies of the *neutral* atom for ions with three and more electrons. They now
    use the ionization threshold of the given ion. Electron-impact ionization rates had been too large by factors of 5 to 80; the tunnel
    ionization of ions changes by many orders of magnitude. *(December'26)*
* **Kinetic charge balance of a plasma**: three-body recombination was multiplied with the electron density only once, and ionization rates
    from computed levels entered in wrong units. Both made the charge-state distributions wrong and are repaired. The free and internal
    energies of ionic mixtures are corrected as well. *(December'26)*
* **Free-free Gaunt factors**: the two arguments $u$ and $\gamma^2$ were interchanged when reading the table. *(December'26)*
* **Exchange of the free electron**: if the exact exchange with the bound electrons was requested (or used by default, for orbitals from an
    `ALField` or `EOLField`), it was counted twice. Photoionization cross sections of Be$^+$ were wrong by up to 37 %. *(December'26)*
* **Cascade computations of dielectronic and radiative recombination** now use orbitals in the field of the ion, instead of the bare nucleus
    for shells that were empty in the first configuration; the resonance energies of carbon change by several eV. *(December'26)*
* **Hyperfine structure**: the mixing of different nuclear isomers and the combined nuclear and electronic amplitudes had wrong factors; the
    hyperfine-induced rates of $^{229}$Th ions change by a factor of about 4. *(December'26)*
* **Alignment after photoexcitation by more than one multipole**, e.g. E1 and M2, lacked the factor $\sqrt{2L+1}$ of each multipole.
    *(December'26)*
* **Elastic electron scattering on open-shell atoms** used a static field without the electrons of the open shells, so that the cross
    sections were far too large. Closed-shell atoms are not affected. *(December'26)*
* **Racah algebra**: three of four recursion relations for the Wigner 3-j symbols and the sum rules for four and five 3-j symbols could give
    wrong results. *(December'26)*
* **Green-function expansions** with `SingleCSFwithoutCI` stopped with an error, and `CoreSpaceCI` gave levels with an unbound electron the
    energy of the ion. Results with `DampedSpaceCI` are not affected. *(January'27)*

### New features

* **`CloseCoupling.Computation`: photoionization with coupled levels of the ion**, by the B-spline R-matrix method (new modules `Rmatrix`,
    `PhotoIonizationRmatrix`). For magnesium, the position and width of the 3p5s resonance agree with experiment (width 102.5 meV, measured
    102.6 meV), and for neon the cross section agrees with the measurements within 2 to 3 % at photon energies from 23.6 to 41.6 eV.
    See the examples `Sc` to `Sf`. The Breit interaction is not yet supported here. *(December'26)*
* **Photon scattering in second order**: `PhotonScattering` provides absolute and angle-differential cross sections for Rayleigh, Raman,
    resonant-inelastic (RIXS) and Compton scattering, and the polarization of the scattered photon. For X-rays on neon and xenon above 2 keV,
    the scattering amplitudes agree with tabulated values within 0.3 and 0.5 %. See the examples `Pb`, `Pc` and `Pf` to `Ph`.
    *(December'26)*
* **Double ionization by a single photon**: for two electrons outside of a closed core, `PhotoDoubleIonization` now offers the approach
    `TwoActiveElectrons`; the cross sections of beryllium agree within 2 to 4 % with published values. See example `Dj`. *(December'26)*
* **Double Auger decay with real free electrons**: the rates of `DoubleAutoIonization` are reliable in size for the first time; for neon with
    a 1s hole, 5.4 % of all decays are double Auger decays (measured: 5.7(5) %, including the decay in two steps). See example `Di`.
    *(December'26)*
* **Polarization of the core by the valence electrons** can be taken into account in the level energies, in E1 transition rates and in the
    photoionization with the R-matrix (`AsfSettings.corePolarization`); all other processes refuse it. *(December'26)*
* **Strong laser fields**: `StrongField` (above-threshold ionization with and without rescattering, nonsequential double ionization) and
    `HighHarmonics` were written anew in the strong-field approximation. They are **still under development** and have been tested for
    simple cases only; see the examples `Ie` to `Iq`. *(December'26)*
* **Fitted level energies**: `AdjustedLevels` can include the Trees correction and the Breit interaction. *(December'26)*

### Faster, safer, easier

* **A new page "Coming from another code"** in the documentation helps users of GRASP, FAC and Cowan's suite to find the corresponding
    parts of JAC. *(January'27)*
* **The CI matrix is built faster**: angular coefficients are re-used, by which three-layer RAS computations gained a factor of 1.8, and
    pairs of CSF that cannot interact are skipped. The configurations of a cascade can be distributed over several processes. *(December'26)*
* **Settings without effect are refused or were removed.** JAC now stops with an explanation, for example, if the Breit interaction is
    requested for the self-consistent field (use `eeInteractionCI`), or if the SCF route does not belong to the field. *(December'26)*
* **Result files of cascade and plasma computations no longer overwrite each other** within the same hour. *(December'26)*
* **All Pluto notebooks in `demos/` are complete and run with the current code.** Missing cells were filled in, outdated calls replaced,
    and the notebooks are no longer tied to JAC 0.3.0 but use the latest release. The new tool `tools/checkDemoNotebooks.jl` runs all of
    them and is to be used before each release (issue #32). *(December'26)*

### What may require a change of your scripts

* `PhotoDoubleIonization.Settings` has one field `approach` for the method, and `gMultiplet`, `NoIntermediateEnergies` and similar
    parameters now belong to the approach `SecondOrderSum`; `eeInteraction` and `calcDifferentialCs` were removed.
* `DoubleAutoIonization.Settings`: `potential` replaces `green` and `continuumExchange`.
* `StrongField.Computation` and `StrongField.Settings` are new; scripts for the previous module need to be rewritten.
* `RayleighCompton` is replaced by `PhotonScattering`. The modules `PhotoExcitationFluores` and `PhotoExcitationAutoion` were removed; they
    had never provided results.
* Fields that had no effect were removed: `AsfSettings.generateScf`, `LSjjSettings.minWeight`, `RadiativeAuger.Settings.maxKappa`,
    `ParticleScattering.Settings.polarization`, `DielectronicRecombination.Settings.calcOnlyPassages` and
    `Cascade.SimulationSettings.initialPhotonEnergy`. Scripts that list all values of these settings in order need one value less; the
    form with keywords is safer, e.g. `AsfSettings(AsfSettings(); scField=...)`.
* `integrate` (without any method) and `MultipoleMoment.transitionAmplitude` (never functional) were removed.

# 2026

## Version 0.9.0

* **A new `Liouville` module: the time-dependent density matrix of a few atomic levels driven by a
    near-resonant pulse, in the Lindblad master-equation sense.** Three schemes are supplied --
    stimulated emission from an already-excited level competing against fast Auger decay (the soft-X-ray
    FEL question: how much of a hole does the pulse bring down radiatively before it decays?), stimulated
    Raman scattering with a pump and a Stokes pulse driving different pairs, and transient absorption,
    where a weak probe is scanned over energy and delay against a pump and the reported observable is the
    pump-induced change in absorption, exactly what a pump-probe experiment measures. All three propagate
    in a rotating frame rather than at the optical carrier, which is what makes a femtosecond pulse at an
    eV-scale detuning tractable at all; the frame is built by propagating reference energies along a
    spanning tree of the coupled pairs and refusing outright wherever a loop forces a residual two-photon
    detuning no time-independent frame can absorb. Every scheme is checked against closed-form or exactly
    solvable physics rather than against its own earlier output: Rabi oscillation, exponential branching
    with a loss channel, a matched-pulse Lambda system solved to 1.18e-11, a resonant lineshape reproduced
    to 3.14e-05. A fourth scheme (optical gain) is deliberately not built yet, pending an application that
    would need it. *(December'26)*

* **A new `PhotonPair` module: the joint polarization density matrix of a two-photon-decay photon pair**,
    and the quantum-optical figures it is specified by -- concurrence, the CHSH Bell parameter, fidelity,
    purity, the polarization correlation function, and each photon's own Stokes parameters. Requested
    through one new field on `MultiPhotonTransition.Settings`, so an ordinary two-photon-emission run can
    now report the entanglement of the pair it emits alongside the rate it already computed. A first real
    case -- the hydrogen 2s-1s two-photon decay -- comes out maximally entangled back-to-back (concurrence
    1, Bell parameter 2*sqrt(2)) and exactly separable at 90 degrees, tunable smoothly in between by the
    detection geometry; for the He-like analogue the same construction shows that the joint state's
    departure from pure angular algebra is a genuinely relativistic effect, scaling as (Z*alpha)^4. *(December'26)*

* **Three physics defects, each found by running code that had never actually been exercised, and each
    fixed at the one place it lived.** `Pulse.convertPulse` was handing a raw intensity to a field
    amplitude it labelled a vector potential, low by a factor 76.3 at a representative FEL intensity; the
    underlying `computeFieldAmplitude` carried an extra `sqrt(8*pi*alpha)` that does not belong to the
    package's own atomic unit of intensity, low by 2.33505. `PhotoIonization`'s non-E1 angle-differential
    cross section setting was declared, documented and silently read by nothing in the package -- wiring
    it up first exposed a negative, angle-independent cross section, so it is wired to a refusal rather
    than to the broken function, with the three defects it would otherwise have printed recorded at the
    call site. In the same module, the photon spin-density matrix used for that same calculation was
    missing its Stokes `P2` term entirely, caught by the simple fact that a physical polarization state
    cannot have a negative population -- the old form failed that test on 698 of 4169 sampled states.
    *(December'26)*

* **A biorthogonal-orbital mean-field repair (priority item 29).** `BasicsAZ.computePotential`'s
    Dirac-Fock-Slater field renormalises each shell's contribution by that shell's own orbital norm, so a
    biorthogonally-transformed ionic core (used when building the free electron for `AutoIonization` and
    `PhotoIonization` with `calcBiorthogonal = true`) integrates to exactly its stated occupation again,
    rather than the ~0.1% excess measured on five Ho-163+ Auger channels. An ordinary SCF orbital is
    unaffected by construction. *(December'26)*

* **The capabilities register is published on the documentation site** (not just a repo-root file) and
    **the example-branch index that register is built from was put right**: five silent-loss defects
    (a duplicated entry, a listed-but-fileless entry, an unlisted file, and the entire `R`-branch and
    four single-module letters missing from the printed menu) found and fixed, now guarded by a dedicated
    check (`docs/checkCoverage.jl`) run before every release. Four single-module letters (`S`, `T`, `U`,
    `W`) folded into the physics theme they belong to; muonic atoms moved out of photon scattering into
    structure; `Q`, which doubled as the menu's quit key, retired as a branch letter. The capability
    register now holds 149 example branches over 18 physics groups with no phantom and no gap.
    *(December'26)*

* **Documentation accuracy and navigation**: the front page's "Current limitations" list is corrected
    against `src/` rather than reread (two of its three claims were out of date -- JAC does offer a
    nonlocal-exchange continuum option and threaded CI runs well past "a few hundred CSF"); a new "scope"
    page states plainly, for a reader arriving from outside atomic structure theory, what JAC does and does
    not supply and where to look instead; the "For pedestrians" landing page gained real content (a worked
    first calculation, a table mapping every `ForPedestrians` function to its runnable example); and the
    API reference pages were split twice (`api-processes`, then `api-basics`) to stay under Documenter's
    hard page-size limit as the register grew. *(December'26)*

* **Governance**: a `CODE_OF_CONDUCT.md` (adopting the Julia Community Standards) and two issue templates
    (bug report; feature request or physics question) are now in place alongside the existing
    `CONTRIBUTING.md` and pull-request template. *(December'26)*

* **Infrastructure**: the CI matrix had been silently red since 09-Nov-2026, still requesting Julia 1.10
    against a `Project.toml` compat bound already narrowed to 1.12 -- fixed, together with several
    dependabot Action-version bumps. A hygiene pass corrected docstrings, comment markers and
    over-width lines across several modules with no behaviour change, and recalibrated the pass's own
    detector for Rule 15.8's paragraph-separator exception. *(December'26)*

## Version 0.8.0

* **A missing angular coefficient on the one-particle QED term, found by an outside contributor's
    pull request and extended to a fourth call site.** The CI matrix's QED correction was missing the
    same subshell-occupation factor the Coulomb term carries, so a closed subshell's QED shift was
    counted once instead of occupation-many times -- numerically invisible on H-like systems (occupation
    1), silently wrong on Li-like and Be-like ones. Fixed at all four call sites, including the alternate
    `CImatrixWithSymmetryJP` route that had never actually been exercised with QED on at all (a missing
    `using` had it raising `UndefVarError` the moment it was tried). The 2s self-energy also now carries
    its own Shabaev F-table column instead of reusing 1s's, repairing a ~29 % error at H-like Bi/U.
    *(December'26)*

* **The cross-code validation page now checks E1 transition rates and a hyperfine A constant against
    GRASP2018**, not just level energies -- a different, sharper question, since the transition and
    hyperfine machinery is where this project's real defects have historically lived. [See the validation
    page](validation.md). *(December'26)*

* **CI matrix construction is now parallelized within a symmetry block's CSF-pair loop**, for a real
    speedup on larger RAS cases on a multi-core machine. *(November'26)*

* **Eighteen transcription bugs were found and fixed in `RacahAlgebra`'s W3j/W6j/W9j special-value and
    sum-rule tables**, and new Gaunt-type integration rules over one, two and three spherical harmonics
    (and Wigner D-functions) were added. *(November'26)*

* **A handful of real, independent bug fixes**: the Babushkin-gauge orientation for mixed subshell pairs
    in `PhotoEmission`/`InteractionStrength`; the exchange core in `Continuum` now uses only the occupied
    part of the basis, not every orbital in it; a unit mismatch in `ParticleScattering`'s cross-section
    extraction; an uninitialised work array in `Math.finiteDifferenceWeights`.

* **Governance**: the licence is now visible to automated tooling, and a real contribution path
    (`CONTRIBUTING.md`) is open for outside pull requests. *(November'26)*

## Version 0.7.1

* **The declared Julia requirement is corrected to 1.12.** 0.7.0 advertised `julia = "1.10, 1.12"`, but its
    `SparseArrays` compat bound (added the same day as the Bsplines sparse shift-invert eigensolver) already
    required the 1.12 stdlib, so installing on Julia 1.10 or 1.11 failed outright. `Project.toml` now states
    what the package has actually required since 0.7.0; no source code changed. *(November'26)*

## Version 0.7.0

!!! warning "Four breaking changes"
    * **String keys into a `perform` result now raise.** A result is asked for by the settings type that
      produced it, `res[PhotoEmission.Settings]`, or by one of the `ResultKeys` types for results that have no
      settings. The old strings were deprecated in 0.6.0 and have been removed; a retired key raises an error
      that names what to write instead.
    * **`TestFrames` is no longer exported.** From 1.0.0 an exported name is a promise, and this one is the
      test suite. Call it as `JenaAtomicCalculator.TestFrames` if you need it.
    * **The `SuperConfiguration` configuration theme has been retired**, having never had a caller. Super
      configurations are now reached through `Plasma.SuperConfigurationOpacityScheme` and the
      `SuperConfigurations` module.
    * **An unrecognized `stepping` no longer passes silently** but names the options it accepts.

* **You can now compute static polarizabilities without choosing a set of intermediate states.** The new
    [`DalgarnoLewis`](api-atomic.md) module solves for the perturbed orbital directly, which saturates the
    channel: there is no perturber sum to truncate and no box to match. Hydrogen's dipole polarizability comes
    out **4.499752 a.u. against the exact 4.5**, from two solves, and unchanged to nine digits over boxes from
    40 to 120 a.u. *(October'26)*

* **And you can now SCREEN them.** The new [`RandomPhase`](api-atomic.md) module couples the response of every
    electron to the induced field of all the others. The screened core polarizability of Ba⁺ comes out
    **9.944 a.u. against the published RPA value 10.6(5)** -- inside that value's own uncertainty, and the
    first screened polarizability in JAC that can be quoted against the literature. Exchange is not yet
    included, which is consistent with the residual. *(October'26)*

* **A caveat that matters more than a feature: do NOT compute a polarizability in the default field.**
    `AsfSettings()` defaults to `DFSField`, and measured on Li 2s against 164.07 a.u. the three fields give
    **+12 % (DFS), +39 % (Hartree-Slater) and +2.2 % (average-level)** -- same code, same basis. The response
    machinery is exact to six parts in 10⁵; the accuracy you get is set almost entirely by the mean field.
    Use `scField = Basics.ALField()` or an optimized level. *(October'26)*

* **Level energies can be fitted to measurement.** The new [`AdjustedLevels`](api-atomic.md) module scales the
    Coulomb interaction to reproduce a set of known levels and merges the result back into a multiplet, with a
    second, orthogonal (Uylings/Raassen-style) route that fits parameters independently. Its companion
    [`NistCalibration`](api-infrastructure.md) replaces computed level energies by measured ones explicitly,
    so a cascade or rate built on them says which energies it used. *(October'26)*

* **Plasma opacities from super configurations.** `Plasma.SuperConfigurationOpacityScheme` groups the
    enormous level spaces of a hot plasma into super configurations and builds the unresolved transition arrays
    between them -- a Gaussian mean and variance per array rather than a line list -- together with
    [average-atom optical properties](api-plasma.md): the Planck and Rosseland means, and a DC conductivity
    taken from the scattering phase shifts with nothing fitted. *(September/October'26)*

* **Nuclear magnetic shielding, self-consistently.** The new [`NuclearShielding`](api-properties.md) module
    computes the shielding of the nuclear magnetic moment by the electron cloud, with the induced electron
    response solved rather than estimated. *(September'26)*

* **Atomic data can be exported for the data community.** `ExportAdas` writes ADAS `adf04`, `ExportChianti`
    writes CHIANTI-style files, and `ExportVamdc` writes a VAMDC/XSAMS sketch. These are demonstrations rather
    than complete writers, and each says what it does and does not cover. *(September'26)*

* **An uncertainty you can actually quote.** `UncertaintyEstimate` runs a quantity across a few named variants
    -- a different mean field, a wider box, one more correlation layer -- and reports the spread, which is a
    defensible statement about a computed number where a single value is not. *(October'26)*

* **Isotope shifts gained a King-plot family**, so field and mass shifts can be separated from measured
    isotope shifts the way the experimental literature does it. *(September'26)*

* **A second-order treatment of a RAS Q space.** A correlation layer can now promote the strongly coupled part
    of its Q space into the CI and fold the rest in at second order, reporting its own sum of weights and
    refusing when the fold-in is not justified. It has a domain: a deep, weakly coupled core folds well, a
    same-`n` core does not, and the step says which it saw. *(September'26)*

* **Three-photon transitions are NOT in this release, and the path is still in flight.** What exists is the
    energy-sharing machinery only -- `computeLines(::ThreePhotonEmissionScheme)` says so when called -- while
    the amplitudes are not implemented. Work on that path was in progress when 0.7.0 was snapshotted and is
    deliberately not part of it. Two-photon emission and absorption are unaffected and complete. *(October'26)*

* **A caveat for two-photon rates at high nuclear charge.** The sum-over-states route of
    `MultiPhotonTransition` reproduces the exact hydrogenic Z⁶ law at Z = 1 and **fails at Z = 18** -- the two
    gauges diverge as states are added rather than converging. Use `DalgarnoLewis.twoPhotonAmplitude` instead,
    which gives 2.7678e8 /s at Z = 18 against the exact 2.7989e8. The limitation is documented at the function
    itself. *(October'26)*

## Version 0.6.0

!!! warning "One breaking change"
    `AsfSettings.maxIterationsScf` has been **removed** and replaced by `AsfSettings.scfRoute`. The iteration
    budget now belongs to the route that actually runs, because one number could not serve four solvers whose
    natural counts differ by two orders of magnitude -- which is why its default of 24 was simultaneously right
    for a mean field and far too small for an optimized level. Passing the old keyword raises an error that
    names the replacement: write, for instance, `scfRoute = Basics.RotationRoute(400)`.

* **You can now choose HOW the orbitals are found, not only what they are optimized for.** `AsfSettings` gained
    `scfRoute`, a family of routes that made explicit what was previously fixed: `MeanFieldRoute`,
    `AverageLevelRoute`, `RotationRoute` (direct minimization of the level energy) and `FockRoute` (the Fock
    equations solved to self-consistency). The default, `Basics.AutomaticRoute()`, takes the standard procedure
    for whichever field you name, so nothing changes unless you ask it to. **The new page
    [Self-consistent fields](scf-routes.md) says which to use and what each costs** -- including the measured
    accuracy of the fast route against the accurate one, from 6e-4 of the total energy near neutrality to 6e-7
    for a highly charged ion. *(September'26)*

* **The optimized-level solvers now report on themselves.** A run says whether it converged and at which
    iteration, or that it exhausted its budget while still moving; the Fock route additionally states that it is
    approximate, by how much, and checks a signature of its own failure -- the two spin-orbit partners of a
    subshell must agree in mean radius to within a bound that grows with `Z`. It also returns the best orbital
    set it saw rather than the last. Previously such a run ended in silence. *(September'26)*

* **Four process modules now print how far their two gauges agree.** `Einstein`, `PhotoExcitation`,
    `PhotoIonization` and `PhotoRecombination` add a short table giving the relative Babushkin/Coulomb deviation
    and a verdict, beside the results it qualifies, in both the log and the summary file. It costs nothing --
    the quantity was already held in both gauges -- and it is honest about its limits: a large deviation is good
    evidence that a number is wrong, a small one is NOT evidence that it is right, since both gauges can miss
    the same correlation. *(September'26)*

* **A frequency-dependent Breit request on an EOL or RAS basis now refuses**, instead of silently returning the
    static limit. Orbitals from those bases carry no orbital energy, so the frequency came out zero and
    `CoulombBreit(1.)` quietly gave the `CoulombBreit(0.)` answer. *(September'26)*

* **The Breit interaction is substantially faster.** `CoulombBreit(factor, :swept)` computes the same radial
    integrals in one pass rather than a double sum, exploiting the fact that every Breit kernel factorizes;
    measured at 116x on the kernel and 4.4x on the surrounding work. `:direct` remains the default and the
    reference form. *(September'26)*

* **Oscillator strengths and Einstein A coefficients: four defects, and why they hid each other.** The printed
    oscillator strengths and, in `Einstein.displayRates`, the A and B coefficients and decay widths are
    corrected in this release, so values from these columns change. Each defect was
    settled against hydrogen Lyman-alpha, where `A = 6.2649e8` 1/s and `f = 0.27750` (2p_3/2) are known exactly,
    rather than by comparing JAC against itself. `Basics.recast(RecastRateToOscillatorF, ...)` returned a
    quantity that is an oscillator strength in no convention -- 1.5e-07 against the tabulated 0.27750, low by
    six orders; `RecastRateToOscillatorGf` returned the UNWEIGHTED f while its name and both its callers said
    gf; `Einstein.displayRates` carried a spurious (2J_f+1), and since A, B, gf and the decay width are all
    built from that one expression, all four of its columns were affected. `Einstein`, `PhotoEmission` and
    `TwoElectronOnePhoton` had used one header for two different quantities; all three now print `g_l f` under a
    header that says `gf`, that being the tabulated convention and the one obeying the Thomas-Reiche-Kuhn sum
    rule directly.

    **Why it survived so long is worth knowing**, because it is the shape of check most people would run:
    Einstein's f and PhotoEmission's gf used to agree numerically for a shared line -- the missing `g_l` and the
    extra (2J_f+1) cancelled. Two wrong quantities produced one agreeing number, so cross-checking the two
    modules confirmed the error rather than exposing it, and repairing either defect alone looked like a
    regression. *(September'26)*

* **New modules**: `GeneralizedOscillatorStrength` (Bethe surface, bound-bound), `ResonantImpactIonization`,
    `PhotonScattering`, `PhotoRecombinationInterference` (coherent RR + DR), `WeakInteractionEnhancement` and
    `WeakInteractionMoment`. *(August/September'26)*

* **The documentation has a front door.** The home page now opens with a complete, runnable example -- the
    K-alpha lines of He-like iron -- together with the output it actually produces; and a new page,
    [How do I ...?](how-to.md), answers sixteen common questions with one worked example each, rather than
    leaving a newcomer to navigate several hundred example branches. *(September'26)*

# Earlier

!!! note "The EOL path is under active development"
    The optimized-level field is being worked on continuously, and 0.5.0 is a snapshot of it rather than a
    finished state. It converges and reports honestly whether it did -- that reporting is itself part of the
    current work -- but the optimizer, its preconditioning and its exit criteria are still changing between
    releases. **Use `Basics.EOLField()` with care for production numbers, and prefer `Basics.ALField()` where an
    individual orbital energy matters**; check the printed convergence line rather than assuming it. The
    average-level field is settled by comparison.

* **Elastic scattering of electrons and positrons, on Dirac partial waves:** The `ParticleScattering` module has
    been rebuilt around a relativistic partial-wave analysis that solves for BOTH spin-orbit partners, `kappa = -l-1`
    and `kappa = +l`. It now yields the direct and spin-flip amplitudes, the differential cross section, the Sherman
    function and the elastic, momentum-transfer and viscosity cross sections, for electrons and positrons and for
    several interaction models -- static field, Slater exchange and the energy-dependent Furness-McCarthy exchange
    used by ELSEPA. The amplitudes reproduce Eqs. (1)-(3) and (13) of the NIST Electron Elastic-Scattering
    Cross-Section Database expression for expression; the transport cross section of helium agrees with the published
    Dirac-Hartree-Fock values to 1.6 %, and the backward cross section joins the exact Rutherford limit to 0.3 % at
    2 keV. See `? ParticleScattering` and `examples/example-Ob.jl` .. `Oe.jl`. *(August'26)*

* **The radial box chooses itself:** `Basics.recommendedGrid` sizes the radial grid from the configurations under
    study rather than from a fixed default, and `Bsplines.checkOrbitalBox` judges the result from the CONVERGED
    orbitals instead of a hydrogenic stand-in. A box far too large starves the B-spline basis exactly as badly as one
    too small, and had previously been mis-diagnosed as an angular-momentum defect. *(August'26)*

* **The optimized-level (EOL) field is solved by orbital rotation:** The former solver optimized a degenerate
    stationary point. The rotation now searches conjugate directions and, since `fcbb9eb`, L-BFGS; it reports whether
    it CONVERGED or merely stopped moving, and two real defects were found on the way -- an orbital gradient that was
    not the gradient of the energy being minimized, and a line search comparing two different functions. The
    average-level field gained Anderson acceleration. *(August'26)*

* **Resonant electron-impact excitation, end to end:** `Cascade.ElectronExcitationScheme` now accounts for the
    resonant contribution -- dielectronic capture followed by radiative or Auger decay -- alongside the direct one,
    with the capture step delegated to `Cascade.DielectronicCaptureScheme`. *(August'26)*

* **Bound-free thresholds of neutral atoms:** The X-ray compilations behind `Empirical.scaledBindingEnergy` are
    core-level tables and carry no valence shell, so the threshold of every atom whose outermost shell is an s shell
    fell back on a Slater-screened estimate -- which errs in BOTH directions: Na 3s +42 %, Ca 4s +13 %, Sr 5s -22 %.
    For the ground-state valence shell of a neutral atom the binding energy IS the first ionization potential, which
    is now used and makes all three exact. *(August'26)*

* **Two-electron Auger amplitudes:** Five defects were repaired in `AutoIonization.computeTeaAmplitude`, of which the
    decisive one confined every possible intermediate space to the initial state's own orbitals -- so the feature
    threw the moment anyone tried to converge it. The rate is now computable and is being validated against the
    argon L23^2-M^3 measurement; it is not yet quantitative. *(August'26)*

* **Hyperfine multiplets are reachable again:** `Hfs` computed the hyperfine structure correctly but an `error(...)`
    stood in front of the working code, and four call sites still read field names of a type retired long ago.
    *(August'26)*

* **What the documentation publishes is now a rule, and it is checked:** The API pages selected content with
    hand-maintained allowlists and the build downgraded every consistency check to a warning, so whole modules were
    absent and nothing said so. Rule 16 of `CLAUDE.md` states what is published -- a physics module qualifies when an
    example file that uses it carries at least two verified `Last successful` dates -- and `docs/checkCoverage.jl`
    re-derives the sets rather than reading a list. Modules in the published API: 35 -> 51. *(August'26)*

* **Crystal-field splittings and crystal-field-resolved emission:** Two new modules `CrystalField` and
    `CrystalFieldEmission` support the (point-charge) splitting of atomic levels in a crystalline environment
    as well as the transitions between the split sublevels; see `? CrystalField`. *(August'26)*

* **Hyperfine-resolved dielectronic recombination:** Resonance strengths can now be resolved into hyperfine
    levels, by re-coupling the fine-structure amplitudes; this route required (and came with) a repair of the
    hyperfine representation itself. See `? DielectronicRecombination`. *(August'26)*

* **Restructured dielectronic recombination:** The DR computations were placed on explicit capture and photon
    lines, which also makes the DR satellite spectrum directly available. Note that this work uncovered and
    corrected an erroneous prefactor in the radiative rate; DR strengths obtained with earlier versions should
    be re-computed, especially in the Auger-dominated regime. *(August'26)*

* **Collisional-radiative level populations:** A new `Plasma.CollisionalRadiativeScheme` solves the kinetic
    balance of level populations of a given ion in a plasma of given temperature and density;
    see `? Plasma`. *(August'26)*

* **Corrected boundary conditions of the B-spline basis:** A defect in the (kappa-sign dependent) boundary
    conditions of the B-spline orbitals has been identified and repaired. This affects all properties that are
    sensitive to the orbitals near the nucleus; for the hyperfine, isotope-shift and Zeeman parameters, the
    agreement with published values improved considerably, and results from earlier versions should be
    re-computed. *(July'26)*

* **Bi-orthogonal transformation:** Transition amplitudes can now be computed from *independently optimized*
    initial- and final-state multiplets, by first transforming the two orbital sets to bi-orthogonality;
    this is supported for photoexcitation, photoionization and autoionization. See `? BiOrthogonal`. *(July'26)*

* **General jj-LS recoupling:** The transformation of atomic levels into a LS-coupled basis has been
    generalized to an arbitrary number of open shells; see `? LSjj`. *(July'26)*

* **AlphaVariation (q-factors):** A working implementation now computes the sensitivity of atomic levels to a
    hypothetical variation of the fine-structure constant, by re-running the SCF and CI at a slightly shifted
    alpha and taking the finite difference. See `? AlphaVariation`. *(July'26)*

* **Plasma computations made real:** The `SahaBoltzmannScheme`, `LineShiftScheme` and `AverageAtomScheme` of
    `Plasma.Computation()` were fixed and completed, replacing several placeholder or broken computation chains
    by working, typed-dispatch implementations. *(July'26)*

* **More ForPedestrians functions:** `computeChargeStateDistribution`, `computeBranchingFractions` and
    `computeLevelEnergies` (now also for isoelectronic sequences) were added to the simple-man's interface;
    see `? ForPedestrians`. *(June'26)*


# 2025

* **Simplified language to deal with electron configurations:** A number of functions have been worked out to simplify
    the generation, manipulation, extraction and display of (large lists of) electron configuration; these 
    functions also help to extract different information about leading configuration, coupling schemes, etc. 
    See, for example, `? AbstractConfigurationThemes` or `? extractFromConfiguration`. *(October'25)* 

* **ForPedestrians:** A new module `ForPedestrians` provides *simple-man's functions* to compute low-lying level
    energies of atoms and ions as well as transition rates, cross sections and selected estimates with minimum
    input but with a number of simplifying assumptions; `? ForPedestrians`. *(September'25)* 

* **Documentation:** An efficient scheme has been established to provide both, stable and development, version for the
    JenaAtomicCalculator package. *(July'25)* 

* **New B-Spline module:** The B-Spline bases of atomic orbitals has been re-implemented to make self-consistent-field
    computations more efficient. *(March'25)* 

* **Re-organized Plasma.Computation():** The computation of plasma properties have been expanded and re-organized 
    in order to support the `SahaBoltzmannScheme` and the `LineShiftScheme`. *(January'25)* 


# 2024

* **Dielectronic recombination into high-h shells:** New empirical and run-time features now support the efficient 
    computation of DR resonances strengths if the electron capture occurs into high-n (n > 15) shells.  *(October'24)* 

* **New and re-organized basic data types:** Several new abstract and concrete data types have been implemented
    (and re-organized) in the module `Basics`. *(August'24)* 

* **First design of empirical computations:** A new kind Empirical.Computation() has been established to support
    electron-impact ionization (EII) cross sections. *(March'24)* 
