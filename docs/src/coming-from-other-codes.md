# Coming from another code

!!! warning "Draft, not yet published"
    This page is not yet linked into the documentation site's navigation (it is not in `docs/make.jl`'s
    `pages` list) and should be checked, corrected and extended before it is. The GRASP and Cowan sections
    rest on work already verified elsewhere in this repository; the FAC section is the one most likely to
    need a maintainer's correction, since JAC's own cross-checks against FAC are narrower than against GRASP.

If you already know one of GRASP, FAC, or Cowan's suite (RCN/RCN2/RCG/RCE), this page is meant to get you to
a working JAC calculation faster than starting from zero — by naming what carries over directly, what maps
onto a different name, and what is genuinely a different modelling choice.

## Coming from GRASP

JAC and GRASP are the closest pair here, by design: both are MCDHF-style relativistic structure codes built
around the same configuration-state-function (CSF) machinery, and JAC's own standing cross-code check
(see [Validation vs. other codes](validation.md)) pins both codes to the *same* CSF list and the *same* radial
grid parameters precisely so that a disagreement is a bug rather than a modelling difference.

| GRASP | JAC | Note |
|---|---|---|
| `rcsfgenerate`, `rangular` | `Basics.generateConfigurations` + CSF generation inside `SelfConsistent.performSCF`/`Hamiltonian.performCI` | JAC builds the CSF list as part of the same call that uses it, rather than as a separate preparatory step. |
| `rwfnestimate`, `rmcdhf` (average-level or extended-optimal-level SCF) | `SelfConsistent.performSCF` with `scfRoute = Basics.AverageLevelRoute(...)` or `Basics.ExtendedOptimalLevelRoute(...)` | JAC's "AL"/"EOL" terminology is GRASP's own; see [Self-consistent fields](scf-routes.md). |
| `rci` (CI, with optional Breit/QED) | `Hamiltonian.performCI`, with `AsfSettings.eeInteractionCI` selecting Coulomb or Coulomb+Breit | |
| `rtransition` | `PhotoEmission.computeLines` (and the other process modules — see [How do I ...?](how-to.md)) | |
| `rhfs` | `Hfs.computeOutcomes` | |
| grid `RNT`, `H`, `HP`, `N` | `Radial.Grid` fields `rnt`, `h`, `hp`, `NoPoints` | Same asymptotically-linear exponential grid law, inherited through the RATIP lineage both codes share. |

**What is genuinely different, not just renamed:** the two codes' radial solvers differ (GRASP integrates the
Dirac pair outward/inward to a matching point; JAC uses a B-spline Galerkin basis), so the two are expected to
agree to each method's own discretization limit, not to machine precision — [Validation vs. other
codes](validation.md) states the measured floor rather than assuming one.

## Coming from Cowan's suite (RCN/RCN2/RCG/RCE)

Cowan's own empirical-scaling practice is directly available in JAC, not just conceptually similar to it: the
`AdjustedLevels` module fits the familiar Slater-Condon parameters — `F^k` (direct), `G^k` (exchange), `R^k`
(configuration-interaction) — against a handful of measured levels and re-diagonalizes, in a form that follows
published Cowan-code practice (including scaling the Slater and configuration-interaction families by
*different* empirical factors, the Uylings/Raassen idea, rather than one global number). See the module's own
docstring for the four available routes, from a single global scale factor up to a class-separated,
multi-block fit.

**What is genuinely different:** Cowan's suite is a semi-relativistic Hartree-Fock-with-relativistic-
corrections scheme; JAC's own structure calculation (the orbitals `AdjustedLevels` starts from) is fully
relativistic (Dirac-based) throughout. The empirical-scaling step itself is Coulomb-only in both — JAC's
`AdjustedLevels` deliberately does not fit Breit or QED contributions, matching Cowan's own restriction to
nonrelativistic radial integrals in the fitted parameters.

## Coming from FAC (Flexible Atomic Code)

*(This section is the most likely to need correction from someone who uses FAC regularly — treat it as a
starting point, not a settled comparison.)*

FAC's native scope is broader on the process side: it computes continuum and collision quantities — Auger
rates, electron-impact cross sections, dielectronic recombination — as a matter of course, which is part of
why JAC's own standing cross-code benchmark uses GRASP for structure (same formalism, same CSF list, so a
difference is unambiguously a bug) rather than FAC. That said, JAC's own test suite does carry at least one
direct, published comparison against a FAC result: a Li-like Z = 53 doubly-excited autoionization amplitude
ratio, where JAC's `|A(kappa=-2)/A(kappa=+1)|` and FAC's independently published value agree to within the
basis sensitivity of the comparison (`module-TestFrames-inc-processes.jl`). If you are coming from FAC
specifically for its process/continuum strengths, the [Scope](scope.md) page and the process-module listing
under [How do I ...?](how-to.md) are the fastest way to see which of those JAC already covers natively.
