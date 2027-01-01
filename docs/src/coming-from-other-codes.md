# Coming from another code

If you already work with GRASP, FAC or Cowan's suite (RCN/RCN2/RCG/RCE), this page names the parts of JAC that correspond
to what you know, and the points where the codes differ in their physics.

Three points apply to all of these codes:

* **One calculation is one Julia script.** There is no chain of programs with intermediate files. An `Atomic.Computation` contains
  the nucleus, the grid, the configurations and the settings, and `perform(...)` carries out all steps.
  [For pedestrians](for-pedestrians.md) shows the shortest way to a first result.
* **Breit interaction and QED are switched off by default.** Both are included into the configuration interaction on request, by
  `AsfSettings(AsfSettings(); eeInteractionCI=CoulombBreit(1.0), qedModel=QedPetersburg())`. Please, check this first if level
  energies differ from those of another code.
* **The radial orbitals are expanded in B-splines** within a finite box. `Basics.recommendedGrid(configs, nuclearModel)` supplies a grid
  that suits the given configurations.

## Coming from GRASP

GRASP and JAC are closely related: both apply the multiconfiguration Dirac-Hartree-Fock (MCDHF) method with *jj*-coupled configuration
state functions (CSF). JAC is therefore compared with GRASP regularly, for the same CSF list; see
[Validation vs. other codes](validation.md).

| GRASP | JAC |
|---|---|
| `rnucleus` | `Nuclear.Model(Z)` |
| `rcsfgenerate`, `rangular` | no separate step: the CSF and the angular coefficients are generated from the given configurations |
| `rwfnestimate` | `startScfFrom` in the `AsfSettings` |
| `rmcdhf`, average level (AL) | `scField=Basics.ALField()` |
| `rmcdhf`, extended optimal level (EOL) | `scField=Basics.EOLField()`; see [Self-consistent fields](scf-routes.md) for the possible routes |
| `rci` | `Hamiltonian.performCI`, with `eeInteractionCI` and `qedModel` in the `AsfSettings`; called automatically by `perform(...)` |
| active sets, layer by layer | restricted-active-space (RAS) expansions, `example-Ai.jl` |
| `jj2lsj` | `jjLS=LSjjSettings(true)` in the `AsfSettings` |
| `rtransition` | the modules `Einstein` (one set of orbitals) and `PhotoEmission` (initial and final levels computed separately) |
| `rhfs`, `ris4` | the modules `Hfs` and `IsotopeShift` |

**What is different:** GRASP solves the radial equations by finite differences on a grid, JAC in a B-spline basis. Results for the same
CSF list should therefore agree within the numerical accuracy of the two codes, but not to all digits. Moreover, JAC starts by default
from a Dirac-Fock-Slater field (`DFSField()`), which is fast but is *not* what `rmcdhf` does: use `ALField()` or `EOLField()` for a
comparison.

## Coming from Cowan's suite (RCN/RCN2/RCG/RCE)

The semi-empirical adjustment of Slater parameters, for which Cowan's suite is often used, is supported by the module `AdjustedLevels`. It
fits the parameters ``F^k`` (direct), ``G^k`` (exchange) and ``R^k`` (configuration interaction) to measured level energies and
diagonalizes the Hamiltonian matrix again, so that the mixing of the levels is improved as well.

| Cowan's suite | JAC |
|---|---|
| RCN/RCN2 (radial orbitals and integrals) | the self-consistent field of an `Atomic.Computation` |
| RCG (levels, mixing and spectra) | `Hamiltonian.performCI`, `Einstein` or `PhotoEmission` |
| RCE, one common scaling factor | `AdjustedLevels.fitScaleFactor` |
| RCE, separate parameters | `AdjustedLevels.fitOrthogonalParameters`, `AdjustedLevels.fitOrthogonalParametersMultiBlock` (several symmetries together) |
| different factors for Slater and CI integrals | `AdjustedLevels.fitGroupedParameters` |
| Breit interaction in the fit | `AdjustedLevels.fitWithBreitCorrection` |

**What is different:** Cowan's suite starts from nonrelativistic orbitals with relativistic corrections, while JAC solves the Dirac equation
throughout. Scaling factors from one code can therefore not simply be taken over by the other. QED corrections are not part of any fit.
`example-Rd.jl` shows how `AdjustedLevels` is used.

## Coming from FAC (Flexible Atomic Code)

FAC and JAC have a similar scope, since both treat atomic structure and processes within one relativistic framework. FAC is
designed for large sets of data for plasma models, whereas JAC gives more choice in how the orbitals and amplitudes are computed
and in which properties of a level or line are considered.

| FAC (Python interface) | JAC |
|---|---|
| `SetAtom` | `Nuclear.Model(Z)` |
| `Config` | `Configuration("1s^2 2s")` |
| `OptimizeRadial` | the self-consistent field, `scField` in the `AsfSettings` |
| `Structure` | `Hamiltonian.performCI`; called automatically by `perform(...)` |
| `TransitionTable` | `PhotoEmission`, `example-Da.jl` |
| `AITable` | `AutoIonization`, `example-De.jl` |
| `RRTable` | `PhotoIonization`, `example-Dc.jl`, and `PhotoRecombination` |
| `CETable` | `ImpactExcitation`, `example-Dl.jl` |
| `CITable` | `ImpactIonization`; semi-empirical models only |

**What is different:** FAC uses a single local central potential for all orbitals. JAC's default field, `DFSField()`, is the closest to
this, while `ALField()` and `EOLField()` include the full, nonlocal Dirac-Fock exchange. Process modules are selected by their settings, for
example `processSettings=AutoIonization.Settings(...)`.

## Something missing?

[How do I ...?](how-to.md) lists frequent tasks with one example each, and the [Capabilities register](capabilities.md) all
computations that JAC supports at present. If you miss a feature of your present code, please, tell us by opening an
[issue on GitHub](https://github.com/OpenJAC/JenaAtomicCalculator.jl/issues).
