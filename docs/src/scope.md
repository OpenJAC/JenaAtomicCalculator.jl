# What JAC can and cannot supply

This page is for a reader who already has a particular number in mind and wants to find out, in one
reading, whether JAC will produce it. It is written for people who come to JAC from outside atomic
structure theory -- quantum optics and quantum technology, plasma and fusion modelling, astrophysics,
nuclear and accelerator physics -- and who should not have to read the API to discover that a quantity
is out of scope.

Nothing here replaces the [User Guide](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/docs/UserGuide-Jac.pdf);
it is a map, drawn deliberately at the edges.


## What JAC is

JAC computes the structure of **single atoms and ions** relativistically, starting from the nuclear
charge and a chosen set of configurations, and from that structure the radiative, collisional and decay
processes those atoms and ions undergo. It is a *structure-and-amplitude* code: everything it returns is
a property of one atom or ion, or of a transition between two of its states.

Three consequences follow, and between them they explain most of the table below.

* JAC solves mostly **time-independent** equations. The time evolution in light pulses is available for a few
  selected levels (`Liouville`), but there is no propagation of a pulse through a medium.
* JAC describes **one** atom or ion. There is no ensemble, no optical depth and no collective behaviour.
* JAC returns **energies, amplitudes and rates** -- in both the Coulomb and the Babushkin gauge wherever
  a gauge applies, so that a disagreement between the two is visible to you rather than hidden.


## What JAC supplies

| You want | Where it comes from | Worth knowing |
|---|---|---|
| level energies, parities, total angular momenta, CSF mixing | `Atomic.Computation` + `perform` | the standard route for everything below |
| E1, E2, E3, M1, M2 ... transition rates, oscillator strengths, lifetimes, branching ratios | `PhotoEmission` | two gauges reported side by side |
| a transition between two **independently optimised** orbital sets | `PhotoEmission`, `calcBiorthogonal = true` | the orbital sets are made mutually bi-orthonormal first |
| hyperfine *A* and *B* constants; hyperfine-resolved levels | `Hfs` | |
| Landé *g* factors, Zeeman splittings | `LandeZeeman` | |
| mass and field isotope shifts | `IsotopeShift` | |
| sensitivity to a varying fine-structure constant (*q* factors) | `AlphaVariation` | |
| static **and dynamic** polarizability `α(ω)`, general multipole and rank, on the real or the imaginary frequency axis | `MultipolePolarizibility` | **read the resonance boundary below before asking** |
| van der Waals `C₆`, `C₈`, `C₁₀`; the atom-wall `C₃` | `DispersionCoefficient` | ground levels only; a guard refuses an excited partner rather than returning a number the formula cannot carry |
| two-photon decay: total rate and the energy-sharing (differential) spectrum | `MultiPhotonTransition`, `TwoPhotonEmissionScheme` | |
| the two-photon amplitude by the Green's-function route | `DalgarnoLewis.twoPhotonAmplitude` | reproduces the exact hydrogenic 2s → 1s rate, gauge-independent and box-independent; preferred over an explicit sum over states at higher nuclear charge |
| two-photon absorption cross sections | `MultiPhotonTransition` | **see the second caveat below** |
| photoionization, radiative recombination | `PhotoIonization`, `PhotoRecombination` | recombination results of versions up to 0.9.0 need a correction, see the [News](news.md) |
| photoionization with autoionizing resonances and coupled levels of the ion | `CloseCoupling`, `PhotoIonizationRmatrix` | tested for Be, Ne and Mg; Coulomb interaction only |
| single-photon double ionization | `PhotoDoubleIonization` | `TwoActiveElectrons` for He, Be, Mg and similar ions up to Z = 20 |
| Rayleigh, Raman, RIXS and Compton scattering of photons | `PhotonScattering` | absolute and angle-differential cross sections; independent electrons for several-electron atoms |
| autoionization and Auger rates, dielectronic recombination | `AutoIonization`, `DielectronicRecombination` | |
| electron-impact excitation and ionization | `ImpactExcitation`, `ImpactIonization` | |
| decay and excitation cascades, ion and charge-state distributions | `Cascade` | |
| twisted (vortex) light and structured beams | `Beam`, `BeamPhotoExcitation` | |
| the two-step directional cascade correlation `W(θ)` | `AngularCorrelation` | pure or mixed multipoles; **not** polarization-sensitive |
| statistical tensors, alignment, the density matrix of one level | `Statistical` | one level's magnetic sublevels |
| populations and coherences of a few levels in light pulses | `Liouville` | stimulated emission, stimulated Raman scattering, transient absorption |
| entanglement and polarization correlation of the photon pair from a two-photon decay | `PhotonPair` | concurrence, Bell (CHSH) parameter, fidelity, purity |
| above-threshold ionization, high harmonics | `StrongField`, `HighHarmonics` | strong-field approximation; new and still under development |
| QED estimates for few-electron and highly charged systems | `AsfSettings`, `qedModel = QedPetersburg()` or `QedSydney()` | model operators, not an ab-initio treatment |

Charge states from neutral to hydrogen-like are in scope, and highly charged ions are where JAC is at its
strongest -- that is the regime its relativistic treatment, its multipole orders beyond E1 and its process
modules were built for.


## What JAC does not supply, and where to look instead

**1. Line shapes of a driven medium -- EIT, slow or stored light, saturated absorption, four-wave mixing.**
These are open-system, time-dependent problems in a *medium*: a density matrix with decoherence, solved
together with field propagation and usually a Doppler average. JAC supplies the atomic constants such a
model consumes, and the density matrix of a few levels of a single atom (`Liouville`), but not the medium. For the medium itself, see
[ElecSus](https://doi.org/10.1016/j.cpc.2014.11.023) for the susceptibility of an alkali vapour and
[QuTiP](https://qutip.org) for the density-matrix dynamics.

**2. Photon-pair generation in a nonlinear medium (SPDC, spontaneous four-wave mixing).** Parametric
down-conversion needs a `χ⁽²⁾` nonlinearity, which vanishes identically in any centrosymmetric medium --
so a gas cell or a trapped-ion cloud has none at all, and no atomic calculation changes that. Spontaneous
four-wave mixing in an atomic cloud *is* driven by atomic structure, but the observable is set by
propagation through an optically thick ensemble, which is outside JAC.

**3. Many-atom and cavity effects** -- superradiance, collective line shifts, optical depth, cavity QED.
JAC has no notion of a second atom.

**4. Rydberg manifolds and pair potentials at scale.** For quantum defects, Stark maps and Rydberg pair
interactions see [ARC](https://doi.org/10.1016/j.cpc.2017.06.015) and
[pairinteraction](https://doi.org/10.1038/s41598-026-72921-0).

**5. Reference-grade data for neutral alkalis and the usual optical-clock species.** For those systems
all-order and coupled-cluster methods are more accurate than JAC's CI-based approach, and curated values
with uncertainty estimates are already published and maintained -- see the
[high-precision atomic data portal](https://arxiv.org/abs/2506.08170) and the
[pCI package](https://arxiv.org/abs/2410.06680) behind it. JAC earns its place at higher charge states, at
multipole orders nobody tabulates, and for quantities that are not in any database.

**6. Solids, crystals and molecules.** JAC is an atomic code. A free atom or ion, in a field if you wish,
but not a lattice and not a bond.


## The resonance boundary, worth reading before asking for `α(ω)`

`MultipolePolarizibility` sums over a discrete set of intermediate states. Its guard **refuses** a
frequency above the lowest excitation energy and **warns** near an excitation energy, for two different
reasons: above the first resonance the true `α(ω)` is complex and no sum of real discrete terms can
represent it, and close to a resonance the result is carried by a single term and is therefore only as
good as that one excitation energy. On the imaginary axis there are no poles, and there the guard is
correctly silent.

Read practically, that means:

* trap depths at a dipole-trap wavelength, magic wavelengths, differential shifts, `C₆`, `C₈`, `C₁₀`,
  `C₃` -- **yes**;
* the susceptibility a few natural linewidths from a resonance line -- **no**, and the clean division of
  labour is that JAC gives you the reduced matrix elements and the level energies while your own
  near-resonant model builds the susceptibility from them.


## Two caveats you should hear from us rather than discover

**The absolute scale of two-photon *absorption* is not benchmarked.** The two-photon *emission* prefactor
is pinned against the exact hydrogenic rate. The absorption normalisation has never been verified against
an independent result, and the intermediate-state sum it rests on does not converge in JAC's usual
settings. Ratios formed from it -- between channels, between species, between detunings -- are meaningful;
an absolute two-photon absorption cross section should not be quoted from JAC today.

**A module that has been set aside refuses to run rather than returning a number.** Several modules carry a
status note in their own documentation saying that they are postponed, what is known about them, and what
it would take to finish them; where such a module could still be called and would produce an untrustworthy
result, it raises an explanatory error instead. If you meet one of those errors, it is not a bug: it is the
code telling you that the number it could give you has not earned your trust.


## Asking for something that is not here

If the quantity you need is missing, say so -- see [Getting involved](getting-involved.md). A request is
most useful when it names four things:

* **the quantity**, in the units you want it in;
* **the species and charge state**, specifically;
* **the accuracy you need**, which decides whether the answer is a week or a year of work;
* **what you will do with the number**, because that often reveals a different quantity that is easier to
  compute and answers the same question.

The last point is not a formality. Several capabilities in the table above exist because somebody
described an experiment rather than requesting a matrix element.
