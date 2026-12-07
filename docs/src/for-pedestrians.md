# For pedestrians

`ForPedestrians` is JAC's simplest front door. Every function in it keeps to one idea: **KISS, "keep input
short and simple"** — a short argument list, sensible defaults for everything else, and a printed explanation
of what was assumed and how to go beyond it. If you don't yet want to think about grids, self-consistent-field
routes, or `Atomic.Computation`, start here; everything in this module eventually tells you, in its own
printout, how to reach for the fuller JAC toolbox once you need it.

## A first calculation

```julia
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator

setDefaults("nuclear: charge", 10.0)
configs = [Configuration("[Ne]"), Configuration("[He] 2s^2 2p^5 3s")]
ForPedestrians.computeLevelEnergies(Basics.ForGivenConfigs(), configs)
```

That's a full, physically meaningful calculation — the level energies of neutral neon and one of its excited
configurations — in four lines, two of which just set the nuclear charge and list the configurations in
ordinary spectroscopic notation.

## What's available, and where to see it run

Every function below has its own "Simplified call" example in its docstring (`? ForPedestrians.computeXxx`
in the REPL), and every one is exercised in a runnable, narrated example file:

| Function | What it computes | Runnable example |
|---|---|---|
| `computeLevelEnergies` | level energies for a given set of configurations, or along an isoelectronic sequence | [`example-Ma.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/examples/example-Ma.jl) |
| `computeTransitionRates`, `computeBranchingFractions`, `displaySpectrum` | radiative (`ForPhotoEmission`) and Auger (`ForAutoIonization`) rates, branching fractions, and a simulated spectrum | [`example-Mb.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/examples/example-Mb.jl) |
| `computeCrossSections` | photoionization and photorecombination cross sections | [`example-Mc.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/examples/example-Mc.jl) |
| `computeLifetimes` | level lifetimes from radiative or autoionization decay, and fluorescence yields | [`example-Md.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/examples/example-Md.jl) |
| `displayCouplings` | how well a level is described in pure *jj* vs. intermediate/LS coupling | [`example-Me.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/examples/example-Me.jl) |
| `estimateCrossSections` | electron-impact ionization cross sections (relativistic BEB model) | [`example-Mf.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/examples/example-Mf.jl) |
| `computeResonanceStrength` | dielectronic-recombination resonance strengths | [`example-Mg.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/examples/example-Mg.jl) |
| `computeChargeStateDistribution` | the charge-state distribution produced by a stepwise (Auger) decay cascade | [`example-Mh.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/examples/example-Mh.jl) |
| `computeProperties` | hyperfine structure (A, B constants) and Zeeman structure (Landé g-factors) | [`example-Mi.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/examples/example-Mi.jl) |

Each example file runs the function on a real, small test case (neon, argon, H-like or Li-like ions) and prints
or plots the result, so it doubles as a worked tutorial and as part of JAC's own test suite.

## When you outgrow this module

Every `ForPedestrians` function prints a short reminder of what it assumed (usually: electric-dipole-only
rates, a default radial grid, a default self-consistent-field model) and how to relax that assumption — either
by passing one of its own optional keyword arguments, or by stepping up to `Atomic.Computation` and `perform`
directly (see [How do I ...?](how-to.md) and [Examples](examples.md)), which is the route every other kind of
JAC calculation goes through.

## Full reference

```@autodocs ; canonical=false
Modules = [ForPedestrians]
Pages   = ["module-ForPedestrians.jl"]
Order   = [:type, :function]
```
