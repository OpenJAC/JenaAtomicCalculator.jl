### A Pluto.jl notebook ###
# v0.20.17

using Markdown
using InteractiveUtils

# ╔═╡ d8001001-0000-4000-8000-000000000001
using JenaAtomicCalculator

# ╔═╡ d8001002-0000-4000-8000-000000000002
html"""
<style>
	main {
		margin: 0 auto;
		max-width: 2000px;
    	padding-left: max(150px, 10%);
    	padding-right: max(150px, 10%);
	}
</style>
"""

# ╔═╡ d8001003-0000-4000-8000-000000000003
md"""
# Compute K-LL Auger rates in a plasma environment
"""

# ╔═╡ d8001004-0000-4000-8000-000000000004
md"""
In a plasma, the atomic energy levels and decay rates are modified by the surrounding
electrons and ions. The simplest model is the **Debye–Hückel** (DH) model, in which the
interactions of the electrons with the nucleus and with each other are multiplied by
$e^{-r/D}$, where $D$ is the Debye length.

This notebook:
1. computes the K-LL Auger rates of neon with a $1s$ hole for the free ion;
2. repeats the computation for several Debye lengths by a `Plasma.Computation`.
"""

# ╔═╡ d8001005-0000-4000-8000-000000000005
md"""
## Step 1: K-LL Auger rates of the free ion

The $1s$ hole of the ion Ne$^+$, `1s 2s^2 2p^6`, is filled by an electron from the $n = 2$ shell, while a second one
leaves the ion. Three configurations of Ne$^{2+}$ can be reached:
"""

# ╔═╡ d8001006-0000-4000-8000-000000000006
##  Auger rates of the free ion
begin
	grid           = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.6e-2, rbox = 10.0)
	nModel         = Nuclear.Model(10.)
	initialConfigs = [Configuration("1s 2s^2 2p^6")]
	finalConfigs   = [Configuration("1s^2 2s^2 2p^4"), Configuration("1s^2 2s 2p^5"), Configuration("1s^2 2p^6")]
	wa = Atomic.Computation(Atomic.Computation(); name = "K-LL Auger rates: Ne with a 1s hole", grid = grid,
	                        nuclearModel    = nModel,
	                        initialConfigs  = initialConfigs,
	                        finalConfigs    = finalConfigs,
	                        processSettings = AutoIonization.Settings(AutoIonization.Settings(); maxKappa = 4))
	perform(wa)
end

# ╔═╡ d8001007-0000-4000-8000-000000000007
md"""
## Step 2: Debye–Hückel plasma model

The Debye–Hückel model is specified by the Debye length $D$ (in atomic units). A length of $D = 100$ a.u. belongs to a thin
plasma with almost no effect on the ion, while $D = 5$ a.u. stands for a dense plasma:
"""

# ╔═╡ d8001008-0000-4000-8000-000000000008
plasmaModels = [Basics.DebyeHueckelModel(D)  for D in [100.0, 20.0, 5.0]]

# ╔═╡ d8001009-0000-4000-8000-000000000009
md"""
## Step 3: Auger rates in the plasma

The Auger rates in the plasma are obtained by a `Plasma.Computation` with a `LineShiftScheme`. This scheme takes the plasma model,
the initial and final configurations as well as the settings `AutoIonization.PlasmaSettings`, which contain only the printout and
the selection of lines. The energies of the levels and the Auger amplitudes are both computed with the screened interactions:
"""

# ╔═╡ d8001010-0000-4000-8000-000000000010
begin
	plasmaSettings = AutoIonization.PlasmaSettings(true, LineSelection())
	for  model  in  plasmaModels
		println("\n>> $model")
		scheme = Plasma.LineShiftScheme(model, initialConfigs, finalConfigs, plasmaSettings)
		perform( Plasma.Computation(Plasma.Computation(), scheme = scheme, nuclearModel = nModel, grid = grid,
		                            settings = Plasma.Settings()), output = true)
	end
end

# ╔═╡ d8001012-0000-4000-8000-000000000012
md"""
## Summary

- `Basics.DebyeHueckelModel(D)` describes a plasma by its Debye length $D$.
- `Plasma.Computation` with a `Plasma.LineShiftScheme` provides the energies and rates in the plasma; photoionization can be
  computed in the same way with `PhotoIonization.PlasmaSettings`.
- For large Debye lengths, the results approach those of the free ion; this is a useful check for each computation.
"""

# ╔═╡ Cell order:
# ╠═d8001001-0000-4000-8000-000000000001
# ╠═d8001002-0000-4000-8000-000000000002
# ╟─d8001003-0000-4000-8000-000000000003
# ╟─d8001004-0000-4000-8000-000000000004
# ╟─d8001005-0000-4000-8000-000000000005
# ╠═d8001006-0000-4000-8000-000000000006
# ╟─d8001007-0000-4000-8000-000000000007
# ╠═d8001008-0000-4000-8000-000000000008
# ╟─d8001009-0000-4000-8000-000000000009
# ╠═d8001010-0000-4000-8000-000000000010
# ╟─d8001012-0000-4000-8000-000000000012
