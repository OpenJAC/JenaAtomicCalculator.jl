### A Pluto.jl notebook ###
# v0.20.17

using Markdown
using InteractiveUtils

# ╔═╡ d6001001-0000-4000-8000-000000000001
using JenaAtomicCalculator

# ╔═╡ d6001002-0000-4000-8000-000000000002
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

# ╔═╡ d6001003-0000-4000-8000-000000000003
md"""
# Compute radiative recombination cross sections
"""

# ╔═╡ d6001004-0000-4000-8000-000000000004
md"""
**Radiative recombination** (RR) is the time-reversed process of photoionization:

$$X^{q+} \;+\; e^- \;\longrightarrow\; X^{(q-1)+} \;+\; h\nu$$

An ion captures a free electron into a bound orbital while emitting a photon.  Because
it is the time-reverse of photo-ionisation, its cross section is connected to the
photo-ionisation cross section through the **Milne relation**.

JAC computes RR cross sections via `PhotoRecombination.Settings` passed as
`processSettings` in `Atomic.Computation`.  The key input is a list of
`electronEnergies` (by default in eV) at which the cross section is evaluated.

- `initialConfigs` specifies the **ion** before electron capture (the H-like target).
- `finalConfigs` specifies the **bound states** after recombination (the He-like product).
"""

# ╔═╡ d6001005-0000-4000-8000-000000000005
##  Kinetic energies of the electron (in eV) at which the cross sections are computed
eEnergies = [1.0, 10.0, 100.0, 1000.0]

##  PhotoRecombination settings: E1 in both gauges, partial waves of the free electron up to |kappa| = 4
rrSettings = PhotoRecombination.Settings(PhotoRecombination.Settings();
                 multipoles       = [E1],
                 gauges           = [UseCoulomb, UseBabushkin],
                 electronEnergies = eEnergies,
                 maxKappa         = 4,
                 printBefore      = true)

# ╔═╡ d6001006-0000-4000-8000-000000000006
md"""
## Radiative recombination into helium-like oxygen (Z=8)

We compute RR of H-like O⁷⁺ (one electron, `1s` ground state) capturing an electron
into the lowest He-like O⁶⁺ states (`1s²`, `1s 2s`, `1s 2p`).
"""

# ╔═╡ d6001007-0000-4000-8000-000000000007
##  RR into He-like O (Z=8): H-like ground + e⁻ → He-like bound states
wa_O = Atomic.Computation(Atomic.Computation();
           name             = "Radiative recombination: H-like → He-like O (Z=8)",
           grid             = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.6e-2, rbox = 10.0),
           nuclearModel     = Nuclear.Model(8.),
           initialConfigs   = [Configuration("1s")],
           finalConfigs     = [Configuration("1s^2"),
                               Configuration("1s 2s"),
                               Configuration("1s 2p")],
           processSettings  = rrSettings)
perform(wa_O)

# ╔═╡ d6001008-0000-4000-8000-000000000008
md"""
## Radiative recombination into helium-like neon (Z=10)

Repeating the calculation for Ne⁹⁺ → Ne⁸⁺ allows comparison of how the RR cross
section scales with $Z$.  We reuse the same settings and electron-energy grid.
"""

# ╔═╡ d6001009-0000-4000-8000-000000000009
##  RR into He-like Ne (Z=10): reuse settings, change nuclear model only
wa_Ne = Atomic.Computation(wa_O;
            name         = "Radiative recombination: H-like → He-like Ne (Z=10)",
            nuclearModel = Nuclear.Model(10.))
perform(wa_Ne)

# ╔═╡ d6001010-0000-4000-8000-000000000010
md"""
## Radiative recombination into helium-like argon (Z=18)

For Ar¹⁷⁺ → Ar¹⁶⁺ the $1s$ orbital is more tightly bound, and the RR cross sections
are larger than for oxygen and neon at the same electron energy.
"""

# ╔═╡ d6001011-0000-4000-8000-000000000011
##  RR into He-like Ar (Z=18)
wa_Ar = Atomic.Computation(wa_O;
            name         = "Radiative recombination: H-like → He-like Ar (Z=18)",
            nuclearModel = Nuclear.Model(18.))
perform(wa_Ar)

# ╔═╡ d6001012-0000-4000-8000-000000000012
md"""
## Summary

The three RR calculations illustrate:

1. `PhotoRecombination.Settings(PhotoRecombination.Settings(); electronEnergies=..., ...)`
   sets up the electron energies and controls which multipoles, gauges and partial waves (`maxKappa`) are included.
2. `initialConfigs` is the ion state *before* recombination; `finalConfigs` lists the
   bound states *after* capture.
3. The keyword copy-constructor `Atomic.Computation(wa_O; nuclearModel=...)` makes
   it easy to compare different elements.
4. The cross sections decrease with the energy of the electron and increase with $Z$ at a fixed energy, since the
   ion attracts the electron more strongly.

**Note:** In all releases of JAC up to 0.9.0, the cross sections were divided by the statistical weight of the final instead of
the initial level. For these releases, they need to be multiplied by $(2J_f+1)/(2J_i+1)$, where $J_i$ belongs to the ion before
the recombination and $J_f$ to the level after it.

For a more refined calculation, one would include further multipoles and final configurations (e.g. `1s 3s`, `1s 3p`, `1s 3d`).
"""

# ╔═╡ Cell order:
# ╠═d6001001-0000-4000-8000-000000000001
# ╠═d6001002-0000-4000-8000-000000000002
# ╟─d6001003-0000-4000-8000-000000000003
# ╟─d6001004-0000-4000-8000-000000000004
# ╠═d6001005-0000-4000-8000-000000000005
# ╟─d6001006-0000-4000-8000-000000000006
# ╠═d6001007-0000-4000-8000-000000000007
# ╟─d6001008-0000-4000-8000-000000000008
# ╠═d6001009-0000-4000-8000-000000000009
# ╟─d6001010-0000-4000-8000-000000000010
# ╠═d6001011-0000-4000-8000-000000000011
# ╟─d6001012-0000-4000-8000-000000000012
