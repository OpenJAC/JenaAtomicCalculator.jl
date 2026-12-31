### A Pluto.jl notebook ###
# v0.20.17

using Markdown
using InteractiveUtils

# ╔═╡ d7001001-0000-4000-8000-000000000001
using JenaAtomicCalculator

# ╔═╡ d7001002-0000-4000-8000-000000000002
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

# ╔═╡ d7001003-0000-4000-8000-000000000003
md"""
# Compute dielectronic recombination resonance strengths
"""

# ╔═╡ d7001004-0000-4000-8000-000000000004
md"""
**Dielectronic recombination** (DR) is a two-step resonant process:

$$X^{q+} \;+\; e^- \;\longrightarrow\; [X^{(q-1)+}]^{**} \;\longrightarrow\; X^{(q-1)+} \;+\; h\nu$$

1. The free electron is captured while simultaneously exciting a core electron
   (dielectronic capture into a doubly-excited **intermediate** state).
2. The doubly-excited intermediate state stabilises radiatively, emitting a photon
   and leaving the ion in a singly-excited or ground **final** state.

DR is the dominant recombination mechanism in hot, low-density plasmas (stellar
coronae, fusion devices) for ions with partially-filled shells.

In JAC the process requires three sets of configurations in `Atomic.Computation`:

| field | role |
|-------|------|
| `initialConfigs`       | the **ion** ground state before capture |
| `intermediateConfigs`  | the doubly-excited **resonance** states |
| `finalConfigs`         | the singly-excited states after radiative stabilisation |

Rate coefficients at chosen plasma temperatures are obtained by setting
`calcRateAlpha=true` and listing `temperatures` in `DielectronicRecombination.Settings`.
"""

# ╔═╡ d7001005-0000-4000-8000-000000000005
##  DR settings: E1 stabilisation, Coulomb gauge, and rate coefficients for three temperatures (in Kelvin)
drSettings = DielectronicRecombination.Settings(DielectronicRecombination.Settings();
                 multipoles    = [E1],
                 gauges        = [UseCoulomb],
                 calcRateAlpha = true,
                 printBefore   = true,
                 temperatures  = [1.0e7, 3.0e7, 1.0e8])

# ╔═╡ d7001006-0000-4000-8000-000000000006
md"""
## KLL resonances of Li-like Ar (Z = 18)

In the **KLL** resonances, a $1s$ electron is excited into the $2s$ or $2p$ shell while the free electron is captured into the
$n = 2$ shell as well. For **Li-like argon** (Ar$^{15+}$, 3 electrons) we need:

- **initial**: `1s^2 2s` (Li-like ground level)
- **intermediate**: `1s 2s^2 2p` and `1s 2s 2p^2` (Be-like, with a hole in the $1s$ shell)
- **final**: `1s^2 2s^2`, `1s^2 2s 2p` and `1s^2 2p^2` (Be-like after the emission of the photon)

The resonances occur only at electron energies of about 2.2 keV. The free electron requires a grid with a constant step size `hp`
at large distances.
"""

# ╔═╡ d7001007-0000-4000-8000-000000000007
##  KLL resonances of Li-like Ar (Z=18)
wa_Ar = Atomic.Computation(Atomic.Computation();
            name                   = "KLL resonances: Li-like Ar (Z=18)",
            grid                   = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.6e-2, rbox = 10.0),
            nuclearModel           = Nuclear.Model(18.),
            initialConfigs         = [Configuration("1s^2 2s")],
            intermediateConfigs    = [Configuration("1s 2s^2 2p"),
                                      Configuration("1s 2s 2p^2")],
            finalConfigs           = [Configuration("1s^2 2s^2"),
                                      Configuration("1s^2 2s 2p"),
                                      Configuration("1s^2 2p^2")],
            processSettings        = drSettings)
perform(wa_Ar)

# ╔═╡ d7001008-0000-4000-8000-000000000008
md"""
## KLL resonances of Li-like Kr (Z = 36)

In krypton, the stronger attraction by the nucleus shifts the resonances to energies of about 9 keV. The emission of a photon
is also much faster, compared to the emission of an electron, and this changes the relative strengths of the resonances.
"""

# ╔═╡ d7001009-0000-4000-8000-000000000009
##  KLL resonances of Li-like Kr (Z=36): only the nuclear model is changed
wa_Kr = Atomic.Computation(wa_Ar;
            name         = "KLL resonances: Li-like Kr (Z=36)",
            nuclearModel = Nuclear.Model(36.))
perform(wa_Kr)

# ╔═╡ d7001010-0000-4000-8000-000000000010
md"""
## Resonances at low energies

An excitation within the $n = 2$ shell, $2s \to 2p$, needs only about 32 or 35 eV in Ar$^{15+}$. The captured electron must then be
bound by less than this energy, which requires a shell with $n \ge 10$. The intermediate configurations are therefore
`1s^2 2p 10s`, `1s^2 2p 10p`, ..., and not `1s^2 2s 2p` or `1s^2 2p^2`: these levels are bound, and no electron can be captured
into them. Such computations need a larger box and more time and are not shown here.
"""

# ╔═╡ d7001012-0000-4000-8000-000000000012
md"""
## Summary

1. Three lists of configurations are needed: `initialConfigs`, `intermediateConfigs` and `finalConfigs`.
2. `DielectronicRecombination.Settings` controls the multipoles and gauges of the emitted photon and whether plasma rate
   coefficients are computed.
3. With `calcRateAlpha=true` and a list of `temperatures`, the rate coefficients $\alpha_{\rm DR}(T)$ for a Maxwellian
   distribution of electrons are obtained from the resonance strengths.
4. Only levels above the ground level of the initial ion can act as resonances; this should be checked for each computation.
"""

# ╔═╡ Cell order:
# ╠═d7001001-0000-4000-8000-000000000001
# ╠═d7001002-0000-4000-8000-000000000002
# ╟─d7001003-0000-4000-8000-000000000003
# ╟─d7001004-0000-4000-8000-000000000004
# ╠═d7001005-0000-4000-8000-000000000005
# ╟─d7001006-0000-4000-8000-000000000006
# ╠═d7001007-0000-4000-8000-000000000007
# ╟─d7001008-0000-4000-8000-000000000008
# ╠═d7001009-0000-4000-8000-000000000009
# ╟─d7001010-0000-4000-8000-000000000010
# ╟─d7001012-0000-4000-8000-000000000012
