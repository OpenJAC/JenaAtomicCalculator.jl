### A Pluto.jl notebook ###
# v0.20.17

using Markdown
using InteractiveUtils

# ╔═╡ fd4ef417-311f-43aa-a601-bf8a9d66b890
using JenaAtomicCalculator

# ╔═╡ 79374db5-1fbd-4499-b8d9-c7b840bdee52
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

# ╔═╡ 8d491602-2e68-4ce9-b949-859f91cfee9d
md"""
# Compute photo-emission rates from $1s$-ionized argon
"""

# ╔═╡ d34112a1-3ef8-523d-b7ed-099dfd3c18bf
md"""
If a $1s$ electron of argon is removed, for example by an X-ray photon, the hole is filled by an electron from the $2p$ or $3p$ shell. The released energy can be carried away by a photon; these transitions are known as the K$\alpha$ ($2p \to 1s$) and K$\beta$ ($3p \to 1s$) lines. We compute their energies and rates.

The kind of computation is selected by its settings, here for electric-dipole (E1) radiation in the Coulomb and Babushkin gauges. The rates in the two gauges should agree, and their difference indicates the quality of the wave functions:
"""

# ╔═╡ 00169ded-167f-50fa-a342-41ea72436db1
begin
	grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 10.0)
	photonSettings = PhotoEmission.Settings(PhotoEmission.Settings(); multipoles=[E1], gauges=[UseCoulomb, UseBabushkin])
end

# ╔═╡ 0b587d69-ecf5-5aee-a4b3-930fe76b1b9c
md"""
We then specify the configurations before and after the emission of the photon. All levels of these configurations and all E1 transitions between them are found automatically:
"""

# ╔═╡ 31f49fc3-c602-5b7f-9967-af4a03e20ab2
begin
	setDefaults("unit: energy", "eV");   setDefaults("unit: rate", "1/s")
	wa = Atomic.Computation(Atomic.Computation(); name = "K lines of 1s-ionized argon", grid = grid,
	                        nuclearModel    = Nuclear.Model(18.),
	                        initialConfigs  = [Configuration("1s 2s^2 2p^6 3s^2 3p^6")],
	                        finalConfigs    = [Configuration("1s^2 2s^2 2p^5 3s^2 3p^6"),
	                                           Configuration("1s^2 2s^2 2p^6 3s^2 3p^5")],
	                        processSettings = photonSettings)
	wb = perform(wa; output=true)
end;

# ╔═╡ 13724d3d-1bda-587d-97db-b3500f46a7d6
md"""
The tables show the two K$\alpha$ lines near 2.96 keV and the two K$\beta$ lines near 3.19 keV. The final level with $J = 3/2$ is reached about twice as often as the one with $J = 1/2$, as expected from the number of electrons in the $p_{3/2}$ and $p_{1/2}$ subshells.

In argon, however, only about one of eight $1s$ holes decays by the emission of a photon. The other ones decay by the emission of an Auger electron, as shown in the notebook *D2-Pluto-argon-1s-autoionization.jl*.
"""

# ╔═╡ Cell order:
# ╟─79374db5-1fbd-4499-b8d9-c7b840bdee52
# ╟─8d491602-2e68-4ce9-b949-859f91cfee9d
# ╠═fd4ef417-311f-43aa-a601-bf8a9d66b890
# ╟─d34112a1-3ef8-523d-b7ed-099dfd3c18bf
# ╠═00169ded-167f-50fa-a342-41ea72436db1
# ╟─0b587d69-ecf5-5aee-a4b3-930fe76b1b9c
# ╠═31f49fc3-c602-5b7f-9967-af4a03e20ab2
# ╟─13724d3d-1bda-587d-97db-b3500f46a7d6
