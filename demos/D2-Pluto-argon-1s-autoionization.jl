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
# Compute Auger rates for $1s$-ionized argon
"""

# ╔═╡ 58b4438e-86da-5275-bf9a-2a42c2bd0996
md"""
A $1s$ hole in argon decays most often without a photon: an electron from an outer shell fills the hole, and the released energy is given to another electron that leaves the atom. This process is known as autoionization or *Auger* emission. If both electrons come from the $n = 2$ shell, one speaks of the K-LL spectrum, which we compute here.

The kind of computation is selected by its settings, here with the partial waves of the free electron up to $|\kappa| = 4$. The free electron moves in the field of an ion, and its wave function is normalized accordingly:
"""

# ╔═╡ 0eb4d18c-154f-5d3e-a403-b7334fb1d390
begin
	grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 10.0)
	setDefaults("method: normalization, Coulomb functions")
	augerSettings = AutoIonization.Settings(AutoIonization.Settings(), maxKappa=4)
end

# ╔═╡ 343b991a-cc48-5a99-a83b-80a93ee06a64
md"""
The final configurations have two electrons less in the $n = 2$ shell. All levels and the energies of the free electrons are determined automatically:
"""

# ╔═╡ 57d107fc-f719-545f-9b54-f08c3267f0cc
begin
	setDefaults("unit: energy", "eV");   setDefaults("unit: rate", "1/s")
	wa = Atomic.Computation(Atomic.Computation(); name = "K-LL Auger spectrum of argon", grid = grid,
	                        nuclearModel    = Nuclear.Model(18.),
	                        initialConfigs  = [Configuration("1s 2s^2 2p^6 3s^2 3p^6")],
	                        finalConfigs    = [Configuration("1s^2 2s^2 2p^4 3s^2 3p^6"),
	                                           Configuration("1s^2 2s 2p^5 3s^2 3p^6"),
	                                           Configuration("1s^2 2p^6 3s^2 3p^6")],
	                        processSettings = augerSettings)
	wb = perform(wa; output=true)
end;

# ╔═╡ 3103bb58-cef2-50d2-a53b-3f6ab2a1d29e
md"""
The table shows the energies of the Auger electrons and the rates to all levels of the three final configurations. The strongest line belongs to the $2p^4\; ^1D_2$ level. The sum of all rates, including the K-LM and K-MM transitions that are not computed here, gives the total Auger rate of the $1s$ hole.
"""

# ╔═╡ Cell order:
# ╟─79374db5-1fbd-4499-b8d9-c7b840bdee52
# ╟─8d491602-2e68-4ce9-b949-859f91cfee9d
# ╠═fd4ef417-311f-43aa-a601-bf8a9d66b890
# ╟─58b4438e-86da-5275-bf9a-2a42c2bd0996
# ╠═0eb4d18c-154f-5d3e-a403-b7334fb1d390
# ╟─343b991a-cc48-5a99-a83b-80a93ee06a64
# ╠═57d107fc-f719-545f-9b54-f08c3267f0cc
# ╟─3103bb58-cef2-50d2-a53b-3f6ab2a1d29e
