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

# ╔═╡ fcec6737-f8e8-4a8f-91b4-34b8d8a71869
md"""
# JAC for pedestrians
"""

# ╔═╡ 75061d53-4fb7-45a6-b8bb-c199d52479da
md"""
Let us first invoke JAC simply by **using JenaAtomicCalculator**
"""

# ╔═╡ 956d7bd6-d59f-4daa-88b6-9b8879918d79
md"""
Most users, likely, wish to see *first, tangible results* without going through lengthy notebooks and instructions. In JAC, therefore, we support **simple atomic comptutation for pedestrians**. These computations require a minimum input but are made with strong assumptions in mind, which might not fit the requests by the user. The computations in this notebook may server as a *first appetizer*, whereas further details will be explained in subsequent notebooks.

The same approach might be **useful for occasional use of JAC**, if comptuational details and accuracy is not considered so relevant.
"""

# ╔═╡ 5e49b1e1-23ca-426b-915d-86a276e88c72
md""""
Perhaps, the most frequent computations refer to the ground and low-lying excitations energies as they can be obtained (with much better accuracy) from the NIST Atomic Level Database. If, however, these data are not available, you call `computeLevelEergies` by just providing the nuclear charge and the configurations of interest.

For the **low-lying levels of atomic neon (Z=10)**, for example, all what you need to provide is:
"""

# ╔═╡ 83e1c39e-35a0-4357-a900-14b07e2724bc
begin
	setDefaults("nuclear: charge", 10.0)
    configs = [Configuration("[Ne]"), Configuration("[He] 2s^2 2p^5 3s")]
    computeLevelEnergies(Basics.ForGivenConfigs(), configs)
end

# ╔═╡ 759da271-0adf-4ae7-9642-8620c4c34690
md"""
Apart from level energies, we can compute also approximate *radiative* and *non-radiative (Auger)* rates for transitions between the levels from some initial- and final-state configurations. If, for example, we consider the **photoemission rates of 1s ionized neon** atoms, we can simple write:
"""

# ╔═╡ cbc61e3a-b650-4577-bf18-a241b0879c02
md"""
Here, of course, we could omit the first line since the nuclear charge was set before. Obviously, the given configurations must support a simple photon emission, i.e. must have the same number of electrons and should allow for a release of (photon) energy.

A rather analogue input is sufficient, to compute the **Auger rates for a 1s ionized neon** atom:
"""

# ╔═╡ c1b8bdb4-f0a2-49f6-9bbc-7ac7ed7efb10
md"""
Along similar lines, we can compute **photoionization cross sections, again for neutral neon**:
"""

# ╔═╡ 644e31bc-d769-4afb-8f81-829a1985a3f3
begin
	setDefaults("nuclear: charge", 10.0)
    initialConfigs = [Configuration("1s 2s^2 2p^6")]
    finalConfigs   = [Configuration("[He] 2s 2p^6"), Configuration("[He] 2s^2 2p^5")]
    computeTransitionRates(Basics.ForPhotoEmission(), initialConfigs, finalConfigs)
end

# ╔═╡ 8853a76a-7485-443e-b7a7-6d52de3bf555
begin
	setDefaults("nuclear: charge", 10.0)
    initialConfigsPI = [Configuration("[Ne]")]
    finalConfigsPI = [Configuration("[He] 2s 2p^6"), Configuration("[He] 2s^2 2p^5")]
    computeCrossSections(Basics.ForPhotoIonization(), initialConfigsPI, finalConfigsPI)
end

# ╔═╡ Cell order:
# ╟─79374db5-1fbd-4499-b8d9-c7b840bdee52
# ╟─fcec6737-f8e8-4a8f-91b4-34b8d8a71869
# ╟─75061d53-4fb7-45a6-b8bb-c199d52479da
# ╠═fd4ef417-311f-43aa-a601-bf8a9d66b890
# ╟─956d7bd6-d59f-4daa-88b6-9b8879918d79
# ╟─5e49b1e1-23ca-426b-915d-86a276e88c72
# ╠═83e1c39e-35a0-4357-a900-14b07e2724bc
# ╟─759da271-0adf-4ae7-9642-8620c4c34690
# ╠═644e31bc-d769-4afb-8f81-829a1985a3f3
# ╟─cbc61e3a-b650-4577-bf18-a241b0879c02
# ╠═c1b8bdb4-f0a2-49f6-9bbc-7ac7ed7efb10
# ╠═8853a76a-7485-443e-b7a7-6d52de3bf555
