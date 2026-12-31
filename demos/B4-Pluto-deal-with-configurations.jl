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
# Dealing with (lists of) electron configurations
"""

# ╔═╡ 3fef8c91-469f-5869-9651-b1a2ee76642d
md"""
Many atomic computations are built upon a list of electron configurations. Such a list can be typed by hand, but it is often easier to generate it from one or a few reference configurations. We first define the ground configuration of chlorine and look at its shells, its number of electrons and its parity:
"""

# ╔═╡ 4e836f70-f4f9-5925-8caf-b9dab62eade2
begin
	config = Configuration("[Ne] 3s^2 3p^5")
	(config, config.NoElectrons, Basics.extractFromConfiguration(Basics.GetParity(), config))
end

# ╔═╡ 3b1a8b4e-f568-58ae-acc0-9e91c1ab2bb8
md"""
We use this configuration as *reference configuration* and move one electron from the $3s$ or $3p$ shell into the $3s,\, 3p,\, 3d,\, 4s,\, 4p,\, 4d$ and $4f$ shells:
"""

# ╔═╡ 283270d0-e9af-5dd0-bb20-f94db45c21c0
begin
	refConfigs = [config]
	fromShells = [Shell("3s"), Shell("3p")]
	toShells   = [Shell("3s"), Shell("3p"), Shell("3d"), Shell("4s"), Shell("4p"), Shell("4d"), Shell("4f")]
	singles    = Basics.generateConfigurations(refConfigs, fromShells, toShells)
end

# ╔═╡ 2e7aab15-a1b2-5a74-a3b8-7c9e4b4dabe8
md"""
The reference configuration belongs to this list as well, since such lists often serve as the starting point for further excitations. An additional argument gives the maximum number of electrons that are moved. The number of configurations increases rapidly:
"""

# ╔═╡ a13d1254-4ae6-523e-9cbc-2994de15a899
[length( Basics.generateConfigurations(refConfigs, fromShells, toShells, n) )  for n = 1:3]

# ╔═╡ ba0a2952-2b05-5ce2-8d5d-73ed0a46b139
md"""
Both parities occur in these lists. To keep the expansion feasible, one or several **restrictions** can be given; a configuration is kept only if it fulfills all of them. We ask, for example, for (i) even parity, (ii) at most one electron in shells with $l \ge 3$ or $n \ge 5$, and (iii) at least five electrons in the $3s$ and $3p$ shells:
"""

# ╔═╡ c73756c6-f027-5dd5-9555-a6a307923fcb
begin
	restrictions = AbstractConfigurationRestriction[ RestrictParity(Basics.plus), RestrictNoElectronsTo(1, 5, 3),
	                                                 RequestMinimumOccupation(5, [Shell("3s"), Shell("3p")]) ]
	restricted   = Basics.generateConfigurations(refConfigs, fromShells, toShells, 3, restrictions=restrictions)
	length(restricted)
end

# ╔═╡ eef9ba4c-2b0d-52ac-899f-437d4a721b74
md"""
Other functions extract information from a list of configurations, for example all the shells that occur in it. All further restrictions are displayed by searching for `AbstractConfigurationRestriction` in the *LiveDocs*.
"""

# ╔═╡ 0a6cf543-3b06-528d-905b-d176e14e72af
Basics.extractNonrelativisticShellList(restricted)

# ╔═╡ Cell order:
# ╟─79374db5-1fbd-4499-b8d9-c7b840bdee52
# ╟─8d491602-2e68-4ce9-b949-859f91cfee9d
# ╠═fd4ef417-311f-43aa-a601-bf8a9d66b890
# ╟─3fef8c91-469f-5869-9651-b1a2ee76642d
# ╠═4e836f70-f4f9-5925-8caf-b9dab62eade2
# ╟─3b1a8b4e-f568-58ae-acc0-9e91c1ab2bb8
# ╠═283270d0-e9af-5dd0-bb20-f94db45c21c0
# ╟─2e7aab15-a1b2-5a74-a3b8-7c9e4b4dabe8
# ╠═a13d1254-4ae6-523e-9cbc-2994de15a899
# ╟─ba0a2952-2b05-5ce2-8d5d-73ed0a46b139
# ╠═c73756c6-f027-5dd5-9555-a6a307923fcb
# ╟─eef9ba4c-2b0d-52ac-899f-437d4a721b74
# ╠═0a6cf543-3b06-528d-905b-d176e14e72af
