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
# Restricted-active-space (RAS) computations of C$^{2+}$
"""

# ╔═╡ 9524950d-2c55-522a-94bc-0d6f176df0fa
md"""
In a restricted-active-space (RAS) computation, the wave function is improved step by step. One starts from one or several *reference configurations* and adds *layers* of further (correlation) shells; in each layer, one or two electrons of the reference are moved virtually into the new shells. The orbitals of the previous layers are kept fixed, so that the energy decreases from layer to layer.

Here we compute the $1s^2 2s^2\; ^1S_0$ ground level of C$^{2+}$ in three layers: (1) the reference configuration only, (2) the $2p$ shell and (3) the $3s,\, 3p$ and $3d$ shells. The $1s$ shell always remains occupied and the excitations are made from the $2s$ shell:
"""

# ╔═╡ 5389bb8a-5ea8-593d-85ef-9484d25aba33
begin
	refConfigs = [Configuration("[He] 2s^2")]
	coreShells = [Shell("1s")]
	fromShells = [Shell("2s")]
	layers     = [ RasLayer(Shell[]; se=false, de=false),  RasLayer([Shell("2p")]),
	               RasLayer([Shell("3s"), Shell("3p"), Shell("3d")]) ]
end

# ╔═╡ efa42896-3746-5dd4-98cf-e6802c94e2ab
md"""
The settings determine the level for which the orbitals are optimized, here the lowest one, the procedure of the self-consistent field with its maximum number of iterations, the accuracy, and the electron-electron interaction in the Hamiltonian matrix:
"""

# ╔═╡ ade241dc-9993-5739-8b3d-cfa75c89f838
rasSettings = RasSettings([1], Basics.RotationRoute(60), 1.0e-6, CoulombInteraction(), LevelSelection(true, indices=[1]))

# ╔═╡ 7fe37f59-e620-5879-a927-d37b5bb64937
md"""
With these definitions, we can specify the whole computation for the symmetry $J^P = 0^+$ and four electrons, and carry it out. This takes a few minutes:
"""

# ╔═╡ 6c1432cf-e6be-536e-b4f0-dbf78a97b0e7
begin
	grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 15.0)
	ras  = Representation("C III ground level in three layers", Nuclear.Model(6.), grid, refConfigs,
	                      RasExpansion([LevelSymmetry(0, Basics.plus)], 4, coreShells, fromShells, layers, rasSettings) )
	results = generate(ras, output=true)
end;

# ╔═╡ d7071765-8b7f-5298-8d64-cb686bab760f
md"""
All results are kept in the dictionary `results`, with one multiplet for each layer. The total energies (in atomic units) show how much correlation energy is gained by each layer:
"""

# ╔═╡ 6d6ba759-651d-57ff-8213-e7e6a18955fe
[results["step$n"].levels[1].energy  for n = 1:3]

# ╔═╡ 780707af-2fb7-534c-ae17-76a8a084eb0f
md"""
The first two values show that most of the correlation energy, about 0.071 a.u. or 1.9 eV, comes from the $2p$ shell; this shell lies close in energy to the $2s$ shell. The $n = 3$ shells add only about 0.002 a.u. In this last layer, the maximum number of iterations is reached before the orbitals are fully converged, and JAC prints a message about it. For accurate computations, one should increase this number in the settings and add further layers.
"""

# ╔═╡ Cell order:
# ╟─79374db5-1fbd-4499-b8d9-c7b840bdee52
# ╟─8d491602-2e68-4ce9-b949-859f91cfee9d
# ╠═fd4ef417-311f-43aa-a601-bf8a9d66b890
# ╟─9524950d-2c55-522a-94bc-0d6f176df0fa
# ╠═5389bb8a-5ea8-593d-85ef-9484d25aba33
# ╟─efa42896-3746-5dd4-98cf-e6802c94e2ab
# ╠═ade241dc-9993-5739-8b3d-cfa75c89f838
# ╟─7fe37f59-e620-5879-a927-d37b5bb64937
# ╠═6c1432cf-e6be-536e-b4f0-dbf78a97b0e7
# ╟─d7071765-8b7f-5298-8d64-cb686bab760f
# ╠═6d6ba759-651d-57ff-8213-e7e6a18955fe
# ╟─780707af-2fb7-534c-ae17-76a8a084eb0f
