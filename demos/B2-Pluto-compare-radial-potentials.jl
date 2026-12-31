### A Pluto.jl notebook ###
# v0.20.17

using Markdown
using InteractiveUtils

# ╔═╡ 1c91feff-a55d-404f-9c93-5e57aa8562f3
begin
    using JenaAtomicCalculator
    using Plots
end

# ╔═╡ a1b2c3d4-e5f6-7a8b-9c0d-1e2f3a4b5c6d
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

# ╔═╡ c87e563e-e6e9-430b-b36e-9b1eaa089b99
md"""
# Compute and compare different radial potentials
"""

# ╔═╡ 1a977b0e-1c1b-408e-ba33-3aed33cf74cf
md"""

We shall here describe how different atomic (radial) potentials can be calculated and compared within the JenaAtomicCalculator toolbox.

Any (radial) potential in JenaAtomicCalculator is represented by the data struct `Radial.Potential` which contains a name, the radial function $Z(r)$, and the radial grid on which the potential is defined. The potential function `Zr` contains the effective charge $Z(r)$ as seen by a single electron, so that the full radial potential is $V(r) = -\:Z(r)/r$. This convention is widely used in atomic physics and is adopted throughout JenaAtomicCalculator.

"""

# ╔═╡ 25fdbc3f-13d5-450c-8a0c-8178a6182415
@doc Radial.Potential

# ╔═╡ 1f216a7a-5a7d-4583-ba2b-21eb311ef678
md"""

Perhaps the simplest radial potential is the **nuclear** potential, which depends on the nuclear model. Let us consider a $\;^{12}$C $\;$ carbon atom with a Fermi-distributed nuclear charge and the standard radial grid.

"""

# ╔═╡ d45495d5-1c16-4527-bbaf-3ec8b04f2d7e
begin
radial_grid = Radial.Grid(true)
nucModel    = Nuclear.Model(6., Nuclear.FermiNucleus())
end

# ╔═╡ 8bfe1059-c378-4abe-af2c-c3b910587629
md"""

The corresponding nuclear potential is then generated simply by:

"""

# ╔═╡ b709fa6c-3be7-414d-b272-a0faaebc5dcf
nucPotential = Nuclear.nuclearPotential(nucModel, radial_grid)

# ╔═╡ 0504fa35-df4e-4d18-a851-30c1bc51e55c
md"""

As seen from the output, the effective charge $Z(r)$ vanishes near the origin and quickly rises to the full charge $Z = 6$ outside the nucleus.

To calculate **atomic** potentials, we also need the electron density from a particular level. We therefore compute the low-lying levels of neutral carbon for the $1s^2 2s^2 2p^2$ ground-state configuration using the simplest available approximation. Later tutorials explain how to control and refine such structure calculations.

"""

# ╔═╡ 0cc196c8-be62-49b2-b015-fee7de7a009b
begin
multiplet = SelfConsistent.performSCF([Configuration("1s^2 2s^2 2p^2")], nucModel, radial_grid, AsfSettings())
end

# ╔═╡ 310ac439-3211-4b13-b28b-8afae5687683
md"""

From this multiplet, we take the *lowest* level to derive the electron density for the potential. JenaAtomicCalculator provides three choices for such an **electronic** potential, as accessible via `? compute` at the REPL:

   •  `Basics.computePotential(Basics.CHField(),  grid, level)` — core-Hartree potential.
   •  `Basics.computePotential(Basics.KSField(),  grid, level)` — Kohn-Sham potential.
   •  `Basics.computePotential(Basics.DFSField(), grid, level)` — Dirac-Fock-Slater potential. This approximation suffers from self-interaction and an incorrect asymptotic behaviour.

"""

# ╔═╡ 8a3b3a24-ec2b-4c5a-b9ee-bb028dfaf7a6
begin
level  = multiplet.levels[1]
potCH  = Basics.computePotential(Basics.CHField(),  radial_grid, level)
potDFS = Basics.computePotential(Basics.DFSField(), radial_grid, level)
potKS  = Basics.computePotential(Basics.KSField(),  radial_grid, level)
end

# ╔═╡ f7b8b729-49f7-4512-b3cb-9b7888cab3c0
md"""

All three potentials are represented as the effective charge $Z(r)$ and can be added to the nuclear potential, for example:

"""

# ╔═╡ 00424e40-6681-4740-a0b7-6c40b8273f9c
atomPotDFS = add(nucPotential, potDFS)

# ╔═╡ 097c63cb-2d59-4462-8619-74c370e37f8b
md"""

As seen from the output, the effective charge of the total atomic potential tends to *zero* at large $r$, as required for a neutral atom. We can display the three potentials graphically using `plot()`:

"""

# ╔═╡ 3c11b594-404e-4748-9ed2-81400b8b71bc
begin
nucPotential2 = Nuclear.nuclearPotential(Nuclear.Model(6., Nuclear.UniformNucleus()), radial_grid)
nucPotential3 = Nuclear.nuclearPotential(Nuclear.Model(6., Nuclear.PointNucleus()),   radial_grid)
atomPotCH     = add(nucPotential2, potCH)
atomPotKS     = add(nucPotential3, potKS)
plot(radial_grid.r[1:300], [atomPotDFS.Zr[1:300], atomPotCH.Zr[1:300], atomPotKS.Zr[1:300]], xlabel="r (a.u.)", ylabel="Z(r)",
     label=["Dirac-Fock-Slater" "core-Hartree" "Kohn-Sham"])
end

# ╔═╡ 1642762b-dbeb-44c9-938b-e95f9d3e50b4
md"""

The Kohn-Sham and Dirac-Fock-Slater potentials show the expected behaviour for a neutral atom: $Z(r) \to 0$ at large $r$. In contrast, the Core-Hartree potential converges to a value larger than zero because the sum in that potential runs only over *core* orbitals — it is primarily designed for alkali-like atoms with a single valence electron, where it describes the effective charge seen by that electron. To examine the short-range structure, we can zoom in by choosing a smaller `N`:

"""

# ╔═╡ e26fa949-c192-4039-a13a-edc465f05417
plot(radial_grid.r[1:75], [atomPotDFS.Zr[1:75], atomPotCH.Zr[1:75], atomPotKS.Zr[1:75]], xlabel="r (a.u.)", ylabel="Z(r)",
     label=["Dirac-Fock-Slater" "core-Hartree" "Kohn-Sham"])

# ╔═╡ a66d097c-d342-4e3e-9818-0a0da2ec13e7
md"""

The zoomed plot shows the characteristics of the different potential models implemented in JenaAtomicCalculator. The three potentials differ near the nucleus, reflecting the different nuclear-model assumptions in each term of the sum. In summary, the Kohn-Sham and Dirac-Fock-Slater potentials are appropriate for general multi-electron atoms, whereas the Core-Hartree potential is best suited to single-valence-electron systems.

"""

# ╔═╡ Cell order:
# ╠═1c91feff-a55d-404f-9c93-5e57aa8562f3
# ╟─a1b2c3d4-e5f6-7a8b-9c0d-1e2f3a4b5c6d
# ╟─c87e563e-e6e9-430b-b36e-9b1eaa089b99
# ╟─1a977b0e-1c1b-408e-ba33-3aed33cf74cf
# ╠═25fdbc3f-13d5-450c-8a0c-8178a6182415
# ╟─1f216a7a-5a7d-4583-ba2b-21eb311ef678
# ╠═d45495d5-1c16-4527-bbaf-3ec8b04f2d7e
# ╟─8bfe1059-c378-4abe-af2c-c3b910587629
# ╠═b709fa6c-3be7-414d-b272-a0faaebc5dcf
# ╟─0504fa35-df4e-4d18-a851-30c1bc51e55c
# ╠═0cc196c8-be62-49b2-b015-fee7de7a009b
# ╟─310ac439-3211-4b13-b28b-8afae5687683
# ╠═8a3b3a24-ec2b-4c5a-b9ee-bb028dfaf7a6
# ╟─f7b8b729-49f7-4512-b3cb-9b7888cab3c0
# ╠═00424e40-6681-4740-a0b7-6c40b8273f9c
# ╟─097c63cb-2d59-4462-8619-74c370e37f8b
# ╠═3c11b594-404e-4748-9ed2-81400b8b71bc
# ╟─1642762b-dbeb-44c9-938b-e95f9d3e50b4
# ╠═e26fa949-c192-4039-a13a-edc465f05417
# ╟─a66d097c-d342-4e3e-9818-0a0da2ec13e7
