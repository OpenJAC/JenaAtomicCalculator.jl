### A Pluto.jl notebook ###
# v0.20.17

using Markdown
using InteractiveUtils

# ╔═╡ bda25162-640e-406e-aa7f-4bc468d688ba

begin
    # Imports (install if missing: import Pkg; Pkg.add("Plots"))
    using JenaAtomicCalculator
    using Plots
end

# ╔═╡ 3f1b2fc1-db62-4995-ae1a-4028748a1e73

md"""
# Define the nuclear (model) parameters & potential
"""

# ╔═╡ 8b6f9e43-7e97-4e14-8aff-087da7b855fb

md"""
The charge and shape of the nucleus is essential to understand the electronic level structure and  some of the processes that may occur in an atom or ion. Usually, these and other nuclear parameters need to be specified prior to the generation of (electronic) wave functions, state representations as well as the computation of atomic amplitudes, properties and processes.

In JenaAtomicCalculator, all information about the underlying **nuclear model** are kept in the data structure `Nuclear.Model` which carries the following information:
"""

# ╔═╡ e35b1873-d547-4be4-a59e-3dcb3668d225
Nuclear.Model

# ╔═╡ 450c1243-e855-416a-b793-545451a27026

md"""
For quick computations and for most atomic processes, it is often sufficient to just specify the nuclear charge $Z$ and to leave all other parameters to their default values. For example, we here define such a nucleus for xenon $(Z=54)$ and will immediatly see the details of this specification:
"""

# ╔═╡ 67b75fff-cea3-4d03-a8e8-ba0e4a6e4bd8

wa = Nuclear.Model(54.0)

# ╔═╡ ec8deef3-9202-484a-adb0-10b4b6bab9fc

md"""
Of course, we can also specify all details about the nucleus by using the *standard* constructor:
"""

# ╔═╡ 55060d8d-9af0-420b-8291-7e9e77ae0da1

wb = Nuclear.Model(54., Nuclear.UniformNucleus(), 132., 5.75, AngularJ64(5//2), 1.0, 2.0, 0.)

# ╔═╡ d029a88b-f6b4-43c1-a2f8-68a230289352

md"""
... or by *overwriting* the parameters from a previously defined nuclues:
"""

# ╔═╡ 588e5480-99df-406e-90b2-523df9190f02

wc = Nuclear.Model(wa, mu=4.1, Q=2.2)

# ╔═╡ 985242fb-5dc8-4317-93fd-c90ac8b882fb

md"""
Indeed, this feature of *overwriting* the parameter of an **existing object** is frequently use within JenaAtomicCalculator to re-define or overwrite the default values of different settings, representations and computations.
"""

# ╔═╡ Cell order:
# ╠═3f1b2fc1-db62-4995-ae1a-4028748a1e73
# ╠═bda25162-640e-406e-aa7f-4bc468d688ba
# ╠═8b6f9e43-7e97-4e14-8aff-087da7b855fb
# ╠═e35b1873-d547-4be4-a59e-3dcb3668d225
# ╠═450c1243-e855-416a-b793-545451a27026
# ╠═67b75fff-cea3-4d03-a8e8-ba0e4a6e4bd8
# ╠═ec8deef3-9202-484a-adb0-10b4b6bab9fc
# ╠═55060d8d-9af0-420b-8291-7e9e77ae0da1
# ╠═d029a88b-f6b4-43c1-a2f8-68a230289352
# ╠═588e5480-99df-406e-90b2-523df9190f02
# ╠═985242fb-5dc8-4317-93fd-c90ac8b882fb
