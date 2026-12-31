### A Pluto.jl notebook ###
# v0.20.17

using Markdown
using InteractiveUtils

# ╔═╡ f4001001-0000-4000-8000-000000000001
using JenaAtomicCalculator

# ╔═╡ f4001002-0000-4000-8000-000000000002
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

# ╔═╡ f4001003-0000-4000-8000-000000000003
md"""
# Evaluate spherical-tensor operators and matrix elements
"""

# ╔═╡ f4001004-0000-4000-8000-000000000004
md"""
Many atomic-physics amplitudes can be written as matrix elements of **spherical-tensor
operators** $T^{(k)}_q$ between angular-momentum eigenstates $|j\,m\rangle$.  The
**Wigner–Eckart theorem** then factors every such matrix element into a Clebsch–Gordan
coefficient and a reduced matrix element that is independent of the magnetic quantum
numbers $m$, $m'$, and $q$.

JAC's `SphericalTensor` module represents operators and states with symbolic ranks
from **SymEngine**; only its constructor `Basic` needs to be loaded in addition:

| Type | Example |
|------|---------|
| `TkOperator(k)`   | generic rank-$k$ tensor $T^{(k)}$ |
| `CkOperator(k)`   | normalised spherical harmonic $C^{(k)}$ |
| `DipoleOperator()`| electric-dipole operator $D^{(1)}$ |
| `TensorProduct(k, T1, T2)` | coupled product $[T_1 \otimes T_2]^{(k)}$ |
| `SphericalState(j, m)` | angular-momentum state $|j\,m\rangle$ |
| `SphericalMatrixElement(bra, T, q, ket)` | $\langle j'\,m' | T^{(k)}_q | j\,m\rangle$ |

`expandSphericalMatrixElements` applies the Wigner–Eckart theorem and returns a
`SphericalAmplitude` collecting the Racah algebra, field components, and reduced
matrix elements.
"""

# ╔═╡ f4001005-0000-4000-8000-000000000005
md"""
## Basic operator construction

We define symbolic quantum numbers using `Basic(:symbol)` from SymEngine and build
several spherical-tensor operators.
"""

# ╔═╡ f4001006-0000-4000-8000-000000000006
##  Symbolic quantum numbers
using SymEngine: Basic
k  = Basic(:k);    k1 = Basic(:k1);    k2 = Basic(:k2)
j  = Basic(:j);    jp = Basic(:jp)
m  = Basic(:m);    mp = Basic(:mp)
q  = Basic(:q)

##  Elementary operators
T_k   = SphericalTensor.TkOperator(k)       ##  generic rank k
C_k1  = SphericalTensor.CkOperator(k1)      ##  normalised spherical harmonic rank k1
D1    = SphericalTensor.DipoleOperator()     ##  electric dipole (rank 1)

println("Rank-k tensor:       ", T_k)
println("Rank-k1 C-operator:  ", C_k1)
println("Dipole operator:     ", D1)

# ╔═╡ f4001007-0000-4000-8000-000000000007
md"""
## Tensor products

A **tensor product** of two operators $[T^{(k_1)} \otimes T^{(k_2)}]^{(k)}$ couples
two spherical tensors to a new tensor of rank $k$.  This is the building block for
composite operators like spin-orbit coupling or two-body interactions.
"""

# ╔═╡ f4001008-0000-4000-8000-000000000008
##  Tensor product [C^(k1) x T^(k2)]^(k)
TP = SphericalTensor.TensorProduct(k, C_k1, SphericalTensor.TkOperator(k2))
println("Tensor product:  ", TP)

##  Dipole squared (rank 0 = scalar) [D^(1) x D^(1)]^(0)
TP_scalar = SphericalTensor.TensorProduct(Basic(0), D1, SphericalTensor.DipoleOperator())
println("Scalar product:  ", TP_scalar)

# ╔═╡ f4001009-0000-4000-8000-000000000009
md"""
## Spherical states and matrix elements

A `SphericalState(j, m)` represents the ket $|j\,m\rangle$.  A
`SphericalMatrixElement` bundles a bra state, an operator, a magnetic component $q$,
and a ket state into a single symbolic object ready for expansion.
"""

# ╔═╡ f4001010-0000-4000-8000-000000000010
##  Bra and ket states
bra = SphericalTensor.SphericalState(jp, mp)
ket = SphericalTensor.SphericalState(j,  m)

println("bra: ", bra)
println("ket: ", ket)

##  Matrix element  < j' m' | T^(k)_q | j m >
me_Tk = SphericalTensor.SphericalMatrixElement(bra, T_k, q, ket)
println("Matrix element: ", me_Tk)

##  Dipole matrix element  < j' m' | D^(1)_q | j m >
me_D1 = SphericalTensor.SphericalMatrixElement(bra, D1, Basic(:q1), ket)
println("Dipole ME:      ", me_D1)

# ╔═╡ f4001011-0000-4000-8000-000000000011
md"""
## Expanding matrix elements via the Wigner–Eckart theorem

`expandSphericalMatrixElements` takes an array of `SphericalMatrixElement` objects
and returns a `SphericalAmplitude` containing:

- a **Racah expression** collecting all Clebsch–Gordan / Wigner symbols,
- any scalar constants,
- field components (e.g.\ polarisation vectors),
- reduced (electron) matrix elements.

This automates the angular-momentum algebra that would otherwise require tables of
3j-symbols.
"""

# ╔═╡ f4001012-0000-4000-8000-000000000012
##  Expand the dipole matrix element
amp_D1 = SphericalTensor.expandSphericalMatrixElements([me_D1])
println("Spherical amplitude for dipole ME:")
println(amp_D1)

# ╔═╡ f4001013-0000-4000-8000-000000000013
md"""
## Tensor-product matrix element expansion

Now expand the matrix element of the coupled tensor product
$\langle j'\,m' | [C^{(k_1)} \otimes T^{(k_2)}]^{(k)}_q | j\,m \rangle$.
The expansion introduces an intermediate sum over $q_1 + q_2 = q$ via a
Clebsch–Gordan coefficient $\langle k_1\,q_1,\,k_2\,q_2 | k\,q \rangle$.
"""

# ╔═╡ f4001014-0000-4000-8000-000000000014
##  Matrix element of the tensor product
me_TP = SphericalTensor.SphericalMatrixElement(bra, TP, q, ket)
println("Tensor-product matrix element: ", me_TP)

##  Expand
amp_TP = SphericalTensor.expandSphericalMatrixElements([me_TP])
println("\nExpanded spherical amplitude:")
println(amp_TP)

# ╔═╡ f4001015-0000-4000-8000-000000000015
md"""
## Summary

The `SphericalTensor` module in JAC provides:

1. **Operator types**: `TkOperator`, `CkOperator`, `DipoleOperator`, `TensorProduct`,
   `CoulombOperator`, `UVector` for polarisation vectors.
2. **State types**: `SphericalState(j, m)` and its complex-conjugate form.
3. **Matrix elements**: `SphericalMatrixElement(bra, op, q, ket)`.
4. **Expansion**: `expandSphericalMatrixElements([me1, me2, ...])` applies the
   Wigner–Eckart theorem and Clebsch–Gordan algebra, returning a
   `SphericalAmplitude` that bundles all angular factors in a single Racah expression.

The constructor `Basic(:symbol)` belongs to the package SymEngine and is loaded by `using SymEngine: Basic`.
"""

# ╔═╡ Cell order:
# ╠═f4001001-0000-4000-8000-000000000001
# ╠═f4001002-0000-4000-8000-000000000002
# ╟─f4001003-0000-4000-8000-000000000003
# ╟─f4001004-0000-4000-8000-000000000004
# ╟─f4001005-0000-4000-8000-000000000005
# ╠═f4001006-0000-4000-8000-000000000006
# ╟─f4001007-0000-4000-8000-000000000007
# ╠═f4001008-0000-4000-8000-000000000008
# ╟─f4001009-0000-4000-8000-000000000009
# ╠═f4001010-0000-4000-8000-000000000010
# ╟─f4001011-0000-4000-8000-000000000011
# ╠═f4001012-0000-4000-8000-000000000012
# ╟─f4001013-0000-4000-8000-000000000013
# ╠═f4001014-0000-4000-8000-000000000014
# ╟─f4001015-0000-4000-8000-000000000015
