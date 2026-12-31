### A Pluto.jl notebook ###
# v0.20.17

using Markdown
using InteractiveUtils

# ╔═╡ fd4ef417-311f-43aa-a601-bf8a9d66b890
using JenaAtomicCalculator

# ╔═╡ a460393c-4c10-473d-9c27-0e5d032e2f58
using Markdown, InteractiveUtils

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
# Obtaining data from the periodic table
"""

# ╔═╡ 956d7bd6-d59f-4daa-88b6-9b8879918d79
md"""
Most atomic computations require input that is specific for some given element or isotope. This information can often be easily read from the Periodic Table of Elements and have to be provided to JAC, wherever necessary. In other situations, it may be helpful to have these data also available within the same toolbox. To obtain for instance the nuclear charge of some element with known symbol, one can call the function `PeriodicTable.getAtomicNumber` [cf. *LiveDocs*] where symbols are defined in Julia by the syntax: 
"""

# ╔═╡ b0f8586c-db7e-4872-b4e3-ff6beafb4c6c
[:He, :Ne, :Ar]

# ╔═╡ 4c2b4d2a-4b34-4f6a-9690-6efc9f2d3fea
PeriodicTable.getAtomicNumber(:U)

# ╔═╡ 759da271-0adf-4ae7-9642-8620c4c34690
md"""
Similarly, basis information about the elements can be obtained from the function `PeriodicTable.getData`
"""

# ╔═╡ d5e827cf-ca43-4b6a-ad79-a1128e8dd187
begin
	@show PeriodicTable.getData("mass", :U), PeriodicTable.getData("mass", 92)
	@show PeriodicTable.getData("1st IP", :He), PeriodicTable.getData("1st IP", :Ne)
	@show PeriodicTable.getData("polarizibility", :He), PeriodicTable.getData("polarizibility", :Ne)
	@show PeriodicTable.getData("ground configuration", :He), PeriodicTable.getData("ground configuration", :Ne)
end

# ╔═╡ 469176ba-343e-462e-bf0c-892471c7e8e6
md"""
These data might be useful especially if some tabulations or legend of some plots need to be prepare. Apart from those data, which can be read of directly from various representations of the periodic table, we shall provide also some isotope-selected data, although no attempt will be made to compete here with any useful tabulations from the literature. For many cases, and as seen below, this function is simply not yet implemented properly, cf. `PeriodicTable.getIsotopeData` and `Semiempirical.estimate`.  
"""

# ╔═╡ 69d47003-77b1-4e29-a29b-044d4067cc2f
md"""
## 1. Basic Data Access
### Access by symbol and atomic number
"""

# ╔═╡ 708cc914-dedd-462e-b2af-73543573ff54
begin
	# Get mass for Uranium by symbol and atomic number - USING THE WORKING API
	mass_U_symbol = JenaAtomicCalculator.PeriodicTable.getData("mass", :U)
	mass_U_number = JenaAtomicCalculator.PeriodicTable.getData("mass", 92)
	
	md"""
	**Uranium mass:**
	- By symbol (:U): $(mass_U_symbol)
	- By atomic number (92): $(mass_U_number)
	"""
end

# ╔═╡ e5b163bc-3eec-4533-95a9-dc1c3fcf1561
md"""
### First ionization potentials
"""

# ╔═╡ 53979a3f-419d-4e39-9cec-ec43f3bfade1
begin
	ip_He = JenaAtomicCalculator.PeriodicTable.getData("1st IP", :He)
	ip_Ne = JenaAtomicCalculator.PeriodicTable.getData("1st IP", :Ne)
	
	md"""
	**First ionization potentials:**
	- Helium (He): $(ip_He) eV
	- Neon (Ne): $(ip_Ne) eV
	"""
end

# ╔═╡ 7c66d150-9670-4a09-a926-d5c80f78e4d3
md"""
### Polarizabilities
"""

# ╔═╡ cb151d51-610d-4c50-9661-75756d62987d
begin
	polar_He = JenaAtomicCalculator.PeriodicTable.getData("polarizibility", :He)
	polar_Ne = JenaAtomicCalculator.PeriodicTable.getData("polarizibility", :Ne)
	
	md"""
	**Polarizabilities:**
	- Helium (He): $(polar_He)
	- Neon (Ne): $(polar_Ne)
	"""
end

# ╔═╡ f1a4e563-f53c-4967-ac07-2fe785450611
md"""
### Ground configurations
"""

# ╔═╡ a1ac50e1-c409-4baf-ba5d-e13f99b91c26
begin
	config_He = JenaAtomicCalculator.PeriodicTable.getData("ground configuration", :He)
	config_Ne = JenaAtomicCalculator.PeriodicTable.getData("ground configuration", :Ne)
	
	md"""
	**Ground configurations:**
	- Helium (He): $(config_He)
	- Neon (Ne): $(config_Ne)
	"""
end

# ╔═╡ ad88be15-41d4-4623-9b4e-b5658976d0f3
md"""
## 2. Working with Symbols and Atomic Numbers
"""

# ╔═╡ fb475c4e-30cf-4574-8d62-a04a867827cb
begin
	# Julia symbols for elements
	element_symbols = [:He, :Ne, :Ar]
	
	# Get atomic numbers
	atomic_numbers = [JenaAtomicCalculator.PeriodicTable.getAtomicNumber(sym) for sym in element_symbols]
	
	md"""
	**Working with Symbol syntax:**
	- Julia symbols: $(element_symbols)
	- Atomic numbers: $(atomic_numbers)
	- Uranium atomic number (Z=92): $(JenaAtomicCalculator.PeriodicTable.getAtomicNumber(:U))
	"""
end

# ╔═╡ 98483bd8-a8a2-4dda-8d92-e1f1810036cc
md"""
## 3. Accessing Multiple Properties for Different Elements
"""

# ╔═╡ fe603003-b733-417b-b2b1-c4e15ca85d96
begin
	# Carbon properties
	mass_C = JenaAtomicCalculator.PeriodicTable.getData("mass", :C)
	ip_C = JenaAtomicCalculator.PeriodicTable.getData("1st IP", :C)
	config_C = JenaAtomicCalculator.PeriodicTable.getData("ground configuration", :C)
	
	md"""
	**Carbon (C) properties:**
	- Atomic mass: $(mass_C) u
	- First ionization potential: $(ip_C) eV
	- Ground configuration: $(config_C)
	"""
end

# ╔═╡ 83445781-cec0-45d3-bb0b-efcf297d3b49
begin
	# Sodium properties
	mass_Na = JenaAtomicCalculator.PeriodicTable.getData("mass", :Na)
	ip_Na = JenaAtomicCalculator.PeriodicTable.getData("1st IP", :Na)
	config_Na = JenaAtomicCalculator.PeriodicTable.getData("ground configuration", :Na)
	
	md"""
	**Sodium (Na) properties:**
	- Atomic mass: $(mass_Na) u
	- First ionization potential: $(ip_Na) eV
	- Ground configuration: $(config_Na)
	"""
end

# ╔═╡ 31cea1e7-361b-47da-ba2f-2835ae1e2a7d
md"""
## 4. Working with Multiple Elements
"""

# ╔═╡ 0365fa51-c199-4c1b-a264-bd9cb64d56b7
begin
	# Noble gases
	noble_gases = [:He, :Ne, :Ar, :Kr, :Xe, :Rn]
	
	# Get masses and ionization potentials
	masses_ng = [JenaAtomicCalculator.PeriodicTable.getData("mass", gas) for gas in noble_gases]
	ips_ng = [JenaAtomicCalculator.PeriodicTable.getData("1st IP", gas) for gas in noble_gases]
	configs_ng = [JenaAtomicCalculator.PeriodicTable.getData("ground configuration", gas) for gas in noble_gases]
	
	# Display as table
	println("Noble Gases Properties:")
	println("Element | Mass (u) | 1st IP (eV) | Configuration")
	println("--------|----------|-------------|----------------")
	for i in 1:length(noble_gases)
		println("$(rpad(noble_gases[i], 6)) | $(rpad(round(masses_ng[i], digits=4), 8)) | $(rpad(round(ips_ng[i], digits=3), 10)) | $(configs_ng[i])")
	end
end

# ╔═╡ 056c1b8c-16b9-43bd-8215-bd42a65c2d4d
md"""
## 5. First 10 Elements Overview
"""

# ╔═╡ ed541f54-6b25-4293-ab5b-765c7beb358c
begin
	# First 10 elements
	first_10_symbols = [:H, :He, :Li, :Be, :B, :C, :N, :O, :F, :Ne]
	
	# Get properties
	masses_10 = [JenaAtomicCalculator.PeriodicTable.getData("mass", sym) for sym in first_10_symbols]
	ips_10 = [JenaAtomicCalculator.PeriodicTable.getData("1st IP", sym) for sym in first_10_symbols]
	configs_10 = [JenaAtomicCalculator.PeriodicTable.getData("ground configuration", sym) for sym in first_10_symbols]
	Z_10 = [JenaAtomicCalculator.PeriodicTable.getAtomicNumber(sym) for sym in first_10_symbols]
	
	# Display as table
	println("First 10 Elements:")
	println("Z  | Symbol | Mass (u)    | 1st IP (eV) | Configuration")
	println("---|--------|------------|-------------|----------------")
	for i in 1:length(first_10_symbols)
		println("$(lpad(Z_10[i], 2)) | $(rpad(first_10_symbols[i], 6)) | $(rpad(round(masses_10[i], digits=4), 10)) | $(rpad(round(ips_10[i], digits=3), 10)) | $(configs_10[i])")
	end
end

# ╔═╡ 051962f8-4853-413b-8b27-ea03a338ca7b
md"""
## 6. Semiempirical Estimates
"""

# ╔═╡ d684d182-6fcb-40db-8421-e0707aeb76d7
begin
	# Binding energies of the 1s electrons, tabulated by Williams et al. (2000)
	theme  = JenaAtomicCalculator.Basics.EstimateBindingEnergyWilliams2000()
	sh_1s  = JenaAtomicCalculator.Subshell("1s_1/2")
	[(symbol, round(27.2114 * JenaAtomicCalculator.Semiempirical.estimate(theme, Z, sh_1s), digits=1))
	                                              for (symbol, Z) in [(:Ne, 10), (:Ar, 18), (:Kr, 36)]]
end

# ╔═╡ 2db007e6-7ef3-4430-b12b-d4f26891b8a4
md"""
## 7. Interactive Element Explorer
"""

# ╔═╡ 9d932e5c-00a9-4924-b90a-0d6f26341cba
# Change this to explore different elements (use Julia Symbol syntax)
element_to_explore = :Fe

# ╔═╡ 98ed57e2-e43d-4742-b56f-d8a08d343bf0
begin
	try
		Z_el = JenaAtomicCalculator.PeriodicTable.getAtomicNumber(element_to_explore)
		mass_el = JenaAtomicCalculator.PeriodicTable.getData("mass", element_to_explore)
		ip_el = JenaAtomicCalculator.PeriodicTable.getData("1st IP", element_to_explore)
		config_el = JenaAtomicCalculator.PeriodicTable.getData("ground configuration", element_to_explore)
		
		md"""
		**Properties for $(element_to_explore):**
		- Atomic number Z: $(Z_el)
		- Atomic mass: $(mass_el) u
		- First ionization potential: $(ip_el) eV
		- Ground configuration: $(config_el)
		"""
	catch e
		md"""
		**Error:** Could not find data for element $(element_to_explore)
		Please try a valid element symbol like :H, :He, :Li, :Fe, :U, etc.
		"""
	end
end

# ╔═╡ f7da0574-0d7a-41d5-bf7c-2be57bba47ec
md"""
## 8. Available Data Properties
"""

# ╔═╡ caac227d-e2b6-5ccc-81b0-ced994f0918a
begin
	# Further data of an element; a value of -1.0 means that no value is available
	keys_all = ["mass", "density", "1st IP", "atomic radius", "polarizibility", "chemical hardness"]
	[(key, JenaAtomicCalculator.PeriodicTable.getData(key, :Fe))  for key in keys_all]
end

# ╔═╡ Cell order:
# ╟─79374db5-1fbd-4499-b8d9-c7b840bdee52
# ╟─8d491602-2e68-4ce9-b949-859f91cfee9d
# ╠═fd4ef417-311f-43aa-a601-bf8a9d66b890
# ╟─956d7bd6-d59f-4daa-88b6-9b8879918d79
# ╠═b0f8586c-db7e-4872-b4e3-ff6beafb4c6c
# ╠═4c2b4d2a-4b34-4f6a-9690-6efc9f2d3fea
# ╟─759da271-0adf-4ae7-9642-8620c4c34690
# ╠═d5e827cf-ca43-4b6a-ad79-a1128e8dd187
# ╟─469176ba-343e-462e-bf0c-892471c7e8e6
# ╠═a460393c-4c10-473d-9c27-0e5d032e2f58
# ╠═69d47003-77b1-4e29-a29b-044d4067cc2f
# ╠═708cc914-dedd-462e-b2af-73543573ff54
# ╠═e5b163bc-3eec-4533-95a9-dc1c3fcf1561
# ╠═53979a3f-419d-4e39-9cec-ec43f3bfade1
# ╠═7c66d150-9670-4a09-a926-d5c80f78e4d3
# ╠═cb151d51-610d-4c50-9661-75756d62987d
# ╠═f1a4e563-f53c-4967-ac07-2fe785450611
# ╠═a1ac50e1-c409-4baf-ba5d-e13f99b91c26
# ╠═ad88be15-41d4-4623-9b4e-b5658976d0f3
# ╠═fb475c4e-30cf-4574-8d62-a04a867827cb
# ╠═98483bd8-a8a2-4dda-8d92-e1f1810036cc
# ╠═fe603003-b733-417b-b2b1-c4e15ca85d96
# ╠═83445781-cec0-45d3-bb0b-efcf297d3b49
# ╠═31cea1e7-361b-47da-ba2f-2835ae1e2a7d
# ╠═0365fa51-c199-4c1b-a264-bd9cb64d56b7
# ╠═056c1b8c-16b9-43bd-8215-bd42a65c2d4d
# ╠═ed541f54-6b25-4293-ab5b-765c7beb358c
# ╠═051962f8-4853-413b-8b27-ea03a338ca7b
# ╠═d684d182-6fcb-40db-8421-e0707aeb76d7
# ╠═2db007e6-7ef3-4430-b12b-d4f26891b8a4
# ╠═9d932e5c-00a9-4924-b90a-0d6f26341cba
# ╠═98ed57e2-e43d-4742-b56f-d8a08d343bf0
# ╠═f7da0574-0d7a-41d5-bf7c-2be57bba47ec
# ╠═caac227d-e2b6-5ccc-81b0-ced994f0918a
