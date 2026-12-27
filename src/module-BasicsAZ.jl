
"""
`module  JAC.BasicsAZ`  
 	   ... a submodel of JAC that contains methods from the Basics module but with reference to many other modules.
"""
module BasicsAZ

# ..ResultKeys exports NOTHING, deliberately, so this brings in the module name alone and cannot shadow
# ManyElectron.Multiplet or Radial.Grid -- see the docstring of module-ResultKeys.jl. ..InteractionStrengthQED
# is likewise not exported from JenaAtomicCalculator (module-Hamiltonian.jl needs the same explicit import,
# for the same reason), so Basics.compute(::CImatrixWithSymmetryJP, ...) raised UndefVarError on its qedLocal
# call whenever qedModel != NoneQed() was actually requested -- found 03-Dec-2026, never reached before then.
using  Dates, Printf,  LinearAlgebra, GaussQuadrature, JenaAtomicCalculator, ..Basics, ..InteractionStrengthQED, ..TableStrings, ..ResultKeys
       # using JenaAtomicCalculator ... since otherwise almost all other modules must be included explicitly



include("module-BasicsAZ-inc-AG.jl")
include("module-BasicsAZ-inc-compute.jl")
include("module-BasicsAZ-inc-configurations.jl")
include("module-BasicsAZ-inc-generate.jl")
include("module-BasicsAZ-inc-HP.jl")
include("module-BasicsAZ-inc-perform.jl")
include("module-BasicsAZ-inc-QZ.jl")

end # module
