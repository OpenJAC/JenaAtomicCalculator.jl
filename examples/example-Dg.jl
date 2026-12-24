println("Dg) RETIRED -- the RayleighCompton module was removed; Rayleigh, Raman and RIXS live in example-Pb.jl and example-Pc.jl.")

# RETIRED 24-Dec-2026, on the maintainer's decision; the letter is not reused.
#
# This file drove the module RayleighCompton for elastic scattering on B-like neon. The branch never gave a result: the sum over the
# intermediate levels ran for the first level only, so that a second-order amplitude was reduced to its first term.
#
# WHERE TO LOOK INSTEAD. PhotonScattering computes total and angle-differential cross sections for Rayleigh, Raman and resonant inelastic
# scattering (RIXS); its second-order amplitudes come from KramersHeisenberg. See examples/example-Pb.jl for Rayleigh and Raman scattering,
# example-Pc.jl for RIXS and example-Pd.jl for the form-factor approximation, including Compton scattering. A Green expansion can still be
# given for the intermediate levels: PhotonScattering.Settings(...; gMultiplet = channels::Array{AtomicState.GreenChannel,1}).
