# probe-pseudostateFamilyNormalization.jl
#
# Priority item 4: `PhotoIonizationPseudostates` divides by the wrong density of states once kappas are
# pooled, so `sigma = dipoleStrength / localSpacing` alternates by ~5000x between adjacent sticks and
# `crossSectionAt` interpolates straight across the gap.
#
# This probe exercises the two changed sites DIRECTLY -- the stick-state spacing and `crossSectionAt` --
# on SYNTHETIC spectra, so it needs no SCF, runs in seconds, and cannot be contaminated by whatever else
# is running on the machine. It is the baseline instrument for the fix: run it before the change, keep the
# output, run it after.
#
# THREE CASES, and the first is the one that must NOT move:
#
#   (1) SINGLE KAPPA -- one family. The fix must reduce EXACTLY to the present behaviour here, because a
#       one-kappa spectrum is the case `example-Dz.jl` branch a validates against the exact Stobbe cross
#       section (`Last successful: 05-Nov-2026`). Any change in case 1 is a regression, not an improvement.
#
#   (2) TWO KAPPAS, bright + non-relativistic null partner, as measured on He 1s^2 -> 2s2p ^1P^o: each
#       ladder rung returns a pair whose dipole strengths differ by ~5000x. The pooled spacing is half the
#       per-channel spacing, so the present code both halves the divisor AND samples the null member.
#
#   (3) TWO KAPPAS with a SMOOTH underlying cross section of known value, so the probe can state the
#       absolute error rather than only the smoothness. sigma(E) = A/E^3 (hydrogenic above threshold).
#
# WHAT THIS PROBE CANNOT SEE, stated because a detector owes the sentence: it tests the NORMALIZATION and
# the interpolation only. It says nothing about whether the eigenvectors themselves are right, nor about
# the mesh dependence of item 5 -- which is measured on a real run, not here. A clean run of this probe is
# therefore necessary and not sufficient.

using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf, LinearAlgebra

const PIP = JenaAtomicCalculator.PhotoIonizationPseudostates


"""
`makeSpectrum(kappas, energies, strengths, weights)`
    ... builds a synthetic PIP.Spectrum whose stick states carry the given energies, dipole strengths and
        per-kappa weights, with the module's own spacing convention applied over the POOLED, energy-sorted
        list -- i.e. exactly what `computeSpectrum` does today. A spectrum::PIP.Spectrum is returned.
"""
function makeSpectrum(kappas::Array{Int64,1}, energies::Array{Float64,1}, strengths::Array{Float64,1},
                      weights::Array{Dict{Int64,Float64},1})
    perm = sortperm(energies)
    es = energies[perm];   ss = strengths[perm];   ws = weights[perm];   n = length(es)
    # the module's OWN assignment and spacing, so that this probe exercises the shipped code rather than a
    # reimplementation of it. Before the item-4 fix these two calls did not exist and the spacing was taken
    # over the pooled list here; with a single kappa the two are identical, which is case 1's whole point.
    fam = [ PIP.channelFamilyOf(ws[k], kappas)  for k = 1:n ]
    sp  = PIP.familySpacings(es, fam)
    states = PIP.StickState[]
    for  k = 1:n
        push!( states, PIP.StickState(es[k], JAC.EmProperty(ss[k], ss[k]), sp[k], 0.0, ws[k], fam[k]) )
    end

    return( PIP.Spectrum( LevelSymmetry(AngularJ64(1), Basics.minus), kappas, Level(), Level(), states ) )
end


"""
`sawtooth(spectrum)`
    ... measures how badly sigma alternates between ADJACENT sticks: the median and the worst ratio
        max/min over every neighbouring pair. On a smooth background both should be close to 1. A tuple
        (median, worst) is returned.
"""
function sawtooth(spectrum::PIP.Spectrum; withinFamily::Bool=false)
    rat = Float64[]
    groups = withinFamily ? [ filter(st -> st.channelKappa == f, spectrum.states)
                              for f in unique(st.channelKappa for st in spectrum.states) ] : [spectrum.states]
    for  g  in  groups
        sig = [ st.dipoleStrength.Coulomb / st.localSpacing  for st in g ]
        for  k = 1:length(sig)-1
            a, b = sig[k], sig[k+1]
            (a > 0.0 && b > 0.0)   &&   push!( rat, max(a,b)/min(a,b) )
        end
    end
    length(rat) == 0   &&   return( (NaN, NaN) )
    sorted = sort(rat)

    return( (sorted[cld(length(sorted),2)], sorted[end]) )
end


println("\n", "="^104)
println("  PROBE: pseudostate family normalization -- priority item 4")
println("="^104)

# ---------------------------------------------------------------------------------------------------------
# CASE 1 -- SINGLE KAPPA.  Hydrogenic sigma = A/E^3 sampled on an even ladder; one family, nothing to split.
# ---------------------------------------------------------------------------------------------------------
A      = 2.0
spc1   = 0.010                                       # per-channel spacing [a.u.]
en1    = collect(0.50:spc1:0.70)
str1   = [ A/e^3 * spc1  for e in en1 ]              # strength = sigma * spacing, so sigma comes back exactly
w1     = [ Dict{Int64,Float64}(-2 => 1.0)  for _ in en1 ]
sp1    = makeSpectrum([-2], en1, str1, w1)

println("\nCASE 1 -- SINGLE KAPPA, ", length(en1), " sticks, spacing ", spc1, ", exact sigma = A/E^3 with A = ", A)
med, wrst = sawtooth(sp1)
@printf("  neighbour sigma ratio: median %8.4f   worst %8.4f   (both ~1 means smooth)\n", med, wrst)
println("  crossSectionAt against the exact value:")
for  om  in  [0.5250, 0.5500, 0.6125, 0.6500]
    got = PIP.crossSectionAt(sp1, om).Coulomb;   want = A/om^3
    @printf("    omega %6.4f   got %12.6f   exact %12.6f   dev %+8.3f %%\n", om, got, want, 100*(got/want - 1))
end

# ---------------------------------------------------------------------------------------------------------
# CASE 2 -- TWO KAPPAS, bright + non-relativistic null partner, as measured on He.
#   Each rung of the ladder returns two eigenstates at nearly the same energy.  The BRIGHT one carries the
#   statistical weights (1/3, 2/3) for (p1/2, p3/2); the NULL combination carries them swapped, and its
#   dipole strength is ~5000x smaller (the remainder is relativistic residue).
# ---------------------------------------------------------------------------------------------------------
split  = 0.0004                                      # the pair's own splitting [a.u.], ~ 10 meV
en2 = Float64[];   str2 = Float64[];   w2 = Dict{Int64,Float64}[]
for  e  in  en1
    push!(en2, e);            push!(str2, A/e^3 * spc1);          push!(w2, Dict(1 => 1/3, -2 => 2/3))
    push!(en2, e + split);    push!(str2, A/e^3 * spc1 / 5000);   push!(w2, Dict(1 => 2/3, -2 => 1/3))
end
sp2 = makeSpectrum([1, -2], en2, str2, w2)

println("\nCASE 2 -- TWO KAPPAS POOLED, ", length(en2), " sticks (", length(en1), " bright + ", length(en1),
        " null), pair splitting ", split)
med, wrst = sawtooth(sp2)
@printf("  POOLED neighbour sigma ratio: median %10.1f   worst %10.1f   (item 4's symptom; the dark states are\n", med, wrst)
println("                                                                      real eigenstates, so this does NOT move)")
med, wrst = sawtooth(sp2, withinFamily=true)
@printf("  WITHIN-FAMILY  sigma ratio: median %10.4f   worst %10.4f   (the quantity that must be ~1)\n", med, wrst)
println("  crossSectionAt against the exact value:")
for  om  in  [0.5250, 0.5500, 0.6125, 0.6500]
    got = PIP.crossSectionAt(sp2, om).Coulomb;   want = A/om^3
    @printf("    omega %6.4f   got %12.6f   exact %12.6f   dev %+10.3f %%\n", om, got, want, 100*(got/want - 1))
end

# ---------------------------------------------------------------------------------------------------------
# CASE 3 -- TWO GENUINE CHANNELS, both bright, carrying 1/3 and 2/3 of the same smooth cross section.
#   This is the case a per-family normalization must get right WITHOUT a bright/dark asymmetry to lean on:
#   the two families interleave, each at its own spacing, and their contributions must ADD to the total.
# ---------------------------------------------------------------------------------------------------------
en3 = Float64[];   str3 = Float64[];   w3 = Dict{Int64,Float64}[]
for  e  in  en1
    e2 = e + spc1/2
    push!(en3, e);   push!(str3, (1/3) * A/e^3  * spc1);   push!(w3, Dict(1 => 0.9, -2 => 0.1))
    push!(en3, e2);  push!(str3, (2/3) * A/e2^3 * spc1);   push!(w3, Dict(1 => 0.1, -2 => 0.9))
end
sp3 = makeSpectrum([1, -2], en3, str3, w3)

println("\nCASE 3 -- TWO GENUINE CHANNELS, both bright, 1/3 + 2/3 of the same smooth sigma, interleaved")
med, wrst = sawtooth(sp3)
@printf("  POOLED neighbour sigma ratio: median %10.4f   worst %10.4f   (2.0 = the two channels' own shares)\n", med, wrst)
med, wrst = sawtooth(sp3, withinFamily=true)
@printf("  WITHIN-FAMILY  sigma ratio: median %10.4f   worst %10.4f\n", med, wrst)
println("  crossSectionAt against the exact value:")
for  om  in  [0.5250, 0.5500, 0.6125, 0.6500]
    got = PIP.crossSectionAt(sp3, om).Coulomb;   want = A/om^3
    @printf("    omega %6.4f   got %12.6f   exact %12.6f   dev %+10.3f %%\n", om, got, want, 100*(got/want - 1))
end

println("\n", "="^104, "\n")
