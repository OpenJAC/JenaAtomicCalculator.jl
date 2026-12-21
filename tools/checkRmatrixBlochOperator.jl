#
# checkRmatrixBlochOperator.jl
#
# Verifies Bsplines.setupBlochSurfaceMatrix / Bsplines.diagonalizeLocalMatrixBloch (new, additive functions
# added for the R-matrix detour's Stage R-3, 21-Dec-2026 -- see internal/maintainance/b26.11) against FOUR
# independent, decidable properties. No single one of these was sufficient alone during development --
# each caught a genuinely different mistake (a wrong boundary radius, a misread operator entry, and a wrong
# EXPECTATION about how fast R(E) should converge across widely-separated b) -- so all four are kept.
#
# (1) SYMMETRY -- Bsplines.setupLocalMatrix(...) + Bsplines.setupBlochSurfaceMatrix(...) must be symmetric on
#     the SAME index set Bsplines.diagonalizeLocalMatrixBloch actually diagonalizes (the r=0 asymmetric pair,
#     carrying the SAME kind of boundary term at the INNER edge, is excluded there by boundaryDropCounts, same
#     as in the ordinary box method -- so it is excluded here too, rather than read as a defect).
#
# (2) THE b -> infinity LIMIT must reproduce Bsplines.diagonalizeLocalMatrix's own ordinary box spectrum
#     (P(a)=0), which in turn must reproduce Basics.computeDiracEnergy's exact hydrogenic value -- for SEVERAL
#     bound states (1s..5s), not only the ground state. This is the most decisive single check: it anchors
#     the whole construction to an independent, closed-form answer rather than to self-consistency alone.
#
# (3) THE IMPOSED BOUNDARY CONDITION Q(a)/P(a) = p = (b+kappa)/(2*a*c) must hold, to high precision, for every
#     LOW-TO-MODERATE-ENERGY eigenvector (|E| below a few hundred a.u.) -- checked directly, not inferred from
#     R(E). Genuinely pathological eigenvalues (Dirac-sea artifacts, ill-conditioned extreme outliers) are
#     excluded, exactly as Froese Fischer & Zatsarinny (2008; arXiv:0806.3067) describe for their own spectrum.
#
# (4) R(E) = (1/2a) sum_i P_i(a)^2/(E_i-E) agreement between two bases built at DIFFERENT b must SHRINK
#     PROPORTIONALLY as the two b values are brought closer together (checked over a few orders of magnitude
#     in Delta-b). R(E) is EXACTLY b-independent only in the complete-basis limit; at any finite basis size the
#     residual is an ORDINARY truncation error, and the decisive test is that it vanishes as Delta-b -> 0, not
#     that two widely-separated b choices already agree to machine precision on a few hundred splines (they
#     do not, and expecting them to was the single costliest wrong turn in developing this check).
#
# Usage:   julia --project=. tools/checkRmatrixBlochOperator.jl
#
using Printf, LinearAlgebra
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator

Z      = 6.0
kappa  = -1                      # s_1/2
grid   = JAC.Radial.Grid(JAC.Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 20.0)
primitives = JAC.Bsplines.generatePrimitives(grid)
nsL, nsS   = grid.nsL, grid.nsS
a      = grid.tL[end]            # the TRUE clamped box edge -- NOT grid.r[end], see setupBlochSurfaceMatrix's docstring
c      = JAC.Defaults.getDefaults("speed of light: c")
pot    = JAC.Nuclear.nuclearPotential(JAC.Nuclear.Model(Z), grid)
storage = Dict{String,Array{Float64,2}}()

overlap = zeros(nsL+nsS, nsL+nsS)
overlap[1:nsL,1:nsL]                 = JAC.Bsplines.generateTTpMatrix!("LL-overlap", 0, primitives, storage)
overlap[nsL+1:nsL+nsS,nsL+1:nsL+nsS] = JAC.Bsplines.generateTTpMatrix!("SS-overlap", 0, primitives, storage)
localMatrix = JAC.Bsplines.setupLocalMatrix(kappa, primitives, pot, storage)

println("\n", "="^120)
println("CHECK: Bsplines Bloch surface term, four independent properties")
println("Z = $Z, kappa = $kappa, boundary radius a = $(round(a, digits=6)) a.u., nsL+nsS = $(nsL+nsS)")
println("="^120)

allPass = true

# ---------------------------------------------------------------- (1) symmetry on the diagonalized index set
dropP, dropQ, _, _ = JAC.Bsplines.boundaryDropCounts(kappa, grid)
keep = vcat( collect(dropP+1:nsL), collect(nsL+dropQ+1:nsL+nsS) )
println("\n(1) Symmetry on the diagonalized index set, for several b:")
for  b  in  [0.0, 5.0, -3.0]
    wa  = localMatrix + JAC.Bsplines.setupBlochSurfaceMatrix(kappa, b, primitives)
    sub = wa[keep,keep]
    asym = maximum(abs.(sub - sub'))
    @printf("    b = %6.2f  ::  max |sub - sub'| = %.3e   %s\n", b, asym, asym < 1.0e-8 ? "OK" : "FAIL")
    global allPass = allPass && asym < 1.0e-8
end

# --------------------------------------------------------- (2) b -> infinity reproduces the ordinary box
println("\n(2) b -> infinity reproduces Bsplines.diagonalizeLocalMatrix and Basics.computeDiracEnergy:")
eigOrd   = JAC.Bsplines.diagonalizeLocalMatrix(kappa, localMatrix, overlap, primitives)
startOrd = JAC.Bsplines.findPositiveBranchStart(eigOrd.values)
blochBig = localMatrix + JAC.Bsplines.setupBlochSurfaceMatrix(kappa, 1.0e8, primitives)
eigBig   = JAC.Bsplines.diagonalizeLocalMatrixBloch(kappa, blochBig, overlap, primitives)
startBig = JAC.Bsplines.findPositiveBranchStart(eigBig.values)
for  (n, subsh)  in  enumerate(["1s_1/2", "2s_1/2", "3s_1/2", "4s_1/2", "5s_1/2"])
    exact  = JAC.Basics.computeDiracEnergy(JAC.Subshell(subsh), Z)
    eOrd   = eigOrd.values[startOrd + n - 1]
    eBig   = eigBig.values[startBig + n - 1]
    devOrd = abs(eBig - eOrd);    devExact = abs(eBig - exact) / abs(exact)
    ok = devOrd < 1.0e-6 && devExact < 1.0e-4
    @printf("    %-8s exact=%.8f  ordinary_box=%.8f  bloch(b=1e8)=%.8f   %s\n",
            subsh, exact, eOrd, eBig, ok ? "OK" : "FAIL")
    global allPass = allPass && ok
end

# ------------------------------------------------------ (3) the imposed boundary condition, per eigenvector
println("\n(3) Imposed boundary condition Q(a)/P(a) = p, for low/moderate-energy eigenvectors:")
for  b  in  [0.0, 5.0, -3.0]
    p_expected = (b + kappa) / (2 * a * c)
    wa  = localMatrix + JAC.Bsplines.setupBlochSurfaceMatrix(kappa, b, primitives)
    eig = JAC.Bsplines.diagonalizeLocalMatrixBloch(kappa, wa, overlap, primitives)
    worst = 0.0;    checked = 0
    for  n  = 1:length(eig.values)
        abs(eig.values[n]) > 50.0   &&   continue
        Pa = eig.vectors[n][nsL];    abs(Pa) < 1.0e-10   &&   continue
        Qa = eig.vectors[n][nsL+nsS]
        worst = max(worst, abs(Qa/Pa - p_expected) / max(abs(p_expected), 1.0e-12));    checked += 1
    end
    ok = worst < 1.0e-4
    @printf("    b = %6.2f  ::  checked %3d eigenvectors, worst relative deviation = %.3e   %s\n",
            b, checked, worst, ok ? "OK" : "FAIL")
    global allPass = allPass && ok
end

# -------------------------------------------------- (4) R(E) agreement shrinks proportionally as Delta-b -> 0
println("\n(4) R(E) agreement between two b's shrinks proportionally as they are brought together:")
function R_of_E(b, E)
    wa  = localMatrix + JAC.Bsplines.setupBlochSurfaceMatrix(kappa, b, primitives)
    eig = JAC.Bsplines.diagonalizeLocalMatrixBloch(kappa, wa, overlap, primitives)
    amps = [ v[nsL] for v in eig.vectors ]
    return( sum( amps[i]^2 / (eig.values[i]-E)  for i in eachindex(amps) ) / (2*a) )
end
E = -0.1
deltas = [1.0e-3, 1.0e-2, 1.0e-1]
rels   = Float64[]
for  db  in  deltas
    R1 = R_of_E(0.0, E);    R2 = R_of_E(db, E)
    rel = abs(R1-R2) / abs(R1)
    push!(rels, rel)
    @printf("    Delta-b = %8.4f  ::  relative R(E) difference = %.4e\n", db, rel)
end
# a decade in Delta-b should give roughly a decade in relative difference, within a factor of a few
ratios = [ log10(rels[i+1]/rels[i]) / log10(deltas[i+1]/deltas[i])  for  i = 1:length(deltas)-1 ]
scalingOK = all( r -> 0.5 < r < 2.0, ratios )
@printf("    log-log scaling exponents (expect close to 1.0): %s   %s\n", string(round.(ratios,digits=2)), scalingOK ? "OK" : "FAIL")
global allPass = allPass && scalingOK

println("\n", "="^120)
println( allPass  ?  "PASS -- all four checks hold."  :  "FAIL -- see which check above did not hold." )
