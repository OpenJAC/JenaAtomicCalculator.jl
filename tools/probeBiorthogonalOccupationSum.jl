#
#  [BIO-OCCUPATION-SUM]  item 32: a `BiOrthogonal`-transformed level's mean subshell occupations sum to
#  3.996873 instead of 4.  Which of the item's two candidate causes is it -- and is it a defect at all?
#
#  THE ALGEBRA SETTLES MOST OF IT BEFORE ANY MEASUREMENT, which is why this probe is small.
#  `Basics.computeMeanSubshellOccupation(sh, [lvl])` is, at `module-BasicsAZ-inc-compute.jl:246`,
#
#        q(sh)  =  sum_i |mc_i|^2 * occupation_i(sh)
#
#  so summing it over EVERY subshell gives
#
#        sum_sh q(sh)  =  sum_i |mc_i|^2 * ( sum_sh occupation_i(sh) )  =  N * sum_i |mc_i|^2
#
#  because every CSF of the basis carries exactly N electrons.  **So the occupation sum equals N if and only
#  if the CI vector is self-normalised**, and the reported 3.996873 PINS `sum |mc|^2 = 3.996873/4 =
#  0.99921825`.  That is a falsifiable prediction and this probe's first job is to check it.
#
#  AND IT KILLS THE ITEM'S CANDIDATE (b) BY INSPECTION, with nothing to run.  (b) supposed that
#  `computeMeanSubshellOccupation`'s reduction "may implicitly assume the left set is self-orthonormal among
#  its own members".  The formula above touches NO ORBITAL AT ALL -- only `mc` and the INTEGER occupations of
#  the CSFs -- so no property of the orbital sets, self-orthonormality included, can reach it.  (b) cannot be
#  the cause of this symptom.  The left set's self-overlap is measured below anyway, to document that it is
#  indeed far from the identity AND that this is irrelevant to the symptom;  those are different claims and
#  the item conflated them.
#
#  SO THE QUESTION IS CANDIDATE (a), AND THE STRUCTURE PREDICTS IT.  The CI vectors are counter-rotated by
#  `M = exp(-Ghat)` with `Ghat` assembled from `G = log(C)` (`generateCounterRotatingCiMatrices`), and an
#  exponential is ORTHOGONAL exactly when its exponent is ANTISYMMETRIC.  For a PURE ROTATION C is orthogonal,
#  `log(C)` is antisymmetric, `M` is orthogonal and `sum |mc|^2` is preserved -- which is the one case a guard
#  cannot fail on, the very pattern item 29 named for the norm defect.  But JAC's symmetric (Loewdin) split
#  makes `Cleft = U Sigma^(-1/2) U'`, which is SYMMETRIC, so `log(Cleft)` is symmetric, `M` is symmetric
#  POSITIVE DEFINITE rather than orthogonal, and the CI norm is RESCALED.
#
#  **WHICH POINTS AT THE REAL ANSWER: `sum |mc|^2 = 1` IS NOT AN INVARIANT OF A BIORTHOGONAL PAIR AND IS NOT
#  SUPPOSED TO BE.** In a biorthogonal representation the left and right vectors are not separately
#  normalised;  what is preserved is the AMPLITUDE `<left| O |right>`, and that was measured on 07-Dec-2026
#  to be invariant even under a further arbitrary within-kappa transformation (1e-11 unweighted, 1e-15
#  weighted, `tools/probeBiorthogonalSplitInvariance.jl`).  So nothing is lost by the transform;  the
#  `sum_i |mc_i|^2 * occ_i` reduction is simply the WRONG FORMULA for such a level, and it returns 3.996873
#  silently rather than saying so.  On that reading the defect is in the CONSUMER, not in `BiOrthogonal`.
#
#  WHAT THIS PROBE WOULD MISS.  It measures ONE case (Be-like C, item 30/32's own) and the SAME-N bound-bound
#  pairing.  A `ContinuumJunction` (N against N-1) pair is NOT exercised, and there the left and right bases
#  have different electron counts, so the identity above (`sum_sh occ_i = N`) needs restating before the
#  conclusion carries.  It also cannot tell whether any shipped consumer actually reads a mean occupation off
#  a transformed level -- that is a grep of `src/`, reported separately below, not a measurement.
#
#  **THE FIX LANDED 08-Dec-2026, SO THIS FILE IS NOW A REGRESSION TEST AND ITS TABLES READ DIFFERENTLY.**
#  `Basics.computeMeanSubshellOccupation(sh, levels)` now divides each level's contribution by that level's own
#  `sum |mc|^2`, gated by `NORM_RENORMALISE_TOL` exactly as the orbital-norm rescaling beside it is, so an
#  ordinary level is bit-identical and a transformed one is restored.  What the tables show now:
#
#      occupation sum      4.000000 on ALL FOUR levels (was 3.996873 / 3.995902 on the transformed two)
#      sum |mc|^2          UNCHANGED at 0.99921834 / 0.99897541 -- the transform itself is untouched, and
#                          should be: that rescaling is what makes the pair biorthogonal
#      N * sum|mc|^2       still 3.996873 / 3.995902, i.e. what the sum WOULD be without the fix
#      sum - N*sum|mc|^2   now +3.13e-03 / +4.10e-03, which IS the correction, not a defect
#      integrated charge   4.000000 with shortfall 0.00e+00 / 1.78e-15 (was -3.13e-03 / -4.10e-03)
#
#  So a FUTURE run showing 3.996873 again means the fix has been lost.  Read the identity rows that way round.
#
#  RUN:  julia --project=. tools/probeBiorthogonalOccupationSum.jl
#
using JenaAtomicCalculator, Printf, LinearAlgebra
const JAC = JenaAtomicCalculator

#  TWO CASES, because the identity the fix rests on is NOT obviously the same in both.
#
#    `BoundStatePair`      -- item 32's own case.  Both sides carry N = 4 electrons.
#    `ContinuumJunction`   -- the pairing `AutoIonization`/`PhotoIonization` actually use at
#                             `calcBiorthogonal = true`, and therefore THE PATH THE FIX WAS MOTIVATED BY.
#                             Here the two bases hold DIFFERENT electron counts (4 against 3), so
#                             `sum_sh occupation_i(sh) = N` has to be read per level with that level's OWN N
#                             -- which is why verifying the fix here is not a formality.  It also exercises
#                             the ONE-SIDED KAPPA path: the initial basis carries 2p, the final does not.
#
#  `kind` is a LABEL and nothing else -- `computeTransformation`'s own docstring says it "is not otherwise
#  used inside this function" -- so what differs between the two cases is the physics handed in, not a code
#  branch, which is exactly why the second case has to be built rather than argued from the first.
const CASES = [
 (label = "BoundStatePair -- Be-like C, 4e vs 4e", kind = BiOrthogonal.BoundStatePair(),
  confsA = ["1s^2 2s^2", "1s^2 2p^2", "2s^2 2p^2", "1s^1 2s^1 2p^2"],
  symA   = [LevelSymmetry(AngularJ64(0), Basics.plus)],
  confsB = ["1s^2 2s^1 2p^1", "1s^1 2s^2 2p^1", "1s^1 2p^3", "2s^1 2p^3"],
  symB   = [LevelSymmetry(AngularJ64(1), Basics.minus)], left = :B),

 (label = "ContinuumJunction -- C K-hole Auger, 4e vs 3e", kind = BiOrthogonal.ContinuumJunction(),
  confsA = ["1s^1 2s^2 2p^1"],
  symA   = [LevelSymmetry(AngularJ64(1), Basics.minus)],
  confsB = ["1s^2 2s^1"],
  symB   = [LevelSymmetry(AngularJ64(1//2), Basics.plus)], left = :A)  ]


"""
`occupationSum(lvl::Level)`
    ... sums `Basics.computeMeanSubshellOccupation` over every subshell of the level's own basis, which is the
        quantity item 32 reports as 3.996873 instead of 4. A tuple tpl(sum::Float64, mcNorm::Float64) is
        returned, the second entry being `sum |mc|^2`, so that the predicted identity sum = N * mcNorm can be
        checked on the same level rather than argued about.
"""
function occupationSum(lvl::Level)
    q = 0.0
    for  sh  in  lvl.basis.subshells
        q += Basics.computeMeanSubshellOccupation(sh, [lvl])
    end
    mcNorm = sum( abs(c)^2 for c in lvl.mc )

    return( q, mcNorm )
end


"""
`selfOverlapDefect(basis::Basis, grid::Radial.Grid)`
    ... measures how far one orbital set is from being orthonormal AMONG ITS OWN MEMBERS, as the worst
        `|<a|b> - delta_ab|` over the pairs of equal kappa. This is the quantity item 32's candidate (b)
        names; it is measured here to document that it is large AND that it cannot reach the symptom, which
        are two different statements. A tuple tpl(worst::Float64, where::String) is returned.
"""
function selfOverlapDefect(basis::Basis, grid::Radial.Grid)
    worst = 0.0;    where = "-"
    shells = [sh for sh in basis.subshells if haskey(basis.orbitals, sh)]
    for  a  in  shells,  b  in  shells
        a.kappa == b.kappa  ||  continue
        s = JAC.RadialIntegrals.overlap(basis.orbitals[a], basis.orbitals[b], grid)
        d = abs( s - (a == b ? 1.0 : 0.0) )
        d > worst  &&  (worst = d;   where = string(a) * "|" * string(b))
    end

    return( worst, where )
end


function runCase(c::NamedTuple)
    @printf("\n%s\n  CASE: %s\n", "#"^104, c.label)
    @printf("  production pairing (initial LEFT, final RIGHT), as `AutoIonization`/`PhotoEmission` call it\n\n")

    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 20.0)
    nm   = Nuclear.Model(6.0)
    asf(syms) = AsfSettings(AsfSettings(); scField = Basics.DFSField(), accuracyScf = 1.0e-10,
                    levelSelectionCI = LevelSelection(true; symmetries = syms))
    (mA, mB) = redirect_stdout(devnull) do
        (SelfConsistent.performSCF(Configuration.(c.confsA), nm, grid, asf(c.symA); printout=false),
         SelfConsistent.performSCF(Configuration.(c.confsB), nm, grid, asf(c.symB); printout=false))
    end
    #  WHICH MULTIPLET IS THE INITIAL ONE IS A PROPERTY OF THE CASE, NOT AN A/B CONVENTION, and writing it as
    #  one was a trap this file briefly contained.  `PhotoEmission` emits DOWNWARD, so its initial state is the
    #  UPPER one (`left = :B` here);  `AutoIonization` decays an N-electron hole state to an (N-1)-electron
    #  ion, so its initial state is the 4-electron configuration (`left = :A`).  Both callers then pass
    #  INITIAL as LEFT.  Getting this backwards puts the admixture on the wrong multiplet and, on this probe,
    #  would compare a 3-electron level against a 4-electron count.
    (mLeft, mRight) = c.left == :B ? (mB, mA) : (mA, mB)
    (nLeft, nRight) = redirect_stdout(devnull) do
        BiOrthogonal.computeTransformation(c.kind, mLeft, mRight, grid)
    end

    #  THE IDENTITY, CHECKED ON FOUR LEVELS: the two untransformed controls and the two transformed ones.
    @printf("  %-34s %8s %12s %14s %14s %12s\n",
            "level", "N", "occ. sum", "sum |mc|^2", "N*sum|mc|^2", "sum - N*..")
    @printf("  %s\n", "-"^100)
    for  (lab, mp)  in  [("LEFT  (initial), untransformed", mLeft),  ("RIGHT (final),   untransformed", mRight),
                         ("LEFT  (initial), TRANSFORMED", nLeft),  ("RIGHT (final),   TRANSFORMED", nRight)]
        lvl = mp.levels[1];    N = lvl.basis.NoElectrons
        (q, mcN) = occupationSum(lvl)
        @printf("  %-34s %8d %12.6f %14.8f %14.6f %12.2e\n", lab, N, q, mcN, N*mcN, q - N*mcN)
    end
    @printf("\n  THE IDENTITY THIS PROBE WAS BUILT ON: the occupation sum is N*sum|mc|^2 identically, because every\n")
    @printf("  CSF carries exactly N electrons -- which is why item 32's 3.996873 PINNED sum|mc|^2 = 0.99921825.\n")
    @printf("  SINCE THE FIX of 08-Dec-2026 the `occ. sum` column reads N on every row and the last column shows\n")
    @printf("  the CORRECTION applied, not a shortfall.  A 3.996873 here again means the fix has been lost.\n")

    #  IS THE COUNTER-ROTATION ORTHOGONAL?  This is candidate (a), and it is decided by one matrix per side.
    transformation = redirect_stdout(devnull) do
        BiOrthogonal.computeTransformationMatrices(mLeft.levels[1].basis, mRight.levels[1].basis, grid)
    end
    @printf("\n  CANDIDATE (a) -- IS THE CI COUNTER-ROTATION ORTHOGONAL?  M'M = I would preserve sum |mc|^2.\n")
    #  THE log(C) COLUMN IS A RATIO, NOT AN ABSOLUTE SIZE -- corrected after the first run, which printed
    #  `max|L+L'|` alone and invited the wrong reading.  C here is CLOSE to the identity, so L = log(C) is
    #  itself tiny and `max|L+L'|` came out at 3.3e-04, which LOOKS small and says nothing.  What decides the
    #  question is the RATIO: for a symmetric L the ratio is 2, for an antisymmetric one it is 0.  Same
    #  absolute-versus-relative mistake as the `mix` flag of the isoelectronic probe, made twice in one day.
    @printf("  %-8s %14s %16s %20s %16s\n", "side", "max|M'M - I|", "max|C - C'|", "max|L+L'|/max|L|", "det M")
    for  (side, basis)  in  [(:left, mLeft.levels[1].basis), (:right, mRight.levels[1].basis)]
        M = redirect_stdout(devnull) do
            BiOrthogonal.generateCounterRotatingCiMatrices(basis, transformation, side)
        end
        dev = maximum(abs.(transpose(M)*M - LinearAlgebra.I))
        #  and the structural reason, read off the kappa = -1 block itself: a SYMMETRIC C has a symmetric
        #  logarithm, whose exponential is symmetric positive definite and NOT orthogonal
        asym = NaN;   logsym = NaN
        if  haskey(transformation, -1)
            (lList, rList, Cleft, Cright) = transformation[-1]
            C = side == :left ? Cleft : Cright
            if  size(C,1) == size(C,2) && size(C,1) > 1
                asym   = maximum(abs.(C - transpose(C)))
                L      = real(log(C))
                mx     = maximum(abs.(L))
                logsym = mx > 0.0 ? maximum(abs.(L + transpose(L))) / mx : NaN
            end
        end
        @printf("  %-8s %14.3e %16.3e %20.4f %16.9f\n", string(side), dev, asym, logsym, LinearAlgebra.det(M))
    end
    @printf("\n  READING.  `max|C - C'|` near zero says C is SYMMETRIC, and the last column then reads 2.0000 --\n")
    @printf("  a symmetric logarithm, whose exponential is symmetric POSITIVE DEFINITE and not orthogonal, which\n")
    @printf("  is exactly why `sum |mc|^2` is rescaled.  A PURE ROTATION gives the opposite pattern (ratio 0, an\n")
    @printf("  antisymmetric logarithm, an orthogonal exponential) and preserves the norm -- the one case a\n")
    @printf("  guard cannot fail on, and the pattern item 29 already named.\n")

    #  CANDIDATE (b)'s OWN QUANTITY, measured to document that it is large and IRRELEVANT to this symptom
    @printf("\n  CANDIDATE (b) -- the orbital sets' SELF-overlap, which the occupation formula never reads\n")
    @printf("  %-34s %14s %14s\n", "orbital set", "worst defect", "where")
    for  (lab, bs)  in  [("LEFT  (initial), untransformed", mLeft.levels[1].basis), ("RIGHT (final),   untransformed", mRight.levels[1].basis),
                         ("LEFT  (initial), TRANSFORMED", nLeft.levels[1].basis), ("RIGHT (final),   TRANSFORMED", nRight.levels[1].basis)]
        (w, wh) = selfOverlapDefect(bs, grid)
        @printf("  %-34s %14.3e %14s\n", lab, w, wh)
    end
    @printf("\n  Whatever these numbers are, they CANNOT explain the occupation sum: the formula at\n")
    @printf("  `module-BasicsAZ-inc-compute.jl:246` contains no orbital and no radial integral.\n")

    #  ============================================================================================
    #  THE CONSUMER, AND THIS IS WHERE THE ITEM'S GAIN IS DECIDED RATHER THAN GUESSED.
    #  `Basics.computePotential(Basics.DFSField(), grid, level)` reads this very occupation and its own
    #  docstring says it is reached WITH A TRANSFORMED LEVEL (`AutoIonization`/`PhotoIonization` at
    #  `calcBiorthogonal = true`).  Item 29 made each shell's contribution rescale by its ORBITAL norm
    #  `nrm2`, so the orbital-norm half is handled;  NOTHING there corrects the CI norm.  The density it
    #  builds is therefore  sum_sh (occ/nrm2) * (P^2+Q^2),  whose integral is  sum_sh occ = N * sum|mc|^2  --
    #  so the core the FREE ELECTRON is generated in carries the wrong charge by exactly the shortfall above.
    #  Measured here by integrating the density the function itself constructs, rather than argued.
    @printf("\n  THE CONSUMER -- integrated core charge of the DFS density `computePotential` builds\n")
    @printf("  %-34s %10s %16s %14s %12s\n", "level", "N", "integral", "N*sum|mc|^2", "shortfall")
    for  (lab, mp)  in  [("LEFT  (initial), untransformed", mLeft), ("LEFT  (initial), TRANSFORMED", nLeft),
                         ("RIGHT (final),   TRANSFORMED", nRight)]
        lvl = mp.levels[1];    bs = lvl.basis;    N = bs.NoElectrons
        rho = zeros(grid.NoPoints);    mtp = 0
        for  sh  in  bs.subshells
            haskey(bs.orbitals, sh)  ||  continue
            orb  = bs.orbitals[sh]
            occ  = Basics.computeMeanSubshellOccupation(sh, [lvl])
            nrm2 = JAC.RadialIntegrals.overlap(orb, orb, grid)
            abs(nrm2 - 1.0) > 1.0e-12  &&  (occ = occ / nrm2)
            nrho = length(orb.P);    mtp = max(mtp, nrho)
            for  i = 1:nrho    rho[i] += occ * (orb.P[i]^2 + orb.Q[i]^2)    end
        end
        tot  = sum( rho[i] * grid.wr[i] for i = 1:grid.NoPoints )
        mcN  = sum( abs(c)^2 for c in lvl.mc )
        @printf("  %-34s %10d %16.6f %14.6f %12.2e\n", lab, N, tot, N*mcN, tot - N)
    end
    @printf("\n  THIS IS THE COLUMN THE FIX EXISTS FOR, and it answers item 32's own open GAIN question.  Before\n")
    @printf("  08-Dec-2026 the transformed rows integrated to 3.996873 and 3.995902 -- so the DFS core that the\n")
    @printf("  CONTINUUM electron is generated in carried that much too little charge, on exactly the\n")
    @printf("  `calcBiorthogonal = true` Auger/photoionization path, which is where the question arose.  Item 29\n")
    @printf("  had fixed the ORBITAL-norm half of this same line;  the CI-norm half was item 32.\n")

    return( nothing )
end


"""
`main()`
    ... runs every case of `CASES`, printing each one's tables in full; nothing is returned, the report being
        the product. The second case is the one that matters for the fix's justification: it is the pairing
        `AutoIonization` uses, where the two bases hold different electron counts.
"""
function main()
    @printf("  [BIO-OCCUPATION-SUM]  item 32 -- the occupation sum, its cause, and the consumer it reaches\n")
    for  c  in  CASES    runCase(c)    end

    return( nothing )
end


main()
