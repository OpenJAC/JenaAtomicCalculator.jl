#
#  [BIO-SPLIT-INVARIANCE]  item 30 of the priority list.  IS JAC'S TRANSFORMED AMPLITUDE INVARIANT UNDER THE
#  CHOICE OF BIORTHOGONAL PAIR?  A reference-free test, on the real Sigma != I case, with no GRASP in it.
#
#  WHY THIS IS THE QUESTION.  `tools/probeBiorthogonalBabushkinOutliers.jl` established the MECHANISM of the
#  gauge split filed with item 30, as an exact identity: the transformation contributes ONE gauge-blind
#  admixture (1s <-> 2s, the only kappa block here with more than one subshell), and the two gauges then
#  multiply it by very different levers -- M(2s-2p)/M(1s-2p) is about -6.7 in Babushkin and -0.18 in Coulomb, a
#  factor near 38.  So Babushkin is a ~38x AMPLIFIER of whatever admixture the split chooses, and Coulomb is
#  nearly blind to it.  That is exactly the shape of the filed symptom -- Coulomb agreeing with GRASP2018 to
#  1e-04 while Babushkin disagrees by per cent -- and it means the remaining question is no longer "why is
#  Babushkin gauge-selective" but "IS THE ADMIXTURE THE RIGHT ONE".
#
#  AND THAT HAS A REFERENCE-FREE ANSWER.  A biorthogonal pair is NOT unique: if Cleft' S Cright = I then so is
#  (Cleft G^-T)' S (Cright G) = G^-1 I G = I, for ANY invertible G acting within a kappa block.  Both pairs
#  describe the SAME two physical states, so once the CI vectors are counter-rotated for G as well, EVERY
#  amplitude must be unchanged.  JAC's own 01-Nov-2026 symmetric (Loewdin) split and GRASP's triangular one
#  differ by precisely such a G -- an upper-triangular one -- so this test asks our own code the question the
#  cross-code comparison asks, and can answer it without the partner.
#
#  IF IT FAILS, the non-invariance is OURS and is localised to the counter-rotation or to the CSF space;  the
#  Babushkin ratio is then a 38x-amplified view of it and the Coulomb agreement is not evidence of health.  IF
#  IT HOLDS, the split is exonerated, our admixture is as good as any other, and the GRASP deviation has to be
#  carried somewhere else.
#
#  WHAT THIS WOULD MISS.  It tests invariance within the SPAN of each kappa block, which is where the freedom
#  is.  It is blind to an error COMMON to every valid split -- a wrong operator, or a CSF space too small in a
#  way that affects all splits alike -- and to a defect that happens to commute with the G family used here.
#  So a pass is not a proof that the transformed amplitude is right;  it is a proof that it does not depend on
#  a choice it must not depend on.
#
#  THE CALIBRATION THAT MAKES EITHER VERDICT BELIEVABLE, and it is not optional.  Two things are checked
#  before any G is applied:  (i) the hand-assembled route must reproduce the PRODUCTION `calcBiorthogonal =
#  true` rates to round-off, or the assembly is wrong and nothing after it means anything;  and (ii) the
#  deviation must be measured at SEVERAL sizes of G.  A real non-invariance scales with G;  round-off does
#  not.  That is the same reasoning that identified the norm defect on 01-Nov-2026, where the error scaled as
#  theta^2 -- the norm -- and not as theta, the mixing.
#
#  RUN:  julia --project=. tools/probeBiorthogonalSplitInvariance.jl
#
using JenaAtomicCalculator, Printf, LinearAlgebra
const JAC = JenaAtomicCalculator


#  applies an extra within-kappa transformation C to one side's orbitals, in the SAME convention
#  BiOrthogonal.generateBiorthogonalShellMatrices uses: newOrbital[i] = sum_j C[j,i] * oldOrbital[j].
#  Subshells outside shList pass through untouched.
function transformOrbitals(orbs, shList, C, grid::Radial.Grid)
    new = Dict{Subshell,Orbital}();    for (k,v) in orbs    new[k] = v    end
    padTo(v::Array{Float64,1}, len::Int64) = length(v) >= len ? v[1:len] : vcat(v, zeros(len - length(v)))
    o   = [orbs[sh] for sh in shList];    n = length(shList)
    len = maximum( length(x.P) for x in o )
    for  i = 1:n
        newP  = sum( padTo(o[j].P,      len) * C[j,i]  for j = 1:n )
        newQ  = sum( padTo(o[j].Q,      len) * C[j,i]  for j = 1:n )
        newPp = sum( padTo(o[j].Pprime, len) * C[j,i]  for j = 1:n )
        newQp = sum( padTo(o[j].Qprime, len) * C[j,i]  for j = 1:n )
        new[shList[i]] = Radial.Orbital(shList[i], o[i].isBound, o[i].useStandardGrid, o[i].energy,
                                        newP, newQ, newPp, newQp, grid)
    end

    return( new )
end


#  rebuilds a multiplet on new orbitals with its CI vectors counter-rotated by M;  the CSF list, the subshell
#  list and every level label are carried over unchanged, exactly as computeTransformation does
function rebuildMultiplet(mp::Multiplet, newOrbs, M, tag::String)
    b0 = mp.levels[1].basis
    nb = Basis(true, b0.NoElectrons, b0.subshells, b0.csfs, b0.coreSubshells, newOrbs)
    lv = [ Level(l.J, l.M, l.parity, l.index, l.energy, l.relativeOcc, l.hasStateRep, nb, M * l.mc)
           for  l  in  mp.levels ]

    return( Multiplet(mp.name * tag, lv) )
end


#  the largest |<left_i | right_j> - delta_ij| over a kappa block's subshells -- the condition the whole test
#  rests on, so it is measured rather than assumed
function biorthonormalityDefect(lb::Basis, rb::Basis, grid::Radial.Grid)
    worst = 0.0
    for  kappa  in  unique([sh.kappa for sh in lb.subshells])
        lList = sort([sh for sh in lb.subshells if sh.kappa == kappa], by = sh -> (sh.n, sh.shape))
        rList = sort([sh for sh in rb.subshells if sh.kappa == kappa], by = sh -> (sh.n, sh.shape))
        for  i  in  eachindex(lList),  j  in  eachindex(rList)
            s = RadialIntegrals.overlap(lb.orbitals[lList[i]], rb.orbitals[rList[j]], grid)
            worst = max(worst, abs(s - (i == j ? 1.0 : 0.0)))
        end
    end

    return( worst )
end


function main()
    @printf("  [BIO-SPLIT-INVARIANCE]  is the transformed amplitude independent of WHICH biorthogonal pair?\n")
    @printf("  Be-like C, outer shell -- same SCF/grid/accuracyScf as tools/probeBiorthogonalVsGrasp.jl\n\n")

    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 20.0)
    nm   = Nuclear.Model(6.0)
    asf(syms) = AsfSettings(AsfSettings(); scField = Basics.DFSField(), accuracyScf = 1.0e-10,
                    levelSelectionCI = LevelSelection(true; symmetries = syms))

    #  mFinal is the LOWER multiplet and mInit the UPPER one.  PhotoEmission.computeLines calls
    #  computeTransformation(kind, initialMultiplet, finalMultiplet, grid) -- INITIAL as the LEFT argument --
    #  so the pairing below is production's, not the reverse.
    mFinal = redirect_stdout(devnull) do
        SelfConsistent.performSCF(Configuration.(["1s^2 2s^2", "1s^2 2p^2", "2s^2 2p^2", "1s^1 2s^1 2p^2"]),
            nm, grid, asf([LevelSymmetry(AngularJ64(0), Basics.plus)]); printout=false)
    end
    mInit = redirect_stdout(devnull) do
        SelfConsistent.performSCF(Configuration.(["1s^2 2s^1 2p^1", "1s^1 2s^2 2p^1", "1s^1 2p^3", "2s^1 2p^3"]),
            nm, grid, asf([LevelSymmetry(AngularJ64(1), Basics.minus)]); printout=false)
    end

    settings(bio) = PhotoEmission.Settings(PhotoEmission.Settings(); multipoles = [E1],
                        gauges = [UseCoulomb, UseBabushkin], printBefore = false, calcBiorthogonal = bio)
    run(fin, ini, bio) = redirect_stdout(devnull) do
        PhotoEmission.computeLines(fin, ini, grid, settings(bio); output = true)
    end
    rates(ls) = Dict((l.initialLevel.index, l.finalLevel.index) =>
                     (l.photonRate.Coulomb, l.photonRate.Babushkin)  for  l  in  ls)

    #  (0) PRODUCTION, the number item 30 is about
    r0 = rates(run(mFinal, mInit, true))

    #  (1) THE SAME THING ASSEMBLED BY HAND, so that a G can be inserted afterwards
    (nInit, nFinal) = redirect_stdout(devnull) do
        BiOrthogonal.computeTransformation(BiOrthogonal.BoundStatePair(), mInit, mFinal, grid)
    end
    r1 = rates(run(nFinal, nInit, false))

    cal = 0.0
    for  k  in  keys(r0)
        haskey(r1, k)  ||  continue
        for  g  in  1:2
            r0[k][g] != 0.0  &&  (cal = max(cal, abs(r1[k][g] - r0[k][g]) / abs(r0[k][g])))
        end
    end
    @printf("  CALIBRATION 1 -- hand-assembled route against production calcBiorthogonal = true\n")
    @printf("    %d lines compared, worst relative rate difference %.3e   %s\n\n", length(r1), cal,
            cal < 1.0e-10 ? "OK" : "<<< THE ASSEMBLY IS WRONG; NOTHING BELOW IS EVIDENCE")
    if  cal >= 1.0e-10
        @printf("  Stopping: the perturbed runs would not be comparable with anything.\n");    return( nothing )
    end

    d0 = biorthonormalityDefect(nInit.levels[1].basis, nFinal.levels[1].basis, grid)
    @printf("  CALIBRATION 2 -- biorthonormality of the unperturbed transformed pair: worst |<i|j> - d_ij| = %.3e\n\n", d0)

    lList = sort([sh for sh in nInit.levels[1].basis.subshells  if sh.kappa == -1], by = sh -> (sh.n, sh.shape))
    rList = sort([sh for sh in nFinal.levels[1].basis.subshells if sh.kappa == -1], by = sh -> (sh.n, sh.shape))
    @printf("  the kappa = -1 block carries the only freedom here:  left %s, right %s\n\n",
            string(lList), string(rList))

    #  THE G FAMILY.  The upper-triangular ones are the physically pointed case -- a triangular (LU) split and
    #  a symmetric (Loewdin) one differ by exactly such a factor -- and they are run at three sizes so that a
    #  real non-invariance, which scales with G, separates from round-off, which does not.  The rotation is run
    #  as well because it is norm-preserving and so probes a different direction of the same freedom.
    cases = Tuple{String,Matrix{Float64}}[]
    for  eps  in  [0.005, 0.02, 0.08]
        push!(cases, (@sprintf("upper-triangular, eps = %.3f", eps), [1.0 eps; 0.0 1.0 + 0.75*eps]))
    end
    push!(cases, ("rotation, theta = 0.1", [cos(0.1) sin(0.1); -sin(0.1) cos(0.1)]))

    @printf("  %-32s %10s %12s %12s %12s %12s\n", "extra transformation G", "biorth.", "max dev C",
            "max dev B", "wgt dev C", "wgt dev B")
    for  (name, G)  in  cases
        Cright = G;    Cleft = inv(transpose(G))
        dict   = Dict{Int64, Tuple{Array{Subshell,1},Array{Subshell,1},Matrix{Float64},Matrix{Float64}}}(
                     -1 => (lList, rList, Cleft, Cright) )
        local initG, finalG
        try
            Mleft  = BiOrthogonal.generateCounterRotatingCiMatrices(nInit.levels[1].basis,  dict, :left)
            Mright = BiOrthogonal.generateCounterRotatingCiMatrices(nFinal.levels[1].basis, dict, :right)
            oI = transformOrbitals(nInit.levels[1].basis.orbitals,  lList, Cleft,  grid)
            oF = transformOrbitals(nFinal.levels[1].basis.orbitals, rList, Cright, grid)
            initG  = rebuildMultiplet(nInit,  oI, Mleft,  " (G)")
            finalG = rebuildMultiplet(nFinal, oF, Mright, " (G)")
        catch  ex
            @printf("  %-32s %10s   RAISED: %s\n", name, "-", first(sprint(showerror, ex), 160));    continue
        end

        dG = biorthonormalityDefect(initG.levels[1].basis, finalG.levels[1].basis, grid)
        r2 = rates(run(finalG, initG, false))

        #  unweighted worst deviation, and the SAME deviation weighted by the line's own Coulomb rate -- the
        #  summed ratio item 30 quotes is weight-dominated, so an excursion on a line carrying nothing is not
        #  what moves that number
        peak = maximum( v[1] for v in values(r1) );    mx = [0.0, 0.0];    num = [0.0, 0.0];   den = 0.0
        for  k  in  keys(r1)
            haskey(r2, k)  ||  continue
            w = r1[k][1] / peak;    den += w
            for  g  in  1:2
                r1[k][g] == 0.0  &&  continue
                d = abs(r2[k][g] - r1[k][g]) / abs(r1[k][g])
                mx[g]  = max(mx[g], d);    num[g] += w * d
            end
        end
        @printf("  %-32s %10.2e %12.3e %12.3e %12.3e %12.3e\n", name, dG, mx[1], mx[2],
                num[1]/den, num[2]/den)
    end

    @printf("\n  READING.  Every row's `biorth.` column must stay at the unperturbed level above -- it confirms\n")
    @printf("  that G really did produce another VALID biorthogonal pair, which is what makes the comparison\n")
    @printf("  meaningful.  Then: deviations at round-off, and NOT growing with eps, mean the amplitude is\n")
    @printf("  invariant and the split is exonerated.  Deviations that GROW with eps mean JAC's transformed\n")
    @printf("  amplitude depends on a choice it must not depend on -- and with Babushkin's ~38x lever over\n")
    @printf("  Coulomb on this case, that is enough to explain the filed symptom by itself.\n")

    return( nothing )
end

main()
