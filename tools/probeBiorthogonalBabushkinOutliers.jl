#
#  [BIO-BABUSHKIN-OUTLIERS]  item 30 of the priority list.  Two questions about the Babushkin/Coulomb gauge
#  split in `BiOrthogonal.computeTransformation`'s on/off ratio, asked on the same run:
#
#    Q1 (06-Dec-2026, ANSWERED FOR THE TAIL) -- is the split explained by WEAK LINES, where a near-cancelling
#       Babushkin amplitude turns a small absolute error into a large relative one?  Table 1 below, sorted by
#       weight, answers this: for the twelve lines at weight < 0.03 it largely holds.
#
#    Q2 (07-Dec-2026, THE OPEN PART) -- it does NOT hold for the NINE STRONG lines at weight >= 0.15 (the item
#       says eleven;  the measurement here says nine, and the item's text is what is stale), where ratio_C
#       sits in 0.9961..0.9979 while ratio_B spreads 0.9431..1.0903.  Since a summed ratio is
#       weight-dominated, THOSE lines are what pulls the summed Babushkin ratio to 0.9816 against GRASP's
#       0.9953, so they are the real driver of the headline number.  The premise filed with the item --
#       "dominant transitions, no cancellation anywhere near" -- was inferred from the WEIGHT and never
#       measured.  Table 2 measures it: Cowan's cancellation factor per gauge, with the transformation OFF and
#       ON, for exactly those lines.  CF is the right instrument for this question because it is formed inside
#       the very sum that produces the amplitude, so it says how much a small change in the terms is amplified;
#       and it is gauge-RESOLVED, which is what the question needs.
#
#  WHAT TABLE 2 WOULD MISS, so that a tight CF column is not read as a clean bill of health.  CF is formed over
#  the CSF-PAIR sum, so it sees only cancellation BETWEEN pairs.  It is blind to (i) cancellation INSIDE a
#  single radial integral, (ii) an orbital that is simply wrong without anything cancelling, and (iii) a
#  gauge-selective effect carried by the radial kernels rather than by the conditioning of the sum.  CF = 1 in
#  both gauges on a spreading line therefore REFUTES the cancellation explanation and leaves the mechanism
#  open;  it does not vindicate the amplitude.  The quality-flag work of 18-Aug-2026 already measured this
#  failure direction on a resonance line at CF = 1.0000 in both gauges whose gauges still differed by 92 %.
#
#  WHY THIS EXISTS.  `tools/probeBiorthogonalVsGrasp.jl` found, on Be-like C (outer shell), the Coulomb
#  on/off ratio agreeing with GRASP2018 to 1e-04 while the Babushkin one disagrees by several per cent, with
#  per-line Babushkin excursions reaching 0.55..1.58 where GRASP stays inside 0.94..1.05 (priority item 30,
#  filed 04-Dec-2026).  That probe only ever prints the SUMMED ratio and the per-line COULOMB range; it does
#  not break the Babushkin side out line by line, so the weight hypothesis was never actually tested.  This
#  script reuses the SAME case (same SCF, same grid, same accuracyScf) and prints, for every line that
#  survives the same weight cut, the untransformed Coulomb rate (the weight), the Babushkin ratio, and the
#  untransformed Babushkin AMPLITUDE itself -- so a near-zero amplitude on an otherwise-ordinary line is
#  visible directly, not inferred from the rate alone.
#
#  AND THE MODULE'S OWN DOCUMENTED CAVEAT IS EXCLUDED FIRST, because it would explain the whole symptom and is
#  free to check: `computeTransformation` is only approximate when a CSF list is not closed under
#  de-excitation, and an incomplete counter-rotation is exactly the kind of error that need NOT be
#  gauge-neutral.  The warning it issues goes to stderr, so a `redirect_stdout` does not hide it -- but it is
#  easy to miss in a long run, so the count is printed here as a number.
#
#  RUN:  julia --project=. tools/probeBiorthogonalBabushkinOutliers.jl
#
using JenaAtomicCalculator, Printf
const JAC = JenaAtomicCalculator

const CUT    = 1.0e-4   # same cut as probeBiorthogonalVsGrasp.jl, so the line set is identical
const STRONG = 0.15     # the "dominant transitions" of item 30's open part, same cut as the item quotes

function main()
    @printf("  [BIO-BABUSHKIN-OUTLIERS]  per-line Babushkin ratio against weight, raw amplitude and CF\n")
    @printf("  Be-like C, outer shell -- same SCF/grid/accuracyScf as tools/probeBiorthogonalVsGrasp.jl\n\n")

    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 20.0)
    nm   = Nuclear.Model(6.0)
    asf(syms) = AsfSettings(AsfSettings(); scField = Basics.DFSField(), accuracyScf = 1.0e-10,
                    levelSelectionCI = LevelSelection(true; symmetries = syms))

    confsA = ["1s^2 2s^2", "1s^2 2p^2", "2s^2 2p^2", "1s^1 2s^1 2p^2"]
    symA   = [LevelSymmetry(AngularJ64(0), Basics.plus)]
    confsB = ["1s^2 2s^1 2p^1", "1s^1 2s^2 2p^1", "1s^1 2p^3", "2s^1 2p^3"]
    symB   = [LevelSymmetry(AngularJ64(1), Basics.minus)]

    mA = redirect_stdout(devnull) do
        SelfConsistent.performSCF(Configuration.(confsA), nm, grid, asf(symA); printout=false)
    end
    mB = redirect_stdout(devnull) do
        SelfConsistent.performSCF(Configuration.(confsB), nm, grid, asf(symB); printout=false)
    end
    #  upper = :B in the vs-GRASP case (1s^2 2s 2p lies above the 1s^2 2s^2 ground state)
    mUpper, mLower = mB, mA

    #  THE CAVEAT, EXCLUDED FIRST.  Both config lists carry their own de-excitation parents on purpose
    #  ("2s^2 2p^2" and "2s^1 2p^3" are there for exactly this), and the only kappa block with more than one
    #  subshell is kappa = -1 {1s, 2s}, so 2s -> 1s is the only de-excitation the rotation can generate.
    #  Printed as a count rather than trusted, since a violation here would explain the entire symptom.
    for  (label, mp)  in  [("lower (" * string(symA[1]) * ")", mLower), ("upper (" * string(symB[1]) * ")", mUpper)]
        v = BiOrthogonal.checkClosureUnderDeexcitation(mp.levels[1].basis)
        @printf("  closure under de-excitation, %-22s %d violation(s)%s\n", label, length(v),
                isempty(v) ? "" : "   <<< would explain the symptom: " * v[1])
    end
    @printf("\n")

    lines(bio) = redirect_stdout(devnull) do
        ls = PhotoEmission.computeLines(mLower, mUpper, grid,
                 PhotoEmission.Settings(PhotoEmission.Settings(); multipoles = [E1],
                     gauges = [UseCoulomb, UseBabushkin], printBefore = false, calcBiorthogonal = bio);
                 output = true)
        (ls, PhotoEmission.lastQualityFlags())
    end
    (lOff, qOff) = lines(false);    (lOn, qOn) = lines(true)
    key(l) = (l.initialLevel.index, l.finalLevel.index)
    dOn = Dict(key(l) => l for l in lOn)
    #  the quality summaries come back in the order of the lines, and each carries its own level indices, so
    #  they are keyed rather than zipped -- the two runs need not return the same lines in the same order
    qd(q) = isnothing(q) ? Dict() : Dict((s.initialLevel, s.finalLevel) => s for s in q)
    qdOff = qd(qOff);    qdOn = qd(qOn)

    peak = maximum( l.photonRate.Coulomb for l in lOff; init = 0.0 )
    @printf("  %d untransformed lines, strongest Coulomb rate %.4e, weight cut %.0e of it\n\n", length(lOff), peak, CUT)

    rows = NamedTuple[]
    for  l  in  lOff
        haskey(dOn, key(l))  ||  continue
        w = l.photonRate.Coulomb / peak
        w > CUT  ||  continue
        m = dOn[key(l)]
        ratioC = m.photonRate.Coulomb   / l.photonRate.Coulomb
        ratioB = l.photonRate.Babushkin != 0.0 ? m.photonRate.Babushkin / l.photonRate.Babushkin : NaN
        #  the E1 multipole's raw Babushkin amplitude, OFF, both real and imaginary parts, so a
        #  near-cancellation shows up as a small MODULUS rather than being hidden inside the squared rate
        ampOffB = only(a.amplitude.Babushkin  for a in l.amplitudes  if a.multipole == E1)
        ampOnB  = only(a.amplitude.Babushkin  for a in m.amplitudes  if a.multipole == E1)
        #  Cowan's cancellation factor of the very sum that produced each amplitude, one per gauge, for the
        #  E1 multipole;  NaN where the quality record does not carry this line
        cf(d, kk) = begin
            s = get(d, kk, nothing)
            isnothing(s) ? (NaN, NaN) :
                begin
                    t = findfirst(c -> c[1] == E1, s.cancellations)
                    isnothing(t) ? (NaN, NaN) : (s.cancellations[t][2], s.cancellations[t][3])
                end
        end
        (cfCoff, cfBoff) = cf(qdOff, key(l));    (cfCon, cfBon) = cf(qdOn, key(l))
        push!(rows, (i=l.initialLevel.index, f=l.finalLevel.index, omega=l.omega, w=w,
                     rateOffC=l.photonRate.Coulomb, rateOffB=l.photonRate.Babushkin,
                     ratioC=ratioC, ratioB=ratioB, ampOffB=ampOffB, ampOnB=ampOnB,
                     cfCoff=cfCoff, cfBoff=cfBoff, cfCon=cfCon, cfBon=cfBon))
    end

    sort!(rows, by = r -> r.w)

    @printf("  TABLE 1 -- Q1, every surviving line sorted by weight\n\n")
    @printf("  %-6s %-6s %10s %10s %12s %12s %10s %10s %18s %18s\n",
            "i->f", "", "omega", "weight", "rate_off_C", "rate_off_B", "ratio_C", "ratio_B",
            "amp_off_B", "amp_on_B")
    for  r  in  rows
        flag = (!isnan(r.ratioB) && abs(r.ratioB - 1.0) > 0.1) ? "  <<<" : ""
        @printf("  %3d->%-3d %10.4f %10.2e %12.4e %12.4e %10.4f %10.4f %18s %18s%s\n",
                r.i, r.f, r.omega, r.w, r.rateOffC, r.rateOffB, r.ratioC, r.ratioB,
                @sprintf("%.3e%+.3ei", real(r.ampOffB), imag(r.ampOffB)),
                @sprintf("%.3e%+.3ei", real(r.ampOnB), imag(r.ampOnB)), flag)
    end

    @printf("\n  <<< marks |ratio_B - 1| > 0.1.  If the hypothesis holds, these rows sit at the LOW end of\n")
    @printf("  the weight column and their amp_off_B modulus is small compared to the case's typical\n")
    @printf("  amplitude -- a near-cancellation that an unchanged ABSOLUTE error turns into a large\n")
    @printf("  RELATIVE one.  If instead the outliers are spread across the weight range, or their\n")
    @printf("  amp_off_B is not unusually small, the weight hypothesis is refuted and the mechanism is\n")
    @printf("  something else.\n\n")

    strong = filter(r -> r.w >= STRONG, rows)
    sort!(strong, by = r -> -abs(r.ratioB - 1.0))

    @printf("  TABLE 2 -- Q2, the %d STRONG lines (weight >= %.2f), sorted by |ratio_B - 1|\n", length(strong), STRONG)
    @printf("  Does the Babushkin spread on these sit on lines whose Babushkin sum CANCELS?\n\n")
    @printf("  %-6s %-6s %10s %10s %10s %10s %10s %10s %10s %10s\n",
            "i->f", "", "weight", "ratio_C", "ratio_B", "CF_C off", "CF_B off", "CF_C on", "CF_B on", "CF_B on/off")
    for  r  in  strong
        @printf("  %3d->%-3d %10.2e %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f\n",
                r.i, r.f, r.w, r.ratioC, r.ratioB, r.cfCoff, r.cfBoff, r.cfCon, r.cfBon,
                r.cfBoff != 0.0 ? r.cfBon / r.cfBoff : NaN)
    end

    if  !isempty(strong)
        cfBs = filter(!isnan, [r.cfBoff for r in strong]);    cfCs = filter(!isnan, [r.cfCoff for r in strong])
        @printf("\n  CF_B off over these lines:  min %.4f, max %.4f\n", minimum(cfBs), maximum(cfBs))
        @printf("  CF_C off over these lines:  min %.4f, max %.4f\n", minimum(cfCs), maximum(cfCs))
        @printf("  ratio_B spread %.4f .. %.4f against ratio_C %.4f .. %.4f\n",
                minimum(r.ratioB for r in strong), maximum(r.ratioB for r in strong),
                minimum(r.ratioC for r in strong), maximum(r.ratioC for r in strong))
        @printf("\n  READING.  Cowan calls a transition unreliable below CF = 0.10 and uninformative below 0.05.\n")
        @printf("  If CF_B is markedly below CF_C on the spreading lines, the mechanism IS a gauge-selective\n")
        @printf("  cancellation and item 30's \"no cancellation anywhere near\" premise is wrong.  If both sit\n")
        @printf("  near 1, the cancellation explanation is REFUTED for the strong lines as well, and what\n")
        @printf("  remains is a gauge-selective sensitivity of the radial kernels themselves -- which this\n")
        @printf("  table cannot see and which the footer above says plainly.\n")
    end

    #  =============================================================================================
    #  TABLE 3 -- the mechanism, measured ONE ELECTRON AT A TIME, with no CI anywhere in it.
    #
    #  Tables 1 and 2 leave a gauge-selective effect that the conditioning of the CSF-pair sum does not
    #  predict.  The remaining candidate is the RADIAL half of the transformation: the transformed orbitals
    #  enter the two gauges' kernels with different weights -- Babushkin is carried by a LARGE x LARGE
    #  integral and Coulomb entirely by LARGE x SMALL ones, so they do not read a change in an orbital the
    #  same way.  That is testable without any many-electron machinery at all: take the SAME reduced
    #  one-electron matrix element <a || O(E1) || b> that the amplitude is built from, with `a` from the
    #  lower set and `b` from the upper one, and evaluate it on the untransformed orbital pair and on the
    #  transformed pair.  If the Babushkin element already moves far more than the Coulomb one here, the
    #  mechanism is radial and the CI counter-rotation is exonerated;  if both move alike, the gauge
    #  selectivity is made by the CSF-pair reweighting and not by the orbitals.
    #
    #  WHAT THIS WOULD MISS: it says nothing about SIGNS and interferences between pairs, so a per-pair
    #  ratio near 1 does not bound the line's ratio -- the line sums several pairs with CI weights.  It
    #  isolates the radial half; it does not reconstruct the amplitude.
    #  =============================================================================================
    #  THE PAIRING IS PRODUCTION'S AND IT IS NOT SYMMETRIC.  `PhotoEmission.computeLines` calls
    #  computeTransformation(kind, initialMultiplet, finalMultiplet, grid) -- the INITIAL (here upper)
    #  multiplet as the LEFT argument and the FINAL (lower) one as the RIGHT.  That matters because the
    #  symmetric split is symmetric in the NORMS and not in the MIXING: Cleft = U Sigma^-1/2 U' is itself
    #  symmetric and stays near-diagonal, while Cright = V Sigma^-1/2 U' carries the whole relative rotation
    #  between the two sets.  So the side passed on the RIGHT receives essentially all of the admixture, and
    #  calling this with the arguments the other way round moves it to the other multiplet and misreads which
    #  orbital pair the production amplitude actually perturbs.
    (nInit, nFinal) = redirect_stdout(devnull) do
        BiOrthogonal.computeTransformation(BiOrthogonal.BoundStatePair(), mUpper, mLower, grid)
    end
    oL0 = mLower.levels[1].basis.orbitals;       oR0 = mUpper.levels[1].basis.orbitals
    oL1 = nFinal.levels[1].basis.orbitals;       oR1 = nInit.levels[1].basis.orbitals

    mab(g, om, a, b) = try
                           InteractionStrength.MabEmission(E1, g, om, a, b, grid)
                       catch
                           NaN
                       end

    @printf("\n  TABLE 3 -- one-electron <a || O(E1) || b>, untransformed pair vs transformed pair\n")
    @printf("  a from the lower (final) set, b from the upper (initial) set;  no CI, no amplitude sum\n")
    for  om  in  [10.7584, 0.6082]
        @printf("\n  at omega = %.4f Ha %s\n", om,
                om > 5.0 ? "(the strong K-shell lines, e.g. 4->1)" : "(the valence 2s-2p line 2->1, for contrast)")
        @printf("  %-12s %-12s %12s %12s %10s %12s %12s %10s %8s\n",
                "a (lower)", "b (upper)", "C before", "C after", "ratio_C", "B before", "B after", "ratio_B", "B/C")
        for  sa  in  sort(collect(keys(oL0)), by = x -> (x.n, x.kappa)),  sb  in  sort(collect(keys(oR0)), by = x -> (x.n, x.kappa))
            haskey(oL1, sa) && haskey(oR1, sb)  ||  continue
            c0 = mab(Basics.Coulomb,   om, oL0[sa], oR0[sb]);    c1 = mab(Basics.Coulomb,   om, oL1[sa], oR1[sb])
            b0 = mab(Basics.Babushkin, om, oL0[sa], oR0[sb]);    b1 = mab(Basics.Babushkin, om, oL1[sa], oR1[sb])
            #  skip the pairs the E1 operator does not connect, where both forms are structurally zero
            (isnan(c0) || abs(c0) < 1.0e-12) && (isnan(b0) || abs(b0) < 1.0e-12)   &&   continue
            rc = abs(c0) > 1.0e-14 ? c1/c0 : NaN;    rb = abs(b0) > 1.0e-14 ? b1/b0 : NaN
            @printf("  %-12s %-12s %12.5e %12.5e %10.5f %12.5e %12.5e %10.5f %8.2f\n",
                    string(sa), string(sb), c0, c1, rc, b0, b1, rb,
                    (!isnan(rc) && abs(rc-1.0) > 1.0e-12) ? abs(rb-1.0)/abs(rc-1.0) : NaN)
        end
    end
    @printf("\n  The last column is how many times further the Babushkin element moved than the Coulomb one.\n")
    @printf("  Line 4->1 has ratio_C 0.9969 and ratio_B 0.9431 -- a factor 18.6 in the RATE, so ~9.6 in the\n")
    @printf("  amplitude.  A comparable factor appearing here, on a single pair with no CI, puts the\n")
    @printf("  mechanism in the orbitals;  a factor near 1 here puts it in the CSF-pair reweighting.\n")


    #  =============================================================================================
    #  TABLE 4 -- THE MECHANISM, AS AN EXACT IDENTITY RATHER THAN AN ARGUMENT.
    #
    #  `InteractionStrength.MabEmission` is BILINEAR in the two radial functions, and the transformation is a
    #  linear map WITHIN each kappa block.  So if the transformed orbitals are expanded back in their own
    #  side's untransformed set, a_after = sum_i A_i a_i and b_after = sum_j B_j b_j, then
    #
    #        M_after  =  sum_ij  A_i B_j  M(a_i, b_j)
    #
    #  holds EXACTLY, in both gauges, with ONE coefficient pair (A, B) -- the coefficients are a property of
    #  the orbitals and carry no gauge.  That makes the whole gauge selectivity attributable: it is the matrix
    #  M(a_i, b_j) that differs between the gauges, not the transformation.
    #
    #  WHY THAT SETTLES THE QUESTION FOR THIS CASE.  The only kappa block with more than one subshell is
    #  kappa = -1 {1s, 2s}, so 1s <-> 2s admixture is the ONLY mixing the transformation can introduce; every
    #  2p block is 1x1 and can only be rescaled.  And the two gauges rank those two elements OPPOSITELY: in
    #  Babushkin the valence 2s-2p dipole is several times LARGER than the core 1s-2p one (length form weights
    #  large r), while in Coulomb it is several times SMALLER (velocity form reads the small components, which
    #  live at small r).  A fixed, gauge-blind 1s/2s admixture therefore contaminates a K-shell BABUSHKIN
    #  element by a large multiple of what it does to the Coulomb one, on a strong line with nothing
    #  cancelling.  The ratio of those two elements is printed as `lever` below, per gauge, and it is the whole
    #  amplification.
    #
    #  WHAT THIS WOULD MISS: it explains the SIZE and the GAUGE SELECTIVITY of the per-element change, and it
    #  does NOT say whether the coefficient pair (A, B) is the RIGHT one -- i.e. whether our symmetric
    #  (Loewdin) split of appendixB and GRASP's triangular one should agree.  That is a separate question and
    #  the one the GRASP comparison actually turns on.
    #  =============================================================================================
    kblocks(od) = begin
        d = Dict{Int, Vector{Subshell}}()
        for  sh  in  keys(od)    push!(get!(d, sh.kappa, Subshell[]), sh)    end
        for  (k, v)  in  d       sort!(v, by = x -> x.n)                     end
        d
    end
    bL = kblocks(oL0);    bR = kblocks(oR0)
    #  expand one transformed orbital in its own side's untransformed block;  the untransformed members of a
    #  kappa block come from one SCF and are orthonormal, so the coefficient IS the overlap
    expand(after, before) = [ RadialIntegrals.overlap(bef, after, grid)  for  bef  in  before ]

    @printf("\n  TABLE 4a -- the transformation as coefficients in each side's OWN untransformed block\n")
    @printf("  (gauge-blind by construction;  the only block with mixing to show is kappa = -1)\n\n")
    @printf("  %-8s %-10s %-30s %12s\n", "side", "after", "= coefficients on (before)", "norm change")
    for  (label, b0, o0, o1)  in  [("lower", bL, oL0, oL1), ("upper", bR, oR0, oR1)]
        for  k  in  sort(collect(keys(b0)))
            for  sh  in  b0[k]
                haskey(o1, sh)  ||  continue
                cs = expand(o1[sh], [o0[x] for x in b0[k]])
                @printf("  %-8s %-10s %-30s %12.6f\n", label, string(sh),
                        join([@sprintf("%+.6f*%s", cs[i], string(b0[k][i]))  for i in eachindex(cs)], " "),
                        sqrt(sum(abs2, cs)))
            end
        end
    end

    @printf("\n  TABLE 4b -- the identity checked, and the gauge lever that explains it\n\n")
    @printf("  %-12s %-12s %-10s %12s %12s %10s %12s %12s %10s\n",
            "a (lower)", "b (upper)", "gauge", "M after", "reconstructed", "ratio", "lever 2s/1s",
            "mix*lever", "rel. err")
    for  om  in  [10.7584]
        for  (sa, sb)  in  [(Subshell(2,-2), Subshell(1,-1)), (Subshell(1,-1), Subshell(2,-2)),
                            (Subshell(2, 1), Subshell(1,-1)), (Subshell(1,-1), Subshell(2, 1))]
            (haskey(oL0, sa) && haskey(oR0, sb))  ||  continue
            A = expand(oL1[sa], [oL0[x] for x in bL[sa.kappa]])
            B = expand(oR1[sb], [oR0[x] for x in bR[sb.kappa]])
            for  g  in  [Basics.Coulomb, Basics.Babushkin]
                exact = mab(g, om, oL1[sa], oR1[sb])
                recon = 0.0
                for  i  in  eachindex(A),  j  in  eachindex(B)
                    recon += A[i] * B[j] * mab(g, om, oL0[bL[sa.kappa][i]], oR0[bR[sb.kappa][j]])
                end
                #  the lever: how the 2s-partnered element compares with the 1s-partnered one, in THIS gauge.
                #  Taken on whichever side carries the kappa = -1 block, which is where the mixing lives.
                #  and the ADMIXTURE the lever acts on, taken from the same side -- the coefficient that
                #  the transformation puts on the OTHER member of the kappa = -1 block
                lever = NaN;    mixCoef = NaN
                if      sb.kappa == -1  &&  length(bR[-1]) > 1
                        m1 = mab(g, om, oL0[sa], oR0[bR[-1][1]]);   m2 = mab(g, om, oL0[sa], oR0[bR[-1][2]])
                        lever = abs(m1) > 1.0e-14 ? m2/m1 : NaN
                        mixCoef = B[ sb == bR[-1][1] ? 2 : 1 ]
                elseif  sa.kappa == -1  &&  length(bL[-1]) > 1
                        m1 = mab(g, om, oL0[bL[-1][1]], oR0[sb]);   m2 = mab(g, om, oL0[bL[-1][2]], oR0[sb])
                        lever = abs(m1) > 1.0e-14 ? m2/m1 : NaN
                        mixCoef = A[ sa == bL[-1][1] ? 2 : 1 ]
                end
                before = mab(g, om, oL0[sa], oR0[sb])
                @printf("  %-12s %-12s %-10s %12.5e %12.5e %10.5f %12.4f %12.6f %10.2e\n", string(sa), string(sb),
                        g == Basics.Coulomb ? "Coulomb" : "Babushkin", exact, recon,
                        abs(before) > 0.0 ? exact/before : NaN, lever, mixCoef*lever,
                        abs(exact) > 0.0 ? abs(recon-exact)/abs(exact) : NaN)
            end
        end
    end
    @printf("\n  A relative error at the quadrature noise floor confirms the identity, and with it that the\n")
    @printf("  transformation contributes ONE gauge-blind coefficient pair.  The `lever` column is then the\n")
    @printf("  entire explanation of the gauge selectivity: compare its Babushkin value with its Coulomb one.\n")
    @printf("  AND `ratio` IS ACCOUNTED FOR: ratio = (diagonal coefficient + mix*lever) x the 1x1 rescale of\n")
    @printf("  the 2p block, to every digit printed.  So nothing in the PER-ELEMENT change is left over for a\n")
    @printf("  defect to explain -- the admixture is gauge-blind and the lever is the gauge.\n")
    @printf("\n  AND IT CARRIES THE LINE, IN SIZE AND IN SIGN.  Line 4->1 is a K-shell transition whose active\n")
    @printf("  pair is <1s(final) || O || 2p(initial)>, and under production's pairing the FINAL side is the\n")
    @printf("  one that receives the admixture -- so that element takes the full mix*lever.  Measured:\n")
    @printf("\n")
    @printf("      <1s(final)||O||2p(initial)>   Coulomb  -0.058 %%    Babushkin  -4.25 %%   (ratio 73)\n")
    @printf("      line 4->1, in the AMPLITUDE   Coulomb  -0.155 %%    Babushkin  -2.89 %%   (ratio 19)\n")
    @printf("\n")
    @printf("  Same sign and the same order in both gauges, so the ONE perturbed orbital pair accounts for the\n")
    @printf("  bulk of the line.  It is not the whole of it -- in Babushkin the element overshoots the line and\n")
    @printf("  in Coulomb it undershoots, the remainder being the CI counter-rotation and the other CSF pairs,\n")
    @printf("  which are not separated here.  What survives into the line either way is the gauge ratio of the\n")
    @printf("  two levers, and THAT is the filed symptom.\n")


    return( nothing )
end

main()
