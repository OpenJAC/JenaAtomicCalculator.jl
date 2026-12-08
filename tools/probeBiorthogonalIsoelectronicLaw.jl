#
#  [BIO-ISOELECTRONIC-LAW]  item 30, route (A).  Does the biorthogonal CORRECTION obey the 1/Z law it must
#  obey -- in BOTH gauges -- along the Be-like isoelectronic sequence?
#
#  WHY THIS IS A TEST AND NOT A PLOT.  The transformation exists only because the initial and final states
#  are optimized separately, so their orbital sets differ;  and they differ only because the two
#  configurations SCREEN the nucleus differently.  Screening is an electron-electron effect, so as Z grows
#  at fixed electron number the two sets must converge onto the SAME hydrogenic limit, and the
#  transformation's effect on any rate must vanish.  **A gauge whose correction does NOT vanish is the
#  wrong one, and that verdict needs no reference code at all.**  That is the same instrument as section
#  K's `(A_C/A_B - 1) * Z` row, which is how the PARTNER was caught degrading above Z ~ 47 and reversing
#  sign above Z ~ 60.
#
#  THE DECIDABLE FACTS, stated here BEFORE the run so that the run can fail them:
#
#    F1  |ratio_g - 1| -> 0, MONOTONELY, for g = Coulomb and g = Babushkin alike.  A gauge that flattens
#        onto a floor, or turns upward, carries a defect that is not screening.
#    F2  NO SIGN REVERSAL in either gauge.  That is the signature that convicted the partner in section K.
#    F3  The gauge-BLIND factor must vanish too.  `mix` (the 2s admixture into the transformed 1s) and the
#        two set-separation measures carry NO gauge;  if THEY misbehave the transformation itself is at
#        fault and no gauge argument applies.
#    F4  lever_B / lever_C must stay BOUNDED.  The gauge split in the correction is exactly this ratio
#        (proven an identity to 1e-15 on 07-Dec), so an unbounded one means the split grows without limit.
#
#  THE DECOMPOSITION IS THE POINT, because it takes CI out of the leading analysis.  Section J already
#  settles that a measured power-law exponent can be contaminated by CI mixing (`measureRydbergExponent`
#  reported p well below 3 for exactly that reason, and the law was not broken), and section K notes that
#  the 1/Z law is analytic in the ONE-CSF case.  Here the case must carry several CSFs -- a gauge split
#  needs a kappa block with two subshells in it, which is what `1s^2 2s^2` provides and a one-CSF Li-like
#  case does not -- so instead of fitting the observable alone, the probe measures the three factors
#  SEPARATELY:
#
#        ratio_g - 1   ~   mix (gauge-blind, one-electron, NO CI)  x  lever_g (one-electron, NO CI)  +  CI
#
#  `mix` and `lever_g` contain no CI whatsoever, so their exponents are clean, and THOSE are the factors the
#  law is tested on.
#
#  THE `mix * lever` PRODUCT IS PRINTED AS AN ORDER CHECK AND MUST NOT BE READ AS AN IDENTITY.  The identity
#  proven on 07-Dec holds for ONE matrix element at the AMPLITUDE level;  `ratio_g - 1` here is a RATE ratio
#  summed over every line within the cut, so the two differ by the amplitude-to-rate factor of two AND by the
#  dilution of a 23-line sum whose valence lines the admixture reaches differently.  Measured at Z = 6:
#  lever_B/lever_C = 48 on the single core pair against 6.7 in the summed correction.  What the product is
#  good for is the SIGN and the ORDER, and what the residual column shows is how much of the correction the
#  one-electron picture does not carry -- it is not an error.
#
#  WHAT THIS PROBE WOULD MISS, so that a clean table is not read as a clean bill of health:
#
#    * **It constrains the EXPONENT, not the PREFACTOR.**  Any defect that multiplies the whole correction
#      by a Z-INDEPENDENT factor -- a wrong constant in one gauge's radial kernel, a missing sqrt(2j+1),
#      a factor of c -- follows the law perfectly and passes untouched.
#    * **It is OUR SIDE ONLY.**  It can convict one of OUR gauges, or exonerate both;  it cannot measure
#      the partner, so a clean pass does NOT by itself license `PARTNER-LIMITED` on section K's row.  That
#      needs the same law run on GRASP2018 (route B), which is a Rule 22 proposal.
#    * An error common to every valid biorthogonal split is invisible here exactly as it is invisible to
#      `tools/probeBiorthogonalSplitInvariance.jl`;  only a cross matrix-element evaluator on a case with a
#      KNOWN answer reaches that class.
#
#  RULE 12 IS LOAD-BEARING HERE AND IS THE MOST LIKELY WAY THIS GOES WRONG.  The orbitals contract as 1/Z,
#  so the rbox = 20 a.u. that the Z = 6 probes use would be some fifteen times too large at Z = 92 -- and a
#  box far too LARGE starves the spline basis and can return a DIFFERENT state while running clean.  The box
#  is therefore sized at every Z by `Basics.recommendedGrid`, which matches it to the orbitals through
#  Slater screening.  `rnt` is scaled as 1/Z as well, so that the innermost grid point stays at a FIXED
#  fraction of the 1s radius along the whole sequence: section D records that the near-nucleus
#  representation error is governed by `rnt` and by nothing else, and holding it fixed in absolute terms
#  would let it grow along the sequence and imitate a trend.
#
#  ROUTE (B), ADDED 08-Dec-2026: THE SAME LAW RUN ON THE PARTNER, SIDE BY SIDE.  (A) above measures our side
#  only, and its result -- both gauges lawful, the Babushkin correction carried entirely by one Z-independent
#  constant -- leaves exactly one shape for a defect of ours: a Z-INDEPENDENT multiplicative factor, which (A)
#  is blind to by construction.  Only the partner's own law separates "our prefactor is wrong by a constant"
#  from "theirs is", so GRASP2018 is run through `tools/graspBiorthogonal.sh` at every Z and reduced to the
#  SAME dimensionless on/off ratio.  Measured 08-Dec: one full GRASP leg of this case -- both SCF sets,
#  `rbiotransform`, both tables -- costs 0.22..0.26 s and under 5 MB at Z = 6, 26, 54 and 92 alike, so the
#  partner side of a twelve-point sweep is about three seconds and needs no remote machine.
#
#  TWO THINGS ABOUT THE COMPARISON, BOTH LOAD-BEARING.
#
#    * **THE PAIRING IS WITHIN EACH CODE, NEVER ACROSS THEM.**  Each code's observable is its OWN summed
#      on/off ratio, and OFF is paired to ON by TRANSITION ENERGY, which the transformation leaves unchanged.
#      Nothing is ever matched line-for-line between the two codes, which is what makes this comparison
#      possible at all -- the two do not share a grid or an SCF, so their absolute rates differ for reasons
#      having nothing to do with the transformation.  What IS a real risk, and is therefore printed rather
#      than assumed, is that the two codes' LINE SETS after the weight cut may contain different lines, so
#      that the two summed ratios average different things;  both counts appear in the table.
#    * **LEAN ON BABUSHKIN AND TREAT COULOMB AS A CONTROL BELOW Z ~ 40.**  Section K already measured the
#      PARTNER's velocity gauge departing from the 1/Z law at Z ~ 47 and REVERSING SIGN above Z ~ 60, so
#      GRASP's high-Z Coulomb numbers are known unreliable before this probe starts;  and on OUR side lever_C
#      passes through zero near Z ~ 30.  Both codes' velocity gauges therefore go uninformative in the same
#      region.  That is not a limitation here, because the gauge actually at issue IS Babushkin -- the one
#      the literature prefers and the one GRASP does well.
#
#  RUN:  julia --project=. tools/probeBiorthogonalIsoelectronicLaw.jl [Z ...]
#        With no arguments the full sequence runs.  Give a few Z to calibrate the harness first.
#        The GRASP leg is skipped, with a note, if the oracle's binaries are absent;  the (A) part of the
#        report does not depend on it.
#
using JenaAtomicCalculator, Printf, LinearAlgebra
const JAC = JenaAtomicCalculator

#  the same weight cut as the other two item-30 probes, so the line sets correspond -- but SETTABLE, because
#  it is the one knob that tests the route-(B) comparison's weakest joint.  Each code applies the cut to ITS
#  OWN strongest line, and the two keep different numbers of lines (measured at Z = 6: JAC 23, GRASP 41), so
#  the two summed ratios average over different sets.  The sum is weight-dominated, so it should be carried by
#  the strong lines both codes certainly share -- and that is a CLAIM, testable in one run:
#      BIO_CUT=1.0e-2 julia --project=. tools/probeBiorthogonalIsoelectronicLaw.jl
#  If the JAC/GRASP quotient is stable when the weak lines are excluded from both codes, the line-set
#  mismatch does not reach the conclusion;  if it moves, the quotient is an artifact of the cut and must not
#  be read as physics.
const CUT      = haskey(ENV, "BIO_CUT") ? parse(Float64, ENV["BIO_CUT"]) : 1.0e-4
#  TWO CASES, EACH CARRYING ITS JAC AND ITS GRASP SPECIFICATION SIDE BY SIDE so that the two codes' views of
#  one case cannot drift apart unnoticed.  The GRASP strings are Z-INDEPENDENT, which is what makes a single
#  specification valid along a whole sequence, and `graspCore = 0` throughout because marking subshells
#  inactive by hand makes `rcsfgenerate` emit zero CSFs and then complain about parity.
#
#  `base`/`partner`/`b` name the three subshells the MECHANISM runs through:  `base` is the s orbital carrying
#  the dominant transition, `b` is the p orbital at the other end of it, and the admixture is whatever the
#  transformation mixes INTO `base` from the rest of its own kappa block.  `partner` is only a HINT for the
#  report -- the probe reads the LARGEST off-diagonal coefficient in `base`'s column and names which subshell
#  it actually belongs to, so a wrong hint cannot bias a number.
#
#  WHY A SECOND CASE EXISTS, 08-Dec-2026.  Route (B) found the partner's Babushkin correction crossing zero on
#  the Be-like case, and the whole attribution then rested on ONE configuration pair.  The Mg-like case is
#  chosen to be as DIFFERENT as it can be while still showing a correction of measurable size: twelve
#  electrons instead of four, the transition one principal shell further out, and a kappa = -1 block of THREE
#  subshells {1s, 2s, 3s} rather than two -- so it exercises a richer admixture instead of a rescaled copy of
#  the same one.  It is also very nearly the ONE-CSF case (1 CSF against 2), which is the regime where section
#  K records the 1/Z law to be analytic;  the Be-like case is not.
const CASES = [
 (label = "Be-like 2s^2 -> 2s2p",   tag = "be",
  zs     = [6.0, 8.0, 10.0, 14.0, 18.0, 26.0, 36.0, 47.0, 54.0, 66.0, 79.0, 92.0],
  confsA = ["1s^2 2s^2", "1s^2 2p^2", "2s^2 2p^2", "1s^1 2s^1 2p^2"],
  confsB = ["1s^2 2s^1 2p^1", "1s^1 2s^2 2p^1", "1s^1 2p^3", "2s^1 2p^3"],
  symA   = [LevelSymmetry(AngularJ64(0), Basics.plus)],
  symB   = [LevelSymmetry(AngularJ64(1), Basics.minus)],
  base = Subshell(1,-1), partner = Subshell(2,-1), b = Subshell(2,-2),
  graspA = "1s(2,*)2s(2,*);1s(2,*)2p(2,*);2s(2,*)2p(2,*);1s(1,*)2s(1,*)2p(2,*)", graspJA = "0,0",
  graspB = "1s(2,*)2s(1,*)2p(1,*);1s(1,*)2s(2,*)2p(1,*);1s(1,*)2p(3,*);2s(1,*)2p(3,*)", graspJB = "2,2",
  graspCore = "0", graspAct = "2s,2p"),

 (label = "Mg-like 3s^2 -> 3s3p",   tag = "mg",
  zs     = [14.0, 18.0, 22.0, 26.0, 36.0, 47.0, 54.0, 66.0, 79.0, 92.0],
  confsA = ["1s^2 2s^2 2p^6 3s^2"],
  confsB = ["1s^2 2s^2 2p^6 3s^1 3p^1"],
  symA   = [LevelSymmetry(AngularJ64(0), Basics.plus)],
  symB   = [LevelSymmetry(AngularJ64(1), Basics.minus)],
  base = Subshell(3,-1), partner = Subshell(2,-1), b = Subshell(3,-2),
  graspA = "1s(2,*)2s(2,*)2p(6,*)3s(2,*)", graspJA = "0,0",
  graspB = "1s(2,*)2s(2,*)2p(6,*)3s(1,*)3p(1,*)", graspJB = "2,2",
  graspCore = "0", graspAct = "3s,3p")  ]


"""
`separationOf(leftBasis::Basis, rightBasis::Basis, grid::Radial.Grid)`
    ... measures how far the two independently optimized orbital sets stand apart, in the two ways that
        vanish at DIFFERENT rates and so must be reported separately: the largest overlap between two
        different subshells of one kappa, which is FIRST order in the separation and is the rotation the
        transformation handles exactly; and the largest departure of a diagonal overlap from unity, which
        is SECOND order and is the stretch. Both are gauge-blind, so they test F3 and they also test the
        premise of the whole law -- that the two sets converge at all. A tuple tpl(offDiag::Float64,
        diagDev::Float64) is returned.
"""
function separationOf(leftBasis::Basis, rightBasis::Basis, grid::Radial.Grid)
    offDiag = 0.0;    diagDev = 0.0
    kappas  = unique( [sh.kappa for sh in leftBasis.subshells] ∪ [sh.kappa for sh in rightBasis.subshells] )
    for  kappa  in  kappas
        lList = sort([sh for sh in leftBasis.subshells  if sh.kappa == kappa], by = sh -> (sh.n, sh.shape))
        rList = sort([sh for sh in rightBasis.subshells if sh.kappa == kappa], by = sh -> (sh.n, sh.shape))
        for  i = 1:length(lList),  j = 1:length(rList)
            (haskey(leftBasis.orbitals, lList[i]) && haskey(rightBasis.orbitals, rList[j]))  ||  continue
            lList[i] == rList[j]  &&  continue
            s = abs( JAC.RadialIntegrals.overlap(leftBasis.orbitals[lList[i]], rightBasis.orbitals[rList[j]], grid) )
            offDiag = max(offDiag, s)
        end
    end
    for  sh  in  leftBasis.subshells
        (haskey(leftBasis.orbitals, sh) && haskey(rightBasis.orbitals, sh))  ||  continue
        diagDev = max(diagDev, abs( abs(JAC.RadialIntegrals.overlap(leftBasis.orbitals[sh],
                                                                    rightBasis.orbitals[sh], grid)) - 1.0 ))
    end

    return( offDiag, diagDev )
end


"""
`mixOf(mUpper::Multiplet, mLower::Multiplet, base::Subshell, grid::Radial.Grid)`
    ... extracts the one gauge-blind coefficient the whole mechanism runs through: the admixture into the
        transformed `base` orbital of the side that receives it, read as the LARGEST off-diagonal coefficient
        in `base`'s own column of its kappa block, so that the subshell responsible is measured and named
        rather than nominated. The pairing is production's -- `computeLines`
        passes INITIAL as LEFT and FINAL as RIGHT, and the symmetric split is symmetric in NORMS and not
        in MIXING, so the RIGHT side takes essentially all the admixture. Both sides' coefficients are
        returned so the 151x asymmetry measured on 07-Dec stays visible rather than assumed. A tuple
        tpl(mixRight::Float64, mixLeft::Float64, diagRight::Float64, whoRight::Subshell) is returned, the
        third entry being the diagonal coefficient the identity needs beside `mix` and the fourth the
        subshell the admixture actually came from.
"""
function mixOf(mUpper::Multiplet, mLower::Multiplet, base::Subshell, grid::Radial.Grid)
    dict = redirect_stdout(devnull) do
        BiOrthogonal.computeTransformationMatrices(mUpper.levels[1].basis, mLower.levels[1].basis, grid)
    end
    haskey(dict, base.kappa)  ||  return( NaN, NaN, NaN, base )
    (lList, rList, Cleft, Cright) = dict[base.kappa]
    #  newOrb[i] = sum_j C[j,i] * oldOrb[j], so the content of subshell j in the new `base` is C[j, i_base];
    #  the LARGEST such j is read rather than a nominated one, and is named in the report, so that a wrong
    #  hint in the case table cannot bias a number
    pick(C, list) = begin
        ib = findfirst(sh -> sh == base, list)
        isnothing(ib)  &&  return( NaN, NaN, base )
        best = 0.0;   who = base
        for  j = 1:length(list)
            list[j] == base  &&  continue
            abs(C[j, ib]) > abs(best)  &&  (best = C[j, ib];   who = list[j])
        end
        ( best, C[ib, ib], who )
    end
    (mixR, diagR, whoR) = pick(Cright, rList)
    (mixL, _,     _   ) = pick(Cleft,  lList)

    return( mixR, mixL, diagR, whoR )
end


"""
`ratiosOf(mUpper::Multiplet, mLower::Multiplet, grid::Radial.Grid)`
    ... computes the E1 lines twice, with `calcBiorthogonal` false and then true, and reduces them to the
        summed on/off ratio in each gauge over the lines within `CUT` of the strongest -- the same
        quantity, the same cut and the same pairing by level index as `tools/probeBiorthogonalVsGrasp.jl`,
        so that the Z = 6 row of this probe is directly comparable with what is already on record there.
        A tuple tpl(nLines::Int64, ratioC::Float64, ratioB::Float64, omegaPeak::Float64) is returned, the
        last entry being the frequency of the strongest line, at which the levers are then formed.
"""
function ratiosOf(mUpper::Multiplet, mLower::Multiplet, grid::Radial.Grid)
    lines(bio) = redirect_stdout(devnull) do
        PhotoEmission.computeLines(mLower, mUpper, grid,
            PhotoEmission.Settings(PhotoEmission.Settings(); multipoles = [E1],
                gauges = [UseCoulomb, UseBabushkin], printBefore = false, calcBiorthogonal = bio);
            output = true)
    end
    lOff = lines(false);    lOn = lines(true)
    key(l) = (l.initialLevel.index, l.finalLevel.index)
    dOn  = Dict(key(l) => l for l in lOn)
    peak = maximum( l.photonRate.Coulomb for l in lOff; init = 0.0 )
    peak > 0.0  ||  return( 0, NaN, NaN, NaN )
    sC = 0.0;   sCon = 0.0;   sB = 0.0;   sBon = 0.0;   n = 0;   omPeak = NaN
    for  l  in  lOff
        haskey(dOn, key(l))  &&  l.photonRate.Coulomb > CUT * peak   ||   continue
        m   = dOn[key(l)];    n += 1
        sC += l.photonRate.Coulomb;      sCon += m.photonRate.Coulomb
        sB += l.photonRate.Babushkin;    sBon += m.photonRate.Babushkin
        l.photonRate.Coulomb == peak  &&  (omPeak = l.omega)
    end
    n == 0  &&  return( 0, NaN, NaN, NaN )

    return( n, sCon/sC, sBon/sB, omPeak )
end


"""
`leversOf(mUpper::Multiplet, mLower::Multiplet, base::Subshell, partner::Subshell, bShell::Subshell, omega::Float64, grid::Radial.Grid)`
    ... forms the one gauge-DEPENDENT factor of the mechanism, the lever M(2s-2p)/M(1s-2p), in each gauge
        and with no CI and no amplitude sum in it, as the ratio of the ADMIXED partner's element to the
        `base` element. The convention is the one the mechanism was established in on 07-Dec: `a` from the
        lower (final) set, `b` from the upper (initial) set, since production's pairing puts the admixture on
        the final side. A tuple tpl(leverC::Float64, leverB::Float64) is
        returned, NaN where either set does not carry the subshells.
"""
function leversOf(mUpper::Multiplet, mLower::Multiplet, base::Subshell, partner::Subshell,
                  bShell::Subshell, omega::Float64, grid::Radial.Grid)
    oL = mLower.levels[1].basis.orbitals;    oU = mUpper.levels[1].basis.orbitals
    (haskey(oL, base) && haskey(oL, partner) && haskey(oU, bShell))  ||  return( NaN, NaN )
    mab(g, a, b) = try  InteractionStrength.MabEmission(E1, g, omega, a, b, grid)  catch;  NaN  end
    lever(g) = begin
        bas = mab(g, oL[base], oU[bShell]);    adm = mab(g, oL[partner], oU[bShell])
        (isnan(bas) || abs(bas) < 1.0e-14) ? NaN : adm / bas
    end

    return( lever(Basics.Coulomb), lever(Basics.Babushkin) )
end


"""
`graspRatiosAt(c::NamedTuple, Z::Float64)`
    ... runs GRASP2018 on the same Be-like case at the given Z through `tools/graspBiorthogonal.sh` and
        reduces its two tables to the same dimensionless on/off ratio per gauge that `ratiosOf` returns for
        JAC, over the lines within `CUT` of the strongest. OFF is paired to ON by TRANSITION ENERGY within
        GRASP's own output, the transformation leaving the energy unchanged; nothing is matched across the
        two codes. A tuple tpl(nLines::Int64, ratioC::Float64, ratioB::Float64, commit::String) is
        returned, with nLines = 0 and the reason in `commit` where the oracle produced nothing usable --
        the (A) part of the report does not depend on this succeeding.
"""
function graspRatiosAt(c::NamedTuple, Z::Float64)
    script = joinpath(@__DIR__, "graspBiorthogonal.sh")
    isfile(script)  ||  return( 0, NaN, NaN, "graspBiorthogonal.sh not found" )
    out = try
        cmd = Cmd([script, string(Int(Z)), c.graspCore, c.graspA, c.graspJA, c.graspB, c.graspJB, c.graspAct])
        read(Cmd(cmd; env = merge(copy(ENV), Dict("GRASP_LEVELS" => "all"))), String)
    catch err
        return( 0, NaN, NaN, "GRASP failed: " * first(sprint(showerror, err), 60) )
    end
    commit = "unknown";    leg = :none
    off = Dict{Float64,Tuple{Float64,Float64}}();    on = Dict{Float64,Tuple{Float64,Float64}}()
    for  line  in  split(out, '\n')
        occursin("oracle commit", line)  &&  (commit = strip(split(line, "commit")[2]))
        startswith(line, "## OFF")       &&  (leg = :off;   continue)
        startswith(line, "## ON")        &&  (leg = :on;    continue)
        startswith(line, "#")            &&  continue
        f = split(line)
        length(f) == 5  &&  leg != :none  ||  continue
        e  = tryparse(Float64, f[3]);    ac = tryparse(Float64, f[4]);    ab = tryparse(Float64, f[5])
        (isnothing(e) || isnothing(ac) || isnothing(ab))  &&  continue
        (leg == :off ? off : on)[round(e, digits=2)] = (ac, ab)
    end
    peak = maximum( (v[1] for v in values(off)); init = 0.0 )
    peak > 0.0  ||  return( 0, NaN, NaN, commit )
    sC = 0.0;   sCon = 0.0;   sB = 0.0;   sBon = 0.0;   n = 0
    for  (e, (ac, ab))  in  off
        haskey(on, e)  &&  ac > CUT * peak   ||   continue
        n += 1;    sC += ac;    sCon += on[e][1];    sB += ab;    sBon += on[e][2]
    end
    n == 0  &&  return( 0, NaN, NaN, commit )

    return( n, sCon/sC, sBon/sB, commit )
end


"""
`fitPower(zs::Array{Float64,1}, ys::Array{Float64,1})`
    ... fits y = c * Z^(-p) by least squares on log Z against log|y|, over the points where y is finite and
        non-zero, and returns the exponent p together with the worst residual in the fitted logarithm. The
        residual is what says whether the word "law" is earned: a clean power leaves it small, while a
        quantity that is flattening onto a floor or turning over does not, whatever single number a fit
        through it reports. A tuple tpl(p::Float64, worstResidual::Float64, nUsed::Int64) is returned.
"""
function fitPower(zs::Array{Float64,1}, ys::Array{Float64,1})
    ok = [i for i = 1:length(ys)  if isfinite(ys[i]) && abs(ys[i]) > 0.0]
    length(ok) >= 3  ||  return( NaN, NaN, length(ok) )
    x = [log(zs[i]) for i in ok];    y = [log(abs(ys[i])) for i in ok];    n = length(ok)
    xm = sum(x)/n;    ym = sum(y)/n
    sxx = sum((x .- xm).^2)
    sxx > 0.0  ||  return( NaN, NaN, n )
    slope = sum((x .- xm) .* (y .- ym)) / sxx;    inter = ym - slope*xm
    worst = maximum( abs(y[i] - (inter + slope*x[i])) for i = 1:n )

    return( -slope, worst, n )
end


function runCase(c::NamedTuple, zsArg::Array{Float64,1})
    zs = isempty(zsArg) ? c.zs : zsArg
    @printf("  [BIO-ISOELECTRONIC-LAW]  item 30 routes (A) and (B) -- does the biorthogonal correction vanish as it must?\n")
    @printf("  CASE: %s   (%d electrons);  box from Basics.recommendedGrid\n",
            c.label, Configuration(c.confsA[1]).NoElectrons)
    @printf("  at every Z (Rule 12), rnt scaled as 1/Z, accuracyScf = 1.0e-10 (section K's first row).\n")
    @printf("  weight cut %.0e of each code's OWN strongest line%s\n\n", CUT,
            haskey(ENV, "BIO_CUT") ? "  [BIO_CUT set -- this is a cut-sensitivity control run]" : "")
    @printf("  %5s %7s %6s %4s %10s %10s %11s %11s %10s %10s %9s\n",
            "Z", "rbox", "nLines", "", "offDiag", "diagDev", "mix(right)", "mix(left)", "lever_C", "lever_B", "lev B/C")
    @printf("  %5s %7s %6s %4s %10s %10s %11s %11s %10s %10s %9s\n",
            "", "", "", "", "ratio_C-1", "ratio_B-1", "mix*lev_C", "mix*lev_B", "resid_C", "resid_B", "")
    @printf("  %5s %7s %6s %4s %10s %10s %11s %11s %10s %10s %9s\n",
            "", "GRASP:", "nLines", "", "ratio_C-1", "ratio_B-1", "", "", "", "", "")
    @printf("  %s\n", "-"^118)

    rows = []
    for  Z  in  zs
        nm   = Nuclear.Model(Z)
        grid = redirect_stdout(devnull) do
            #  the rnt reference is the CASE's own first Z and NOT the Z list actually being run:  running a
            #  single Z must put the same grid under it as the full sweep does, or a spot check silently
            #  measures something else
            Basics.recommendedGrid(Configuration.(vcat(c.confsA, c.confsB)), nm; rnt = 2.0e-6 * c.zs[1]/Z)
        end
        asf(syms) = AsfSettings(AsfSettings(); scField = Basics.DFSField(), accuracyScf = 1.0e-10,
                        levelSelectionCI = LevelSelection(true; symmetries = syms))
        (mA, mB) = try
            redirect_stdout(devnull) do
                (SelfConsistent.performSCF(Configuration.(c.confsA), nm, grid, asf(c.symA); printout=false),
                 SelfConsistent.performSCF(Configuration.(c.confsB), nm, grid, asf(c.symB); printout=false))
            end
        catch err
            @printf("  %5.0f  SCF FAILED: %s\n", Z, first(sprint(showerror, err), 100));    continue
        end
        mUpper, mLower = mB, mA

        #  THE MODULE'S OWN DOCUMENTED CAVEAT, CHECKED AT THE FIRST Z OF EACH CASE RATHER THAN REASONED ABOUT.
        #  `computeTransformation` is only approximate where a CSF list is not closed under de-excitation, and
        #  an incomplete counter-rotation need NOT be gauge-neutral -- so it would explain a gauge-selective
        #  symptom entirely.  It is free to check and a new case is exactly where it must not be assumed.
        if  Z == zs[1]
            for  (lab, mp)  in  [("lower", mLower), ("upper", mUpper)]
                v = BiOrthogonal.checkClosureUnderDeexcitation(mp.levels[1].basis)
                @printf("  closure under de-excitation, %-6s %d violation(s)%s\n", lab, length(v),
                        isempty(v) ? "" : "   <<< would explain a gauge-selective symptom: " * v[1])
            end
            @printf("\n")
        end
        (offDiag, diagDev)        = separationOf(mLower.levels[1].basis, mUpper.levels[1].basis, grid)
        (mixR, mixL, diagR, whoR) = mixOf(mUpper, mLower, c.base, grid)
        (n, ratioC, ratioB, omPk) = ratiosOf(mUpper, mLower, grid)
        (leverC, leverB)          = leversOf(mUpper, mLower, c.base, whoR, c.b, omPk, grid)
        dC = ratioC - 1.0;    dB = ratioB - 1.0
        #  the one-electron prediction of the correction, with no CI in it at all
        pC = mixR * leverC;   pB = mixR * leverB

        @printf("  %5.0f %7.2f %6d %4s %10.3e %10.3e %11.3e %11.3e %10.4f %10.4f %9.2f\n",
                Z, grid.r[grid.NoPoints], n, "", offDiag, diagDev, mixR, mixL, leverC, leverB,
                (isfinite(leverC) && abs(leverC) > 0.0) ? leverB/leverC : NaN)
        @printf("  %5s %7s %6s %4s %10.3e %10.3e %11.3e %11.3e %10.3e %10.3e %9s\n",
                "", "", "", "", dC, dB, pC, pB, dC - pC, dB - pB, "")

        #  ROUTE (B):  the same quantity as the partner computes it.  Its line COUNT is printed beside ours
        #  because the two codes' line sets after the weight cut need not contain the same lines, and two
        #  summed ratios over different sets average different things -- a caveat, not a defect.
        (nG, rCG, rBG, commitG) = graspRatiosAt(c, Z)
        gC = nG > 0 ? rCG - 1.0 : NaN;    gB = nG > 0 ? rBG - 1.0 : NaN
        if  nG > 0
            @printf("  %5s %7s %6d %4s %10.3e %10.3e %11s %11s %10s %10s %9s\n\n",
                    "", "GRASP", nG, "", gC, gB, "", "", "", "", "")
        else
            @printf("  %5s %7s %6s %4s %-40s\n\n", "", "GRASP", "-", "", commitG)
        end
        push!(rows, (Z=Z, offDiag=offDiag, diagDev=diagDev, mix=mixR, leverC=leverC, leverB=leverB,
                     dC=dC, dB=dB, n=n, rbox=grid.r[grid.NoPoints], nG=nG, gC=gC, gB=gB, commitG=commitG))
    end

    length(rows) >= 3  ||  (@printf("  too few points for a fit\n");   return( nothing ))

    zv = [r.Z for r in rows]
    @printf("  %s\n  THE FITS -- y = c * Z^(-p), least squares in log-log, with the worst residual beside each\n", "="^118)
    @printf("  %-26s %8s %12s %6s   %s\n", "quantity", "p", "worst resid", "pts", "reading")
    for  (name, ys, note)  in  [("offDiag (rotation, 1st)", [r.offDiag for r in rows], "F3: gauge-blind, must vanish"),
                                ("diagDev (stretch, 2nd)",  [r.diagDev for r in rows], "F3: expected ~2x the rotation's p"),
                                ("mix (the admixture)",     [r.mix     for r in rows], "F3: the gauge-blind factor itself"),
                                ("lever_C",                 [r.leverC  for r in rows], "F4: should be ~flat, p ~ 0"),
                                ("lever_B",                 [r.leverB  for r in rows], "F4: should be ~flat, p ~ 0"),
                                ("ratio_C - 1",             [r.dC      for r in rows], "F1: must vanish"),
                                ("ratio_B - 1",             [r.dB      for r in rows], "F1: must vanish"),
                                ("GRASP ratio_C - 1",       [r.gC      for r in rows], "(B) partner, control below Z ~ 40 only"),
                                ("GRASP ratio_B - 1",       [r.gB      for r in rows], "(B) partner, THE decisive row")]
        (p, resid, nu) = fitPower(zv, ys)
        @printf("  %-26s %8.3f %12.3f %6d   %s\n", name, p, resid, nu, note)
    end

    #  F1 and F2 are decided by the sequence itself, not by a fit, so they are checked separately
    @printf("\n  %s\n  THE VERDICTS\n", "="^118)
    for  (g, ys)  in  [("Coulomb  ", [r.dC for r in rows]), ("Babushkin", [r.dB for r in rows])]
        fin  = [y for y in ys if isfinite(y)]
        mono = all( abs(fin[i+1]) <= abs(fin[i]) * 1.0000001 for i = 1:length(fin)-1 )
        sgn  = length(unique(sign.(fin))) == 1
        @printf("  %s  F1 decay to zero: %-14s  monotone: %-5s   F2 one sign throughout: %-5s   first %.3e -> last %.3e\n",
                g, abs(fin[end]) < abs(fin[1]) ? "YES" : "**NO**", mono, sgn, fin[1], fin[end])
    end
    #  ============================================================================================
    #  ROUTE (B) -- THE DECISIVE BLOCK.  (A) left exactly one shape for a defect of ours: a Z-INDEPENDENT
    #  multiplicative factor, which (A) cannot see.  The ratio of the two codes' corrections at the same Z
    #  tests precisely that shape, and it is the whole point of running the partner:
    #
    #    CONSTANT in Z  ->  the two codes differ by a Z-INDEPENDENT factor.  Both follow the law;  one of
    #                       the two prefactors is wrong and this block does NOT say which.  Item 30 then
    #                       becomes "a constant, localized to the Babushkin lever or to the admixture",
    #                       and route (C) -- a cross matrix element on a case with a KNOWN answer -- settles it.
    #    TRENDS in Z    ->  one code does not follow the 1/Z law.  Read the two fitted exponents above to
    #                       see WHICH, and if it is the partner then `PARTNER-LIMITED` becomes writable
    #                       with a measurement behind it, which is what section K's last row demands.
    #
    #  Either outcome is progress;  the first narrows the item, the second closes its attribution.
    gRows = [r for r in rows  if r.nG > 0]
    if  isempty(gRows)
        @printf("\n  %s\n  ROUTE (B) -- NO PARTNER DATA: %s\n", "="^118, rows[1].commitG)
        @printf("  The (A) verdicts above stand on their own;  only the cross-code attribution is missing.\n")
    else
        @printf("\n  %s\n  ROUTE (B) -- THE TWO CODES' CORRECTIONS AT THE SAME Z, and whether their ratio is CONSTANT\n",
                "="^118)
        @printf("  CONSTANT means a Z-INDEPENDENT factor, which is exactly the shape (A) could not see.\n")
        @printf("  A TREND means one code does not follow the law -- the fitted exponents above say which.\n\n")
        @printf("  %5s %8s %8s %12s %14s %14s %12s\n",
                "Z", "lines J", "lines G", "JAC B", "GRASP B", "JAC/GRASP B", "JAC/GRASP C")
        for  r  in  gRows
            @printf("  %5.0f %8d %8d %12.4e %14.4e %14.3f %12.3f\n", r.Z, r.n, r.nG, r.dB, r.gB,
                    (isfinite(r.gB) && abs(r.gB) > 0.0) ? r.dB/r.gB : NaN,
                    (isfinite(r.gC) && abs(r.gC) > 0.0) ? r.dC/r.gC : NaN)
        end
        qB = [r.dB/r.gB for r in gRows  if isfinite(r.gB) && abs(r.gB) > 0.0]
        if  length(qB) >= 3  &&  length(unique(sign.(qB))) == 1
            @printf("\n  JAC/GRASP Babushkin:  min %.3f  max %.3f  spread %.1f %% over Z = %.0f..%.0f\n",
                    minimum(qB), maximum(qB), 100*(maximum(qB)-minimum(qB))/abs(minimum(qB)),
                    gRows[1].Z, gRows[end].Z)
            @printf("  A spread of the order of the Babushkin constancy above (9.5 %%) means CONSTANT;  a factor\n")
            @printf("  of two or more across the sequence means a TREND, and the exponents say whose.\n")
        elseif  length(qB) >= 3
            @printf("\n  JAC/GRASP Babushkin CHANGES SIGN across the sequence -- one code's correction reverses\n")
            @printf("  while the other's does not, which is a finding in itself;  read the F1/F2 lines below.\n")
        end
        #  ============================================================================================
        #  THE DISCRIMINATOR, and it is the sharpest thing in this probe.  Two codes can disagree about a
        #  biorthogonal correction for two COMPLETELY DIFFERENT reasons, and the one question that separates
        #  them is whether the disagreement is the SAME IN BOTH GAUGES:
        #
        #    GAUGE-BLIND (the factor is equal in C and B)  ->  the two codes' ORBITAL SETS are differently
        #        separated, because their mean fields differ (JAC runs DFS here, GRASP its own AL).  `mix` is
        #        gauge-blind, so a difference in it scales BOTH gauges by one factor.  **THAT IS NOT A DEFECT
        #        IN EITHER TRANSFORMATION** -- it is two different calculations, and must not be filed as one.
        #    GAUGE-SELECTIVE (the factors differ)  ->  the disagreement is in the AMPLITUDE machinery, since
        #        no difference in the orbitals can reach one gauge and not the other.  That is the class item
        #        30 lives in.
        #
        #  The comparison is made against JAC's one-electron PREDICTION `mix * lever` rather than its measured
        #  summed ratio, deliberately: where our own summed correction sits in a near-cancellation (which it
        #  does in the Mg-like case, at 1e-05) the measured value carries a dilution factor of its own, and
        #  dividing by the prediction leaves the orbital-separation factor bare.
        @printf("\n  THE DISCRIMINATOR -- is the cross-code disagreement GAUGE-BLIND or GAUGE-SELECTIVE?\n")
        @printf("  equal factors in the two gauges = the ORBITAL SETS differ (mean field, NOT a defect);\n")
        @printf("  unequal = the AMPLITUDE machinery differs, which is the class item 30 lives in.\n\n")
        #  A ROW IS FLAGGED BY THE SIGN OF ITS `mix`, NOT BY THE SIZE OF IT -- corrected 08-Dec-2026, having
        #  first been written the wrong way round.  `mix` decays along the sequence, so an absolute threshold
        #  flags the HIGHEST Z merely for having decayed (it flagged Z = 92 of the Mg-like case, whose quotient
        #  is perfectly in line) while saying nothing about a zero CROSSING.  The crossing is what matters: a
        #  row on the far side of `mix`'s own zero from the bulk of the sequence has a correction of the
        #  opposite sign, and since the two codes' zeros need not sit at the same Z, the quotient there is
        #  meaningless.  So the test is whether a row's `mix` disagrees in SIGN with the
        #  MAJORITY of the sequence -- the majority, and NOT the largest |mix|, which was the second wrong
        #  version of this flag: on the Mg-like case the largest |mix| sits at the LOWEST Z, itself on the
        #  minority branch, so keying on it flagged the whole bulk of the sequence and cleared the two bad rows.
        nPos    = count(r -> r.mix > 0.0, gRows)
        domSign = nPos * 2 >= length(gRows) ? 1.0 : -1.0
        @printf("  %5s %14s %14s %16s\n", "Z", "G_C/pred_C", "G_B/pred_B", "ratio (1 = blind)")
        for  r  in  gRows
            pc = r.mix * r.leverC;    pb = r.mix * r.leverB
            (isfinite(pc) && isfinite(pb) && abs(pc) > 0.0 && abs(pb) > 0.0)  ||  continue
            qc = r.gC/pc;    qb = r.gB/pb
            @printf("  %5.0f %14.1f %14.1f %16.2f%s\n", r.Z, qc, qb,
                    abs(qb) > 0.0 ? qc/qb : NaN,
                    sign(r.mix) != domSign ? "   <- WRONG SIDE of mix's own zero, row meaningless" : "")
        end
        @printf("\n  A flagged row says nothing.  The correction is proportional to `mix`, and the two codes'\n")
        @printf("  zeros of `mix` need not sit at the same Z, so between them the quotient compares a positive\n")
        @printf("  correction with a negative one.  Read such rows OUT of the sequence rather than into it.\n")

        #  the partner's own F1/F2, asked exactly as they were asked of our side
        @printf("\n  THE PARTNER'S OWN VERDICTS, asked exactly as they were asked of ours:\n")
        for  (g, ys)  in  [("Coulomb  ", [r.gC for r in gRows]), ("Babushkin", [r.gB for r in gRows])]
            fin = [y for y in ys if isfinite(y)]
            length(fin) >= 2  ||  continue
            mono = all( abs(fin[i+1]) <= abs(fin[i]) * 1.0000001 for i = 1:length(fin)-1 )
            sgn  = length(unique(sign.(fin))) == 1
            @printf("  GRASP %s  F1 decay to zero: %-9s  monotone: %-5s   F2 one sign: %-5s   first %.3e -> last %.3e\n",
                    g, abs(fin[end]) < abs(fin[1]) ? "YES" : "**NO**", mono, sgn, fin[1], fin[end])
        end
        @printf("  [oracle %s]\n", gRows[1].commitG)
    end

    #  THE SHARPEST STATEMENT THE PROBE MAKES, and it is a CONSTANCY rather than a fit.  If the one-electron
    #  mechanism of 07-Dec really is the whole of a gauge's correction, then `delta / (mix * lever)` is a single
    #  Z-INDEPENDENT number -- the amplitude-to-rate factor of two times the dilution of the line sum -- and
    #  that is a far stronger test than either exponent on its own, because it has no fitted parameter in it.
    @printf("\n  %s\n  THE ONE-ELECTRON MECHANISM AGAINST THE MEASURED CORRECTION -- delta / (mix * lever)\n", "="^118)
    @printf("  A CONSTANT here means the 07-Dec mechanism carries the whole correction, up to one Z-independent\n")
    @printf("  factor.  No fitted parameter enters this, so it is the strongest statement in the table.\n\n")
    for  (g, ds, ps)  in  [("Coulomb  ", [r.dC for r in rows], [r.mix * r.leverC for r in rows]),
                           ("Babushkin", [r.dB for r in rows], [r.mix * r.leverB for r in rows])]
        q = [ (isfinite(ds[i]) && isfinite(ps[i]) && abs(ps[i]) > 0.0) ? ds[i]/ps[i] : NaN  for i = 1:length(rows) ]
        fq = [x for x in q if isfinite(x)]
        isempty(fq)  &&  continue
        @printf("  %s  ", g)
        for  i = 1:length(rows)    @printf("%8.3f", q[i])    end
        #  a "spread" across a series that CHANGES SIGN is a meaningless percentage and must not be printed as
        #  one -- it is the signature of a lever passing through zero, which the note below explains
        if  length(unique(sign.(fq))) == 1
            @printf("\n             min %.4f  max %.4f  spread %.1f %% over Z = %.0f..%.0f\n",
                    minimum(fq), maximum(fq), 100*(maximum(fq)-minimum(fq))/abs(minimum(fq)),
                    rows[1].Z, rows[end].Z)
        else
            @printf("\n             min %.4f  max %.4f  spread n/a -- THE SERIES CHANGES SIGN, so no spread is\n", minimum(fq), maximum(fq))
            @printf("             meaningful;  see the note below on lever_C passing through zero\n")
        end
    end
    @printf("\n  AND WHERE IT BREAKS, IT BREAKS FOR A KNOWN REASON.  lever_C passes through ZERO between Z ~ 26 and\n")
    @printf("  Z ~ 36 -- smoothly and monotonely, so it is physical and not a mesh artifact -- because the VELOCITY\n")
    @printf("  form of the 2s-2p element cancels there.  Section G's settled row on a length-form-only transition\n")
    @printf("  and `InteractionStrength.MabEmission`'s own docstring both say that a vanishing velocity element is\n")
    @printf("  a structural feature and NOT a defect, and that a gauge ratio formed across it has nothing in it to\n")
    @printf("  read.  So the Coulomb column of THIS block is uninformative above Z ~ 26 BY CONSTRUCTION, which is\n")
    @printf("  also why `ratio_C - 1` fits a steeper power: its lever is shrinking toward a zero, not its physics\n")
    @printf("  improving.\n")

    @printf("\n  F1/F2 are the reference-free part: a gauge that fails either carries a defect that is NOT\n")
    @printf("  screening, and that is a finding on OUR side with no partner code involved.  A clean pass\n")
    @printf("  exonerates both gauges' Z-DEPENDENCE and says nothing about either gauge's PREFACTOR, which\n")
    @printf("  is the class this probe cannot see.\n")

    return( nothing )
end

"""
`main()`
    ... runs the case named on the command line -- `be` or `mg`, optionally followed by explicit Z values --
        or every case if none is named, printing each one's report in full; nothing is returned, the report
        being the product. Naming a case with no Z uses that case's own sequence from the table above.
"""
function main()
    wanted = String[];    zs = Float64[]
    for  a  in  ARGS
        z = tryparse(Float64, a)
        isnothing(z) ? push!(wanted, lowercase(a)) : push!(zs, z)
    end
    cases = isempty(wanted) ? CASES : [c for c in CASES if c.tag in wanted || lowercase(c.label) in wanted]
    isempty(cases)  &&  error("no case matches $(wanted);  the tags are " * join([c.tag for c in CASES], ", "))
    for  (i, c)  in  enumerate(cases)
        i > 1  &&  @printf("\n\n%s\n\n", "#"^118)
        runCase(c, zs)
    end

    return( nothing )
end


main()
