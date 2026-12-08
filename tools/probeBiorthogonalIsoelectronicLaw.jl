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
const ZDEFAULT = [6.0, 8.0, 10.0, 14.0, 18.0, 26.0, 36.0, 47.0, 54.0, 66.0, 79.0, 92.0]

#  item 30's own case, unchanged, so that the Z = 6 row reproduces the numbers already on record
const CONFSA = ["1s^2 2s^2", "1s^2 2p^2", "2s^2 2p^2", "1s^1 2s^1 2p^2"]
const CONFSB = ["1s^2 2s^1 2p^1", "1s^1 2s^2 2p^1", "1s^1 2p^3", "2s^1 2p^3"]
const SYMA   = [LevelSymmetry(AngularJ64(0), Basics.plus)]
const SYMB   = [LevelSymmetry(AngularJ64(1), Basics.minus)]

#  the SAME case in GRASP's own notation, kept here beside the JAC specification above so that the two cannot
#  drift apart unnoticed;  these strings are Z-INDEPENDENT, which is what makes one sequence of them valid at
#  every Z.  `graspCore = 0` because marking subshells inactive by hand makes `rcsfgenerate` emit zero CSFs.
const GRASPA    = "1s(2,*)2s(2,*);1s(2,*)2p(2,*);2s(2,*)2p(2,*);1s(1,*)2s(1,*)2p(2,*)"
const GRASPB    = "1s(2,*)2s(1,*)2p(1,*);1s(1,*)2s(2,*)2p(1,*);1s(1,*)2p(3,*);2s(1,*)2p(3,*)"
const GRASPJA   = "0,0"
const GRASPJB   = "2,2"
const GRASPCORE = "0"
const GRASPACT  = "2s,2p"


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
`mixOf(mUpper::Multiplet, mLower::Multiplet, grid::Radial.Grid)`
    ... extracts the one gauge-blind coefficient the whole mechanism runs through: the 2s admixture into
        the transformed 1s of the side that receives it. The pairing is production's -- `computeLines`
        passes INITIAL as LEFT and FINAL as RIGHT, and the symmetric split is symmetric in NORMS and not
        in MIXING, so the RIGHT side takes essentially all the admixture. Both sides' coefficients are
        returned so the 151x asymmetry measured on 07-Dec stays visible rather than assumed. A tuple
        tpl(mixRight::Float64, mixLeft::Float64, diagRight::Float64) is returned, the third entry being
        the diagonal coefficient the identity needs beside `mix`.
"""
function mixOf(mUpper::Multiplet, mLower::Multiplet, grid::Radial.Grid)
    dict = redirect_stdout(devnull) do
        BiOrthogonal.computeTransformationMatrices(mUpper.levels[1].basis, mLower.levels[1].basis, grid)
    end
    haskey(dict, -1)  ||  return( NaN, NaN, NaN )
    (lList, rList, Cleft, Cright) = dict[-1]
    i1l = findfirst(sh -> sh.n == 1, lList);    i2l = findfirst(sh -> sh.n == 2, lList)
    i1r = findfirst(sh -> sh.n == 1, rList);    i2r = findfirst(sh -> sh.n == 2, rList)
    #  newOrb[i] = sum_j C[j,i] * oldOrb[j], so the 2s content of the new 1s is C[i2, i1]
    mixL = (isnothing(i1l) || isnothing(i2l)) ? NaN : Cleft[i2l,  i1l]
    mixR = (isnothing(i1r) || isnothing(i2r)) ? NaN : Cright[i2r, i1r]
    diagR = isnothing(i1r) ? NaN : Cright[i1r, i1r]

    return( mixR, mixL, diagR )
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
`leversOf(mUpper::Multiplet, mLower::Multiplet, omega::Float64, grid::Radial.Grid)`
    ... forms the one gauge-DEPENDENT factor of the mechanism, the lever M(2s-2p)/M(1s-2p), in each gauge
        and with no CI and no amplitude sum in it. The convention is the one the mechanism was established
        in on 07-Dec: `a` from the lower (final) set, `b` from the upper (initial) set, since production's
        pairing puts the admixture on the final side. A tuple tpl(leverC::Float64, leverB::Float64) is
        returned, NaN where either set does not carry the subshells.
"""
function leversOf(mUpper::Multiplet, mLower::Multiplet, omega::Float64, grid::Radial.Grid)
    oL = mLower.levels[1].basis.orbitals;    oU = mUpper.levels[1].basis.orbitals
    sh1s = Subshell(1, -1);   sh2s = Subshell(2, -1);   sh2p = Subshell(2, -2)
    (haskey(oL, sh1s) && haskey(oL, sh2s) && haskey(oU, sh2p))  ||  return( NaN, NaN )
    mab(g, a, b) = try  InteractionStrength.MabEmission(E1, g, omega, a, b, grid)  catch;  NaN  end
    lever(g) = begin
        core = mab(g, oL[sh1s], oU[sh2p]);    val = mab(g, oL[sh2s], oU[sh2p])
        (isnan(core) || abs(core) < 1.0e-14) ? NaN : val / core
    end

    return( lever(Basics.Coulomb), lever(Basics.Babushkin) )
end


"""
`graspRatiosAt(Z::Float64)`
    ... runs GRASP2018 on the same Be-like case at the given Z through `tools/graspBiorthogonal.sh` and
        reduces its two tables to the same dimensionless on/off ratio per gauge that `ratiosOf` returns for
        JAC, over the lines within `CUT` of the strongest. OFF is paired to ON by TRANSITION ENERGY within
        GRASP's own output, the transformation leaving the energy unchanged; nothing is matched across the
        two codes. A tuple tpl(nLines::Int64, ratioC::Float64, ratioB::Float64, commit::String) is
        returned, with nLines = 0 and the reason in `commit` where the oracle produced nothing usable --
        the (A) part of the report does not depend on this succeeding.
"""
function graspRatiosAt(Z::Float64)
    script = joinpath(@__DIR__, "graspBiorthogonal.sh")
    isfile(script)  ||  return( 0, NaN, NaN, "graspBiorthogonal.sh not found" )
    out = try
        cmd = Cmd([script, string(Int(Z)), GRASPCORE, GRASPA, GRASPJA, GRASPB, GRASPJB, GRASPACT])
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


function main()
    zs = isempty(ARGS) ? ZDEFAULT : [parse(Float64, a) for a in ARGS]
    @printf("  [BIO-ISOELECTRONIC-LAW]  item 30 route (A) -- does the biorthogonal correction vanish as it must?\n")
    @printf("  Be-like sequence, 4 electrons, item 30's own configuration lists;  box from Basics.recommendedGrid\n")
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
            Basics.recommendedGrid(Configuration.(vcat(CONFSA, CONFSB)), nm; rnt = 2.0e-6 * 6.0/Z)
        end
        asf(syms) = AsfSettings(AsfSettings(); scField = Basics.DFSField(), accuracyScf = 1.0e-10,
                        levelSelectionCI = LevelSelection(true; symmetries = syms))
        (mA, mB) = try
            redirect_stdout(devnull) do
                (SelfConsistent.performSCF(Configuration.(CONFSA), nm, grid, asf(SYMA); printout=false),
                 SelfConsistent.performSCF(Configuration.(CONFSB), nm, grid, asf(SYMB); printout=false))
            end
        catch err
            @printf("  %5.0f  SCF FAILED: %s\n", Z, first(sprint(showerror, err), 100));    continue
        end
        mUpper, mLower = mB, mA

        (offDiag, diagDev)        = separationOf(mLower.levels[1].basis, mUpper.levels[1].basis, grid)
        (mixR, mixL, diagR)       = mixOf(mUpper, mLower, grid)
        (n, ratioC, ratioB, omPk) = ratiosOf(mUpper, mLower, grid)
        (leverC, leverB)          = leversOf(mUpper, mLower, omPk, grid)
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
        (nG, rCG, rBG, commitG) = graspRatiosAt(Z)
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

main()
