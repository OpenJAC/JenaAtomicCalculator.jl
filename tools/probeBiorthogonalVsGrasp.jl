#
#  [BIO-VS-GRASP]  JAC's biorthogonal transformation against GRASP2018's `rbiotransform`.
#
#  WHY THIS EXISTS.  `BiOrthogonal.computeTransformation` implements Olsen, Godefroid, Jonsson,
#  Malmqvist & Froese Fischer, Phys. Rev. E 52, 4499 (1995), and GRASP2018's `rbiotransform` is the
#  reference implementation of that same algorithm.  It is therefore the only INDEPENDENT check the
#  module has:  every other guard in this repository compares JAC with itself.
#   * `TestFrames.testModule_BiOrthogonalRotation` asserts norm preservation for a PURE ROTATION,
#     where the overlap block's singular values are all 1 and both factors are orthogonal -- the one
#     case that cannot fail;
#   * `tools/probeBiorthogonalNormDefect.jl` measures what the transformation does to orbital NORMS,
#     and found the defect repaired on 01-Nov-2026, again on a rotation;
#   * this file asks whether the transformation's EFFECT ON A RATE is the same size as the reference
#     implementation says it should be, for two genuinely different SCF orbital sets.
#
#  THE OBSERVABLE IS EACH CODE'S OWN RATIO (transformation on / off), NEVER AN ABSOLUTE RATE.  The two
#  codes do not share a radial grid or an SCF -- GRASP runs on its own default grid, JAC on the one set
#  below -- so absolute rates differ for reasons with nothing to do with the transformation.  Within
#  one code the ratio divides most of that out, which is the only reason a comparison is possible at
#  all.  So a disagreement here means the two TRANSFORMATIONS differ, not that the two codes do.
#
#  WHAT THIS CANNOT CHECK, AND IT IS THE WHOLE LIMITATION.  Every case below is a RADIATIVE transition,
#  which keeps the electron count fixed.  The two orbital sets are then two solutions for the SAME
#  number of electrons and relax only slightly.  Measured 04-Dec-2026, the worst DIAGONAL overlap
#  deviation max |<a|a'>| - 1 came out at 7.7e-07, 9.1e-05 and 6.2e-04 across the three cases below --
#  and the third of them is a deep 4s/4p hole pair, which gave the SMALLEST value of the three.  So the
#  depth of the hole is NOT the variable.  The variable is the electron count:
#
#      an AUGER transition goes from N to N-1 electrons -- the final state is an ION -- so the
#      screening changes by a full unit, every orbital changes shape by over a per cent, and the
#      Ho-163 N1 case measured 1.5e-02, between 25 and 20000 times further out than anything here.
#
#  GRASP2018 carries no general Auger module, so that regime is OUTSIDE THIS ORACLE and no choice of
#  case brings it inside.  AGREEMENT HERE MUST NOT BE READ AS VALIDATION THERE.  That matters because
#  it is exactly where the question arose:  with `AutoIonization.Settings.calcBiorthogonal = true` the
#  Ho-163 M1 width fell 35 % and the N1 width ROSE 56 %, one channel by a factor 4.7, from one setting.
#
#  WHY THE OFF-DIAGONAL OVERLAP IS NOT THE RIGHT MEASURE, since it is the obvious one to reach for.
#  Two nearly identical orbital sets have an overlap matrix that is nearly a pure ROTATION:  the
#  off-diagonal entries are first order in the separation, while the singular values depart from 1 only
#  at SECOND order.  The rotation part is handled exactly (1e-9, by the guards above), so what survives
#  is the second-order STRETCH -- and the diagonal deviation is what measures it.  Both are printed;
#  read the diagonal one.
#
#  RUN:  julia --project=. tools/probeBiorthogonalVsGrasp.jl [case label ...]
#        GRASP is called through `tools/graspBiorthogonal.sh` and is skipped, with a note, if its
#        binaries are absent;  set GRASP_BINDIR to point elsewhere than ~/grasp-oracle/bin.
#
using JenaAtomicCalculator, Printf, LinearAlgebra
const JAC = JenaAtomicCalculator

"""
`⊕(a::AbstractDict, b::AbstractDict)`
    ... the environment `a` with the entries of `b` overriding it, used to hand one setting to the GRASP
        driver without disturbing the rest of the environment; a merged Dict is returned.
"""
⊕(a::AbstractDict, b::AbstractDict) = merge(a, b)

#  Each case carries the JAC specification and the GRASP specification SIDE BY SIDE, so that the two
#  cannot drift apart unnoticed.  `graspCore` is GRASP's own core keyword (0 none, 1 He, 2 Ne, 3 Ar,
#  4 Kr, 5 Xe, 6 Rn);  marking many subshells inactive by hand instead makes `rcsfgenerate` emit zero
#  CSFs and then complain about parity, which is why the keyword is used.
#  A 55-ELECTRON OUTER-SHELL CASE WAS TRIED AND DROPPED, 04-Dec-2026, and that is worth recording because
#  it bounds the oracle rather than the test.  With a 6s/6p valence on a Z = 66, 55-electron ion, GRASP's
#  `rmcdhf` stops with "maximum tabulation point exceeds dimensional limit (currently 220); radial
#  wavefunction may indicate a continuum state":  its default grid is too short for a diffuse 6p.  That is
#  GRASP's own analogue of JAC's Rule 12, and enlarging one code's grid alone would destroy the comparison,
#  so the case is excluded rather than forced.  Prefer cases whose orbitals are compact.
#  a line enters the comparison only if its untransformed Coulomb rate is within this factor of the
#  strongest line of the case
const CUT = 1.0e-4

const CASES = [
 (label = "Be-like C, outer shell",      Z = 6.0,  rbox = 20.0,
  confsA = ["1s^2 2s^2", "1s^2 2p^2", "2s^2 2p^2", "1s^1 2s^1 2p^2"],
  symA   = [LevelSymmetry(AngularJ64(0), Basics.plus)],
  confsB = ["1s^2 2s^1 2p^1", "1s^1 2s^2 2p^1", "1s^1 2p^3", "2s^1 2p^3"],
  symB   = [LevelSymmetry(AngularJ64(1), Basics.minus)],
  upper = :B,                       # 1s^2 2s 2p lies ABOVE the 1s^2 2s^2 ground state
  graspCore = 0, graspActive = "2s,2p", graspLevels = "all",
  graspA = "1s(2,*)2s(2,*);1s(2,*)2p(2,*);2s(2,*)2p(2,*);1s(1,*)2s(1,*)2p(2,*)", graspJA = "0,0",
  graspB = "1s(2,*)2s(1,*)2p(1,*);1s(1,*)2s(2,*)2p(1,*);1s(1,*)2p(3,*);2s(1,*)2p(3,*)", graspJB = "2,2"),

 (label = "Z=66, 55 e, 4s hole <-> 4p hole", Z = 66.0, rbox = 25.0,
  confsA = ["1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^1 4p^6 4d^10 5s^2 5p^6 6s^2"],
  symA   = [LevelSymmetry(AngularJ64(1//2), Basics.plus)],
  confsB = ["1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^5 4d^10 5s^2 5p^6 6s^2"],
  symB   = [LevelSymmetry(AngularJ64(1//2), Basics.minus), LevelSymmetry(AngularJ64(3//2), Basics.minus)],
  upper = :A,                       # a 4s hole lies ABOVE a 4p hole, 4s being the more bound
  graspCore = 3, graspActive = "6s,6p,4d", graspLevels = "1",
  graspA = "3d(10,i)4s(1,*)4p(6,i)4d(10,i)5s(2,i)5p(6,i)6s(2,i)", graspJA = "1,1",
  graspB = "3d(10,i)4s(2,i)4p(5,*)4d(10,i)5s(2,i)5p(6,i)6s(2,i)", graspJB = "1,3")  ]

"""
`separationOf(leftBasis::Basis, rightBasis::Basis, grid::Radial.Grid)`
    ... measures how far two independently optimised orbital sets stand apart, in the two ways that
        matter separately:  the largest overlap between two DIFFERENT subshells of the same kappa,
        which is first order in the separation and is the pure ROTATION the transformation handles
        exactly;  and the largest departure of a DIAGONAL overlap from unity, which is second order
        and measures the STRETCH that no other guard exercises.  A tuple
        tpl(offDiag::Float64, offWhere::String, diagDev::Float64, diagWhere::String) is returned.
"""
function separationOf(leftBasis::Basis, rightBasis::Basis, grid::Radial.Grid)
    offDiag = 0.0;   offWhere = "-";   diagDev = 0.0;   diagWhere = "-"
    kappas  = unique( [sh.kappa for sh in leftBasis.subshells] ∪ [sh.kappa for sh in rightBasis.subshells] )
    for  kappa  in  kappas
        lList = sort([sh for sh in leftBasis.subshells  if sh.kappa == kappa], by = sh -> (sh.n, sh.shape))
        rList = sort([sh for sh in rightBasis.subshells if sh.kappa == kappa], by = sh -> (sh.n, sh.shape))
        for  i = 1:length(lList),  j = 1:length(rList)
            (haskey(leftBasis.orbitals, lList[i]) && haskey(rightBasis.orbitals, rList[j]))  ||  continue
            lList[i] == rList[j]  &&  continue
            s = abs( JAC.RadialIntegrals.overlap(leftBasis.orbitals[lList[i]],
                                                 rightBasis.orbitals[rList[j]], grid) )
            s > offDiag  &&  (offDiag = s;   offWhere = string(lList[i]) * "|" * string(rList[j]))
        end
    end
    for  sh  in  leftBasis.subshells
        (haskey(leftBasis.orbitals, sh) && haskey(rightBasis.orbitals, sh))  ||  continue
        d = abs( abs(JAC.RadialIntegrals.overlap(leftBasis.orbitals[sh], rightBasis.orbitals[sh], grid)) - 1.0 )
        d > diagDev  &&  (diagDev = d;   diagWhere = string(sh))
    end

    return( offDiag, offWhere, diagDev, diagWhere )
end

"""
`ratiosOf(mUpper::Multiplet, mLower::Multiplet, grid::Radial.Grid)`
    ... computes the E1 lines between the two given multiplets twice, with
        `PhotoEmission.Settings.calcBiorthogonal` false and then true, and reduces them to the
        dimensionless on/off ratio in each gauge.  Lines are paired by their level indices, which are
        unchanged by the transformation.  A tuple tpl(nLines::Int64, ratioC::Float64, ratioB::Float64,
        loC::Float64, hiC::Float64) is returned, the summed ratios first and then the smallest and
        largest per-line Coulomb ratio.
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
    #  THE WEIGHT CUT IS NOT COSMETIC.  Without it the per-line range and the summed Babushkin ratio are
    #  set by lines carrying no rate at all: measured 04-Dec-2026, ratios of 0.05 and 1945 appeared on
    #  lines below 1e-6 of the strongest, and a sum over those says nothing about the transformation.
    #  Only lines within CUT of the strongest enter.
    peak = maximum( l.photonRate.Coulomb for l in lOff; init = 0.0 )
    peak > 0.0  ||  return( 0, NaN, NaN, NaN, NaN )
    sC = 0.0;   sCon = 0.0;   sB = 0.0;   sBon = 0.0;   n = 0;   lo = Inf;   hi = -Inf
    for  l  in  lOff
        haskey(dOn, key(l))  &&  l.photonRate.Coulomb > CUT * peak   ||   continue
        m   = dOn[key(l)];    n += 1
        sC += l.photonRate.Coulomb;      sCon += m.photonRate.Coulomb
        sB += l.photonRate.Babushkin;    sBon += m.photonRate.Babushkin
        r   = m.photonRate.Coulomb / l.photonRate.Coulomb
        lo  = min(lo, r);     hi = max(hi, r)
    end
    n == 0  &&  return( 0, NaN, NaN, NaN, NaN )

    return( n, sCon/sC, sBon/sB, lo, hi )
end

"""
`graspRatios(c::NamedTuple)`
    ... calls `tools/graspBiorthogonal.sh` for the given case and reduces GRASP2018's two tables to the
        same dimensionless quantities `ratiosOf` returns, the lines of the two legs being paired by
        transition energy, which the transformation leaves unchanged.  A tuple tpl(nLines::Int64,
        ratioC::Float64, ratioB::Float64, loC::Float64, hiC::Float64, commit::String) is returned, with
        nLines = 0 and an explanatory commit string where GRASP produced nothing usable.
"""
function graspRatios(c::NamedTuple)
    script = joinpath(@__DIR__, "graspBiorthogonal.sh")
    isfile(script)  ||  return( 0, NaN, NaN, NaN, NaN, "graspBiorthogonal.sh not found" )
    out = try
        cmd = Cmd([script, string(Int(c.Z)), string(c.graspCore), c.graspA, c.graspJA,
                             c.graspB, c.graspJB, c.graspActive])
        read(Cmd(cmd; env = copy(ENV) ⊕ Dict("GRASP_LEVELS" => c.graspLevels)), String)
    catch err
        return( 0, NaN, NaN, NaN, NaN, "GRASP failed: " * first(sprint(showerror, err), 70) )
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
    peak > 0.0  ||  return( 0, NaN, NaN, NaN, NaN, commit )
    sC = 0.0;   sCon = 0.0;   sB = 0.0;   sBon = 0.0;   n = 0;   lo = Inf;   hi = -Inf
    for  (e, (ac, ab))  in  off
        haskey(on, e)  &&  ac > CUT * peak   ||   continue
        n += 1;    sC += ac;    sCon += on[e][1];    sB += ab;    sBon += on[e][2]
        r  = on[e][1]/ac;    lo = min(lo, r);    hi = max(hi, r)
    end
    n == 0  &&  return( 0, NaN, NaN, NaN, NaN, commit )

    return( n, sCon/sC, sBon/sB, lo, hi, commit )
end

"""
`main()`
    ... runs every case named on the command line, or all of them if none is named, printing for each
        the separation of the two orbital sets and the on/off ratio as JAC and as GRASP2018 compute it;
        nothing is returned, the report being printed.
"""
function main()
    only = String[a for a in ARGS]
    @printf("  [BIO-VS-GRASP]  JAC's biorthogonal transformation against GRASP2018's rbiotransform\n")
    @printf("  the observable is each code's OWN on/off ratio, never an absolute rate\n")
    @printf("  READ THE DIAGONAL separation, not the off-diagonal one: the off-diagonal part is the\n")
    @printf("  rotation, which other guards already prove exact to 1e-9\n")
    @printf("  julia %s,  threads %d\n\n", VERSION, Threads.nthreads());    flush(stdout)

    for  c  in  CASES
        !isempty(only) && !(c.label in only)  &&  continue
        t0   = time()
        grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = c.rbox)
        nm   = Nuclear.Model(c.Z)
        #  `accuracyScf` IS SET EXPLICITLY, and leaving it at the default would be a real defect of this
        #  probe -- the same one `tools/crossCheckBenchmark.jl` carried until 22-Nov-2026.  The AL
        #  criterion is an overlap defect and so QUADRATIC in the orbital change, so the 1e-6 default
        #  accepts orbitals still moving by 1.4e-03;  an unconverged orbital is read at FULL weight by a
        #  velocity-gauge amplitude and only at O(alpha^2) by a length-gauge one, which makes a code's own
        #  truncation present itself as gauge-selective physics.  CHECK THIS BEFORE ANY GAUGE ARGUMENT.
        asf(syms) = AsfSettings(AsfSettings(); scField = Basics.DFSField(), accuracyScf = 1.0e-10,
                        levelSelectionCI = LevelSelection(true; symmetries = syms))
        mA = redirect_stdout(devnull) do
            SelfConsistent.performSCF(Configuration.(c.confsA), nm, grid, asf(c.symA); printout=false)
        end
        mB = redirect_stdout(devnull) do
            SelfConsistent.performSCF(Configuration.(c.confsB), nm, grid, asf(c.symB); printout=false)
        end
        nEl = Configuration(c.confsA[1]).NoElectrons
        for  cf  in  vcat(c.confsA, c.confsB)
            Configuration(cf).NoElectrons == nEl  ||
                error("case '$(c.label)': configuration $(cf) has $(Configuration(cf).NoElectrons) " *
                      "electrons, not $(nEl) -- a radiative transition keeps the count fixed.")
        end
        (od, ow, dd, dw) = separationOf(mA.levels[1].basis, mB.levels[1].basis, grid)
        (mU, mL, uName) = c.upper == :A ? (mA, mB, "A") : (mB, mA, "B")
        (nJ, rCJ, rBJ, loJ, hiJ) = ratiosOf(mU, mL, grid)
        (nG, rCG, rBG, loG, hiG, commit) = graspRatios(c)

        @printf("  %s   (Z = %.0f, %d electrons, rbox %.0f a.u.)\n", c.label, c.Z, nEl, c.rbox)
        @printf("    orbital sets apart:  off-diagonal %.3e (%s)   DIAGONAL %.3e (%s)\n", od, ow, dd, dw)
        @printf("    upper state: %s;  GRASP levels per block: %s;  weight cut %.0e of the strongest line\n",
                uName, c.graspLevels, CUT)
        @printf("    %-11s %6s   %-14s %-14s   %s\n", "code", "lines", "summed C", "summed B", "per-line C range")
        @printf("    %-11s %6d   %-14.4f %-14.4f   %.4f .. %.4f\n", "JAC", nJ, rCJ, rBJ, loJ, hiJ)
        if  nG > 0
            @printf("    %-11s %6d   %-14.4f %-14.4f   %.4f .. %.4f   [oracle %s]\n",
                    "GRASP2018", nG, rCG, rBG, loG, hiG, commit)
            @printf("    difference in the summed Coulomb ratio: %.4f\n", abs(rCJ - rCG))
            #  A SUMMED RATIO OVER DIFFERENT LINE LISTS IS NOT A COMPARISON, and the usual cause is
            #  GRASP_LEVELS=1, which truncates GRASP's levels and so its transition list.
            if  max(nJ, nG) > 2 * min(nJ, nG)
                @printf("    *** LINE COUNTS DIFFER %d vs %d -- the summed ratios are NOT like-for-like;\n", nJ, nG)
                @printf("        compare the per-line ranges instead and do not quote the summed difference.\n")
                @printf("        Two causes, and this guard does not distinguish them: graspLevels=\"%s\" may\n", c.graspLevels)
                @printf("        have truncated GRASP's level list, or the `upper` field may name the wrong\n")
                @printf("        state, which makes JAC drop every line of negative photon energy.\n")
            end
        else
            @printf("    %-11s %6s   %s\n", "GRASP2018", "-", commit)
        end
        @printf("    %.0f s\n\n", time()-t0);    flush(stdout)
    end

    @printf("  WHAT THIS CANNOT CHECK.  Every case above keeps the ELECTRON COUNT FIXED, so the two\n")
    @printf("  orbital sets relax only slightly -- the diagonal separations above are 1e-06 to 1e-03.\n")
    @printf("  An AUGER transition goes from N to N-1 electrons, the screening changes by a full unit,\n")
    @printf("  and the Ho-163 N1 case measured 1.5e-02 there: 25 to 20000 times further out.  GRASP2018\n")
    @printf("  has no general Auger module, so that regime is outside this oracle and no choice of case\n")
    @printf("  brings it inside.  Agreement here is NOT validation there.\n")

    return( nothing )
end

main()
