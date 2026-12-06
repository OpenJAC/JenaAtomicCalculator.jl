#
#  [BIO-BABUSHKIN-OUTLIERS]  item 30 of the priority list, next step: is the Babushkin/Coulomb gauge split in
#  `BiOrthogonal.computeTransformation`'s on/off ratio explained by WEAK LINES, where a near-cancelling
#  Babushkin amplitude turns a small absolute error into a large relative one?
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
#  RUN:  julia --project=. tools/probeBiorthogonalBabushkinOutliers.jl
#
using JenaAtomicCalculator, Printf
const JAC = JenaAtomicCalculator

const CUT = 1.0e-4   # same cut as probeBiorthogonalVsGrasp.jl, so the line set is identical

function main()
    @printf("  [BIO-BABUSHKIN-OUTLIERS]  per-line Babushkin ratio against weight and raw amplitude\n")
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

    lines(bio) = redirect_stdout(devnull) do
        PhotoEmission.computeLines(mLower, mUpper, grid,
            PhotoEmission.Settings(PhotoEmission.Settings(); multipoles = [E1],
                gauges = [UseCoulomb, UseBabushkin], printBefore = false, calcBiorthogonal = bio);
            output = true)
    end
    lOff = lines(false);    lOn = lines(true)
    key(l) = (l.initialLevel.index, l.finalLevel.index)
    dOn = Dict(key(l) => l for l in lOn)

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
        push!(rows, (i=l.initialLevel.index, f=l.finalLevel.index, omega=l.omega, w=w,
                     rateOffC=l.photonRate.Coulomb, rateOffB=l.photonRate.Babushkin,
                     ratioC=ratioC, ratioB=ratioB, ampOffB=ampOffB, ampOnB=ampOnB))
    end

    sort!(rows, by = r -> r.w)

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
    @printf("  something else.\n")

    return( nothing )
end

main()
