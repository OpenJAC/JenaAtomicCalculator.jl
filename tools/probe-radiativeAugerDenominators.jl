#
#  WHERE DO THE SECOND-ORDER DENOMINATORS ACTUALLY SIT, AND IS THE LEVEL SPECTRUM GAPPED?
#  Written 17-Dec-2026 for priority item 3 and promoted from scratch because it EARNED its place: it refuted, in
#  forty seconds, the near-pole explanation that a reasoned argument had just made sound -- and the thing it printed
#  instead, a 775 eV GAP in the final-ion level spectrum, is what actually explains the measurement it was called to
#  explain.  Reach for it whenever a second-order sum here behaves oddly, BEFORE reasoning about why.
#
#  WHAT IT ANSWERS:  for the electron-first ordering of `RadiativeAuger.amplitude` the denominator is
#  `den = E_i - epsilon - E_n'`, with E_n' running over levels of the FINAL ion.  A term is dropped only at
#  |den| < 1e-6 a.u., which is a guard against an exact pole and NOT against a near one, so a denominator of 0.01
#  passes it and multiplies its term by a hundred.  This prints every denominator and the smallest of them.
#
#  WHAT IT FOUND ON THE Ne K-LL LINE, 17-Dec-2026, which is also its calibration:  the smallest |den| over all 138
#  levels and both sharings is 7.8 a.u. -- no pole anywhere near -- while the level spectrum is GAPPED, ranks 1-16
#  sitting 6.8 to 95 eV above the final ground state and ranks 17 upward at 869 to 939 eV.  Those are the 1s-HOLE
#  states of the final ion, and `tools/probe-radiativeAugerGreenDepth.jl` shows they carry the entire twentyfold
#  growth of the length-form rate.  The denominators across the gap carry OPPOSITE SIGNS, +7.8 against -23 a.u., so
#  the two blocks interfere destructively.
#
#  REPAIRED 17-Dec-2026, AND THE DEFECT IS WORTH RECORDING BECAUSE IT IS THE KIND THIS PROBE EXISTS TO CATCH.  The
#  first version took a LIST of sharings on the command line and then used TWO of them -- `d1` and `d2` and nothing
#  else -- so a run handed twelve sharings reported on two and said "over all 138 levels and both sharings", which
#  reads like a complete census and was not one.  It also elided the middle ranks of each symmetry when printing, so
#  reading the pole structure off its table covered 61 of 138 levels.  Both are fixed: every sharing given is used,
#  and the census is formed over the whole spectrum whatever is printed.
#
#  AND THE IDENTITY THAT MAKES THE WHOLE QUESTION SHARP, derived rather than fitted.  With the sharing condition
#  epsilon = (E_i - E_f) - omega,
#
#        den  =  E_i - epsilon - E_n'  =  omega - (E_n' - E_f)
#
#  so the electron-first denominator vanishes exactly when the PHOTON ENERGY EQUALS AN EXCITATION ENERGY OF THE FINAL
#  ION.  That is a physical resonance condition, so an energy-sharing scan is GUARANTEED to pass near poles -- the
#  only questions are how near, and at which sharings.  Measured on the Ne K-LL line over the twelve sharings of
#  `probe-radiativeAugerOffShellLaw.jl`:  omega = 93.27 eV sits 0.01 eV from a level, |den| = 3.67e-4 a.u., which is
#  367 times the 1e-6 guard and passes it untouched while weighting its term some 2700-fold against an ordinary one.
#
#  WHAT IT CANNOT SEE, stated because a diagnostic owes the sentence:  it reads ENERGIES ONLY.  A term with a
#  comfortable denominator can still dominate through its matrix elements -- which is exactly what happens here -- so
#  a clean bill from this probe is not a clean bill for the sum.  It also takes E_i, E_f and the sharings as GIVEN
#  rather than recomputing them, so a run against a different grid or ion must pass its own.  And it says nothing
#  about what SHOULD be done with a pole:  a principal value, a finite width, or an expansion restricted to
#  non-resonant levels are different PHYSICS, not different code, and that choice is the maintainer's.
#
#  ARGS:  E_i  E_f  eps1,eps2,...   (all in a.u.;  eps are the ELECTRON energies of the sharings, ANY NUMBER of
#  them).  The defaults are the Ne K-LL case above, so a bare invocation reproduces the calibration run exactly.
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf

const EI    = length(ARGS) > 0 ? parse(Float64, ARGS[1]) : -96.71620164190
const EF    = length(ARGS) > 1 ? parse(Float64, ARGS[2]) : -126.5088244299
const EPS   = length(ARGS) > 2 ? parse.(Float64, split(ARGS[3], ",")) : [504.26, 306.44] ./ 27.211386
const GAPEV = 500.0                       # a level this far above E_f carries an inner-shell hole, not an optical one

setDefaults("print summary: open", "zzz-probe-radiativeAugerDenominators.sum")
nm   = Nuclear.Model(10.)
fSymmetries = [LevelSymmetry(0//1, Basics.plus),  LevelSymmetry(1//1, Basics.plus),  LevelSymmetry(2//1, Basics.plus),
               LevelSymmetry(0//1, Basics.minus), LevelSymmetry(1//1, Basics.minus), LevelSymmetry(2//1, Basics.minus)]
fRep = Representation("final-ion Green expansion", nm, Radial.Grid(true), [Configuration("1s^2 2s^2 2p^4")],
                      GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(), fSymmetries, 3,
                                      GreenSettings(3, [0, 1], 0.01, true, LevelSelection()) ) )
greenFinal = generate(fRep, output=true)[ResultKeys.GreenChannels]

#  `NEAR` is the threshold at which a sharing is called resonant.  It is 0.1 a.u. because that is where a term starts
#  to outweigh an ordinary one by more than an order of magnitude, NOT because anything physical happens there;  the
#  census below prints four thresholds so the choice can be read off rather than taken on trust.
const NEAR = 0.1


"""
`poleCensus(gf, eps)`  ... forms `den = E_i - eps - E_n'` for every level of `gf` and every sharing in `eps`, and
    returns `(rows, mins)`:  `rows` carries one entry per (sharing, level) pair as
    `(iSharing, symmetry, rank, excitation energy in eV, den)`, and `mins` the smallest |den| per sharing.  Nothing is
    elided -- the whole spectrum enters, whatever the caller then chooses to print.
"""
function poleCensus(gf, eps)
    rows = Tuple{Int64,String,Int64,Float64,Float64}[]
    for  (j, e)  in  enumerate(eps)
        for  c  in  gf
            levels = sort(c.gMultiplet.levels, by = lv -> lv.energy)
            for  (i, lv)  in  enumerate(levels)
                push!(rows, (j, string(c.symmetry), i, (lv.energy - EF)*27.211386, EI - e - lv.energy))
            end
        end
    end
    mins = [minimum(abs(r[5])  for r in rows  if r[1] == j)  for j in 1:length(eps)]

    return( rows, mins )
end


function report(gf, eps)
    rows, mins = poleCensus(gf, eps)
    nLevels    = length(rows) / length(eps)
    println("\n", "="^124)
    println("  ELECTRON-FIRST DENOMINATORS  den = E_i - epsilon - E_n' = omega - (E_n' - E_f)")
    println("  A term is dropped only below 1e-6 a.u., which guards against an EXACT pole and not against a near one.")
    println("="^124)
    @printf("  %d sharings against %d final-ion levels = %d pairs.\n", length(eps), Int(nLevels), length(rows))

    #  (1) one row per SHARING, which is the question:  WHICH sharings sit on a pole, and how near.
    println("\n  (1) THE POLE CENSUS, BY SHARING.  `nearest` is the level whose excitation energy is closest to omega.")
    @printf("  %5s %11s %11s | %11s %7s %5s | %12s | %5s %5s %5s %5s\n", "#", "omega [eV]", "eps [a.u.]",
            "nearest [eV]", "sym", "rank", "min |den|", "<1.0", "<0.1", "<.01", "<.001")
    for  j  in  1:length(eps)
        mine = sort([r  for r in rows  if r[1] == j], by = r -> abs(r[5]))[1]
        @printf("  %5d %11.2f %11.4f | %11.2f %7s %5d | %12.6f | %5d %5d %5d %5d\n", j,
                (EI - EF - eps[j])*27.211386, eps[j], mine[4], mine[2], mine[3], abs(mine[5]),
                count(r -> r[1] == j && abs(r[5]) < 1.0,   rows), count(r -> r[1] == j && abs(r[5]) < 0.1,   rows),
                count(r -> r[1] == j && abs(r[5]) < 0.01,  rows), count(r -> r[1] == j && abs(r[5]) < 0.001, rows))
    end

    #  (2) every near-pole pair named on both sides, so a spike in an amplitude can be traced to a LEVEL.
    near = sort([r  for r in rows  if abs(r[5]) < NEAR], by = r -> abs(r[5]))
    @printf("\n  (2) EVERY PAIR WITH |den| < %.2f a.u., nearest first -- %d of %d.\n", NEAR, length(near), length(rows))
    if  isempty(near)
        println("      none:  no sharing of this scan lies near a pole of the electron-first sum.")
    else
        @printf("  %5s %11s | %7s %5s %11s | %12s %10s\n", "#", "omega [eV]", "sym", "rank", "E_n - E_f", "den [a.u.]",
                "x guard")
        for  r  in  near
            @printf("  %5d %11.2f | %7s %5d %11.2f | %12.6f %10.0f\n", r[1], (EI - EF - eps[r[1]])*27.211386, r[2],
                    r[3], r[4], r[5], abs(r[5])/1.0e-6)
        end
    end

    #  (3) the inner-shell-hole block, which is a property of the SPECTRUM and not of any sharing.
    spectrum = [r  for r in rows  if r[1] == 1]
    nBlock   = count(r -> r[4] > GAPEV, spectrum)
    println("\n", "="^124)
    @printf("  smallest |den| over all %d levels and all %d sharings:  %.6f a.u.  (sharing #%d, omega = %.2f eV)\n",
            Int(nLevels), length(eps), minimum(mins), argmin(mins), (EI - EF - eps[argmin(mins)])*27.211386)
    @printf("  sharings whose nearest pole is within %.2f a.u.:  %d of %d\n", NEAR, count(<(NEAR), mins), length(eps))
    @printf("  levels more than %.0f eV above E_f (inner-shell-hole block):  %d of %d\n", GAPEV, nBlock,
            length(spectrum))
    println("="^124)

    return( nothing )
end


report(greenFinal, EPS)
