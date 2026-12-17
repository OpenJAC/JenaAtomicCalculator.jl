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
#  WHAT IT CANNOT SEE, stated because a diagnostic owes the sentence:  it reads ENERGIES ONLY.  A term with a
#  comfortable denominator can still dominate through its matrix elements -- which is exactly what happens here -- so
#  a clean bill from this probe is not a clean bill for the sum.  It also takes E_i, E_f and the sharings as GIVEN
#  rather than recomputing them, so a run against a different grid or ion must pass its own.
#
#  ARGS:  E_i  E_f  eps1,eps2   (all in a.u.;  eps are the ELECTRON energies of the sharings).  The defaults are the
#  Ne K-LL case above, so a bare invocation reproduces the calibration run exactly.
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

function report(gf)
    println("\n", "="^112)
    println("  ELECTRON-FIRST DENOMINATORS  den = E_i - epsilon - E_n'   (a term is dropped only below 1e-6 a.u.)")
    println("="^112)
    @printf("  %-9s %5s %15s %13s %13s %11s\n", "symmetry", "rank", "E_n - E_f [eV]", "den, eps#1", "den, eps#2",
            "min |den|")
    mins = Float64[];    nBlock = 0
    for  c  in  gf
        levels = sort(c.gMultiplet.levels, by = lv -> lv.energy)
        for  (i, lv)  in  enumerate(levels)
            d1 = EI - EPS[1] - lv.energy;    d2 = EI - EPS[2] - lv.energy
            push!(mins, min(abs(d1), abs(d2)))
            (lv.energy - EF)*27.211386 > GAPEV  &&  (nBlock = nBlock + 1)
            #  only the first two ranks and the neighbourhood of the gap are printed;  the rest is uniform
            if  i <= 2  ||  (i >= 16 && i <= 34)
                @printf("  %-9s %5d %15.2f %13.4f %13.4f %11.4f\n", string(c.symmetry), i,
                        (lv.energy - EF)*27.211386, d1, d2, min(abs(d1), abs(d2)))
            end
        end
    end
    println("="^112)
    @printf("  smallest |den| over all %d levels and both sharings:  %.6f a.u.\n", length(mins), minimum(mins))
    @printf("  levels with |den| < 1.0: %d;   < 0.1: %d;   < 0.01: %d   -- all three are zero when there is no pole\n",
            count(<(1.0), mins), count(<(0.1), mins), count(<(0.01), mins))
    @printf("  levels more than %.0f eV above E_f (inner-shell-hole block):  %d of %d\n", GAPEV, nBlock, length(mins))
    println("="^112)
    return( nothing )
end

report(greenFinal)
