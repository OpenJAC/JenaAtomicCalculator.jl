#
#  DOES THE ELECTRON-FIRST SUM CONVERGE, OR DOES ITS RATE SIMPLY TRACK THE NUMBER OF INTERMEDIATE LEVELS?
#  Written 17-Dec-2026 for priority item 3, third probe in the series.  The first showed that switching the
#  electron-first time ordering on improves the gauge ratio ninefold (19.71 -> 2.18) while multiplying the length-form
#  rate by 20.04;  the second (`tools/probe-radiativeAugerDiagonalTerm.jl`) showed that the whole effect sits in the
#  ODD-PARITY final-ion intermediates and that the suspected n'=f diagonal term is parity-forbidden for an E1 line --
#  the even-parity channels reproduce the one-ordering result to every digit.  Two candidates for the twentyfold
#  growth survive that elimination:  the sum is not converged, or the term carries a wrong factor.  THIS PROBE
#  SEPARATES THEM, and only this one is cheap.
#
#  THE ONE VARIABLE:  how many final-ion intermediates the sum is allowed, taken lowest-first by energy within each
#  Green channel.  Nothing is rebuilt and nothing is re-diagonalized -- the SAME expansion is truncated, so every arm
#  draws on identical orbitals, identical CI and identical continuum states.
#
#  WHAT EACH OUTCOME MEANS, fixed here BEFORE the run:
#    * the rate PLATEAUS well before the last level  -> the sum is converged within this expansion.  The twentyfold
#                                                       growth is then either real or a wrong factor, and the next
#                                                       test is the off-shell law, which this cannot address.
#    * the rate is STILL CLIMBING at the last level  -> the expansion is too shallow and no rate from it is quotable.
#                                                       A deeper expansion is then owed before anything else is run.
#    * the rate grows ROUGHLY LINEARLY in the count  -> the terms are adding incoherently, which for a coherent sum of
#                                                       amplitudes is a signature of a defect rather than of physics.
#    * the rate is NOT MONOTONE                      -> interference between intermediates;  physical, but then
#                                                       convergence must be judged on the sum and not on a count.
#
#  WHAT THIS PROBE CANNOT SEE:  it tests convergence WITHIN the given expansion only.  A plateau here does NOT show
#  that a deeper expansion -- higher n, more excitation classes -- would add nothing;  that needs a rebuild, which is
#  the expensive test this one is meant to decide the need for.  Nor can it distinguish converged-and-correct from
#  converged-and-wrong-by-a-factor:  no truncation scan can, and the off-shell law is what does.
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf

setDefaults("print summary: open", "zzz-probe-radiativeAugerGreenDepth.sum")
setDefaults("method: continuum, Galerkin")
setDefaults("method: normalization, Coulomb functions")
setDefaults("unit: rate", "a.u.")

grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 10.0)
nm   = Nuclear.Model(10.)

greenSettings = GreenSettings(3, [0, 1], 0.01, true, LevelSelection())
iRep  = Representation("radiative Auger decay of 1s photoionized neon", nm, Radial.Grid(true),
                       [Configuration("1s 2s^2 2p^6")],
                       GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(),
                                       [LevelSymmetry(1//2, Basics.minus), LevelSymmetry(1//2, Basics.plus)],
                                       3, greenSettings) )
green = generate(iRep, output=true)[ResultKeys.GreenChannels]

fSymmetries = [LevelSymmetry(0//1, Basics.plus),  LevelSymmetry(1//1, Basics.plus),  LevelSymmetry(2//1, Basics.plus),
               LevelSymmetry(0//1, Basics.minus), LevelSymmetry(1//1, Basics.minus), LevelSymmetry(2//1, Basics.minus)]
fRep  = Representation("final-ion Green expansion for radiative Auger", nm, Radial.Grid(true),
                       [Configuration("1s^2 2s^2 2p^4")],
                       GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(),
                                       fSymmetries, 3, greenSettings) )
greenFinal = generate(fRep, output=true)[ResultKeys.GreenChannels]

#  keep the `nKeep` lowest levels of each channel;  the levels are sorted explicitly rather than assumed ordered.
function truncate(gc::Array{GreenChannel,1}, nKeep::Int)
    out = GreenChannel[]
    for  c  in  gc
        levels = sort(c.gMultiplet.levels, by = lv -> lv.energy)
        levels = levels[1:min(nKeep, length(levels))]
        isempty(levels)  &&  continue
        push!(out, GreenChannel(c.symmetry, Multiplet(c.gMultiplet.name, levels)))
    end
    return( out )
end
noLevels(gc::Array{GreenChannel,1}) = sum(Int[length(c.gMultiplet.levels) for c in gc]; init=0)

function runLine(label::String, gFinal::Array{GreenChannel,1})
    settings = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], green, gFinal, 2, 2.0, 1, false,
                                       CoulombInteraction(), LineSelection(true, indexPairs=[(1,1)]))
    comp = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger, " * label, grid=grid,
                              nuclearModel=nm, initialConfigs=[Configuration("1s 2s^2 2p^6")],
                              finalConfigs  =[Configuration("1s^2 2s^2 2p^4")], processSettings = settings )
    t0    = time()
    lines = perform(comp, output=true)[RadiativeAuger.Settings]
    @printf(">>> PROBE %-12s %4d level(s), %5.1f s\n", label, noLevels(gFinal), time()-t0)
    return( lines[1] )
end

base  = runLine("nKeep=0",  GreenChannel[])
rows  = [(0, noLevels(GreenChannel[]), base)]
for  nKeep  in  [1, 2, 4, 8, 16, 32, 64]
    gf = truncate(greenFinal, nKeep)
    push!(rows, (nKeep, noLevels(gf), runLine("nKeep=$nKeep", gf)))
    noLevels(gf) == noLevels(greenFinal)  &&  break
end

#  the report is a FUNCTION rather than top-level code:  a `for` loop at top level puts its assignments in a new
#  local scope, so a running total written there is not the global of the same name.
function report(rows, base)
    println("\n", "="^120)
    println("  DOES THE ELECTRON-FIRST SUM CONVERGE? -- priority item 3, truncation scan on one Ne K-LL line")
    println("="^120)
    @printf("  %8s %8s %18s %18s %11s %13s %13s\n", "nKeep", "levels", "Coulomb [a.u.]", "length [a.u.]",
            "|Cou/Bab|", "length/base", "d(length) %")
    prev = 0.0
    for  (nKeep, nLev, ln)  in  rows
        d  = prev == 0.0 ? NaN : 100*(ln.totalRate.Babushkin - prev)/prev
        ds = isnan(d) ? "--" : @sprintf("%+.3f", d)
        @printf("  %8d %8d %18.8e %18.8e %11.4f %13.4f %13s\n", nKeep, nLev, ln.totalRate.Coulomb,
                ln.totalRate.Babushkin, ln.totalRate.Coulomb/ln.totalRate.Babushkin,
                ln.totalRate.Babushkin/base.totalRate.Babushkin, ds)
        prev = ln.totalRate.Babushkin
    end
    println("="^120)
    return( nothing )
end

report(rows, base)
