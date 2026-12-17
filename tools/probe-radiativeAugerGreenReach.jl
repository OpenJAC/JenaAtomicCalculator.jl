#
#  CAN A GREEN EXPANSION OVER BOUND SINGLE EXCITATIONS CARRY THE ELECTRON-FIRST ORDERING AT ALL?
#  Written 17-Dec-2026 for priority item 3, fourth probe in the series and the first expensive one.  The chain so far:
#  `058883e9` built the electron-first term and the gauge ratio fell 19.71 -> 2.18 while the length-form rate rose
#  20.04x;  `probe-radiativeAugerDiagonalTerm.jl` showed the suspected n'=f diagram is parity-forbidden for an E1 line;
#  `probe-radiativeAugerGreenDepth.jl` showed 91 intermediates carry 2 % and the whole factor arrives in one step; and
#  `probe-radiativeAugerDenominators.jl` showed there is no pole -- the step is a 775 eV GAP in the level spectrum, the
#  1s-HOLE states of the final ion, reached because the expansion admits 1s->3l.
#
#  SO THE QUESTION IS NO LONGER DEPTH BUT KIND.  The dominant intermediate is 1s^1 2s^2 2p^4 3p^1: the K hole still
#  open, filled radiatively from 3p.  But 3p is ONE MEMBER of an np Rydberg series with a continuum above it, and a
#  Green expansion over BOUND single excitations can represent neither the series nor the continuum.  Summing n = 3
#  alone is arbitrary, so the test is whether the answer stabilizes as the series is extended or simply follows it.
#
#  THE ONE VARIABLE:  the reach of the final-ion expansion, `GreenSettings.nMax` and `.lValues`.  Everything else --
#  grid, initial-ion expansion, sharings, selected level, conventions -- is held fixed.
#
#  WHAT EACH OUTCOME MEANS, fixed here BEFORE the run:
#    * the length rate STABILIZES as the block grows -> the series saturates, the expansion is an adequate instrument,
#                                                       and the next test is the off-shell law.
#    * it CLIMBS MONOTONICALLY with the block         -> a bound expansion cannot carry this term.  Item 3 then needs a
#                                                       different construction, not a bigger run, and that is a finding
#                                                       about the APPROACH rather than about this module's arithmetic.
#    * it SWINGS without settling                     -> the two blocks' destructive interference is unconverged, which
#                                                       is the same verdict with a worse signature.
#
#  WHAT THIS PROBE CANNOT SEE:  it extends the BOUND series only.  Even a stable answer here leaves the CONTINUUM part
#  of the np series untested, and that part cannot be reached by adding shells -- so stabilization is necessary for the
#  approach to work and not sufficient.  It also says nothing about whether the term is correct;  that is the law test.
#
#  COST:  each arm rebuilds the whole six-symmetry final-ion expansion and then runs the line.  The baseline arm took
#  about a minute end to end;  the widest arm is several times that.  Every arm prints as it completes, so a run that
#  has died is distinguishable from one that is still working.
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf

setDefaults("print summary: open", "zzz-probe-radiativeAugerGreenReach.sum")
setDefaults("method: continuum, Galerkin")
setDefaults("method: normalization, Coulomb functions")
setDefaults("unit: rate", "a.u.")

grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 10.0)
nm   = Nuclear.Model(10.)
const EF    = -126.5088244299            # the selected final level, as the earlier probes report it
const GAPEV = 500.0                      # above this, a level carries an inner-shell hole rather than an optical one

iRep  = Representation("radiative Auger decay of 1s photoionized neon", nm, Radial.Grid(true),
                       [Configuration("1s 2s^2 2p^6")],
                       GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(),
                                       [LevelSymmetry(1//2, Basics.minus), LevelSymmetry(1//2, Basics.plus)], 3,
                                       GreenSettings(3, [0, 1], 0.01, true, LevelSelection()) ) )
green = generate(iRep, output=true)[ResultKeys.GreenChannels]

fSymmetries = [LevelSymmetry(0//1, Basics.plus),  LevelSymmetry(1//1, Basics.plus),  LevelSymmetry(2//1, Basics.plus),
               LevelSymmetry(0//1, Basics.minus), LevelSymmetry(1//1, Basics.minus), LevelSymmetry(2//1, Basics.minus)]

noLevels(gc) = sum(Int[length(c.gMultiplet.levels) for c in gc]; init=0)
noBlock(gc)  = sum(Int[count(lv -> (lv.energy - EF)*27.211386 > GAPEV, c.gMultiplet.levels) for c in gc]; init=0)

function oneArm(nMax::Int, lValues::Array{Int64,1})
    t0   = time()
    fRep = Representation("final-ion Green expansion", nm, Radial.Grid(true), [Configuration("1s^2 2s^2 2p^4")],
                          GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(), fSymmetries,
                                          3, GreenSettings(nMax, lValues, 0.01, true, LevelSelection()) ) )
    gf    = generate(fRep, output=true)[ResultKeys.GreenChannels]
    tGen  = time() - t0
    sett  = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], green, gf, 2, 2.0, 1, false,
                                    CoulombInteraction(), LineSelection(true, indexPairs=[(1,1)]))
    comp  = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger", grid=grid, nuclearModel=nm,
                               initialConfigs=[Configuration("1s 2s^2 2p^6")],
                               finalConfigs  =[Configuration("1s^2 2s^2 2p^4")], processSettings = sett )
    t1    = time()
    line  = perform(comp, output=true)[RadiativeAuger.Settings][1]
    #  `@printf` needs a LITERAL format string -- a concatenated one is rejected at macro expansion, which
    #  `Meta.parseall` cannot see because the syntax itself is valid.  So the line is assembled with `@sprintf`.
    sa = @sprintf(">>> REACH ARM nMax=%d l=%-9s %4d levels (%3d inner-shell)", nMax, string(lValues),
                  noLevels(gf), noBlock(gf))
    sb = @sprintf(", build %5.1f s, run %5.1f s, length %.8e, |Cou/Bab| %.4f", tGen, time()-t1,
                  line.totalRate.Babushkin, line.totalRate.Coulomb/line.totalRate.Babushkin)
    println(sa * sb);    flush(stdout)
    return( (nMax, lValues, noLevels(gf), noBlock(gf), line) )
end

#  the baseline FIRST, so a comparison exists even if a later arm dies
rows = [ oneArm(3, [0, 1]) ]
for  (nMax, lValues)  in  [ (3, [0, 1, 2]), (4, [0, 1]), (4, [0, 1, 2]) ]
    push!(rows, oneArm(nMax, lValues))
end

function report(rows)
    base = rows[1][5].totalRate.Babushkin
    println("\n", "="^126)
    println("  CAN A BOUND GREEN EXPANSION CARRY THE ELECTRON-FIRST ORDERING? -- item 3, reach scan on one Ne K-LL line")
    println("="^126)
    @printf("  %5s %-11s %8s %14s %18s %18s %11s %13s\n", "nMax", "lValues", "levels", "inner-shell",
            "Coulomb [a.u.]", "length [a.u.]", "|Cou/Bab|", "length/base")
    for  (nMax, lValues, nLev, nBlk, ln)  in  rows
        @printf("  %5d %-11s %8d %14d %18.8e %18.8e %11.4f %13.4f\n", nMax, string(lValues), nLev, nBlk,
                ln.totalRate.Coulomb, ln.totalRate.Babushkin, ln.totalRate.Coulomb/ln.totalRate.Babushkin,
                ln.totalRate.Babushkin/base)
    end
    println("="^126)
    return( nothing )
end

report(rows)
