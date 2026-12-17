#
#  DOES THE REPAIRED ELECTRON-FIRST TIME ORDERING RUN AT ALL, AND DOES IT MOVE THE GAUGE RATIO?
#  Written 17-Dec-2026 for priority item 3, immediately after the term was built, because the control that proved the
#  repair changes nothing for existing callers could not execute a single line of the new code:  nothing in the
#  repository supplies a non-empty `RadiativeAuger.Settings.greenFinal`.  This file is that first execution.
#
#  THE ONE QUESTION, with one variable:  the SAME Ne K-LL line is computed twice and nothing differs between the two
#  runs but `greenFinal` -- empty in run A, the final-ion Green expansion in run B.  Same grid, same orbitals, same
#  sharings, same selected level, same conventions.
#
#  WHAT EACH OUTCOME MEANS, fixed here BEFORE the run so the reading is not chosen afterwards:
#    * run B raises                      -> the term is wrong as written;  the message says where.
#    * B identical to A, to every digit  -> the new branch never executed.  Either no final-ion level couples to the
#                                           initial symmetry, or the loop was not entered;  the skip counter says which.
#    * B differs and |Cou/Bab| FALLS     -> the missing term is contributing in the direction the item predicts.
#    * B differs and the ratio RISES     -> it contributes with the wrong sign or the wrong factor.  A finding either way.
#
#  WHAT THIS PROBE CANNOT SEE, stated because a probe owes the sentence:  it does NOT validate the second ordering.
#  A ratio that improves is consistent with a correct term and equally with a wrong term of roughly the right size, and
#  the Green expansion below is SMALL (3 levels per symmetry, single excitations only) -- so a residual ratio away from
#  unity may be the expansion rather than the amplitude.  Nothing here earns a `Last successful` date for anybody.
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf

setDefaults("print summary: open", "zzz-probe-radiativeAugerElectronFirst.sum")
setDefaults("method: continuum, Galerkin")
setDefaults("method: normalization, Coulomb functions")
setDefaults("unit: rate", "a.u.")

grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 10.0)
nm   = Nuclear.Model(10.)

#  (1) the expansion of the INITIAL ion, 1s 2s^2 2p^6, exactly as branch (a) of examples/example-Dk.jl builds it;  it
#      feeds the photon-first ordering and is the same in both runs.
greenSettings = GreenSettings(3, [0, 1], 0.01, true, LevelSelection())
iRep  = Representation("radiative Auger decay of 1s photoionized neon", nm, Radial.Grid(true),
                       [Configuration("1s 2s^2 2p^6")],
                       GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(),
                                       [LevelSymmetry(1//2, Basics.minus), LevelSymmetry(1//2, Basics.plus)],
                                       3, greenSettings) )
green = generate(iRep, output=true)[ResultKeys.GreenChannels]

#  (2) the expansion of the FINAL ion, 1s^2 2s^2 2p^4 -- ONE ELECTRON FEWER, which is the whole point.  The intermediate
#      scattering state (n', epsilon kappa) must couple to the INITIAL symmetry 1/2+, so with the partial waves this
#      line uses (kappa = -1, 1, -2, 2) the final-ion levels that can contribute carry J = 0, 1, 2 in BOTH parities:
#      an even-l partial wave needs an even n', an odd-l one an odd n'.  All six are built rather than guessed at.
fSymmetries = [LevelSymmetry(0//1, Basics.plus),  LevelSymmetry(1//1, Basics.plus),  LevelSymmetry(2//1, Basics.plus),
               LevelSymmetry(0//1, Basics.minus), LevelSymmetry(1//1, Basics.minus), LevelSymmetry(2//1, Basics.minus)]
fRep  = Representation("final-ion Green expansion for radiative Auger", nm, Radial.Grid(true),
                       [Configuration("1s^2 2s^2 2p^4")],
                       GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(),
                                       fSymmetries, 3, greenSettings) )
greenFinal = generate(fRep, output=true)[ResultKeys.GreenChannels]

@printf("\n>>> PROBE: initial-ion expansion carries %d Green channels;  final-ion expansion carries %d.\n",
        length(green), length(greenFinal))
for  gc  in  greenFinal
    @printf(">>>   final-ion channel %-8s  %d level(s)\n", string(gc.symmetry), length(gc.gMultiplet.levels))
end

#  (3) the two runs.  `runLine` differs between them in `greenFinal` alone.
function runLine(label::String, gFinal::Array{GreenChannel,1})
    settings = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], green, gFinal, 2, 2.0, 1, false,
                                       CoulombInteraction(), LineSelection(true, indexPairs=[(1,1)]))
    comp = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger, " * label, grid=grid, nuclearModel=nm,
                              initialConfigs=[Configuration("1s 2s^2 2p^6")],
                              finalConfigs  =[Configuration("1s^2 2s^2 2p^4")],
                              processSettings = settings )
    t0    = time()
    lines = perform(comp, output=true)[RadiativeAuger.Settings]
    @printf(">>> PROBE run %s finished in %.1f s, %d line(s).\n", label, time()-t0, length(lines))
    return( lines[1] )
end

lineA = runLine("A (greenFinal EMPTY -- photon-first ordering alone)", GreenChannel[])
lineB = runLine("B (greenFinal GIVEN -- both time orderings)",         greenFinal)

#  (4) the comparison.
rA = lineA.totalRate.Coulomb / lineA.totalRate.Babushkin
rB = lineB.totalRate.Coulomb / lineB.totalRate.Babushkin
println("\n", "="^118)
println("  PROBE RESULT -- priority item 3, the electron-first time ordering of RadiativeAuger")
println("="^118)
@printf("  %-44s %18s %18s %14s\n", "quantity", "A: one ordering", "B: both", "B/A")
@printf("  %-44s %18.10e %18.10e %14.4f\n", "total rate, Coulomb (velocity)  [a.u.]",
        lineA.totalRate.Coulomb, lineB.totalRate.Coulomb, lineB.totalRate.Coulomb/lineA.totalRate.Coulomb)
@printf("  %-44s %18.10e %18.10e %14.4f\n", "total rate, Babushkin (length)  [a.u.]",
        lineA.totalRate.Babushkin, lineB.totalRate.Babushkin, lineB.totalRate.Babushkin/lineA.totalRate.Babushkin)
@printf("  %-44s %18.4f %18.4f %14.4f\n", "|Coulomb / Babushkin|", rA, rB, rB/rA)
println("="^118)
if      lineA.totalRate.Coulomb == lineB.totalRate.Coulomb  &&  lineA.totalRate.Babushkin == lineB.totalRate.Babushkin
    println("  VERDICT: the two runs agree to every digit -- THE NEW BRANCH DID NOT CONTRIBUTE.  Read the skip counts")
    println("           printed above:  either no final-ion level couples to 1/2+, or the loop was never entered.")
elseif  abs(rB - 1.0) < abs(rA - 1.0)
    @printf("  VERDICT: the ratio moved TOWARD unity, %.4f -> %.4f.  The missing term contributes in the predicted\n", rA, rB)
    println("           direction.  This is NOT validation -- see the header on what this probe cannot see.")
else
    @printf("  VERDICT: the ratio moved AWAY from unity, %.4f -> %.4f.  The term runs but does not cancel the\n", rA, rB)
    println("           off-shell error;  wrong sign, wrong factor or an incomplete expansion.  A finding either way.")
end
println("="^118)
