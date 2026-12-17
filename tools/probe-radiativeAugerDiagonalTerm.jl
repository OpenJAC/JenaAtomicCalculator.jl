#
#  WHERE DOES THE TWENTYFOLD GROWTH OF THE LENGTH-FORM RATE COME FROM?
#  Written 17-Dec-2026 for priority item 3, directly after `tools/probe-radiativeAugerElectronFirst.jl` showed that
#  switching the electron-first time ordering on multiplies the Babushkin (length) rate by 20.04 while improving the
#  gauge ratio ninefold.  A 2.6 % K-LL yield carried by that factor becomes about 50 %, which is unphysical for a
#  satellite, so the improved ratio must not be read as the repair working until the factor is accounted for.
#
#  THE SUSPECT THIS PROBE TESTS, and it is the one the maintainer has a ruling to make on:  the final-ion Green
#  expansion is built from `1s^2 2s^2 2p^4`, which IS the final configuration, so the sum CONTAINS the final level
#  itself.  The n' = f term is the photon emitted by the FREE ELECTRON rather than by the ion, its denominator is
#  exactly omega, and it is in the sum unflagged.
#
#  FIVE ARMS, one variable each, and the reference configuration's parity is what makes the middle three sharp:
#  `1s^2 2s^2 2p^4` is EVEN, so an odd-parity Green channel cannot contain f at all while an even one can.
#      A  greenFinal empty                        ... the photon-first ordering alone, the baseline
#      B  all six channels                        ... the state committed in 058883e9
#      C  odd-parity channels only                ... CANNOT contain f;  pure single-excitation intermediates
#      D  even-parity channels only               ... CAN contain f, and contains the whole reference configuration
#      E  all six, minus levels degenerate with f ... the SURGICAL cut:  the strict n' = f term and nothing else
#
#  WHAT EACH OUTCOME MEANS, fixed here BEFORE the run:
#    * E ~ A, far below B        -> the strict diagonal term IS essentially the whole effect.  Then the number waits
#                                   on the maintainer's ruling about that diagram and on nothing else.
#    * E ~ B                     -> the strict diagonal term is negligible;  look to D versus C next.
#    * D >> C                    -> the growth sits in the channels that carry the reference configuration, so it is
#                                   the near-diagonal structure rather than one term.
#    * C >~ D                    -> genuine excited-state structure;  the diagonal term is NOT the explanation and
#                                   the next question is expansion convergence.
#
#  WHAT THIS PROBE CANNOT SEE:  rates are |amplitude|^2 summed over channels, so the arms do NOT decompose additively
#  and no arm's rate is a "contribution".  This localises the growth to a class of intermediate states;  it does not
#  partition it.  It also says nothing about whether the surviving term is CORRECT -- that is the off-shell law test,
#  which is a separate run.
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf

setDefaults("print summary: open", "zzz-probe-radiativeAugerDiagonalTerm.sum")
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

#  the three cuts.  A channel or a level that survives is copied unchanged;  nothing is re-diagonalized.
function keepChannels(gc::Array{GreenChannel,1}; parity=nothing, dropNear=nothing, tol::Float64=1.0e-3)
    out = GreenChannel[]
    for  c  in  gc
        if  !isnothing(parity)  &&  c.symmetry.parity != parity    continue    end
        levels = c.gMultiplet.levels
        if  !isnothing(dropNear)
            levels = [lv  for lv in levels  if  abs(lv.energy - dropNear) > tol]
        end
        isempty(levels)  &&  continue
        push!(out, GreenChannel(c.symmetry, Multiplet(c.gMultiplet.name, levels)))
    end
    return( out )
end
noLevels(gc::Array{GreenChannel,1}) = sum(Int[length(c.gMultiplet.levels) for c in gc]; init=0)

function runLine(label::String, gFinal::Array{GreenChannel,1})
    settings = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], green, gFinal, 2, 2.0, 1, false,
                                       CoulombInteraction(), LineSelection(true, indexPairs=[(1,1)]))
    comp = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger, arm " * label, grid=grid,
                              nuclearModel=nm, initialConfigs=[Configuration("1s 2s^2 2p^6")],
                              finalConfigs  =[Configuration("1s^2 2s^2 2p^4")], processSettings = settings )
    t0    = time()
    lines = perform(comp, output=true)[RadiativeAuger.Settings]
    @printf(">>> PROBE arm %s:  %d final-ion level(s) in %d channel(s), %.1f s\n",
            label, noLevels(gFinal), length(gFinal), time()-t0)
    return( lines[1] )
end

lineA = runLine("A", GreenChannel[])
eF    = lineA.finalLevel.energy
@printf(">>> PROBE: the selected final level sits at E_f = %.10f a.u.;  arm E drops any final-ion level within 1e-3 of it.\n", eF)
lineB = runLine("B", greenFinal)
lineC = runLine("C", keepChannels(greenFinal, parity=Basics.minus))
lineD = runLine("D", keepChannels(greenFinal, parity=Basics.plus))
lineE = runLine("E", keepChannels(greenFinal, dropNear=eF))

println("\n", "="^122)
println("  WHERE THE LENGTH-FORM GROWTH SITS -- priority item 3, five arms on one Ne K-LL line")
println("="^122)
@printf("  %-3s %-34s %16s %16s %10s %12s\n", "arm", "final-ion intermediates", "Coulomb [a.u.]", "length [a.u.]",
        "|Cou/Bab|", "length / A")
for  (lab, descr, ln)  in  [("A", "none (photon-first alone)",        lineA), ("B", "all six channels",            lineB),
                            ("C", "odd parity only -- cannot hold f", lineC), ("D", "even parity only -- holds f", lineD),
                            ("E", "all six, minus the n'=f level",    lineE)]
    @printf("  %-3s %-34s %16.8e %16.8e %10.4f %12.4f\n", lab, descr, ln.totalRate.Coulomb, ln.totalRate.Babushkin,
            ln.totalRate.Coulomb/ln.totalRate.Babushkin, ln.totalRate.Babushkin/lineA.totalRate.Babushkin)
end
println("="^122)
