
"""
`module  JAC.RadiativeAuger`  
... a submodel of JAC that contains all methods for computing radiative Auger and autoionization amplitudes and rates.

    In the radiative Auger effect an inner-shell vacancy is filled while ONE photon and ONE electron share the transition energy
    continuously, `omega + epsilon = E_i - E_f`. The final state carries the same two outer-shell holes as a normal Auger decay,
    so the photon band ends at the energy of the corresponding Auger ELECTRON and lies below the diagram X-ray line, with a
    typical intensity of 1e-3 .. 1e-2 of it. The amplitude is second order and is formed over a Green expansion.

    STATUS, 15-Dec-2026: THE PARKING IS LIFTED BY THE MAINTAINER, and the module computes for the first time. It may be used,
    with the one reservation in the closing paragraph. What was wrong until this date is worth stating, because it was not a
    missing feature: the channel and energy-sharing machinery was complete and `computeAmplitudesProperties` was a STUB that
    returned a hard-coded `phase = 1.3`, an `amplitude = 1.0im` and an `EmProperty(-1., -1.)`, while `computeLines` handed the
    UNEVALUATED line list to all four of its display calls -- so every rate this module printed was the `EmProperty(0., 0.)`
    written at initialization, whatever had been computed. Three further faults made it unreachable or wrong on its face:
    `Settings` was a bare struct rather than `<: AbstractProcessSettings`, so `Basics.perform` could not dispatch on it at all;
    `displayDifferentialRates` formed the transition energy as final minus initial where every sibling method forms it the
    other way, so the two printed tables carried opposite signs for one line; and the nuclear model never reached the module,
    so no continuum orbital could be generated.

    WHAT IS NOW KNOWN, measured on 1s-photoionized neon (`examples/example-Dk.jl`): the K-LL band's upper edge comes out at
    8.1069e+02 eV, which is the K-LL Auger electron energy and correctly below the Ne K-alpha line at 848.6 eV; the
    differential rate rises four orders of magnitude across the band and piles up at that edge, which is the shape the process
    must have; and `testModule_RadiativeAuger` holds four exact invariants of the computation -- energy conservation per
    sharing, the printed total against the Gauss-Legendre sum of the printed differential rates, finite positive rates in both
    gauges, and the band lying below the diagram line.

    AND WHAT IS NOT: THE ABSOLUTE SCALE, AND THE COULOMB COLUMN IS WORSE THAN UNCONVERGED. Branch (d) of the example file
    forms the yield relative to the parent diagram line, which is the quantity experiment reports, and it localises the fault:
    the Ne K-alpha rate comes out at 1.72880e-04 a.u., a radiative width of 4.7e-03 eV against the 4.5e-03 eV implied by the
    measured K fluorescence yield, with the two gauges 3.7 % apart -- so the one-photon operator and the gauge machinery are
    SOUND, and whatever is wrong is wrong in the SECOND-ORDER SUM. The yields this block quoted on 15-Dec-2026 -- Babushkin
    2.6 %, Coulomb 55 % -- ARE SUPERSEDED TWICE OVER, by the second time ordering of 17-Dec and by the rate prefactor of
    19-Dec; the current figures stand in the closing STATUS block. WHAT DOES STAND IS THE BAR THEY WERE JUDGED AGAINST, AND
    IT MUST BE READ ON ONE DENOMINATOR. The reported light-element yields of 1e-3 .. 1e-2 are fractions of the K-alpha
    DIAGRAM LINE, as is krypton K-MM at 0.77 % of Kalpha_1,3. THE OFTEN-QUOTED ARGON K-MM FIGURE OF 4 % IS A FRACTION OF
    Kbeta_1,3 AND NOT OF Kalpha: reduced to a common K-alpha denominator it is 0.52 %, so it AGREES with that band to a
    factor 1.5 rather than widening it. Quoted among K-alpha fractions it makes a yield of several per cent look
    corroborated, and that is the one way this block has misled a reader.

    THE SHARING QUADRATURE, WHICH THIS BLOCK CALLED UNCONVERGED ON THE MORNING OF 15-Dec-2026, IS CONVERGED SINCE THAT
    AFTERNOON, and the sentence calling the yield a LOWER BOUND is WITHDRAWN. What it rested on -- "6 to 10 sharings moved
    the band by 25 %" -- was true and had two causes rather than one, which is why fixing only the mesh would not have been
    enough: about 15 % of it was the plain quadrature missing the photon-rich edge where this process keeps almost all of
    its strength, and the rest was an asymptotic-sine normalization inflating the slowest-electron node as that node crept
    toward threshold. So `gradingPower` (above) and the Coulomb-function normalization had to arrive together. The evidence
    that it is now settled is two INDEPENDENT rules agreeing rather than one rule repeating itself: the plain rule at 24
    sharings gives 4.550138e-06 a.u. and the graded rule at 16 gives 4.550136e-06, from differently placed nodes and
    differently weighted sums, while ten graded sharings reach that to 7e-5. The full table is in branch (d) of the example.

    AND CONVERGED IS NOT CORRECT -- the distinction matters more here than anywhere else in this module. The sum is now
    being FORMED properly; the gauge ratio of about 20 is untouched by any of it, the absolute scale remains unvalidated,
    and the fault stays where it was localised, in the second-order sum. DO NOT READ THE ACTIVITY OF 15-Dec-2026 AS
    VALIDATION: the four invariants of the test all hold for an amplitude wrong by any constant factor, two quadrature
    rules agreeing says only that they integrate the same function, and no `Last successful` date in
    `examples/example-Dk.jl` was earned or written.

    THE GAUGE RATIO IS EXPLAINED, 16-Dec-2026, AND IT IS A DEFECT OF THIS MODULE AND NOT A LIMIT OF THE APPROXIMATION:
    THE SECOND TIME ORDERING IS IDENTICALLY ZERO AND ALWAYS HAS BEEN. `RadiativeAuger.amplitude` summed the electron-first
    term over the Green levels carrying the symmetry of the INITIAL level, and every one of its photon factors
    `<(f, epsilon kappa) || O^(gamma,L) || n>` came back exactly 0.0 -- measured over all 11 such levels, in both gauges and
    at every sharing. The reason holds for every line this module can ever compute and owes nothing to neon or to the size
    of the expansion: a level `n` of the initial ion still carries the inner-shell VACANCY, the final state has it FILLED
    and an electron in the CONTINUUM, so the two differ by TWO electron jumps where a one-particle operator moves one. The
    electron factor of that same term was wrong as well and the zero concealed it: `AutoIonization.amplitude` was handed a
    BOUND level in the slot that must hold an ion plus a free electron, and returned an ordinary bound-bound two-body matrix
    element of 1.2 to 3.0 a.u., orders above every amplitude in the live term. BOTH HALVES WERE WRONG AND THEIR PRODUCT WAS
    ZERO, which is why only one of the two errors was ever visible.

    AND THE MISSING TERM IS PRECISELY WHAT THE GAUGE RATIO MEASURES, which is what makes that ratio the right test of the
    repair rather than a nuisance. The two orderings sit off the energy shell by `(E_i - E_n)` and `(E_n - E_t)`, which SUM
    TO `omega`, so each is built to cancel the other's error. Measured off-shell on the Ne K-alpha pair,
    `|A_Coulomb / A_Babushkin| = 0.982 * (E_i - E_f) / omega` to four digits across a hundredfold range of `omega`: the
    length form is strictly proportional to the photon energy it is given, the velocity form changes by one part in a
    thousand while that energy changes a hundredfold, and at the physical energy the two agree to 1.8 % -- which squares to
    the 3.7 % already seen in the K-alpha rate. With one ordering dead nothing cancels, so the velocity form keeps the whole
    mismatch, about `((E_i - E_f) / omega)^2` at the top of the band, and that is the 20.

    THE SECOND ORDERING IS BUILT SINCE 17-Dec-2026, AND IT TOOK A SECOND GREEN EXPANSION RATHER THAN A FIX AT THE CALL SITE.
    `Settings` gained a `greenFinal` field holding the expansion of the FINAL ion -- one electron fewer than the one `green`
    carries -- and `RadiativeAuger.amplitude` sums the electron-first term over it, coupling each of its levels to the SAME
    continuum orbital the final scattering state carries, at the symmetry of the INITIAL level, since `V^(e-e)` is a scalar.
    That is what makes the term non-zero: a final-ion level differs from `f` by ONE bound electron, which the one-particle
    photon operator can connect, where a level of `green` differs by two. The spectator recoupling is done by
    `Basics.generateLevelWithExtraElectron` and the many-electron machinery, so no angular factor is assembled by hand.
    AN EMPTY `greenFinal` IS THE DEFAULT and leaves the second ordering out, which is exactly the behaviour of every run
    before that date; it is reported in every printout rather than passed over, and a nine-argument `Settings` constructor
    is kept so that code written against the earlier struct still works.

    AND THE COULOMB COLUMN IS DISPLAYED AGAIN WHEN, AND ONLY WHEN, BOTH ORDERINGS ARE IN. Both components were always
    COMPUTED AND STORED in every `sharing.differentialRate` and `line.totalRate`; what changed is that the rate tables now
    show the velocity column too once `greenFinal` is non-empty. With only the photon-first ordering that column carries
    the whole off-shell error of a single term and is not a rate, so it stays out of the table and out of any quoted number.

    WHAT IS STILL OWED, AND IT IS THE WHOLE POINT OF THE REPAIR: the second ordering has been WRITTEN, not VALIDATED. The
    test is the gauge ratio, and it is a sharp one, because the law `|A_Coulomb / A_Babushkin| = 0.982 * (E_i - E_f) / omega`
    is the signature of ONE ordering acting alone. A correct second term must therefore make that law FAIL and bring the
    ratio toward unity; until it has been shown to do so on a real line, the Coulomb column is unproven rather than
    repaired, and no absolute rate from this module is quotable. The suite cannot settle this -- the four invariants of
    `testModule_RadiativeAuger` hold for an amplitude wrong by any constant factor.

    AND THE SECOND PARITY THE EXAMPLE ASKS FOR IS NOW USED. `examples/example-Dk.jl` and `TestFrames.testModule_RadiativeAuger`
    build the Green expansion for BOTH J = 1/2 parities; with only the photon-first ordering alive just one of them was ever
    read, which cost time and no accuracy. The electron-first term reaches the other, so that request has stopped being
    waste -- but note that it is `greenFinal`, the FINAL-ion expansion, that the new term consumes, and neither file builds
    one yet.

    STATUS, 19-Dec-2026: PARKED BY THE MAINTAINER UNTIL A REAL APPLICATION FOR THIS PROCESS ARISES. Nothing here is broken in
    the way the blocks above describe -- the module computes, both time orderings are in, the sharing quadrature is converged
    and the rate conversion is right since this date. What is missing is the last factor of about two in the ABSOLUTE SCALE,
    and it is not worth hunting while nobody is waiting for the number. DO NOT PICK THIS UP WITHOUT ASKING: not to re-measure
    the yield, not to widen an expansion, and above all not to adjust any factor until the published band is reached, which
    is the one action that would destroy the evidence the next reader needs.

    WHAT IS KNOWN, so that it can be resumed from. The repair of 17-Dec was to be judged by two tests, and they came out
    differently. (1) THE OFF-SHELL LAW HAD TO FAIL, and it does: with the photon-first ordering alone the channel-summed
    `sqrt(rate_Coulomb/rate_Babushkin) / ((E_i - E_f)/omega)` plateaus at 2.486 to four digits over a hundredfold range of
    `omega`, which is the signature of one term acting alone; with both orderings there is no plateau at all (2.13, 1.81,
    1.31, 1.22, 1.60, 4.71 over that same range). So the second term is doing what a second term must. (2) THE ABSOLUTE
    YIELD HAD TO LAND IN THE PUBLISHED BAND, AND IT DOES NOT: 1s-photoionized neon gives a K-LL band of 1.911e-02 of its
    parent K-alpha in the length form and 9.811e-02 in the velocity form, against the 1e-3 .. 1e-2 reported for light
    elements -- so 1.9 times the top of that band, a width of 8.99e-05 hbar eV, with the two gauges still a factor 4.95
    apart.

    THE THREE CANDIDATES NAMED FOR THAT GAP ARE ALL CLOSED, which is why the item was parked rather than continued. The
    `n' = f` diagonal term of the electron-first sum CANNOT CONTRIBUTE HERE and was measured dead: its photon factor carries
    the SAME continuum orbital on both sides, so an E1 operator needs parity(n') != parity(f), and the neon final
    configuration `1s^2 2s^2 2p^4` is even -- every even-parity electron-first channel is identically zero, confirmed to six
    digits by removing the level and by splitting the sum by parity. The expansions were widened and the band moved by a
    factor 2.99 before settling. The sharing-to-level accounting was checked term by term. Whatever carries the remaining
    factor of two has not been named, and naming it is the work this item is waiting for.

    AND DO NOT READ THE EDIT OF 19-Dec-2026 AS PROGRESS TOWARD THAT BAND. It corrected a DIMENSIONAL defect -- the sharing
    rate was formed with the `2 pi` of `DoubleAutoIonization`, where it is correct, instead of the photon's own
    `8 pi alpha omega/(2J_i+1)` -- and it was verified to multiply every differential rate by exactly `4 alpha omega/(2J_i+1)`
    and nothing else, over 45 sharings spanning omega = 20.8 to 807.0 eV. That it happens to move the yield toward the band
    is a consequence of the correction and not evidence for it; a factor of any size would have moved it too. The four
    invariants of `testModule_RadiativeAuger` continue to hold for an amplitude wrong by any constant factor, and no
    `Last successful` date in `examples/example-Dk.jl` has been earned.
"""
module RadiativeAuger

using Printf, ..AngularMomentum, ..AtomicState, ..AutoIonization, ..Basics, ..Bsplines, ..Continuum, ..Defaults, 
                ..ManyElectron, ..Nuclear, ..Radial, ..PhotoEmission, ..TableStrings

"""
`struct  RadiativeAuger.Settings  <:  AbstractProcessSettings`  
    ... defines a type for the settings in estimating radiative-Auger and autoionization rates.

    + multipoles              ::Array{EmMultipole}      ... Specifies the multipoles of the radiation field that are to be included.
    + gauges                  ::Array{UseGauge}         ... Specifies the gauges to be included into the computations.
    + green                   ::Array{GreenChannel,1}   ... Precalculated and user-specified Green function of the ion;  it carries the SAME
                                                            number of electrons as the initial level, and feeds the photon-first ordering.
    + greenFinal              ::Array{GreenChannel,1}   ... Green function of the FINAL ion, one electron fewer, over which the
                                                            electron-first time ordering is summed.  An EMPTY list leaves that ordering out
                                                            and says so in every printout;  it is the default, so a caller that knows
                                                            nothing of this field keeps exactly the behaviour of 16-Dec-2026.
    + greenFinalWidth         ::Float64                 ... Width Gamma (a.u.) of the intermediate levels of the electron-first ordering,
                                                            entering its denominator as `E_i - epsilon - E_n' + i Gamma/2`.  It is needed
                                                            because that denominator vanishes whenever the photon energy equals an
                                                            excitation energy of the final ion, where the intermediate is a REAL cascade
                                                            step rather than a virtual one and carries a lifetime.  ZERO is the default and
                                                            leaves the sum undamped, which reproduces every earlier number exactly and is
                                                            sound only away from those resonances;  a warning fires where it is not.
    + NoEnergySharings        ::Int64                   ... Number of energy sharings that are used in the computations for each line.
    + gradingPower            ::Float64                 ... Grading of the energy-sharing quadrature toward the photon-rich end of the
                                                            band, where this process puts almost all of its strength; 1.0 is the plain
                                                            Gauss-Legendre rule and 2.0 the default. See the note below the struct.
    + printBefore             ::Bool                    ... True, if all energies and lines are printed before their evaluation.
    + operator                ::AbstractEeInteraction   ... Auger operator that is to be used for evaluating the Auger amplitudes: 
                                                            allowed values are: CoulombInteraction(), BreitInteraction(), ...
    + lineSelection           ::LineSelection           ... Specifies the selected levels, if any.
"""
struct Settings  <:  AbstractProcessSettings
    multipoles                ::Array{EmMultipole}
    gauges                    ::Array{UseGauge}
    green                     ::Array{GreenChannel,1}
    greenFinal                ::Array{GreenChannel,1}
    greenFinalWidth           ::Float64
    NoEnergySharings          ::Int64 
    gradingPower              ::Float64
    printBefore               ::Bool   
    operator                  ::AbstractEeInteraction 
    lineSelection             ::LineSelection 
end 


# WHY `gradingPower` DEFAULTS TO 2.0 HERE AND TO 1.0 IN `Basics.determineEnergySharings`, measured 15-Dec-2026 on the
# K-LL band of 1s-photoionized neon.  This process puts almost all of its strength where the ELECTRON is slow and the
# photon carries nearly the whole transition energy:  over 24 sharings the differential rate climbs eleven orders of
# magnitude, and the last five nodes alone carry 94 % of the integral.  A plain Gauss-Legendre rule never samples the
# top few per cent of the band -- its outermost node sits at a fixed fraction of the range -- so, MEASURED DIRECTLY on
# the band rather than estimated from its shape, it reads 14.89 % low at 6 sharings and 1.47 % low at 10 against a
# reference of 4.550138e-06 a.u. (the plain rule itself at 24).  At `gradingPower = 2.0` the same counts read 1.17 %
# and 0.007 % low, so SIX graded sharings already beat TEN plain ones and ten match twenty-four.  The Basics default
# stays 1.0 because three other processes call that routine and none of them was measured here;  the choice belongs to
# the process, which is why it is a field.
#
# TWO EARLIER STATEMENTS OF MINE ARE SUPERSEDED HERE and are named so that neither is quoted again.  Figures of 17.6 %
# and 3.1 % appear in the `Basics.determineEnergySharings` docstring: those came from integrating an INTERPOLATION of
# a 24-point scan, not from running the module, and the direct numbers above replace them for this band.  And the
# 25 % that moved between 6 and 10 sharings when this module was first built was NOT all quadrature -- about 15 % was,
# and the remainder was the asymptotic-sine normalization inflating the slowest-electron node.  Which is exactly why
# the paragraph below is not an aside.
#
# AND IT MUST NOT BE RAISED FREELY.  The nodes the grading moves inward are CONTINUUM energies, and a slow electron
# needs a box to oscillate in.  At 2.0 with 6 sharings the smallest electron energy on an 810.7 eV band is 0.92 eV,
# which is 0.41 of one oscillation inside a 10 a.u. box;  there the asymptotic-sine conventions are already wrong by
# tens of per cent, measured as a factor 2.3 against the Coulomb-function convention at 0.60 oscillations, while the
# two agree to 0.4 % above about four.  So run this module under
# `setDefaults("method: normalization, Coulomb functions")`, which is exempt from both box guards and was measured
# box-insensitive;  under a sine convention a higher power converges FASTER TO A WORSE NUMBER.  `Basics.
# determineEnergySharings` carries the formula for the smallest share a given power produces.


"""
`RadiativeAuger.Settings()`  ... constructor for the default values of RadiativeAuger line computations
        A `settings::RadiativeAuger.Settings` is returned.
"""
function Settings()
    Settings(EmMultipole[], UseGauge[], GreenChannel[], GreenChannel[], 0.0, 0, 2.0, false, CoulombInteraction(),
             LineSelection())
end


"""
`RadiativeAuger.Settings(multipoles::Array{EmMultipole}, gauges::Array{UseGauge}, green::Array{GreenChannel,1},
                        NoEnergySharings::Int64, gradingPower::Float64, printBefore::Bool,
                        operator::AbstractEeInteraction, lineSelection::LineSelection)`
    ... constructor for the fields this struct carried before `greenFinal` was added on 17-Dec-2026, so that a caller written against the
        earlier struct still works unchanged -- less `maxKappa`, which was retired on 18-Dec-2026 because nothing read it.  `greenFinal` is
        left EMPTY, which leaves the electron-first time ordering out of the amplitude -- the behaviour of every run before that date -- and
        every printout says so rather than passing the omission over in silence, and `greenFinalWidth` is zero for the same reason.  Give
        the ten-field constructor, or the keyword constructor above, to request that ordering.
        A `settings::RadiativeAuger.Settings` is returned.
"""
function Settings(multipoles::Array{EmMultipole}, gauges::Array{UseGauge}, green::Array{GreenChannel,1},
                  NoEnergySharings::Int64, gradingPower::Float64, printBefore::Bool,
                  operator::AbstractEeInteraction, lineSelection::LineSelection)
    Settings(multipoles, gauges, green, GreenChannel[], 0.0, NoEnergySharings, gradingPower, printBefore,
             operator, lineSelection)
end


"""
`RadiativeAuger.Settings(multipoles::Array{EmMultipole}, gauges::Array{UseGauge}, green::Array{GreenChannel,1},
                        greenFinal::Array{GreenChannel,1}, NoEnergySharings::Int64, gradingPower::Float64,
                        printBefore::Bool, operator::AbstractEeInteraction, lineSelection::LineSelection)`
    ... constructor for the fields this struct carried between 17-Dec-2026 and the addition of `greenFinalWidth` later the same day, so
        that a caller written against that form still works unchanged.  The width is left at ZERO, which leaves the electron-first sum
        UNDAMPED;  that is sound away from the resonances `greenFinalWidth` exists for and is reported rather than passed over where it is
        not.  A `settings::RadiativeAuger.Settings` is returned.
"""
function Settings(multipoles::Array{EmMultipole}, gauges::Array{UseGauge}, green::Array{GreenChannel,1},
                  greenFinal::Array{GreenChannel,1}, NoEnergySharings::Int64, gradingPower::Float64,
                  printBefore::Bool, operator::AbstractEeInteraction, lineSelection::LineSelection)
    Settings(multipoles, gauges, green, greenFinal, 0.0, NoEnergySharings, gradingPower, printBefore,
             operator, lineSelection)
end


"""
`RadiativeAuger.Settings(multipoles::Array{EmMultipole}, gauges::Array{UseGauge}, green::Array{GreenChannel,1},
                        greenFinal::Array{GreenChannel,1}, NoEnergySharings::Int64, gradingPower::Float64,
                        maxKappa::Int64, printBefore::Bool, operator::AbstractEeInteraction,
                        lineSelection::LineSelection)`
    ... REFUSES the pre-18-Dec-2026 argument order and says why.  `maxKappa` was retired on that date because nothing in this module read it
        -- the channel list comes from `AngularMomentum.allowedKappaSymmetries`, which returns every angular-momentum-allowed partial wave
        and no more, so there was never anything for the field to truncate.  THIS METHOD EXISTS BECAUSE SILENCE HERE WOULD BE WORSE THAN AN
        ERROR:  with `maxKappa` gone the old ten-argument call matches the ten-field constructor instead, and Julia converts between `Int64`
        and `Float64` without complaint, so `(..., greenFinal, 2, 2.0, 1, false, ...)` would quietly load `greenFinalWidth = 2.0 a.u.` --
        54 eV, enough to damp every resonance in the sum -- together with `gradingPower = 1.0` in place of 2.0.  It never returns.
"""
function Settings(multipoles::Array{EmMultipole}, gauges::Array{UseGauge}, green::Array{GreenChannel,1},
                  greenFinal::Array{GreenChannel,1}, NoEnergySharings::Int64, gradingPower::Float64,
                  maxKappa::Int64, printBefore::Bool, operator::AbstractEeInteraction,
                  lineSelection::LineSelection)
    error("RadiativeAuger.Settings: the `maxKappa` argument was retired on 18-Dec-2026 -- nothing read it, and the "  *
          "partial-wave sum is already exhaustive by `AngularMomentum.allowedKappaSymmetries`.  Drop it:  "           *
          "Settings(multipoles, gauges, green, greenFinal, NoEnergySharings, gradingPower, printBefore, operator, "   *
          "lineSelection), or give `greenFinalWidth` before `NoEnergySharings` for the full form.")
end


"""
`RadiativeAuger.Settings(set::RadiativeAuger.Settings;
                        multipoles::Union{Nothing,Array{EmMultipole,1}} = nothing,
                        gauges::Union{Nothing,Array{UseGauge,1}} = nothing,
                        green::Union{Nothing,Array{GreenChannel,1}} = nothing,
                        greenFinal::Union{Nothing,Array{GreenChannel,1}} = nothing,
                        greenFinalWidth::Union{Nothing,Float64} = nothing,
                        NoEnergySharings::Union{Nothing,Int64} = nothing,
                        gradingPower::Union{Nothing,Float64} = nothing,
                        printBefore::Union{Nothing,Bool} = nothing,
                        operator::Union{Nothing,AbstractEeInteraction} = nothing,
                        lineSelection::Union{Nothing,LineSelection} = nothing )`

    ... constructor for modifying the given RadiativeAuger.Settings by 'overwriting' the previously selected parameters.
        A settings::RadiativeAuger.Settings is returned.
"""
function Settings(set::RadiativeAuger.Settings;
                        multipoles::Union{Nothing,Array{EmMultipole,1}} = nothing,
                        gauges::Union{Nothing,Array{UseGauge,1}} = nothing,
                        green::Union{Nothing,Array{GreenChannel,1}} = nothing,
                        greenFinal::Union{Nothing,Array{GreenChannel,1}} = nothing,
                        greenFinalWidth::Union{Nothing,Float64} = nothing,
                        NoEnergySharings::Union{Nothing,Int64} = nothing,
                        gradingPower::Union{Nothing,Float64} = nothing,
                        printBefore::Union{Nothing,Bool} = nothing,
                        operator::Union{Nothing,AbstractEeInteraction} = nothing,
                        lineSelection::Union{Nothing,LineSelection} = nothing )

    if  isnothing(multipoles)         multipolesx       = set.multipoles         else   multipolesx       = multipoles         end
    if  isnothing(gauges)             gaugesx           = set.gauges             else   gaugesx           = gauges             end
    if  isnothing(green)              greenx            = set.green              else   greenx            = green              end
    if  isnothing(greenFinal)         greenFinalx       = set.greenFinal         else   greenFinalx       = greenFinal         end
    if  isnothing(greenFinalWidth)    greenFinalWidthx  = set.greenFinalWidth    else   greenFinalWidthx  = greenFinalWidth    end
    if  isnothing(NoEnergySharings)   NoEnergySharingsx = set.NoEnergySharings   else   NoEnergySharingsx = NoEnergySharings   end
    if  isnothing(gradingPower)       gradingPowerx     = set.gradingPower       else   gradingPowerx     = gradingPower       end
    if  isnothing(printBefore)        printBeforex      = set.printBefore        else   printBeforex      = printBefore        end
    if  isnothing(operator)           operatorx         = set.operator           else   operatorx         = operator           end
    if  isnothing(lineSelection)      lineSelectionx    = set.lineSelection      else   lineSelectionx    = lineSelection      end

    Settings( multipolesx, gaugesx, greenx, greenFinalx, greenFinalWidthx, NoEnergySharingsx, gradingPowerx,
              printBeforex, operatorx, lineSelectionx )
end


function Base.show(io::IO, settings::RadiativeAuger.Settings) 
    println(io, "multipoles:                   $(settings.multipoles)  ")
    println(io, "gauges:                       $(settings.gauges)  ")
    println(io, "green:                        $(settings.green)  ")
    println(io, "greenFinal:                   $(settings.greenFinal)  ")
    println(io, "greenFinalWidth:              $(settings.greenFinalWidth)  ")
    println(io, "NoEnergySharings:             $(settings.NoEnergySharings)  ")
    println(io, "gradingPower:                 $(settings.gradingPower)  ")
    println(io, "printBefore:                  $(settings.printBefore)  ")
    println(io, "operator :                    $(settings.operator )  ")
    println(io, "lineSelection:                $(settings.lineSelection)  ")
end


"""
`struct  RadiativeAuger.ReducedChannel`  
    ... defines a type for a RadiativeAuger (reduced) channel to help characterize a scattering (continuum) state of many 
        electron-states with a single free electron.

    + multipole      ::EmMultipole          ... Multipole of the photon absorption.
    + gauge          ::EmGauge              ... Gauge for dealing with the (coupled) radiation field.
    + omega          ::Float64              ... photon energy
    + epsilon        ::Float64              ... (free) electron energy
    + kappa          ::Int64                ... partial-wave of the free electron
    + phase          ::Float64              ... phase of the partial wave
    + tSymmetry      ::LevelSymmetry        ... total angular momentum and parity of the scattering state
    + amplitude      ::Complex{Float64}     ... Auger amplitude associated with the given channel.
"""
struct  ReducedChannel
    multipole        ::EmMultipole  
    gauge            ::EmGauge
    omega            ::Float64 
    epsilon          ::Float64   
    kappa            ::Int64 
    phase            ::Float64   
    tSymmetry        ::LevelSymmetry
    amplitude        ::Complex{Float64}
end


"""
`struct  Sharing`  
    ... defines a type for a RadiativeAuger sharing to help characterize energy sharing between the emitted photon and
        the scattering (continuum) state with a single free electron.

    + omega            ::Float64         ... Energy of the emitted photon.
    + epsilon          ::Float64         ... Energy of the (outgoing free) electron.
    + weight           ::Float64         ... Gauss-Lengendre weight of this sharing for energy-integrated quantities.
    + differentialRate ::EmProperty      ... differential rate of this energy sharing.
    + channels         ::Array{RadiativeAuger.ReducedChannel,1}  ... List of RadiativeAuger channels of this line.
"""
struct  Sharing
    omega              ::Float64
    epsilon            ::Float64
    weight             ::Float64
    differentialRate   ::EmProperty
    channels           ::Array{RadiativeAuger.ReducedChannel,1}
end




# RadiativeAuger line between an initial and final (bound-state) level
"""
`struct  Line`  
    ... defines a type for a radiative Auger line that may include the definition of sublines and their corresponding amplitudes.

    + initialLevel   ::Level          ... initial-(state) level
    + finalLevel     ::Level          ... final-(state) level
    + totalRate      ::EmProperty     ... Total rate of this line.
    + sharings       ::Array{RadiativeAuger.Sharing,1}  ... List of RadiativeAuger sharings of this line.
"""
struct  Line
    initialLevel     ::Level
    finalLevel       ::Level
    totalRate        ::EmProperty
    sharings         ::Array{RadiativeAuger.Sharing,1}
end 


function Base.show(io::IO, line::RadiativeAuger.Line) 
    println(io, "initialLevel:           $(line.initialLevel)  ")
    println(io, "finalLevel:             $(line.finalLevel)  ")
    println(io, "totalRate:              $(line.totalRate)  ")
    println(io, "sharings:               $(line.sharings)  ")
end


"""
`RadiativeAuger.amplitude(channel::RadiativeAuger.ReducedChannel, continuumLevel::Level, green::Array{GreenChannel,1},
                          greenFinal::Array{GreenChannel,1}, greenFinalWidth::Float64, initialLevel::Level,
                          operator::AbstractEeInteraction,
                          grid::Radial.Grid; printout::Bool=false)`  
    ... to compute the second-order radiative-Auger amplitude

            <(alpha_f J_f, epsilon kappa) J_t || A || alpha_i J_i>,
            A  =  Sum_n  [ V^(e-e) |n> <n| O^(gamma, L)  +  O^(gamma, L) |n> <n| V^(e-e) ] / (E_i - E_carried - E_n),

        in which ONE photon of multipolarity L and ONE electron share the transition energy. The two terms are the two TIME
        ORDERINGS -- in the first the photon is emitted and the remaining perturbation shakes the electron into the continuum,
        in the second the electron leaves first and the photon is emitted afterwards -- and both are REQUIRED by the physics.

        BOTH ARE NOW EVALUATED, SINCE 17-Dec-2026, AND THEY DRAW ON DIFFERENT EXPANSIONS -- which is the whole content of the repair.
        The photon-first term sums over `green`, the expansion of the ion with as many electrons as the initial level, keeping the levels
        with `symmetry(n) == symmetry(J_t)`, and its denominator is `E_i - omega - E_n`. The electron-first term sums over `greenFinal`,
        the expansion of the FINAL ion -- ONE ELECTRON FEWER -- over all its levels whose `(J_n', j_kappa)` can couple to `symmetry(J_i)`,
        with denominator `E_i - epsilon - E_n`. If `greenFinal` is EMPTY the second term is absent, every printout says so, and the result
        is exactly what this routine returned before that date.

        WHY THE SECOND EXPANSION IS THE POINT, AND WHY PATCHING THE OLD CALL SITE COULD NEVER HAVE WORKED. Until 16-Dec-2026 this term was
        summed over `green` and returned EXACTLY ZERO for every channel, every sharing and both gauges -- measured over all 11 contributing
        levels -- and it could not have returned anything else. A level `n` of the INITIAL ion still carries the inner-shell VACANCY, while
        `(f, epsilon kappa)` has that vacancy FILLED and an electron in the continuum: the two differ by TWO electron jumps, and the
        one-particle operator `O^(gamma,L)` moves one. A level of the FINAL ion differs from `f` by ONE jump, which is what makes the
        repaired term non-zero. Its other factor was wrong as well, hidden behind that zero: `AutoIonization.amplitude` received the bound
        `nLevel` where an ion PLUS a free electron belongs, and returned an ordinary bound-bound two-body element of 1.2 to 3.0 a.u., orders
        above every amplitude in the surviving term. Both halves were wrong and their product was zero, which is why only one of the two
        errors was ever visible.

        THE FREE ELECTRON IS A SPECTATOR AND ITS RECOUPLING IS NOT WRITTEN HERE. `Basics.generateLevelWithExtraElectron` couples the
        final-ion level to the SAME continuum orbital the final scattering state carries, at the symmetry of the initial level -- `V^(e-e)`
        is a scalar, so that is the intermediate symmetry, and the photon then takes `symmetry(J_i) -> symmetry(J_t)`, the step from which
        `determineSharingsAndChannels` built this channel in the first place. The many-electron machinery then carries the spectator through
        both factors by itself, so no angular factor is assembled by hand at this call site. The final-ion level is handed over UNREDUCED,
        as the photon-first ordering already hands over its own Green levels: a Green level carries the single-excitation subshells its
        expansion was built with, so reducing it onto the initial level's shorter list is not merely unnecessary but impossible, and
        `generateLevelWithSymmetryReducedBasis` stops outright when asked. A final-ion level whose `(J_n', j_kappa)` cannot reach
        `symmetry(J_i)` is counted and skipped rather than handed on, since the coupling routine raises on an impossible coupling instead of
        returning zero.

        AND THE GAUGE RATIO IS WHAT TESTS THE REPAIR, which is why it is worth stating here rather than in a report. The two orderings sit
        off the energy shell by `(E_i - E_n)` and `(E_n - E_t)`, which SUM TO `omega`, so each one's off-shell error is built to cancel the
        other's. With only the first ordering alive, nothing cancelled, and the velocity form kept the whole mismatch: measured on the Ne
        K-alpha pair, `|A_Coulomb / A_Babushkin| = 0.982 * (E_i - E_f) / omega` to four digits over a hundredfold range of `omega`, which is
        the factor of about 20 seen in the Ne K-LL yield. So a correct second term must make that LAW FAIL and bring the ratio toward one.
        Until it has been shown to do so on a real line, treat the Coulomb column as unproven rather than as repaired.

        With `printout=true` both orderings are reported with their term counts, together with the number of final-ion levels that could not
        carry the requested partial wave, and an empty `greenFinal` is named as an ABSENT ordering rather than shown as a zero that could be
        read as a physical cancellation.

        NOT YET VALIDATED AGAINST ANY REFERENCE, 15-Dec-2026. The published target to aim at is Kostroun and Baptista's
        1976 second-order K-MM calculation for free argon, which gives a total radiative-Auger rate of 2.68e-04 (in units
        of hbar eV), or 4 % of the Kbeta_1,3 rate of 6.7e-03; the measured K-MM yield of krypton is 0.77 % of its
        Kalpha_1,3 line. Branch (d) of `examples/example-Dk.jl` forms the corresponding ratio for neon. Until a number of
        that kind is reproduced, treat every rate from this module as an order-of-magnitude statement.
"""
function amplitude(channel::RadiativeAuger.ReducedChannel, continuumLevel::Level, green::Array{GreenChannel,1},
                   greenFinal::Array{GreenChannel,1}, greenFinalWidth::Float64, initialLevel::Level,
                   operator::AbstractEeInteraction,
                   grid::Radial.Grid; printout::Bool=false)
    symi = LevelSymmetry(initialLevel.J, initialLevel.parity)
    symt = LevelSymmetry(continuumLevel.J, continuumLevel.parity)
    eni  = initialLevel.energy
    photonFirst   = ComplexF64(0.);    noPhotonFirst   = 0
    electronFirst = ComplexF64(0.);    noElectronFirst = 0
    noNearPole    = 0;                 noUncoupled     = 0
    #  `noInCore` counts the terms lying inside the Lorentzian core, i.e. within `widest` of a pole.  With a width given,
    #  `widest` IS that width and the count says how much of the answer rests on one level's energy and lifetime;  with no
    #  width it is a fixed 0.1 a.u., the scale at which a term starts to outweigh an ordinary one by more than tenfold.
    noInCore      = 0
    # The denominator may come arbitrarily close to zero where a Green level sits at the energy left after the photon or
    # the electron has been emitted. Such a term is NOT dropped silently -- it is counted and reported, since a near-pole
    # is a statement about the Green expansion rather than about the physics of this line.
    thr    = 1.0e-6
    widest = greenFinalWidth > 0.0 ? greenFinalWidth : 0.1

    for  greenChannel  in  green
        for  nLevel  in  greenChannel.gMultiplet.levels
            # (a) the photon is emitted first:  i --O^(gamma,L)--> n --V^(e-e)--> (f, epsilon kappa)
            if  greenChannel.symmetry == symt
                den = eni - channel.omega - nLevel.energy
                if  abs(den) < thr    noNearPole = noNearPole + 1
                else
                    amPh = PhotoEmission.amplitude(Emission(), channel.multipole, channel.gauge, channel.omega,
                                                   nLevel, initialLevel, grid)
                    amEe = AutoIonization.amplitude(operator, channel.kappa, channel.phase, continuumLevel, nLevel, grid;
                                                    printout=false)
                    photonFirst   = photonFirst + amEe * amPh / den
                    noPhotonFirst = noPhotonFirst + 1
                end
            end
        end
    end

    # (b) the electron is emitted first:  i --V^(e-e)--> (n', epsilon kappa) --O^(gamma,L)--> (f, epsilon kappa).  The
    # intermediate ion level n' comes from `greenFinal`, the expansion of the FINAL ion, and that is what makes this term
    # non-zero at all:  n' and f differ by ONE bound electron, which a one-particle photon operator can connect, where the
    # levels of `green` still carry the inner-shell vacancy and differ from the final state by two.  V^(e-e) is a scalar,
    # so the intermediate scattering state carries the symmetry of the INITIAL level, and the photon then takes
    # symi -> symt -- which is the very step `determineSharingsAndChannels` built this channel from.  The free electron is
    # a spectator throughout, and its recoupling is written nowhere below on purpose:  `generateLevelWithExtraElectron`
    # couples (J_n', j_kappa) to symi, and the many-electron machinery then carries that spectator through both factors,
    # exactly as it already does for the final scattering state of the surviving ordering.
    if  !isempty(greenFinal)
        cSubshell = Subshell(101, channel.kappa)
        if  !haskey(continuumLevel.basis.orbitals, cSubshell)
            error("RadiativeAuger.amplitude(): the given continuumLevel carries no orbital for $cSubshell, so the "    *
                  "electron-first ordering has no continuum orbital to carry through its intermediate state.")
        end
        cOrbital = continuumLevel.basis.orbitals[cSubshell]
        # `generateLevelWithExtraElectron` WRITES THE GLOBAL relativistic subshell list, and the loop below calls it once
        # per final-ion level, so on exit that list would point at the last intermediate state instead of at the one
        # `computeAmplitudesProperties` set up for this channel.  It is saved here and put back after the loop;  without
        # that, the contamination is silent and reaches the NEXT channel rather than this one.
        savedSubshells = deepcopy(Defaults.GBL_STANDARD_SUBSHELL_LIST)

        for  greenChannel  in  greenFinal
            for  nLevel  in  greenChannel.gMultiplet.levels
                symn = LevelSymmetry(nLevel.J, nLevel.parity)
                # (J_n', j_kappa) must be able to couple to symi.  `allowedKappaSymmetries` tests the triangle and the
                # parity together, so a level that cannot carry this partial wave is counted and skipped rather than
                # handed to `generateLevelWithExtraElectron`, which raises on an impossible coupling.
                if  !(channel.kappa in AngularMomentum.allowedKappaSymmetries(symi, symn))
                    noUncoupled = noUncoupled + 1
                    continue
                end
                den = eni - channel.epsilon - nLevel.energy
                #  `den` is `omega - (E_n' - E_f)` exactly, since the sharing fixes `epsilon = (E_i - E_f) - omega`, so it
                #  VANISHES whenever the photon energy equals an excitation energy of the final ion.  There the
                #  intermediate is not virtual at all but a REAL cascade step -- Auger emission into n', then radiative
                #  decay n' -> f -- and a real level carries a lifetime, which is what `greenFinalWidth` supplies.
                abs(den) < widest  &&  (noInCore = noInCore + 1)
                if  greenFinalWidth > 0.0
                    #  the resonant Lorentzian;  nothing is ever dropped, because the width removes the pole itself
                    denX = Complex(den, 0.5*greenFinalWidth)
                elseif  abs(den) < thr
                    noNearPole = noNearPole + 1
                    continue
                else
                    #  THE UNDAMPED BRANCH IS KEPT SEPARATE AND REAL on purpose:  dividing by `Complex(den, 0.0)` is not
                    #  guaranteed to reproduce a real division bit for bit, and every number computed before the width
                    #  existed came through this line.
                    denX = den
                end
                nPlusE = Basics.generateLevelWithExtraElectron(cOrbital, symi, nLevel)
                amEe   = AutoIonization.amplitude(operator, channel.kappa, channel.phase, nPlusE, initialLevel, grid;
                                                  printout=false)
                amPh   = PhotoEmission.amplitude(Emission(), channel.multipole, channel.gauge, channel.omega,
                                                 continuumLevel, nPlusE, grid)
                electronFirst   = electronFirst + amPh * amEe / denX
                noElectronFirst = noElectronFirst + 1
            end
        end
        Defaults.setDefaults("relativistic subshell list", savedSubshells; printout=false)
    end

    if  printout
        sa = ">>> RadiativeAuger amplitude for $(channel.multipole) $(channel.gauge), kappa = $(channel.kappa):  "   *
             "photon first = $photonFirst ($noPhotonFirst terms);  electron first = $electronFirst "                 *
             "($noElectronFirst terms)"
        if  noUncoupled > 0
            sa = sa * ";  $noUncoupled final-ion level(s) cannot couple this partial wave to $symi and were skipped"
        end
        if  isempty(greenFinal)
            sa = sa * ".  NO FINAL-ION GREEN EXPANSION WAS GIVEN (`Settings.greenFinal` is empty), so the "           *
                      "electron-first ordering is ABSENT from this amplitude rather than small"
        end
        println(sa * ". ")
    end
    if  noPhotonFirst + noElectronFirst == 0
        sa = ">>> RadiativeAuger.amplitude(): no intermediate level contributes to this channel, so this amplitude is "  *
             "zero for want of a Green expansion rather than for a physical reason.  The photon-first ordering found no " *
             "level of symmetry $symt in `green`"
        if  isempty(greenFinal)
            sa = sa * ", and the electron-first ordering was never asked for:  `Settings.greenFinal` is empty. "
        else
            sa = sa * ", and no level of `greenFinal` can couple kappa = $(channel.kappa) to $symi. "
        end
        println(sa)
    end
    if  noNearPole > 0
        println(">>> RadiativeAuger.amplitude(): $noNearPole intermediate level(s) lie within $thr a.u. of a pole of " *
                "this amplitude and were left out;  the Green expansion is not suited to this energy sharing.")
    end
    #  THE RESONANCE GUARD.  `den` = omega - (E_n' - E_f) vanishes on a real cascade step, so this is not a defect of the
    #  expansion but a feature of the process, and the two cases must be reported differently:  WITH a width the answer is
    #  finite and rests on the energy and lifetime of the few levels inside the Lorentzian core;  WITHOUT one it rests on
    #  nothing at all, and that message is NOT suppressible by `printout` for the same reason the two-photon omega guard
    #  is not -- a number nobody was warned about is the failure both guards exist to prevent.
    if  noInCore > 0  &&  !isempty(greenFinal)
        if  greenFinalWidth > 0.0
            println(">>> RadiativeAuger.amplitude(): $noInCore intermediate level(s) lie within the width "               *
                    "$greenFinalWidth a.u. of a pole, so this amplitude is carried by the Lorentzian core and is only "   *
                    "as good as the energy AND the lifetime of those levels.")
        else
            println(">>> RadiativeAuger.amplitude(): $noInCore intermediate level(s) lie within $widest a.u. of a pole "  *
                    "and `Settings.greenFinalWidth` is ZERO, so the electron-first sum is UNDAMPED where it is "          *
                    "resonant and this amplitude is not a physical number.  Set a width:  the intermediate is a real "    *
                    "cascade step there and carries a lifetime.")
        end
    end

    return( photonFirst + electronFirst )
end


"""
`RadiativeAuger.computeAmplitudesProperties(line::RadiativeAuger.Line, nm::Nuclear.Model, grid::Radial.Grid, 
                                            settings::RadiativeAuger.Settings)`  
    ... to compute all amplitudes and properties of the given line; a line::RadiativeAuger.Line is returned for which the amplitudes 
        and properties have now been evaluated. For each energy sharing and each channel, a continuum orbital of the requested
        kappa is generated in the field of the FINAL (two-hole) level, the scattering state is coupled to the channel's total
        symmetry, and the second-order amplitude is formed by `RadiativeAuger.amplitude`.

        The differential rate of a sharing is `8 pi alpha omega/(2J_i+1) Sum_channels |A|^2`, and the total rate is the Gauss-Legendre sum
        over the sharings. THE PREFACTOR IS THE PHOTON'S OWN RATE CONVERSION AND NOT THE `2 pi` OF THE DOUBLE-AUGER CASE, which this method
        was otherwise modelled on; the reason is set out at the line that applies it. BOTH GAUGE COMPONENTS ARE COMPUTED AND STORED in every
        `sharing.differentialRate` and in `line.totalRate`, but only the Babushkin (length) one is TABULATED by the display methods: with
        the electron-first ordering disabled the velocity form carries the entire off-shell gauge error of the surviving term and is not a
        rate. It is kept rather than discarded because gauge agreement is the one test of this amplitude that needs no external reference,
        so `line.totalRate.Coulomb` is what will show whether a correct electron-first term has been built. The rate carries NO factor 1/2:
        the photon and the electron are DISTINGUISHABLE, so the sharing integral counts each physical final state once, where the two
        electrons of `DoubleAutoIonization` make it count each twice. `Basics.determineEnergySharings` supplies no statistics factor of its
        own -- the 1/2 in its weights is the Jacobian of [-1,1] -> [0, energy] -- so nothing is to be compensated here.
"""
function  computeAmplitudesProperties(line::RadiativeAuger.Line, nm::Nuclear.Model, grid::Radial.Grid, 
                                      settings::RadiativeAuger.Settings)
    newSharings  = RadiativeAuger.Sharing[]
    contSettings = Continuum.Settings(false, grid.NoPoints-50)
    # The nuclear potential and the B-spline primitives depend only on (nm, grid); building them once keeps that work out of
    # the loop below, which generates one continuum orbital per channel and per sharing.
    nucPot       = Nuclear.nuclearPotential(nm, grid)
    primitives   = Bsplines.generatePrimitives(grid)
    trateC       = 0.;    trateB = 0.

    for sharing in line.sharings
        newChannels = RadiativeAuger.ReducedChannel[];    drateC = 0.;    drateB = 0.
        # THE PHOTON'S OWN RATE CONVERSION, and it is NOT the `2 pi` of the double-Auger case this method was otherwise
        # modelled on.  `RadiativeAuger.amplitude` forms its two factors by calling `PhotoEmission.amplitude` and
        # `AutoIonization.amplitude` directly, so each is exactly the object those modules turn into a rate, and their own
        # rate lines fix what the conversion here has to be:  `AutoIonization` uses `2 pi |amEe|^2`, so `[|amEe|^2]` is an
        # ENERGY, while `PhotoEmission` uses `8 pi alpha omega/(2J_i+1) |amPh|^2`, so `[|amPh|^2]` is DIMENSIONLESS.  With
        # `A = amEe * amPh / den` that leaves `[|A|^2] = 1/energy`;  the weights of `Basics.determineEnergySharings` carry
        # the Jacobian of [-1,1] -> [0, energy] and are therefore energies, so `Sum(weight * drate)` is a rate only where
        # `drate` is DIMENSIONLESS.  A bare `2 pi` thus returns a TIME per unit energy instead of a rate, and the factor
        # that is missing is precisely PhotoEmission's own.  IN `DoubleAutoIonization`, FROM WHICH THE `2 pi` WAS TAKEN, IT
        # IS CORRECT:  both emitted particles there are energy-normalized electrons, `[|A|^2]` is dimensionless, and that
        # is why the form could be copied across without showing.  No angular factor enters -- this conversion depends on
        # the operator's rank convention and on J_i alone, and both are inherited verbatim from `PhotoEmission`.  It is
        # omega-dependent, so it belongs inside the sharing loop and RESHAPES the band rather than scaling it.
        wa = 8pi * Defaults.getDefaults("alpha") * sharing.omega / (Basics.twice(line.initialLevel.J) + 1)
        for ch in sharing.channels
            newiLevel = Basics.generateLevelWithSymmetryReducedBasis(line.initialLevel, line.initialLevel.basis.subshells)
            newfLevel = Basics.generateLevelWithSymmetryReducedBasis(line.finalLevel, newiLevel.basis.subshells)
            # The outgoing electron moves in the potential of the final, doubly-ionized level
            cOrbital, phase = Continuum.generateOrbitalForLevel(ch.epsilon, Subshell(101, ch.kappa), newfLevel, nm, grid, 
                                                                contSettings; nuclearPot=nucPot, primitives=primitives)
            cLevel    = Basics.generateLevelWithExtraElectron(cOrbital, ch.tSymmetry, newfLevel)
            amplitude = RadiativeAuger.amplitude(RadiativeAuger.ReducedChannel(ch.multipole, ch.gauge, ch.omega, ch.epsilon, 
                                                                              ch.kappa, phase, ch.tSymmetry, ComplexF64(0.)), 
                                                 cLevel, settings.green, settings.greenFinal, settings.greenFinalWidth,
                                                 newiLevel, settings.operator,
                                                 grid)
            push!( newChannels, ReducedChannel(ch.multipole, ch.gauge, ch.omega, ch.epsilon, ch.kappa, phase, ch.tSymmetry, 
                                               amplitude) )
            # A magnetic multipole has no gauge freedom and contributes to both columns, as everywhere else in JAC
            if       ch.gauge == Basics.Coulomb     drateC = drateC + wa * abs(amplitude)^2
            elseif   ch.gauge == Basics.Babushkin   drateB = drateB + wa * abs(amplitude)^2
            elseif   ch.gauge == Basics.Magnetic    drateC = drateC + wa * abs(amplitude)^2
                                                    drateB = drateB + wa * abs(amplitude)^2
            end
        end
        push!( newSharings, RadiativeAuger.Sharing( sharing.omega, sharing.epsilon, sharing.weight, 
                                                    EmProperty(drateC, drateB), newChannels) )
        trateC = trateC + sharing.weight * drateC
        trateB = trateB + sharing.weight * drateB
    end

    newLine = RadiativeAuger.Line( line.initialLevel, line.finalLevel, EmProperty(trateC, trateB), newSharings)
    return( newLine )
end


"""
`RadiativeAuger.computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, 
                                grid::Radial.Grid, settings::RadiativeAuger.Settings; output=true)`  
    ... to compute the radiative Auger transition amplitudes and all properties as requested by the given settings. A list of 
        lines::Array{RadiativeAuger.Lines} is returned.
"""
function  computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid, 
                        settings::RadiativeAuger.Settings; output=true)
    println("")
    printstyled("RadiativeAuger.computeLines(): The computation of radiative Auger rates starts now ... \n", color=:light_green)
    printstyled("-------------------------------------------------------------------------------------- \n", color=:light_green)
    println("")

    lines = RadiativeAuger.determineLines(finalMultiplet, initialMultiplet, settings)
    # Display all selected lines before the computations start
    if  settings.printBefore    RadiativeAuger.displayLines(lines)    end
    # Calculate all amplitudes and requested properties
    newLines = RadiativeAuger.Line[]
    for  line in lines
        newLine = RadiativeAuger.computeAmplitudesProperties(line, nm, grid, settings) 
        push!( newLines, newLine)
    end
    # Print all results to screen
    # THE EVALUATED LIST, not `lines`:  until 15-Dec-2026 all four calls below were given the list as it came from
    # determineLines, whose rates are the EmProperty(0., 0.) placed there at initialization, so every rate this module
    # printed was a zero regardless of what had been computed.
    RadiativeAuger.displayTotalRates(stdout, newLines, settings)
    RadiativeAuger.displayDifferentialRates(stdout, newLines, settings)
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary   RadiativeAuger.displayTotalRates(iostream, newLines, settings)
                        RadiativeAuger.displayDifferentialRates(iostream, newLines, settings)     end

    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`RadiativeAuger.determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::RadiativeAuger.Settings)` 
    ... to determine a list of RadiativeAuger.Line's for transitions between levels from the initial- and final-state multiplets, 
        and  by taking into account the particular selections and settings for this computation; an Array{RadiativeAuger.Line,1} is 
        returned. Apart from the level specification, all physical properties are set to zero during the initialization process.
"""
function  determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::RadiativeAuger.Settings)
    lines = RadiativeAuger.Line[]
    for  iLevel  in  initialMultiplet.levels
        for  fLevel  in  finalMultiplet.levels
            if  Basics.selectLevelPair(iLevel, fLevel, settings.lineSelection)
                energy   = iLevel.energy - fLevel.energy
                channels = RadiativeAuger.determineSharingsAndChannels(fLevel, iLevel, energy, settings) 
                push!( lines, RadiativeAuger.Line(iLevel, fLevel, EmProperty(0., 0.,), channels) )
            end
        end
    end
    return( lines )
end


"""
`RadiativeAuger.determineSharingsAndChannels(finalLevel::Level, initialLevel::Level, energy::Float64, settings::RadiativeAuger.Settings)`  
    ... to determine a list of RadiativeAuger Sharing's and Channel's for a transitions from the initial to final level and by taking into 
        account the particular settings of for this computation; an Array{RadiativeAuger.Sharing,1} is returned.
"""
function determineSharingsAndChannels(finalLevel::Level, initialLevel::Level, energy::Float64, settings::RadiativeAuger.Settings)
    sharings  = RadiativeAuger.Sharing[]
    eSharings = Basics.determineEnergySharings(energy, settings.NoEnergySharings, gradingPower=settings.gradingPower) 
    for  es in eSharings
        omega     = es[1];    epsilon = es[2];    weight = es[3] 
        channels  = RadiativeAuger.ReducedChannel[];   
        symi      = LevelSymmetry(initialLevel.J, initialLevel.parity);    symf = LevelSymmetry(finalLevel.J, finalLevel.parity) 
        for  mp in settings.multipoles
            for  gauge in Basics.channelGauges(mp, settings.gauges)
                symList = AngularMomentum.allowedMultipoleSymmetries(symi, mp)
                for  symt in symList
                    kappaList = AngularMomentum.allowedKappaSymmetries(symt, symf)
                    for  kappa in kappaList
                        push!(channels, ReducedChannel(mp, gauge, omega, epsilon, kappa, 0., symt, Complex(0.)) )
                    end
                end
            end
        end
        push!(sharings, RadiativeAuger.Sharing(omega, epsilon, weight, EmProperty(0., 0.), channels) )
    end
    return( sharings )  
end


"""
`RadiativeAuger.displayDifferentialRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)`  
    ... to display all differential rates, etc. of the selected lines. A neat table is printed but nothing is returned otherwise.
"""
function  displayDifferentialRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)

    # First, print lines and sharings.  BOTH GAUGE COLUMNS APPEAR ONLY WHEN BOTH TIME ORDERINGS ARE IN THE AMPLITUDE,
    # i.e. when a final-ion Green expansion was given.  With only the photon-first ordering the velocity form carries that
    # ordering's entire off-shell error and is not a rate, so it is computed, stored and NOT tabulated;  with both, the
    # agreement of the two columns is the one test of this amplitude that needs no outside reference.
    bothOrderings = !isempty(settings.greenFinal)
    nx = bothOrderings ? 139 : 116
    println(stream, " ")
    println(stream, "  Energy-differential rates of selected radiative-Auger lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.flushleft(38, "Energies (all in " * TableStrings.inUnits("energy") * ")"; na=4);              
    sb = sb * TableStrings.flushleft(38, "  i -- f          omega        epsilon"; na=4)
    sa = sa * TableStrings.center(14, "Weight"; na=0);                            sb = sb * TableStrings.hBlank(14)
    if  bothOrderings
        sa = sa * TableStrings.center(20, "diff. rate (Coulomb)"; na=3) * TableStrings.center(20, "diff. rate (length)"; na=3)
        sb = sb * TableStrings.center(20, TableStrings.inUnits("rate"); na=3) * TableStrings.center(20, TableStrings.inUnits("rate"); na=3)
    else
        sa = sa * TableStrings.center(20, "diff. rate (length)"; na=3)
        sb = sb * TableStrings.center(20, TableStrings.inUnits("rate"); na=3)
    end
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        # THE SIGN WAS REVERSED HERE and nowhere else:  displayTotalRates and displayLines both form the transition
        # energy as initial minus final, so the differential table printed -810.695 eV beside the total table's
        # +810.695 eV for one and the same line.  Corrected 15-Dec-2026.
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", energy)) * "    "

        for  (is, sharing)  in  enumerate(line.sharings)
            if  is == 1     sb = sa     else    sb = TableStrings.hBlank( length(sa) )    end
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.omega))                    * "    "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon))                  * "    "
            sb = sb * @sprintf("%.4e",                                              sharing.weight)                    * "       "
            if  bothOrderings
                sb = sb * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", sharing.differentialRate.Coulomb)) * "          "
            end
            sb = sb * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", sharing.differentialRate.Babushkin)) * "   "
            println(stream,  sb )
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`RadiativeAuger.displayLines(lines::Array{RadiativeAuger.Line,1})`  
    ... to display a list of lines, sharings and channels that have been selected due to the prior settings. A neat table 
        of all selected transitions and energies is printed but nothing is returned otherwise.
"""
function  displayLines(lines::Array{RadiativeAuger.Line,1})
    nx = 170
    println(" ")
    println("  Selected radiative-Auger lines:")
    println(" ")
    println("  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=2);                         sb = sb * TableStrings.hBlank(20)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.center(34, "Energy  " * TableStrings.inUnits("energy"); na=5);              
    sb = sb * TableStrings.center(34, "i -- f        omega      e_Auger "; na=5)
    sa = sa * TableStrings.flushleft(57, "List of multipoles, gauges, kappas and total symmetries"; na=4)  
    sb = sb * TableStrings.flushleft(57, "partial (multipole, gauge, total J^P)                  "; na=4)
    println(sa);    println(sb);    println("  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "  ";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", energy)) * "  "

        for  sharing  in  line.sharings
            sb =      @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.omega))   * "  "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon)) * "    "
            kappaMultipoleSymmetryList = Tuple{Int64,EmMultipole,EmGauge,LevelSymmetry}[]
            for  i in 1:length(sharing.channels)
                push!( kappaMultipoleSymmetryList, (sharing.channels[i].kappa, sharing.channels[i].multipole, sharing.channels[i].gauge, 
                                                    sharing.channels[i].tSymmetry) )
            end
            wa = TableStrings.kappaMultipoleSymmetryTupels(85, kappaMultipoleSymmetryList)
            sc = sa * sb * wa[1];    println( sc )  
            for  i = 2:length(wa)
                sc = TableStrings.hBlank( length(sa*sb) ) * wa[i];    println( sc )
            end
        end
    end
    println("  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`RadiativeAuger.displayTotalRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)`  
    ... to display all total rates, etc. of the selected lines. A neat table is printed but nothing is returned otherwise.
"""
function  displayTotalRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)

    # First, print lines and sharings;  two gauge columns only when both time orderings are in the amplitude, exactly as
    # in displayDifferentialRates above and for the same reason.
    bothOrderings = !isempty(settings.greenFinal)
    nx = bothOrderings ? 97 : 74
    println(stream, " ")
    println(stream, "  Total rates of selected radiative-Auger lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=2);                         sb = sb * TableStrings.hBlank(21)
    sa = sa * TableStrings.center(12, "i--Energy--f"; na=3)               
    sb = sb * TableStrings.center(12,TableStrings.inUnits("energy"); na=3)
    if  bothOrderings
        sa = sa * TableStrings.center(20, "total rate (Coulomb)"; na=4) * TableStrings.center(20, "total rate (length)"; na=4)
        sb = sb * TableStrings.center(20, TableStrings.inUnits("rate"); na=3) * TableStrings.center(20, TableStrings.inUnits("rate"); na=3)
    else
        sa = sa * TableStrings.center(20, "total rate (length)"; na=4)
        sb = sb * TableStrings.center(20, TableStrings.inUnits("rate"); na=3)
    end
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", energy))                 * "      "

        if  bothOrderings
            sa = sa * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", line.totalRate.Coulomb)) * "           "
        end
        sb = sa * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", line.totalRate.Babushkin)) * "   "
        println(stream,  sb )
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end

end # module
