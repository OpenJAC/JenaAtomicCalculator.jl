#
# probe-pseudostateResonanceGuards.jl
#
# PRIORITY ITEM 38: both resonance-sampling guards of `PhotoIonizationPseudostates`, tested IN BOTH DIRECTIONS.
#
# A guard that has only ever been seen to FIRE is decoration -- it may be firing on everything.  So every case
# below states which way it must go, and the probe exits non-zero if any one of them goes the other way.
#
#   `checkWidthFeasibility(rbox, settings)`   ... the A PRIORI refusal.  Needs `expectedResonanceWidth` declared;
#                                                 raises before the first eigensolve when the box cannot put about
#                                                 three pseudostates inside that width.
#   `checkResonanceSampling(spectrum, rbox)` ... the A POSTERIORI warning.  Needs nothing declared;  warns when one
#                                                 stick carries more than a third of a unit of reference weight,
#                                                 i.e. when fewer than three sticks share the resonance.
#
# THE CALIBRATION THESE CASES REST ON, measured 13-Dec-2026 and not assumed:
#   * He 1s^2 -> 2s2p at rbox 200, hp 0.01: 114 sticks, the resonant one carrying `weightOnReference` = 0.9576
#     (an effective 1.04 sticks) against a MEDIAN of 7.4e-05 and a minimum of 1.3e-06.  The one-third threshold
#     therefore sits three orders of magnitude above the background, and nothing lies between 0.2129 and 0.0532.
#   * the free-particle spacing law `pi*sqrt(2E)/rbox` gives 12.96 meV at rbox 10000 against the 13.08 meV
#     measured there (0.9 %), and 23.82 meV at rbox 200 against a mean family spacing of 1.3 Ha / 57 = 22.8 meV
#     (4 %).  The box it demands for the 38 meV He width, 10235 a.u., is the box the width-axis probe had
#     independently settled on -- which is why the rbox 10000 / rbox 10300 pair below is the interesting case.
#
# WHAT THIS PROBE DOES NOT TEST: it calls the two checks DIRECTLY, with no SCF and no diagonalization, so it says
# nothing about whether they are reached on a real run -- that is what re-running `examples/example-Dz.jl` branch c
# is for, where the warning must appear and no number may move.  It also tests the synthetic stick lists it builds
# itself, which carry a plausible shape rather than a real eigenvector.
#
# RUN (from anywhere; it writes nothing):
#     julia --project=<JAC-root> <JAC-root>/tools/probe-pseudostateResonanceGuards.jl
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf
const PIP = JenaAtomicCalculator.PhotoIonizationPseudostates

const GAMMA_HE = 38.0e-3 / 27.211386          # the He 2s2p width, 38 meV, in Ha
failures = String[]

setFor(gamma) = PIP.Settings(PIP.Settings(); pseudostateWindow=(0.5, 1.8), pseudostateRbox=200.0,
                             expectedResonanceWidth=gamma)

function mustRefuse(label::String, f, expectError::Bool)
    try
        f()
        if  expectError   push!(failures, label);   @printf("  %-54s : *** NO REFUSAL -- THE GUARD DID NOT FIRE ***\n", label)
        else                                        @printf("  %-54s : silent, as it should be\n", label)   end
    catch e
        if  expectError                             @printf("  %-54s : REFUSED, as it should\n", label)
        else              push!(failures, label);   @printf("  %-54s : *** REFUSED A FEASIBLE CASE ***\n", label)   end
    end
end

function sticks(weights::Array{Float64,1})
    sts = PIP.StickState[]
    for  (k, w)  in  enumerate(weights)
        push!( sts, PIP.StickState(1.0 + 0.0125*k, EmProperty(1.0e-3, 1.0e-3), 0.0125, w,
                                    Dict(-2 => 0.3, 1 => 0.6), -2) )
    end

    return( sts )
end


# A synthetic Spectrum around those sticks.  `Level()` carries zero energy, so the photon energy the warning
# prints is the stick energy itself here -- which is what makes the printed numbers below easy to check by eye.
specOf(weights::Array{Float64,1}) = PIP.Spectrum( LevelSymmetry(AngularJ64(1), Basics.minus), [-2, 1],
                                                 Level(), Level(), sticks(weights) )

@printf("\n  He 2s2p Gamma = %.6e Ha\n\n--- checkWidthFeasibility, one variable at a time ---\n", GAMMA_HE)
mustRefuse("rbox 200, Gamma = 38 meV      (must refuse)",    () -> PIP.checkWidthFeasibility(  200.0, setFor(GAMMA_HE)), true)
mustRefuse("rbox 10000, Gamma = 38 meV    (must refuse, just)", () -> PIP.checkWidthFeasibility(10000.0, setFor(GAMMA_HE)), true)
mustRefuse("rbox 10300, Gamma = 38 meV    (must be silent)",  () -> PIP.checkWidthFeasibility(10300.0, setFor(GAMMA_HE)), false)
mustRefuse("rbox 200, Gamma = 0.5 Ha      (must be silent)",  () -> PIP.checkWidthFeasibility(  200.0, setFor(0.5)),      false)
mustRefuse("rbox 200, no width declared   (must be silent)",  () -> PIP.checkWidthFeasibility(  200.0,
                 PIP.Settings(PIP.Settings(); pseudostateWindow=(0.5,1.8), pseudostateRbox=200.0)),                        false)
mustRefuse("rbox 200, Gamma = -1 Ha       (must refuse)",     () -> PIP.checkWidthFeasibility(  200.0, setFor(-1.0)),     true)

println("\n--- checkResonanceSampling, on synthetic stick lists ---")
println("  (a) one stick carries the measured 0.9576 -- MUST warn:")
PIP.checkResonanceSampling( specOf([1.0e-4, 1.0e-4, 0.9576, 1.0e-4, 1.0e-4]), 200.0 )
println("\n  (b) the SAME unit of weight spread over five sticks, 0.2 each -- must be SILENT:")
PIP.checkResonanceSampling( specOf([0.2, 0.2, 0.2, 0.2, 0.2]), 200.0 )
println("  (c) no bound-dominated stick at all -- must be SILENT, and this silence means the OPPOSITE of (b)'s;")
println("      the two are told apart by the stick table and not by the guard, which is why it says so:")
PIP.checkResonanceSampling( specOf([1.0e-4, 7.0e-5, 2.0e-5, 1.0e-5, 3.0e-6]), 200.0 )
println("  (d) exactly at the threshold, 1/3 -- must be SILENT (the test is a strict >):")
PIP.checkResonanceSampling( specOf([1.0e-4, 1/3, 1.0e-4]), 200.0 )
println("  (e) a hair above it, 0.3334 -- MUST warn, which is what makes (d) a boundary and not a gap:")
PIP.checkResonanceSampling( specOf([1.0e-4, 0.3334, 1.0e-4]), 200.0 )

if  length(failures) == 0
    println("\n  >>> ALL CASES AS EXPECTED.  (b), (c) and (d) must have printed NO warning above;  (a) and (e) must have.\n")
else
    println("\n  >>> FAILED: ", length(failures), " case(s) went the wrong way:");   for f in failures   println("      ", f)   end
    exit(1)
end
