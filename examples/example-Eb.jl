
println("Eb) RETIRED -- the PhotoExcitationFluores module was a quasi-stub and was removed; the letter is not reused.")

# RETIRED 11-Dec-2026, on the maintainer's decision.  This file drove PhotoExcitationFluores through an
# Atomic.Computation: 1s photoexcitation of a Li-like ion followed by fluorescence, with the resonant cross
# section and the photon density matrix as its intended results.  It had never earned a date -- its header read
# "Last successful:  unknown" -- and it raised rather than ran, so no number here was ever judged.
#
# WHY THE MODULE WAS RETIRED RATHER THAN FINISHED, since it was NOT a bare scaffold.  It computed REAL
# amplitudes: PhotoEmission.amplitude(Basics.Absorption(), ...) for the excitation step and
# (Basics.Emission(), ...) for the fluorescence, both gauges, no stubs anywhere.  Two things were wrong:
#
#   1. Pathway(...) was called with NINE arguments against an EIGHT-field struct -- an extra `true` left where a
#      retired `hasSublines` field used to sit -- so every call raised a MethodError.  That is a one-word repair.
#   2. Behind it, computeAmplitudesProperties returned crossSection = EmProperty(-1., -1.): a NEGATIVE SENTINEL
#      rather than a computed quantity.  Repairing (1) alone would have turned a module that refuses into one
#      that hands back a cross section of -1 as though it were a result.
#
# THE MODULE'S OWN PARKING BLOCK CLAIMED "THE HARD HALF IS WRITTEN", AND THAT IS THE ARGUMENT THAT DID NOT
# SURVIVE.  Two calls into PhotoEmission.amplitude are the EASY half: four lines and no physics decisions.  The
# hard half is the resonant contraction of the two steps and its NORMALIZATION, and that was exactly what was
# missing.  JAC had already measured what that costs: MultipoleMoment.transitionAmplitude had its amplitudes in
# place too, and its normalization came out wrong by a factor of 1974 in length and 9309 in velocity with the two
# gauges differing in SIGN.  Existing amplitudes say nothing about whether the contraction over them is right.
#
# NOTHING IS LOST THAT IS EXPENSIVE TO REGAIN, which is why this is a retirement and not a repair: it is unclear
# when photo-excitation fluorescence will be wanted, and the module can be rebuilt on request.
#
# WHERE TO LOOK, if it is rebuilt.  The excitation step's machinery is live and verified:
# PhotoExcitation.computeExcitedLevelTensors builds the sublevel density matrix of a level excited from an
# unpolarized one and hands it to Statistical -- see examples/example-Ea.jl and example-Ed.jl -- and a second
# process beginning with an excitation should reach for it across the module boundary rather than copy it.
