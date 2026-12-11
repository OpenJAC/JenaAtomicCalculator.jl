
println("Ec) RETIRED -- the PhotoExcitationAutoion module was a quasi-stub and was removed; the letter is not reused.")

# RETIRED 11-Dec-2026, on the maintainer's decision.  This file drove PhotoExcitationAutoion through an
# Atomic.Computation: 1s photoexcitation of Li-like carbon and the subsequent autoionization, with a partial
# cross section and a Fano q as its intended results.  It had never earned a date -- its header read
# "Last successful:  unknown" -- and it raised rather than ran.
#
# WHY THE MODULE WAS RETIRED.  It was a SCAFFOLD that had never computed anything.  computeAmplitudesProperties
# built the three channel sets -- excitation, Auger, photoionization -- correctly, and then substituted a
# hardcoded constant for every one of them: amplitude = 1.0im for the excitation, 1.0 for the Auger, and
# EmPropertyC(1.0im) for each photoionization multipole.  It then returned partialCs = EmProperty(-1., -1.) and
# qFano = EmProperty(-2., -2.): both observables NEGATIVE SENTINELS, a cross section of -1 and a Fano q of -2.
#
# AND BESIDE EACH STUB SAT THE REAL CALL, COMMENTED OUT -- for instance the AutoIonization.amplitude line for
# the Auger step.  Those lines were what had NEVER BEEN WRITTEN, not what had recently been disabled, and
# reading them as progress is the mistake this note exists to prevent.
#
# IT WAS ALSO REACHABLE ON THE PUBLIC perform ROUTE, which is half the reason for removing it rather than
# leaving it parked: Atomic.Computation dispatched on its Settings, so a user writing the obvious thing was
# handed -1 and -2 as though they were results.  A parking recorded in a docstring protects nobody who calls
# the module.
#
# NOTHING IS LOST THAT IS EXPENSIVE TO REGAIN.  What existed was a correct pathway skeleton -- initial ->
# intermediate -> final, carrying the three amplitude sets a Fano treatment needs -- and the skeleton is the
# cheap half to write again.  The hard half, the physics, was the part that was missing.  It is unclear when
# the process will be wanted, and it can be rebuilt on request.
