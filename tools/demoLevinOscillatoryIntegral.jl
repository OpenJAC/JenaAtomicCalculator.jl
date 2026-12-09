#
# demoLevinOscillatoryIntegral.jl -- two runnable demonstrations of why Levin's method (src/module-Levin.jl)
#                                     was built, each against a decidable reference, not an opinion.
#
#   Run from the JAC root:   julia --project=. tools/demoLevinOscillatoryIntegral.jl
#
# WHY THIS EXISTS.  module-Levin.jl is generic infrastructure built in response to a derivation gap found in
# StrongField's own rescattering amplitude (internal/maintainance/b26.05-strongfield-hati-derivation-claude.txt,
# section 10): rather than a saddle-point search for that amplitude's time integrals, the maintainer suggested
# Levin's method, used successfully before. This script is the demonstration that was promised alongside the
# suite test (TestFrames.testModule_Levin) -- the suite test proves CORRECTNESS on cheap cases; this script
# shows the actual PAYOFF (speed, and robustness at a stationary point) with real, printed numbers, since this
# module has no end-user "physical computation" of its own and so gets no examples/example-Xx.jl branch (see
# the session record for that argument) -- a tools/ demonstration is the right home instead.
#
# SCENARIO 1: a non-stationary oscillatory integral, int_0^1 e^{i*omega*t} dt, against its own closed form,
# at omega growing from 1 to 10^5. Levin's cost should stay FLAT (even fall) while QuadGK's grows -- that is
# the entire promise of the method, and it is checked here with real timings, not asserted.
#
# SCENARIO 2: a phase WITH an interior stationary point, S(t) = a*t^2 (S'(0)=0), checked against a tightened
# QuadGK reference. This is the case classical Levin excludes and a saddle-point search must locate explicitly;
# module-Levin.jl's truncated-SVD regularization handles it with no special-casing at all.
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using QuadGK, Printf

println("="^100)
println("SCENARIO 1 -- non-stationary closed form, int_0^1 e^{i*omega*t} dt, Levin vs QuadGK as omega grows")
println("="^100)

f1(t)      = 1.0
closedForm(omega) = (cis(omega) - 1.0) / (im*omega)

# warm up (JIT)
JAC.Levin.integrate(f1, t -> 1.0*t, t -> 1.0, 0.0, 1.0)
QuadGK.quadgk(t -> cis(1.0*t), 0.0, 1.0)

@printf("%10s  %16s  %16s  %10s  %12s\n", "omega", "QuadGK [ms]", "Levin [ms]", "speedup", "reldiff")
for  omega in (1.0, 10.0, 100.0, 1000.0, 10000.0, 100000.0)
    S(t)      = omega*t
    Sprime(t) = omega
    want      = closedForm(omega)

    got  = JAC.Levin.integrate(f1, S, Sprime, 0.0, 1.0)
    reldiff = abs(got-want) / abs(want)

    t1 = time_ns()
    for _ = 1:20   JAC.Levin.integrate(f1, S, Sprime, 0.0, 1.0)   end
    tLevin = (time_ns()-t1) / 20 / 1.0e6

    t2 = time_ns()
    for _ = 1:20   QuadGK.quadgk(t -> cis(S(t)), 0.0, 1.0; rtol=1.0e-10)   end
    tQuadGK = (time_ns()-t2) / 20 / 1.0e6

    @printf("%10.0f  %16.3f  %16.3f  %10.1fx  %12.3e\n", omega, tQuadGK, tLevin, tQuadGK/tLevin, reldiff)
end
println("(Levin has a fixed collocation-solve overhead, so QuadGK can win at a cheap, low-omega integral; "  *
         "the point is that Levin's cost stays flat as omega grows while QuadGK's does not.)")

println()
println("="^100)
println("SCENARIO 2 -- an interior stationary point, S(t) = a*t^2 (S'(0)=0), vs a tightened QuadGK reference")
println("="^100)

@printf("%10s  %18s  %18s  %12s\n", "a", "Levin", "QuadGK (ref.)", "reldiff")
for  a in (5.0, 50.0, 500.0)
    lo, hi = -1.0, 1.3
    f2(t)      = 1.0 + 0.3*t
    S2(t)      = a*t^2
    Sprime2(t) = 2*a*t

    got = JAC.Levin.integrate(f2, S2, Sprime2, lo, hi)
    ref = QuadGK.quadgk(t -> f2(t)*cis(S2(t)), lo, hi; rtol=1.0e-13, order=21)[1]

    @printf("%10.1f  %9.6e%+9.6eim  %9.6e%+9.6eim  %12.3e\n",
            a, real(got), imag(got), real(ref), imag(ref), abs(got-ref)/abs(ref))
end

println()
println("No approved data is used; both references are closed forms or an independently tightened QuadGK call.")
