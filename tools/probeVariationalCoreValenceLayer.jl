using JenaAtomicCalculator, Printf

# ==========================================================================================================
# S38, THE EFFORT-L VARIATIONAL ROUTE -- STEP 1: HOW BIG MUST A FRESH CORRELATION SET BE BEFORE A VARIATIONAL
# CORE-VALENCE LAYER MATCHES WHAT THE SHAPE-CROSSING ROUTE CAPTURES?  Cl III, 09-Dec-2026.
#
# WHY THIS AND NOT THE TI III RUN.  S38's three bounded remedies are all tried and ranked (151.21 -> 126.25 ->
# 113.92 -> 91.82 mHa spread, none reaching "smooth"), and the entry names the next step as "the full
# variational RAS-layer route ... EFFORT L".  Two measured facts decide how to start it:
#
#   (1) `shapedTo` + `Basics.Variational()` RAISES BY DESIGN -- `BasicsAZ.runRasStep!` refuses the pair, so the
#       L route cannot be reached by flipping the treatment of Ti III step 3.  A variational core-valence layer
#       must send its excitations into a FRESH shell, which is also what the dual-role guard's own message
#       tells a caller to do ("add the core-valence excitation into an unused shell instead").
#   (2) AND A FRESH SHELL HAS ALREADY BEEN MEASURED ON Cl III, AND IT IS SHELL-STARVED: `example-Ar.jl` branch
#       (g) records a fresh, never-reused n5 shell capturing **-0.2478 mHa** where the shape-crossing route
#       captures **-3.93 mHa** -- SIXTEEN TIMES less.
#
# So the L route's real obstacle is neither legality nor machine time: it is that ONE borrowed shell cannot
# represent a core hole's correlation, and nobody has measured how many shells can.  That is this probe's ONE
# QUESTION, with ONE VARIABLE (the size of the fresh set), on the SMALL case where the shape-crossing answer is
# known -- which is also the only case that can VALIDATE the variational layer, since on Ti III the
# second-order layer is itself broken and there is nothing to agree with.
#
# THE CONFOUND, AND THE CONTROL THAT REMOVES IT.  A step whose `seFrom` carries the valence as well as the core
# adds a SECOND VALENCE LAYER into the fresh set at the same time, so `E(step3) - E(step2)` is not the
# core-valence capture.  Each set is therefore run TWICE, changing only whether the core is a source:
#
#       capture(set)  =  E( core+valence -> set )  -  E( valence-only -> set )
#
# ONE RUN PER INVOCATION, AND ONE SYMMETRY -- BOTH LEARNED BY GETTING IT WRONG, 09-Dec-2026.  A first version
# ran all six ladders and all three symmetries in one process: it reached 11 GB on a 15 GB machine beside
# another session's job, ran 60 minutes, and -- because Julia buffers stdout to a file -- printed NOTHING, so
# not even which of the six it was on could be seen.  Hence: a single ladder per process (memory is released at
# exit and one failure costs one ladder), `flush(stdout)` after every line, and J = 3/2 alone.
#
# THE ONE-SYMMETRY CHOICE NEEDS ITS OWN TARGET, AND THAT IS WHY `target` IS A RUN HERE.  Branch (g)'s
# -3.9346...-4.1747 mHa were earned on a FIVE-LEVEL EOL average over three symmetries, and that branch's own
# comment warns that "a single-symmetry run is not a cheaper way to get the same numbers" -- EOL optimizes for
# whatever set of levels is named.  So the shape-crossing capture is re-measured here on J = 3/2 alone, and the
# saturation trend is compared against THAT, not against the published five-level numbers.
#
# THE TARGET, MEASURED 09-Dec-2026 BY THE `target` RUN BELOW, so a later reader need not re-run it:
#   842 genuinely new Q-CSFs (835 promoted into a joint diagonalization), 3 reference-dominated levels of
#   J = 3/2 (4S, 2D, 2P), 310.9 s at -t 8:
#
#       P level 1   deltaE = -3.9571 mHa    (diagonalized -3.9256)
#       P level 2   deltaE = -4.1666 mHa    (diagonalized -4.1182)
#       P level 3   deltaE = -4.1973 mHa    (diagonalized -4.1326)
#       spread 0.240 mHa,  mean -4.107 mHa
#
#   This REPRODUCES branch (g)'s five-level spread of 0.24 mHa on three symmetries, so the one-symmetry
#   reduction is sound for a saturation trend even though the individual energies differ (EOL averages over
#   whichever levels are named).  The saturation runs are compared against THIS, not against branch (g).
#
# WHAT THIS PROBE WOULD MISS.  It measures the ENERGY captured, not the SPREAD across levels, on a case whose
# spread is already healthy -- so a fresh set that reaches the target here is NOT thereby shown to fix Ti III's
# 151.21 mHa spread.  What it can decide is the opposite and that is why it is worth running first: if the
# capture SATURATES well short of the target however many shells are added, the variational route is answered
# in the negative on the cheap case and the Ti III run should never be launched.
# ==========================================================================================================

const Z     = 17.0
const refs  = [Configuration("1s^2 2s^2 2p^6 3s^2 3p^3")]
const sym   = LevelSymmetry(AngularJ64(3//2), Basics.minus)
const val   = [Shell("3s"), Shell("3p")]
const core  = [Shell("2s"), Shell("2p")]
const to2   = [Shell("3s"), Shell("3p"), Shell("3d")]
const froz1 = [Shell("1s"), Shell("2s"), Shell("2p")]
# TWO frozen lists, and conflating them is an error the `shapedTo` guard catches outright (09-Dec-2026):
#   the SHAPE-CROSSING step re-optimizes 3d, so 3d must NOT be frozen there -- this is branch (g)'s own
#   `frozen2`, and it differs from the Ti III branch (i), whose shaped shell is 4d and which therefore
#   DOES freeze 3d;
#   the FRESH-SET steps freeze step 2's 3d and optimize only the new shells, which is the whole point.
const frozShaped = [Shell("1s"), Shell("2s"), Shell("2p"), Shell("3s"), Shell("3p")]
const frozFresh  = [Shell("1s"), Shell("2s"), Shell("2p"), Shell("3s"), Shell("3p"), Shell("3d")]

const SETS = Dict( "set1" => [Shell("4s"), Shell("4p"), Shell("4d")],
                   "set2" => [Shell("4s"), Shell("4p"), Shell("4d"), Shell("4f")],
                   "set3" => [Shell("4s"), Shell("4p"), Shell("4d"), Shell("4f"),
                              Shell("5s"), Shell("5p"), Shell("5d")] )

say(s::String) = (println(s);  flush(stdout))

# the reference-dominated levels, in energy order -- branch (g)'s own selector
function refLevels(mp)
    refKeys = Set( Hamiltonian.configurationKey(c)  for c in refs )
    ls = Level[]
    for  lv  in  mp.levels
        bs = lv.basis
        w  = sum( lv.mc[r]^2  for r = 1:length(bs.csfs)
                  if  Hamiltonian.configurationKey(
                          Basics.extractConfiguration(Basics.FromBasis(), bs, bs.csfs[r])) in refKeys )
        w >= 0.5   &&   push!(ls, lv)
    end
    return( sort(ls, by = l -> l.energy) )
end

function report(label::String, wb, t0::Float64)
    for  key  in  ["step2", "step3"]
        haskey(wb, key)   ||   continue
        mp = wb[key];   ls = refLevels(mp)
        nc = isempty(mp.levels) ? 0 : length(mp.levels[1].basis.csfs)
        say(@sprintf(">> %-34s %-6s  %5d CSFs, %2d of %2d levels reference-dominated, lowest %.8f Ha",
                     label, key, nc, length(ls), length(mp.levels),
                     isempty(ls) ? NaN : ls[1].energy))
    end
    say(@sprintf(">> %-34s DONE in %.1f s", label, time() - t0))
end

function runLadder(label::String, step3::RasStep)
    steps = [ RasStep(),
              RasStep(RasStep(); seFrom=val, seTo=to2, deFrom=val, deTo=to2, frozen=froz1),
              step3 ]
    grid  = Basics.recommendedGrid(refs, Nuclear.Model(Z); rbox = 20.)
    rs    = RasSettings(Int64[], Basics.RotationRoute(24), 1.0e-6, CoulombInteraction(),
                        LevelSelection(true, configurations=refs))
    wa    = Representation("Cl III -- $label", Nuclear.Model(Z), grid, refs, RasExpansion([sym], 15, steps, rs))
    say(">> starting: $label")
    t0   = time()
    # THE OUTPUT IS CAPTURED, NOT SUPPRESSED -- learned 09-Dec-2026.  A SHAPE-CROSSING step is a LEAF: it does
    # not change the ladder's running multiplet, so `wb["step3"]` comes back IDENTICAL to `wb["step2"]` and the
    # correction exists ONLY in the step's own printout (`ShapeCrossingPartition`, the `deltaE` lines).  A first
    # version sent that to `devnull` and so threw away the one number the target run exists to produce.
    logf = joinpath(tempdir(), "s38-" * replace(label, r"[^A-Za-z0-9]" => "_") * ".log")
    wb   = open(logf, "w") do io
        redirect_stdout(io) do
            generate(wa, output=true)
        end
    end
    report(label, wb, t0)
    for  ln  in  eachline(logf)
        (occursin("deltaE", ln) || occursin("ShapeCrossingPartition", ln) ||
         occursin("intruder", ln) || occursin("NOT CONVERGED", ln))   &&   say("   | " * strip(ln))
    end
    say("   (full JAC output: $logf)")
    return( wb )
end

# ---- the runs, one per invocation ------------------------------------------------------------------------
const what = isempty(ARGS) ? "help" : ARGS[1]

if      what == "target"
    # branch (g)'s shape-crossing step 3, re-measured on J = 3/2 alone so the trend has a matching target
    runLadder("target: shape-crossing -> 3d",
              RasStep(RasStep(); seFrom=vcat(core,val), seTo=to2, deFrom=vcat(core,val), deTo=to2,
                                 shapedTo=[Shell("3d")], frozen=frozShaped,
                                 treatment = Basics.SecondOrder(1.0e-5, 1.0e-12)))
elseif  haskey(SETS, replace(what, "a" => "", "b" => ""))  &&  (endswith(what, "a") || endswith(what, "b"))
    setKey = what[1:end-1];    fresh = SETS[setKey]
    from   = endswith(what, "a") ? vcat(core, val) : val
    tag    = endswith(what, "a") ? "core+valence" : "VALENCE-ONLY control"
    say(">> fresh set $setKey = " * join(string.(fresh), ", "))
    runLadder("$setKey $tag -> fresh",
              RasStep(RasStep(); seFrom=from, seTo=fresh, deFrom=from, deTo=fresh, frozen=frozFresh))
else
    say("usage:  julia --project=. tools/probeVariationalCoreValenceLayer.jl <run>")
    say("  target              branch (g)'s shape-crossing step 3 on J = 3/2 alone -- the target")
    say("  set1a / set1b       fresh n4 spd,        core+valence / valence-only control")
    say("  set2a / set2b       fresh n4 spdf,       core+valence / valence-only control")
    say("  set3a / set3b       fresh n4 spdf+n5 spd, core+valence / valence-only control")
    say("")
    say("  capture(set) = E(step3 of <set>a) - E(step3 of <set>b),  against `target`'s own step3 - step2.")
    say("  RUN ONE AT A TIME on a QUIET machine:  the first all-in-one version reached 11 GB of 15.")
end
