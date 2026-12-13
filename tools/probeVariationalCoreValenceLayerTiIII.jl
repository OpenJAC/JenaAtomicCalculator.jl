using JenaAtomicCalculator, Printf, LinearAlgebra

# Pinned explicitly, not only via the launch environment -- helmtop starts BLAS on 12 threads by default
# (measured 13-Dec-2026, same as the 14-Nov-2026 finding this repeats), and a "one-core" worker that does not
# pin this itself drives the load far past what was agreed.
LinearAlgebra.BLAS.set_num_threads(1)

# ==========================================================================================================
# S38, THE EFFORT-L VARIATIONAL ROUTE -- STEP 2: THE SAME QUESTION ON TI III ITSELF, NOT ON Cl III.  13-Dec-2026.
#
# `tools/probeVariationalCoreValenceLayer.jl` answered its one question on Cl III: a fresh correlation set is
# NOT shell-starved (17-19x the shape-crossing target), but that does not validate the route either (the fresh
# set is a superset of the shape-crossing Q space), and the next size step (set3, n4 spdf + n5 spd, 18829 CSFs)
# already hit a cost wall on the SMALL case -- did not converge in a 3 h cap, predictor warning 46.3 GB.  Ti
# III's own dense Q space is "larger again" (challenges list S38) and has never been tried.
#
# THIS PROBE THEREFORE STARTS AT THE SMALLEST POSSIBLE STEP, DELIBERATELY SMALLER IN RELATIVE TERMS THAN Cl
# III's OWN set1 -- one fresh shell [5s,5p,5d], one shell above the shaped 4d correlation orbital, exactly as
# Cl III's fresh sets started one shell above its own shaped 3d -- and ONE SYMMETRY (J=2), which is Ti III's
# OWN (Ar)3d^2 ground-term J block and carries THREE reference-dominated levels with a KNOWN target already
# measured on the full five-symmetry run (examples/example-Ar.jl branch (i), 04-Nov-2026, Coulomb, rbox=24):
#
#       level      term    MBPT correction (step2+MBPT - step2, full 5-symmetry run)
#       3F_2               -386.1516 mHa
#       1D_2               -431.4523 mHa
#       3P_2               -434.0010 mHa
#
#   (spread within J=2 alone: 47.85 mHa -- a fraction of the full 9-level, 151.21 mHa spread, since most of the
#   extreme levels, 1S_0 and 3P_0/3P_1, sit at OTHER symmetries.  This probe does not need the full spread; it
#   only needs a capture number to compare a fresh-set ladder against, the same role Cl III's `target` run
#   played there.)
#
# NO NEW "target" RUN IS NEEDED: unlike Cl III, where the one-symmetry reduction had to be independently
# remeasured against a five-level EOL average, Ti III's own branch (i) already diagonalizes symmetry by
# symmetry (RasExpansion([J=0,1,2,3,4], ...) with LevelSelection, not an EOL average over named levels), so the
# three J=2 numbers above are not a reduction -- they are exactly what a J=2-only run would reproduce for step
# 2 + shape-crossing MBPT. The quantity THIS probe adds is the fresh-SET capture, not a re-measurement of that.
#
# SAME TWO LESSONS AS THE Cl III PROBE, carried over rather than re-learned: ONE ladder per process (`flush`ed
# stdout; memory released at exit), and the core-valence vs valence-only CONTROL pair, because a step whose
# `seFrom` carries 3d as well as 3s,3p would otherwise fold a second valence layer into the fresh set:
#
#       capture(set)  =  E( core+valence -> set )  -  E( valence-only -> set )
#
# RESULT, set1a/set1b, 13-Dec-2026 (helmtop, -t 8, BLAS pinned to 1): core+valence step3 = 2914 CSFs,
# E = -852.26680926 Ha (268.0 s); valence-only control step3 = 16 CSFs, E = -852.18031497 Ha (73.9 s).
# Capture = -86.49429 mHa, against the three J=2 targets above (-386 to -434 mHa) -- only ~20 % of a single
# level's own correction.  OPPOSITE DIRECTION from Cl III's set1 (17-19x its target): this smallest Ti III
# rung is under-sized, not a superset.  Do not read this as the L route failing on Ti III -- it is one rung
# of the same ladder that needed two rungs before Cl III's comparison became informative.  The next step is
# this probe's own set2 (add one further fresh shell) before concluding anything.  Recorded in the challenges
# list, S38.
# ==========================================================================================================

const Z        = 22.0
const refs     = [Configuration("1s^2 2s^2 2p^6 3s^2 3p^6 3d^2")]
const sym      = LevelSymmetry(AngularJ64(2), Basics.plus)
const val      = [Shell("3d")]
const core     = [Shell("3s"), Shell("3p")]
const to2      = [Shell("3d"), Shell("4d")]
const frozen1  = [Shell("1s"), Shell("2s"), Shell("2p"), Shell("3s"), Shell("3p")]
# The FRESH-set ladder freezes everything through the valence-correlation shell 4d -- the direct analogue of
# the Cl III probe's `frozFresh`, which freezes through ITS OWN valence-correlation shell 3d.
const frozFresh = [Shell("1s"), Shell("2s"), Shell("2p"), Shell("3s"), Shell("3p"), Shell("3d"), Shell("4d")]

const FRESH = [Shell("5s"), Shell("5p"), Shell("5d")]

say(s::String) = (println(s);  flush(stdout))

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
    say(@sprintf(">> threads = %d, BLAS = %d", Threads.nthreads(), LinearAlgebra.BLAS.get_num_threads()))
end

function runLadder(label::String, step3::RasStep)
    steps = [ RasStep(),
              RasStep(RasStep(); seFrom=val, seTo=to2, deFrom=val, deTo=to2, frozen=frozen1),
              step3 ]
    grid  = Basics.recommendedGrid(refs, Nuclear.Model(Z); rbox = 24.)
    rs    = RasSettings(Int64[], Basics.RotationRoute(24), 1.0e-6, CoulombInteraction(),
                        LevelSelection(true, configurations=refs))
    wa    = Representation("Ti III -- $label", Nuclear.Model(Z), grid, refs, RasExpansion([sym], 15, steps, rs))
    say(">> starting: $label")
    t0   = time()
    logf = joinpath(tempdir(), "s38-tiiii-" * replace(label, r"[^A-Za-z0-9]" => "_") * ".log")
    wb   = open(logf, "w") do io
        redirect_stdout(io) do
            generate(wa, output=true)
        end
    end
    report(label, wb, t0)
    say("   (full JAC output: $logf)")
    return( wb )
end

const what = isempty(ARGS) ? "help" : ARGS[1]

if      what == "set1a"
    say(">> fresh set = " * join(string.(FRESH), ", ") * "   (core+valence)")
    runLadder("set1 core+valence -> fresh", RasStep(RasStep(); seFrom=vcat(core,val), seTo=FRESH,
                                                               deFrom=vcat(core,val), deTo=FRESH, frozen=frozFresh))
elseif  what == "set1b"
    say(">> fresh set = " * join(string.(FRESH), ", ") * "   (VALENCE-ONLY control)")
    runLadder("set1 valence-only -> fresh", RasStep(RasStep(); seFrom=val, seTo=FRESH,
                                                               deFrom=val, deTo=FRESH, frozen=frozFresh))
else
    say("usage:  julia --project=. tools/probeVariationalCoreValenceLayerTiIII.jl <run>")
    say("  set1a   fresh n5 spd, core+valence   (3s,3p,3d -> 5s,5p,5d)")
    say("  set1b   fresh n5 spd, VALENCE-ONLY control   (3d -> 5s,5p,5d)")
    say("")
    say("  capture = E(step3 of set1a) - E(step3 of set1b), compared against the J=2 target above")
    say("  (-386.1516 / -431.4523 / -434.0010 mHa).  RUN ONE AT A TIME.")
end
