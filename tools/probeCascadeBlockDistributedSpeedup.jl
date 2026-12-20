#
# probeCascadeBlockDistributedSpeedup.jl
#
# STAGE C of b26.10 (20-Dec-2026). Cascade.generateBlocks (module-Cascade-inc-computations.jl, shipped
# 36c70a4d) now dispatches each block to Distributed.pmap when extra worker processes exist, instead of
# running its old sequential loop. Correctness was already verified BIT-IDENTICAL by
# tools/checkCascadeBlockDistributedEquivalence.jl on three small synthetic blocks; this probe measures
# whether it is actually FASTER on a real cascade, using LOCAL worker processes only
# (Distributed.addprocs) -- no network, no helmtop, no Rule 22 request needed for this stage.
#
# Reuses the SAME three cascade cases and the SAME stdout-timestamp harness as
# tools/probeCascadeBlockShare.jl -- duplicated here rather than imported, so that file's own
# already-referenced table is not disturbed (the same choice tools/probeCombinedCrossover.jl made for the
# pair-enumeration probe). "* Generate blocks" / "* Configuration 'blocks'" bracket the phase this script
# is actually timing; everything else (initial SCF, determineSteps, computeSteps) is reported too, so a
# real gain in generateBlocks is not read in isolation from what it does to the WHOLE cascade.
#
# WHAT THIS WOULD MISS: worker start-up (addprocs + loading JAC on each) is paid ONCE per probe case here,
# outside the timed window, which is optimistic for a single short cascade run in isolation -- a real
# caller pays that cost every time unless workers are kept alive across several `perform` calls. The
# number quoted as "distributed" below is therefore the best case, not the typical one; see the printed
# worker start-up time for what a single short run would actually add.
#
# Usage:   julia --project=. tools/probeCascadeBlockDistributedSpeedup.jl [--cases=1,2,3] [--workers=0,2,4]
#          julia --project=. tools/probeCascadeBlockDistributedSpeedup.jl --run=<case> --workers=<n>   (inner job)
#
using Printf, Distributed

const CASES = Dict(
  1 => ("Mg+ 1s hole, loss 1  (the 08-Oct anchor)", 12.0, "1s^1 2s^2 2p^6 3s^2",        1),
  2 => ("Mg+ 1s hole, loss 2  (more charge states)", 12.0, "1s^1 2s^2 2p^6 3s^2",       2),
  3 => ("Ar+ 1s hole, loss 1  (more shells)",        18.0, "1s^1 2s^2 2p^6 3s^2 3p^6",  1) )


# ----------------------------------------------------------------------------- the inner job
# `using Distributed` is loaded UNCONDITIONALLY ABOVE, as its own top-level form, deliberately NOT nested
# inside this `if` -- the whole `if any(...) ... end` block below is ONE top-level form, so everything
# inside it (including the `@everywhere` macro call further down) is macro-expanded together, in one pass,
# BEFORE any of it runs. A `using Distributed` nested inside that same block would still be sitting
# unevaluated at the moment `@everywhere` is being macro-expanded, and resolving `@everywhere` would fail
# with "not defined in Main" -- exactly what a first version of this file hit.
if  any(a -> startswith(a, "--run="), ARGS)
    case = parse(Int, split(ARGS[findfirst(a -> startswith(a, "--run="), ARGS)], "=")[2])
    iw   = findfirst(a -> startswith(a, "--workers="), ARGS)
    nw   = isnothing(iw) ? 0 : parse(Int, split(ARGS[iw], "=")[2])

    tWorkerStart = @elapsed begin
        if  nw > 0
            addprocs(nw)
            @everywhere using JenaAtomicCalculator
        else
            using JenaAtomicCalculator
        end
    end
    const JAC = JenaAtomicCalculator
    println(">>>> worker start-up (addprocs + load JAC on $(nw) worker(s)): $(round(tWorkerStart, digits=1)) s");   flush(stdout)

    label, Z, conf, loss = CASES[case]
    setDefaults("method: continuum, asymptotic Coulomb")
    setDefaults("method: normalization, pure sine")
    setDefaults("print summary: open", "zzz-probe-cascade-dist-$(case)-$(nw).sum")
    grid   = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.6e-2, rbox = 10.0)
    scheme = Cascade.StepwiseDecayScheme([Auger(), Radiative()], loss, Dict{Int64,Float64}(), 0,
                                         Shell[], Shell[], Shell[])
    wa     = Cascade.Computation(Cascade.Computation(); name="probe-dist $(case)/$(nw)", nuclearModel=Nuclear.Model(Z),
                                 grid=grid, approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs = [Configuration(conf)] )
    # TWICE IN ONE PROCESS, ONLY THE SECOND PASS MEASURED -- same reasoning and same 88 %-cold-pass figure
    # as probeCascadeBlockShare.jl: a subprocess is always cold, and the driver keys on the WARM marker.
    println(">>>> PROBE case $(case) workers=$(nw) COLD PASS: $(label)");    flush(stdout)
    perform(wa; output=true, outputDirectory=".")
    println(">>>> PROBE case $(case) workers=$(nw) WARM PASS BEGINS");       flush(stdout)
    perform(wa; output=true, outputDirectory=".")
    setDefaults("print summary: close", "")
    println(">>>> PROBE case $(case) workers=$(nw) COMPLETE")
    exit(0)
end


# ----------------------------------------------------------------------------- the driver
"""
`runCase(case::Int64, nw::Int64, root::String, scratch::String)`
    ... runs one cascade in a subprocess, with `nw` local worker processes added before JAC loads, and
        every stdout line timestamped as it arrives. Returns `(stamps::Array{Tuple{Float64,String},1},
        ok::Bool)`.
"""
function runCase(case::Int64, nw::Int64, root::String, scratch::String)
    stamps = Tuple{Float64,String}[];    ok = false
    cmd    = Cmd(`$(Base.julia_cmd()) --project=$(root) $(joinpath(root, "tools", "probeCascadeBlockDistributedSpeedup.jl"))
                  --run=$(case) --workers=$(nw)`, dir = scratch)
    t0     = time()
    open(cmd, "r") do io
        while  !eof(io)
            line = readline(io);    push!(stamps, (time() - t0, line))
            occursin("PROBE case", line)  &&  occursin("COMPLETE", line)  &&  (ok = true)
        end
    end

    return( (stamps, ok) )
end


"""
`phases(stampsAll::Array{Tuple{Float64,String},1})`
    ... turns the timestamped lines into the phase costs this probe needs -- same reading as
        tools/probeCascadeBlockShare.jl's own `phases()`, plus the worker start-up line. Returns a named
        tuple with the total, generateBlocks cost and the worker start-up cost.
"""
function phases(stampsAll::Array{Tuple{Float64,String},1})
    tStart = (i = findfirst(s -> occursin("worker start-up", s[2]), stampsAll);
              isnothing(i) ? 0.0 : parse(Float64, match(r":\s*([\d.]+)\s*s", stampsAll[i][2]).captures[1]))
    iw = findfirst(s -> occursin("WARM PASS BEGINS", s[2]), stampsAll)
    stamps = isnothing(iw) ? stampsAll : [ (s[1] - stampsAll[iw][1], s[2]) for s in stampsAll[iw+1:end] ]
    at(pat) = ( i = findfirst(s -> occursin(pat, s[2]), stamps);  isnothing(i) ? nothing : stamps[i][1] )
    total     = isempty(stamps) ? 0.0 : stamps[end][1]
    tGenStart = at("* Generate blocks")
    tGenEnd   = at("* Configuration 'blocks' (multiplets)")

    return( (total = total, gen = (isnothing(tGenStart) || isnothing(tGenEnd)) ? NaN : tGenEnd - tGenStart,
             workerStart = tStart) )
end


wantedCases   = "1,2,3"
wantedWorkers = "0,2,4"
for  arg in ARGS
    global wantedCases, wantedWorkers
    startswith(arg, "--cases=")    &&  (wantedCases   = split(arg, "=")[2])
    startswith(arg, "--workers=")  &&  (wantedWorkers = split(arg, "=")[2])
end
root    = dirname(@__DIR__)
scratch = get(ENV, "PROBE_SCRATCH", mktempdir())
println("\n", "="^140)
println("STAGE C of b26.10:  IS Cascade.generateBlocks' NEW pmap BRANCH ACTUALLY FASTER, NOT JUST CORRECT?")
println("      scratch = ", scratch)
println("="^140)

cases   = [parse(Int, x) for x in split(wantedCases, ",")]
workers = [parse(Int, x) for x in split(wantedWorkers, ",")]
results = Dict{Tuple{Int,Int}, NamedTuple}()
for  c in cases
    haskey(CASES, c)  ||  continue
    for  nw in workers
        @printf("\n>>>> %s  --  %d worker(s)\n", CASES[c][1], nw);   flush(stdout)
        stamps, ok = runCase(c, nw, root, scratch)
        p = phases(stamps)
        if  !ok
            @printf("     DID NOT COMPLETE after %.1f s\n", p.total)
        end
        @printf("     generateBlocks %.2f s  |  total (warm) %.1f s  |  worker start-up %.1f s\n",
                p.gen, p.total, p.workerStart)
        flush(stdout)
        results[(c, nw)] = p
    end
end

println("\n", "="^140)
@printf("  %-40s", "case")
for  nw in workers   @printf("  gen@%dw", nw)   end
println()
println("  ", "-"^(40 + 10*length(workers)))
for  c in cases
    haskey(CASES, c)  ||  continue
    @printf("  %-40s", CASES[c][1])
    base = results[(c, workers[1])].gen
    for  nw in workers
        g = results[(c, nw)].gen
        @printf("  %5.2fs", g)
    end
    println()
    @printf("  %-40s", "  (speed-up over $(workers[1]) worker(s))")
    for  nw in workers
        g = results[(c, nw)].gen
        @printf("  %5.2fx", base / max(g, 1e-9))
    end
    println()
end
println("  ", "-"^(40 + 10*length(workers)))
println("""
  READING. generateBlocks is TIMED INSIDE THE WARM PASS ONLY; worker start-up (addprocs + loading JAC on
  each worker) is reported separately and is NOT included in the generateBlocks time -- it is a ONE-TIME
  cost a real caller would pay once per `perform` call (or once per session, if workers are kept alive
  across several calls). A genuine speed-up here is `gen` falling as workers increase; if it does not fall,
  or falls by much less than Stage A's ideal factor predicted, that is itself the finding, not a defect in
  the probe.
""")
