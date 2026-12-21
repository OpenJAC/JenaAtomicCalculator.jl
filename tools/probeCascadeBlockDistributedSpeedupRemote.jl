#
# probeCascadeBlockDistributedSpeedupRemote.jl
#
# STAGE D of b26.10 (21-Dec-2026). Stage C (probeCascadeBlockDistributedSpeedup.jl) measured
# Cascade.generateBlocks' new pmap branch with LOCAL addprocs workers only. This script adds the genuinely
# new ingredient Stage D's own setup (b26.10 section 9) verified works mechanically but never timed: a
# REMOTE worker reached over `ssh helmtop`, via the exact addprocs recipe already confirmed there --
# exename="/home/fritzsch/.juliaup/bin/julia", dir="/home/fritzsch/fri/JAC.jl", exeflags=["--project=."],
# env=["OPENBLAS_NUM_THREADS"=>"1","OMP_NUM_THREADS"=>"1"]. Duplicated from the Stage C script rather than
# imported, for the same reason that file gives for duplicating probeCascadeBlockShare.jl: so neither
# script's own already-referenced table is disturbed by a later edit to the other.
#
# Case 4 is a cascade LARGER than the three Stage A-C cases (Mg+ 1s hole loss 1/2, Ar+ 1s hole loss 1):
# same heaviest-already-tested ion (Ar+, 18, three shells) but loss=2, which deepens the decay chain and
# so the block count generateBlocks actually has to handle, rather than widening the atom itself.
#
# WHAT THIS WOULD MISS: a single remote worker says nothing about how the win scales with MORE remote
# workers, or about a slower/more loaded network link than this one quiet-afternoon measurement; and
# worker start-up (ssh connect + addprocs + loading JAC remotely) is paid once, outside the timed window,
# same convention as Stage C -- see its own printed line for what a single short run would actually add.
#
# Usage:   julia --project=. tools/probeCascadeBlockDistributedSpeedupRemote.jl
#          julia --project=. tools/probeCascadeBlockDistributedSpeedupRemote.jl --run=4 --workers=<n> --remote=<n>   (inner job)
#
using Printf, Distributed

const CASES = Dict(
  4 => ("Ar+ 1s hole, loss 2  (deeper chain than any Stage A-C case)", 18.0, "1s^1 2s^2 2p^6 3s^2 3p^6", 2) )


# ----------------------------------------------------------------------------- the inner job
# Same reasoning as the Stage C script for why `using Distributed` sits OUTSIDE this `if`, as its own
# top-level form: the whole `if any(...) ... end` block is macro-expanded together in one pass, and
# `@everywhere` inside it needs Distributed already resolved in Main before that expansion happens.
if  any(a -> startswith(a, "--run="), ARGS)
    case = parse(Int, split(ARGS[findfirst(a -> startswith(a, "--run="), ARGS)], "=")[2])
    iw   = findfirst(a -> startswith(a, "--workers="), ARGS);    nw = isnothing(iw) ? 0 : parse(Int, split(ARGS[iw], "=")[2])
    ir   = findfirst(a -> startswith(a, "--remote="), ARGS);     nr = isnothing(ir) ? 0 : parse(Int, split(ARGS[ir], "=")[2])

    tWorkerStart = @elapsed begin
        if  nw > 0   addprocs(nw)   end
        if  nr > 0
            addprocs( [("helmtop", nr)]; exename="/home/fritzsch/.juliaup/bin/julia", dir="/home/fritzsch/fri/JAC.jl",
                      exeflags=["--project=."], env=["OPENBLAS_NUM_THREADS"=>"1","OMP_NUM_THREADS"=>"1"] )
        end
        if  nw > 0 || nr > 0   @everywhere using JenaAtomicCalculator   else   using JenaAtomicCalculator   end
    end
    const JAC = JenaAtomicCalculator
    println(">>>> worker start-up ($(nw) local + $(nr) remote-on-helmtop): $(round(tWorkerStart, digits=1)) s");   flush(stdout)

    label, Z, conf, loss = CASES[case]
    setDefaults("method: continuum, asymptotic Coulomb")
    setDefaults("method: normalization, pure sine")
    setDefaults("print summary: open", "zzz-probe-cascade-dist-remote-$(case)-$(nw)-$(nr).sum")
    # rbox enlarged from Stage C's 10.0 to 60.0, 21-Dec-2026: this deeper (loss=2) chain ejects some
    # electrons at much lower energy than the Stage A-C cases, and Continuum.gridConsistency() correctly
    # refused the smaller box (0.71 oscillations at 0.1 Ha, below its minimum of one full wave).
    grid   = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.6e-2, rbox = 60.0)
    scheme = Cascade.StepwiseDecayScheme([Auger(), Radiative()], loss, Dict{Int64,Float64}(), 0,
                                         Shell[], Shell[], Shell[])
    wa     = Cascade.Computation(Cascade.Computation(); name="probe-dist-remote $(case)/$(nw)+$(nr)", nuclearModel=Nuclear.Model(Z),
                                 grid=grid, approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs = [Configuration(conf)] )
    # TWICE IN ONE PROCESS, ONLY THE SECOND PASS MEASURED -- same convention as Stage C.
    println(">>>> PROBE case $(case) local=$(nw) remote=$(nr) COLD PASS: $(label)");    flush(stdout)
    perform(wa; output=true, outputDirectory=".")
    println(">>>> PROBE case $(case) local=$(nw) remote=$(nr) WARM PASS BEGINS");       flush(stdout)
    perform(wa; output=true, outputDirectory=".")
    setDefaults("print summary: close", "")
    println(">>>> PROBE case $(case) local=$(nw) remote=$(nr) COMPLETE")
    exit(0)
end


# ----------------------------------------------------------------------------- the driver
"""
`runCase(case::Int64, nw::Int64, nr::Int64, root::String, scratch::String)`
    ... runs one cascade in a subprocess, with `nw` local worker processes and `nr` remote-on-helmtop
        worker processes added before JAC loads, timestamping every stdout line as it arrives. Returns
        `(stamps::Array{Tuple{Float64,String},1}, ok::Bool)`.
"""
function runCase(case::Int64, nw::Int64, nr::Int64, root::String, scratch::String)
    stamps = Tuple{Float64,String}[];    ok = false
    cmd    = Cmd(`$(Base.julia_cmd()) --project=$(root) $(joinpath(root, "tools", "probeCascadeBlockDistributedSpeedupRemote.jl"))
                  --run=$(case) --workers=$(nw) --remote=$(nr)`, dir = scratch)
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
    ... same reading as the Stage C script's own `phases()`. Returns a named tuple with the total,
        generateBlocks cost and the worker start-up cost.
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


# ONE batched job, two configurations only: local-only (2 workers, matching Stage C's own baseline) against
# local+remote (2 local + 1 remote-on-helmtop, matching the exact spec Stage D's setup already verified
# connects). Not a sweep -- Rule 22 asks for one batched request, not a chatty series.
root    = dirname(@__DIR__)
scratch = get(ENV, "PROBE_SCRATCH", mktempdir())
println("\n", "="^140)
println("STAGE D of b26.10:  DOES A REAL REMOTE WORKER ON HELMTOP STILL WIN ONCE NETWORK/SERIALIZATION IS PAID?")
println("      scratch = ", scratch)
println("="^140)

configs = [ (2, 0, "2 local only"), (2, 1, "2 local + 1 remote-on-helmtop") ]
results = NamedTuple[]
for  (nw, nr, tag)  in  configs
    @printf("\n>>>> %s  --  %s\n", CASES[4][1], tag);   flush(stdout)
    stamps, ok = runCase(4, nw, nr, root, scratch)
    p = phases(stamps)
    if  !ok
        @printf("     DID NOT COMPLETE after %.1f s\n", p.total)
    end
    @printf("     generateBlocks %.2f s  |  total (warm) %.1f s  |  worker start-up %.1f s\n",
            p.gen, p.total, p.workerStart)
    flush(stdout)
    push!(results, p)
end

println("\n", "="^140)
@printf("  %-40s  %10s  %10s\n", "configuration", "gen (s)", "speed-up")
println("  ", "-"^66)
base = results[1].gen
for  (i, (nw, nr, tag))  in  enumerate(configs)
    g = results[i].gen
    @printf("  %-40s  %10.2f  %9.2fx\n", tag, g, base / max(g, 1e-9))
end
println("  ", "-"^66)
println("""
  READING. generateBlocks is TIMED INSIDE THE WARM PASS ONLY; worker start-up (ssh connect + addprocs +
  loading JAC on the remote worker) is reported separately and NOT included -- a one-time cost per
  `perform` call or per session, same convention as Stage C. A genuine net win here is the remote
  configuration's `gen` falling below the local-only baseline BY MORE than network/serialization overhead
  costs; if it does not, or the margin is too close to call on one run, that is itself the finding.
""")
