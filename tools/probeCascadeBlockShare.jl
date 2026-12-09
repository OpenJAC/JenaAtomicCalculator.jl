#
# probeCascadeBlockShare.jl
#
# A PROBE, not a module:  the one cheap measurement the challenges-list entry S13 (threading
# `Cascade.generateBlocks`, and the threading question as a whole) names as its own next step.
#
# S13 IS HELD UNDER A 30 % BAR -- "we NEVER wanted to struggle for < 30 % accelerations in this technical
# round" -- and the arithmetic that keeps it held rests on two numbers.  The share of a cascade's wall clock
# that sits in `generateBlocks` was measured at 36.3 % on 08-Oct-2026, on ONE small case (Mg K-hole, 10
# blocks);  applying the only threading speed-up ever measured in JAC (1.63x on four threads, from the LINE
# loops) to 36 % of the wall clock gives 16.3 % overall, under the bar.  The entry's own remaining question is
# whether that share GROWS on a larger cascade, since the initial SCF is a roughly FIXED cost per cascade
# while `generateBlocks` and `computeSteps` both grow with the cascade's size.  This probe measures that.
#
# AND IT MEASURES THE SECOND THING THE ARITHMETIC NEEDS, WHICH THE SHARE ALONE CANNOT GIVE: THE LOAD BALANCE.
# `generateBlocks`'s loop body is one `SelfConsistent.performSCF` per configuration block, and since
# 15-Aug-2026 every block is seeded from the INITIAL ion's orbitals (a BROADCAST warm start) rather than from
# its predecessor -- a change made precisely so the loop carries no dependence.  So the blocks are independent
# coarse-grained work units, not "structure generation", and the speed-up available is set by how EVENLY their
# costs are spread, not by 1.63x.  A loop whose largest block carries half the time cannot be threaded past 2x
# however many threads exist.  Both numbers come out of one run here.
#
# HOW, and why it needs no instrumentation of `src/`.  The cascade is run in a SUBPROCESS and every line of its
# stdout is TIMESTAMPED as it arrives, so the printed phase markers become clocks:
#
#     "* Generate blocks"                        generateBlocks begins
#     "  Multiplet computations for ..."         one per block -- successive stamps give each block's own cost
#     "* Configuration 'blocks' ..."             displayBlocks, i.e. generateBlocks has returned
#     "* Steps of decay cascade"                 determineSteps has returned
#     the @time line printed by computeSteps     computeSteps' own cost, from JAC itself
#
# Everything before the first marker is the INITIAL ion's self-consistent field plus start-up.
#
# WHAT THIS PROBE WOULD MISS, stated so a small share is not read as good news.  (1) A COLD run is dominated by
# Julia compiling the cascade path -- 88 % of a first call, measured 08-Oct-2026 -- so the first case here is
# run twice and only the second is reported;  a share taken from a cold run measures the compiler.  (2) The
# per-block stamps attribute the time BETWEEN two prints, so whatever the loop does after the last block's
# print and before `displayBlocks` lands on no block;  that residue is reported as `loop residue` rather than
# hidden.  (3) It says nothing about whether a threaded version would be CORRECT -- the blocks share the
# summary stream and `Defaults`, and that is an implementation question this does not touch.
#
# Usage:   julia --project=. tools/probeCascadeBlockShare.jl [--cases=1,2,3]
#          julia --project=. tools/probeCascadeBlockShare.jl --run=<case>      (the inner job; not called by hand)
#
using Printf

const CASES = Dict(
  1 => ("Mg+ 1s hole, loss 1  (the 08-Oct anchor)", 12.0, "1s^1 2s^2 2p^6 3s^2",        1),
  2 => ("Mg+ 1s hole, loss 2  (more charge states)", 12.0, "1s^1 2s^2 2p^6 3s^2",       2),
  3 => ("Ar+ 1s hole, loss 1  (more shells)",        18.0, "1s^1 2s^2 2p^6 3s^2 3p^6",  1) )


# ----------------------------------------------------------------------------- the inner job
if  any(a -> startswith(a, "--run="), ARGS)
    using JenaAtomicCalculator
    const JAC = JenaAtomicCalculator
    case  = parse(Int, split(ARGS[findfirst(a -> startswith(a, "--run="), ARGS)], "=")[2])
    label, Z, conf, loss = CASES[case]
    setDefaults("method: continuum, asymptotic Coulomb")
    setDefaults("method: normalization, pure sine")
    setDefaults("print summary: open", "zzz-probe-cascade-$(case).sum")
    grid   = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 0.6e-2, rbox = 10.0)
    scheme = Cascade.StepwiseDecayScheme([Auger(), Radiative()], loss, Dict{Int64,Float64}(), 0,
                                         Shell[], Shell[], Shell[])
    wa     = Cascade.Computation(Cascade.Computation(); name="probe $(case)", nuclearModel=Nuclear.Model(Z),
                                 grid=grid, approach=Cascade.AverageSCA(), scheme=scheme,
                                 initialConfigs = [Configuration(conf)] )
    # TWICE IN ONE PROCESS, AND ONLY THE SECOND PASS IS MEASURED.  A subprocess is ALWAYS cold, and a cold
    # cascade is 88 % Julia compiling the cascade path (measured 08-Oct-2026):  the first attempt at this
    # probe reported the initial SCF at 37.1 s of a 42.7 s run and `generateBlocks` at 3.2 %, against the
    # 36.3 % the same case gives warm.  The driver keys on the WARM marker below and ignores everything above
    # it, which is the whole reason the measurement is trustworthy.
    println(">>>> PROBE case $(case) COLD PASS: $(label)");    flush(stdout)
    perform(wa; output=true, outputDirectory=".")
    println(">>>> PROBE case $(case) WARM PASS BEGINS");       flush(stdout)
    perform(wa; output=true, outputDirectory=".")
    setDefaults("print summary: close", "")
    println(">>>> PROBE case $(case) COMPLETE")
    exit(0)
end


# ----------------------------------------------------------------------------- the driver
"""
`runCase(case::Int64, root::String, scratch::String)`
    ... runs one cascade in a subprocess with every stdout line timestamped as it arrives, and returns
        `(stamps::Array{Tuple{Float64,String},1}, ok::Bool)` -- the elapsed seconds and the line itself.
"""
function runCase(case::Int64, root::String, scratch::String)
    stamps = Tuple{Float64,String}[];    ok = false
    cmd    = Cmd(`$(Base.julia_cmd()) --project=$(root) $(joinpath(root, "tools", "probeCascadeBlockShare.jl")) --run=$(case)`,
                 dir = scratch)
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
`phases(stamps::Array{Tuple{Float64,String},1})`
    ... turns the timestamped lines into the phase costs S13's arithmetic needs, by reading the markers JAC
        itself prints.  Returns a named tuple with the total, the initial-SCF, generateBlocks, determineSteps
        and computeSteps costs, the per-block costs and the loop residue.
"""
function phases(stampsAll::Array{Tuple{Float64,String},1})
    # Keep the WARM pass only, and re-zero the clock on it.
    iw = findfirst(s -> occursin("WARM PASS BEGINS", s[2]), stampsAll)
    stamps = isnothing(iw) ? stampsAll : [ (s[1] - stampsAll[iw][1], s[2]) for s in stampsAll[iw+1:end] ]
    at(pat) = ( i = findfirst(s -> occursin(pat, s[2]), stamps);  isnothing(i) ? nothing : stamps[i][1] )
    total   = isempty(stamps) ? 0.0 : stamps[end][1]
    tGenStart  = at("* Generate blocks")
    tGenEnd    = at("* Configuration 'blocks' (multiplets)")
    tStepsEnd  = at("* Steps that are defined for the current")
    blockLines = [ s for s in stamps if occursin("Multiplet computations for", s[2]) ]
    # a block's cost is the gap between its own print and the next block's (or the end of the loop)
    blocks = Float64[]
    for  i = 1:length(blockLines)
        tNext = i < length(blockLines) ? blockLines[i+1][1] : (isnothing(tGenEnd) ? blockLines[i][1] : tGenEnd)
        push!(blocks, tNext - blockLines[i][1])
    end
    residue = (isnothing(tGenEnd) || isempty(blockLines)) ? 0.0 :
              (tGenEnd - tGenStart) - sum(blocks) - (blockLines[1][1] - tGenStart)

    return( (total = total, scf = isnothing(tGenStart) ? NaN : tGenStart,
             gen = (isnothing(tGenStart) || isnothing(tGenEnd)) ? NaN : tGenEnd - tGenStart,
             det = (isnothing(tGenEnd)   || isnothing(tStepsEnd)) ? NaN : tStepsEnd - tGenEnd,
             steps = isnothing(tStepsEnd) ? NaN : total - tStepsEnd,
             blocks = blocks, residue = residue) )
end


"""
`amdahl(share::Float64, speedup::Float64)`
    ... the overall speed-up from accelerating a fraction `share` of the wall clock by `speedup`, i.e.
        Amdahl's law, which is the whole of S13's arithmetic.  Returns the overall factor.
"""
amdahl(share::Float64, speedup::Float64) = 1.0 / ((1.0 - share) + share / speedup)


wanted = "1,2,3"
for  arg in ARGS
    global wanted
    startswith(arg, "--cases=")  &&  (wanted = split(arg, "=")[2])
end
root    = dirname(@__DIR__)
scratch = get(ENV, "PROBE_SCRATCH", mktempdir())
println("\n", "="^140)
println("S13:  WHERE DOES A CASCADE'S WALL CLOCK GO, AND CAN THE BLOCK LOOP BE THREADED PAST THE 30 % BAR?")
println("      scratch = ", scratch)
println("="^140)

results = []
for  c in [parse(Int, x) for x in split(wanted, ",")]
    haskey(CASES, c)  ||  continue
    label = CASES[c][1]
    # Each case runs the cascade twice INSIDE one process;  the driver reports the warm pass only.
    @printf("\n>>>> %s\n", label);   flush(stdout)
    stamps, ok = runCase(c, root, scratch)
    p = phases(stamps)
    if  !ok
        @printf("     DID NOT COMPLETE after %.1f s -- %d blocks seen;  reported anyway, marked incomplete\n",
                p.total, length(p.blocks))
    end
    nb = length(p.blocks);    mx = nb > 0 ? maximum(p.blocks) : NaN
    @printf("     total %.1f s  |  initial SCF + start-up %.1f s  |  generateBlocks %.1f s (%.1f %%)  |  determineSteps %.1f s  |  computeSteps %.1f s\n",
            p.total, p.scf, p.gen, 100*p.gen/p.total, p.det, p.steps)
    @printf("     %d blocks, largest %.1f s (%.1f %% of the loop), mean %.1f s, loop residue %.1f s\n",
            nb, mx, 100*mx/max(p.gen,1e-9), nb > 0 ? sum(p.blocks)/nb : NaN, p.residue)
    flush(stdout)
    push!(results, (label=label, ok=ok, p=p, nb=nb, mx=mx))
end

println("\n", "="^140)
@printf("  %-40s %8s %8s %9s %8s %8s | %4s %8s %9s | %9s %9s\n", "case", "total", "SCF", "genBlocks",
        "detSteps", "compSteps", "blks", "largest", "balance", "x at 1.63", "x at ideal")
println("  ", "-"^138)
for  r in results
    p = r.p;    share = p.gen / p.total
    # The IDEAL speed-up of the block loop is bounded by its own load balance: sum(blocks)/max(blocks), i.e.
    # what infinitely many threads would reach on these work units, never more.
    ideal = r.nb > 0 ? sum(p.blocks)/max(r.mx, 1e-9) : 1.0
    @printf("  %-40s %7.1fs %7.1fs %7.1fs%s %7.1fs %7.1fs | %4d %7.1fs %8.2fx | %8.2fx %9.2fx%s\n",
            r.label, p.total, p.scf, p.gen, r.ok ? " " : "!", p.det, p.steps, r.nb, r.mx, ideal,
            amdahl(share, 1.63), amdahl(share, ideal), r.ok ? "" : "   (INCOMPLETE)")
end
println("  ", "-"^138)
println("""
  READING.  S13's bar is 30 %, i.e. an overall factor 1.30.  `x at 1.63` applies the only threading speed-up
  ever measured in JAC (the line loops, four threads) to the measured generateBlocks share -- that is the
  arithmetic the entry is held under.  `x at ideal` applies instead the best the BLOCK LOOP could ever reach on
  its own work units, sum(blocks)/max(blocks), which is what the load balance permits with threads to spare.
  Crossing 1.30 at 1.63x needs a share of 59.7 %;  crossing it at a 4x speed-up needs 30.8 %.
  If the largest block alone carries most of the loop, no thread count helps and the entry closes on the
  balance rather than on the share.
""")
