#
# probeAngularRadialSplit.jl
#
# A PROBE, not a module:  the ONE quantity the challenges-list entry S43 (CSF generators -- compute the
# spin-angular part once per n-family) still leaves unmeasured, and the quantity its own return condition is
# written against:  WHAT SHARE OF A REAL CI MATRIX BUILD IS THE ANGULAR PASS?
#
# `tools/probeAngularSkeletonReuse.jl` measured the angular side exactly, and needed no orbitals to do it:  the
# position-free reuse among contributing CSF pairs is 1.00x / 1.42x / 2.77x for one, two and three correlation
# layers.  What it could not say is what the OTHER half of the same matrix costs.  Without that, a 2.77x saving
# on the angular pass has no size:  it is 2.77x of an unknown fraction.  S43's condition is therefore a number --
# "it returns to the priority list when the angular pass is measured at a third or more of a CI matrix build that
# somebody is waiting on", and "if that ratio comes back below a third, this entry should be CLOSED rather than
# held, because the premise is then proven and the prize still too small".  This probe measures that ratio.
#
# HOW, and why it is the real function rather than a model of it.  A basis is built exactly as
# `SelfConsistent.performSCF` builds one -- `initializeBasis` then the mean-field solve -- and then
# `Hamiltonian.setupMatrix` is called on its LARGEST symmetry block, which is what `performCI` itself calls and
# where the quadratic cost lives.  Nothing is simulated and no source file is modified.  The split is taken two
# INDEPENDENT ways, because a single method near a 1/3 threshold is not evidence:
#
#   1. A SAMPLING PROFILE of that one call, every sample classified by the module it is in:  any frame in
#      `module-SpinAngular*` makes the sample ANGULAR, any frame in `module-RadialIntegrals` /
#      `module-InteractionStrength*` makes it RADIAL, anything else inside the call is OVERHEAD (the pair loop,
#      the three memo Dicts, allocation, GC).  The two sets never co-occur -- SpinAngular evaluates no integral
#      and the integrals call no angular code -- so the "any frame" rule needs no innermost-frame tie-break, and
#      it correctly keeps the Wigner symbols that `SpinAngular` calls out to on the ANGULAR side.
#   2. A DIRECT RE-TIMING of the angular pass alone:  the same pairs, the same two `computeCoefficients` calls,
#      nothing else, warm.  Its ratio to the measured `setupMatrix` wall clock is the second estimate.
#
# WHAT THIS PROBE WOULD MISS, stated so a low number is not read as good news.  The ratio is not a constant of
# the code;  it moves with two things that are properties of the CASE and not of the algorithm, and both are
# printed so the number can be re-read rather than trusted:
#   * THE GRID.  A radial integral's cost is roughly linear in the number of grid points, while the angular pass
#     does not see the grid at all.  A larger box or a finer mesh therefore moves the ratio toward RADIAL and
#     makes the angular share look smaller.  `--rbox` runs the same case on a deliberately different box so the
#     sensitivity is measured rather than argued about.
#   * THE INTERACTION.  `CoulombBreit` adds a second, more expensive two-particle integral per coefficient and
#     so also moves the ratio toward radial;  the default `CoulombInteraction` is what is measured here.
#   * And the integral memo of item 17 is what makes the radial side small at all:  the distinct integrals
#     saturate with the SUBSHELL count while the pairs grow as O(N^2), so the angular share GROWS with the CSF
#     count.  A verdict read off a small block would understate it;  that is why the largest case is the one
#     that decides.
#
# Usage:   julia --project=. -t 1 tools/probeAngularRadialSplit.jl [--cases=1,2,3] [--rbox=<a.u.>] [--delay=<s>]
#
# ONE THREAD IS DELIBERATE.  `setupMatrix` chunks its pair loop across threads above
# CI_MATRIX_CHUNK_MIN_PAIRS, and a multi-threaded profile mixes in the idle threads' `poptask` samples, which
# would have to be filtered out by hand.  The SPLIT is a property of the work, not of how it is divided.
#
using JenaAtomicCalculator, Printf, Profile
const JAC = JenaAtomicCalculator

const ANGULAR_FILES = ["module-SpinAngular"]
const RADIAL_FILES  = ["module-RadialIntegrals", "module-InteractionStrength"]


"""
`classifySample(ips::Array{UInt64,1}, lidict::Dict)`
    ... classifies one profile sample by the module it is in, returning one of `:angular`, `:radial`,
        `:overhead` (inside the matrix build but in neither half) or `:outside` (not inside `setupMatrix`
        at all, which should not occur since only that call is profiled and is reported if it does).
"""
function classifySample(ips::Array{UInt64,1}, lidict::Dict)
    isAngular = false;   isRadial = false;   inBuild = false
    for  ip in ips
        haskey(lidict, ip)  ||  continue
        for  frame in lidict[ip]
            f = string(frame.file)
            for  pat in ANGULAR_FILES   occursin(pat, f)  &&  (isAngular = true)   end
            for  pat in RADIAL_FILES    occursin(pat, f)  &&  (isRadial  = true)   end
            (occursin("module-Hamiltonian", f)  ||  string(frame.func) == "setupMatrix")  &&  (inBuild = true)
        end
    end
    isAngular  &&  return( :angular )
    isRadial   &&  return( :radial  )
    inBuild    &&  return( :overhead )

    return( :outside )
end


"""
`buildBasis(refConfigs::Array{Configuration,1}, fromShells::Array{Shell,1}, toShells::Array{Shell,1}, Z::Float64)`
    ... builds a real many-electron basis with real orbitals for the single- and double-excited configuration
        set, by the same two steps `SelfConsistent.performSCF` uses, and WITHOUT the CI that would follow.
        Returns `(basis::Basis, nm::Nuclear.Model, grid::Radial.Grid, settings::AsfSettings)`.
"""
function buildBasis(refConfigs::Array{Configuration,1}, fromShells::Array{Shell,1}, toShells::Array{Shell,1},
                    Z::Float64; rbox::Float64=0.0, breit::Symbol=:none)
    configs = Basics.generateConfigurations(refConfigs, fromShells, toShells, 2)
    nm      = Nuclear.Model(Z)
    grid    = rbox > 0.0 ? Basics.recommendedGrid(configs, nm; rbox=rbox, printout=false) :
                           Basics.recommendedGrid(configs, nm, printout=false)
    settings = breit == :none ? AsfSettings() :
                                AsfSettings(AsfSettings(); eeInteractionCI = CoulombBreit(0., breit))
    Defaults.setDefaults("standard grid", grid)
    primitives = Bsplines.generatePrimitives(grid)
    basis      = SelfConsistent.initializeBasis(configs, nm, primitives, settings; printout=false)
    basis      = SelfConsistent.solveMeanFieldBasis(basis, nm, primitives, settings; printout=false)

    return( (basis, nm, grid, settings) )
end


"""
`largestBlock(basis::Basis)`
    ... returns `(sym::LevelSymmetry, n::Int64)` for the symmetry block holding the most CSFs, since
        `Hamiltonian.setupMatrix` builds one block at a time and the quadratic cost is per block.
"""
function largestBlock(basis::Basis)
    counts = Dict{LevelSymmetry,Int64}()
    for  csf in basis.csfs
        sym = LevelSymmetry(csf.J, csf.parity);    counts[sym] = get(counts, sym, 0) + 1
    end
    sym = argmax(k -> counts[k], collect(keys(counts)))

    return( (sym, counts[sym]) )
end


"""
`timeAngularAlone(sym::LevelSymmetry, basis::Basis)`
    ... re-times the angular pass alone over exactly the pairs `setupMatrix` visits for this symmetry -- the
        same two `computeCoefficients` calls and nothing else, warmed first -- as the second, independent
        estimate of the angular cost.  Returns the elapsed seconds.
"""
function timeAngularAlone(sym::LevelSymmetry, basis::Basis)
    idx = Int64[];   for i = 1:length(basis.csfs)
        (basis.csfs[i].J == sym.J  &&  basis.csfs[i].parity == sym.parity)  &&  push!(idx, i)
    end
    n   = length(idx);    sub = basis.subshells
    op1 = SpinAngular.OneParticleOperator(0, plus);    op2 = SpinAngular.TwoParticleOperator(0, plus)
    # Warm before timing:  the skeleton probe measured 282 us where the warm figure is 44, i.e. the compiler.
    for  r = 1:min(n,6),  s = r:min(n,6)
        SpinAngular.computeCoefficients(op1, basis.csfs[idx[r]], basis.csfs[idx[s]], sub)
        SpinAngular.computeCoefficients(op2, basis.csfs[idx[r]], basis.csfs[idx[s]], sub)
    end
    tStart = time()
    for  r = 1:n,  s = r:n
        SpinAngular.computeCoefficients(op1, basis.csfs[idx[r]], basis.csfs[idx[s]], sub)
        SpinAngular.computeCoefficients(op2, basis.csfs[idx[r]], basis.csfs[idx[s]], sub)
    end

    return( time() - tStart )
end


"""
`probe(label::String, refConfigs::Array{Configuration,1}, fromShells::Array{Shell,1}, toShells::Array{Shell,1},
       Z::Float64; rbox::Float64=0.0, delay::Float64=0.001)`
    ... runs one case end to end: builds the basis, profiles one real `Hamiltonian.setupMatrix` call on its
        largest block, re-times the angular pass alone, prints both estimates, and returns a named tuple with
        the CSF count, the grid size, the wall clock and the two angular shares.
"""
function probe(label::String, refConfigs::Array{Configuration,1}, fromShells::Array{Shell,1},
               toShells::Array{Shell,1}, Z::Float64; rbox::Float64=0.0, delay::Float64=0.001,
               breit::Symbol=:none)
    @printf("\n>>>> %s\n", label)
    basis, nm, grid, settings = buildBasis(refConfigs, fromShells, toShells, Z; rbox=rbox, breit=breit)
    sym, nBlock = largestBlock(basis)
    @printf("     %d CSFs over all symmetries, largest block %s^%s with %d, %d subshells, grid %d points to %.1f a.u.\n",
            length(basis.csfs), string(sym.J), string(sym.parity), nBlock, length(basis.subshells),
            grid.NoPoints, grid.r[grid.NoPoints])
    flush(stdout)

    # Warm the whole build path once on a SMALL block, so the profiled call measures the algorithm and not
    # Julia's compiler.  A cold first call to setupMatrix is dominated by compilation.
    counts = Dict{LevelSymmetry,Int64}()
    for  csf in basis.csfs   s = LevelSymmetry(csf.J, csf.parity);  counts[s] = get(counts, s, 0) + 1   end
    warmSym = argmin(k -> counts[k], collect(keys(counts)))
    Hamiltonian.setupMatrix(warmSym, basis, nm, grid, settings, InteractionStrength.XLCache(); printout=false)

    Profile.clear();    Profile.init(n = 10^8, delay = delay)
    tStart = time()
    @profile Hamiltonian.setupMatrix(sym, basis, nm, grid, settings, InteractionStrength.XLCache(); printout=false)
    tBuild = time() - tStart

    data   = Profile.fetch(include_meta = false)
    lidict = Profile.getdict(data)
    tally  = Dict(:angular => 0, :radial => 0, :overhead => 0, :outside => 0)
    cur    = UInt64[]
    for  ip in data
        if  ip == 0
            isempty(cur)  ||  (tally[classifySample(cur, lidict)] += 1);    empty!(cur)
        else
            push!(cur, UInt64(ip))
        end
    end
    nSamples = sum(values(tally))
    shareP   = nSamples > 0 ? tally[:angular] / nSamples : NaN

    tAngular = timeAngularAlone(sym, basis)
    shareT   = tAngular / tBuild

    @printf("     setupMatrix %.1f s |  PROFILE %d samples: angular %.1f %%, radial %.1f %%, overhead %.1f %%, outside %.1f %%\n",
            tBuild, nSamples, 100*shareP, 100*tally[:radial]/max(nSamples,1),
            100*tally[:overhead]/max(nSamples,1), 100*tally[:outside]/max(nSamples,1))
    @printf("     angular pass re-timed alone %.1f s  ->  DIRECT share %.1f %%\n", tAngular, 100*shareT)
    flush(stdout)

    return( (label=label, nCsf=length(basis.csfs), nBlock=nBlock, nSub=length(basis.subshells),
             points=grid.NoPoints, rbox=grid.r[grid.NoPoints], tBuild=tBuild, tAngular=tAngular,
             shareProfile=shareP, shareDirect=shareT, nSamples=nSamples,
             radial=tally[:radial]/max(nSamples,1), overhead=tally[:overhead]/max(nSamples,1)) )
end


# ---- the cases are the SAME three the skeleton probe measured, so the two results can be read together:
#      a fixed Ne-like reference with a growing orbital set, which is the generator regime.
wanted = "1,2,3";    rbox = 0.0;    delay = 0.001
breit  = :none
for  arg in ARGS
    global wanted, rbox, delay, breit
    startswith(arg, "--cases=")  &&  (wanted = split(arg, "=")[2])
    startswith(arg, "--rbox=")   &&  (rbox   = parse(Float64, split(arg, "=")[2]))
    startswith(arg, "--delay=")  &&  (delay  = parse(Float64, split(arg, "=")[2]))
    arg == "--breit"             &&  (breit  = :direct)
    arg == "--breit=swept"       &&  (breit  = :swept)
    arg == "--breit=direct"      &&  (breit  = :direct)
end
pick   = [parse(Int, c) for c in split(wanted, ",")]
neon   = [Configuration("1s^2 2s^2 2p^6")]
from   = [Shell("2s"), Shell("2p")]
# Cases 1-3 are the CLOSED-SHELL reference the skeleton probe used.  Case 4 is the one regime they do not cover:
# an OPEN-shell reference, where each pair carries more coefficients AND the integral set is larger, so both
# halves grow and it is not obvious from the closed-shell trend which grows faster.
siLike = [Configuration("1s^2 2s^2 2p^6 3s^2 3p^2")]
fromSi = [Shell("3s"), Shell("3p")]
layers = [ ("SD + n3     (one layer)",    neon,   from,   [Shell("3s"), Shell("3p"), Shell("3d")]),
           ("SD + n3,n4  (two layers)",   neon,   from,   [Shell("3s"), Shell("3p"), Shell("3d"),
                                           Shell("4s"), Shell("4p"), Shell("4d"), Shell("4f")]),
           ("SD + n3..n5 (three layers)", neon,   from,   [Shell("3s"), Shell("3p"), Shell("3d"),
                                           Shell("4s"), Shell("4p"), Shell("4d"), Shell("4f"),
                                           Shell("5s"), Shell("5p"), Shell("5d"), Shell("5f")]),
           ("Si-like, SD + n3,n4 (OPEN)", siLike, fromSi, [Shell("3d"), Shell("4s"), Shell("4p"), Shell("4d")]) ]

println("\n", "="^150)
println("S43:  WHAT SHARE OF A REAL CI MATRIX BUILD IS THE ANGULAR PASS?   Ne-like Fe, Z = 26, one thread")
println("      threads = ", Threads.nthreads(), ",  profile delay = ", delay, " s",
        rbox > 0.0 ? ",  rbox forced to $(rbox) a.u." : ",  grid from Basics.recommendedGrid",
        breit == :none ? ",  eeInteractionCI = CoulombInteraction (default)" :
                         ",  eeInteractionCI = CoulombBreit(0., :$(breit))")
println("="^150)

results = []
for  i in pick
    (1 <= i <= length(layers))  ||  continue
    label, refs, fromSh, toShells = layers[i]
    try    push!(results, probe(label, refs, fromSh, toShells, 26.0; rbox=rbox, delay=delay, breit=breit))
    catch err
        @printf("     RAISED: %s\n", sprint(showerror, err)[1:min(end,300)])
        flush(stdout)
    end
end

println("\n", "="^150)
@printf("  %-28s %6s %6s %5s %7s | %9s %9s | %9s %9s %9s | %9s\n", "case", "CSFs", "block", "sub", "points",
        "build [s]", "ang [s]", "ANG prof", "ANG direct", "radial", "overhead")
println("  ", "-"^148)
for  r in results
    @printf("  %-28s %6d %6d %5d %7d | %9.1f %9.1f | %8.1f %% %8.1f %% %8.1f %% | %8.1f %%\n",
            r.label, r.nCsf, r.nBlock, r.nSub, r.points, r.tBuild, r.tAngular,
            100*r.shareProfile, 100*r.shareDirect, 100*r.radial, 100*r.overhead)
end
println("  ", "-"^148)
println("""
  READING.  S43's condition is a THIRD.  `ANG prof` and `ANG direct` are two independent estimates of the same
  quantity and should agree to a few points;  where they do not, the direct one is the conservative choice for
  the angular side (it re-times the identical calls) and the profile is the one that also sees where the REST
  of the time goes.  `radial` is the integral half, `overhead` the pair loop, the three memo Dicts and GC.
  A share BELOW a third on the largest case closes S43;  at or above it, S43 returns to the priority list as
  the EFFORT S route A already sized in its entry (a memo inside setupMatrix, class id + union-relative key).
""")
