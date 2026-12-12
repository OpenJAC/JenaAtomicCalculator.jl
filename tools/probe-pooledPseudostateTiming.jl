#
# probe-pooledPseudostateTiming.jl -- localizes where time and memory go in the pooled, two-kappa, resonance-
# matched Fe K-LL pseudostate CI (priority-list item 17 / the sparse-solver wiring plan's own open blocker).
#
# Exactly example-Dz.jl branch b's system (Fe K-LL), but replicates PhotoIonizationPseudostates.computeSpectrum's
# own body step by step -- ladder build per kappa, CSF/basis assembly, Hamiltonian.performCI, the amplitude loop
# -- with an explicit, FLUSHED timing line after each, so a background run redirected to a file still shows
# where the wall-clock actually goes instead of staying silent until completion or death.
#
# Run from the JAC root:   julia --project=. -t 8 tools/probe-pooledPseudostateTiming.jl
#   PROBE_SYSTEM=fe|he     which system (default fe = Fe K-LL;  he = the He 2s2p ^1P Fano case)
#   PROBE_RBOX=<a.u.>      the pseudostate box (default 17000)
#   PROBE_HALFWINDOW=<Ha>  half-width of the derived electron-energy window (default 0.02 Ha ~ 0.54 eV)
#   PROBE_WINDOW_LO/HI     an explicit window in Ha, overriding the derived one
#   PROBE_MAXCACHE=<n>     LazyLadderOrbitals cache size;  PROBE_PROFILE=1 adds a CPU profile of performCI
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf, LinearAlgebra, Distributed, Profile

setDefaults("unit: energy", "eV")

# WHICH SYSTEM, AND AT WHICH BOX.  `fe` (the default) is `example-Dz.jl` branch b -- Fe K-LL, the case priority
# item 17 was closed on, kept so that its 1h48m `performCI` remains reproducible.  `he` is branch c -- He
# 1s^2 -> 2s2p ^1P deg, the Fano lineshape of challenge S29, whose own blocker was pseudostate DENSITY.
# Everything after the setup block is shared between them, so a difference between two runs is the system, the
# box and the window, and nothing else.
probeSystem = lowercase( get(ENV, "PROBE_SYSTEM", "fe") )
probeRbox   = parse(Float64, get(ENV, "PROBE_RBOX", "17000.0"))
halfWindow  = parse(Float64, get(ENV, "PROBE_HALFWINDOW", "0.02"))
doProfile   = get(ENV, "PROBE_PROFILE", "0") == "1"
probeSystem in ("fe", "he")   ||   error("PROBE_SYSTEM must be fe or he, not $probeSystem")

# an explicit window always wins;  `nothing` means "derive it from the resonance this run finds itself", which
# only the `he` branch can do -- Fe's resonance is not a level of its own initial multiplet.
windowLo = haskey(ENV, "PROBE_WINDOW_LO") ? parse(Float64, ENV["PROBE_WINDOW_LO"]) : nothing
windowHi = haskey(ENV, "PROBE_WINDOW_HI") ? parse(Float64, ENV["PROBE_WINDOW_HI"]) : nothing

function  stage(f::Function, label::String)
    print(">>> [", label, "] starting at ", Dates.format(Dates.now(), "HH:MM:SS"), " ... ")
    flush(stdout)
    t0  = time()
    out = f()
    dt  = time() - t0
    @printf("done in %.1f s\n", dt)
    flush(stdout)

    return( out )
end

using Dates

@printf("probe-pooledPseudostateTiming.jl: system = %s, pooled kappas -2/+1, pseudostateRbox = %.1f\n",
        probeSystem, probeRbox)
flush(stdout)

symmetry = LevelSymmetry(AngularJ64(1), Basics.minus)

if  probeSystem == "fe"
    grid   = Radial.Grid( Radial.Grid(false); hp=0.02, rbox=4.0 )
    nModel = Nuclear.Model(26.)

    iMult = stage("initial multiplet SCF") do
        SelfConsistent.performSCF([Configuration("1s^2 2s^2"), Configuration("1s 2s^2 2p")], nModel, grid,
                                   AsfSettings(); printout=false)
    end
    initialLevel = iMult.levels[1]

    fMult = stage("final-ion frozen-orbital CI") do
        Hamiltonian.performCIwithFrozenOrbitals([Configuration("1s^2 2s")], initialLevel.basis.orbitals,
                                                 nModel, grid, AsfSettings(); printout=false)
    end
    finalIonLevel = fMult.levels[1]
else
    # `example-Dz.jl` branch c, setting for setting:  the initial basis spans the 1s^2/2p^2 ground CI AND the
    # 2s2p autoionizing configuration together, and the ion reuses that run's OWN 1s frozen -- the order
    # `checkFrozenOrbitalConsistency` requires.
    grid   = Radial.Grid( Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=25.0 )
    nModel = Nuclear.Model(2.)

    iSettings = AsfSettings(AsfSettings(); scField=Basics.EOLField(), scfRoute=Basics.RotationRoute(60),
                            levelSelectionCI=LevelSelection(true,
                                symmetries=[LevelSymmetry(AngularJ64(0), Basics.plus), symmetry]))
    iMult = stage("initial multiplet SCF") do
        SelfConsistent.performSCF([Configuration("1s^2"), Configuration("2p^2"), Configuration("2s 2p")],
                                   nModel, grid, iSettings; printout=false)
    end
    initialLevel = iMult.levels[1]

    fMult = stage("final-ion frozen-orbital CI") do
        Hamiltonian.performCIwithFrozenOrbitals([Configuration("1s")], initialLevel.basis.orbitals,
                                                 nModel, grid, AsfSettings(); printout=false)
    end
    finalIonLevel = fMult.levels[1]
end

thrEv = Defaults.convertUnits("energy: from atomic to eV", finalIonLevel.energy - initialLevel.energy)
@printf("\n>>> ionization threshold = %.4f eV\n", thrEv)

# THE WINDOW, EITHER GIVEN OR DERIVED FROM THE RESONANCE ITSELF.  The pseudostate window is an ELECTRON-energy
# range in Hartree:  a resonance whose own level sits at E_d has electron energy E_d - E_ion, and the scan the
# example reports runs a few tenths of an eV either side of it.
# Fe keeps the window item 17 was closed on, so that case stays reproducible to the number;  only `he` derives
# one, its resonance being a level of its own initial multiplet.
if  probeSystem == "fe"
    windowLo = something(windowLo, 171.0);    windowHi = something(windowHi, 171.6)
end

dIdx = findfirst( lev -> LevelSymmetry(lev.J, lev.parity) == symmetry, iMult.levels )
if  !isnothing(dIdx)
    eRes = iMult.levels[dIdx].energy - finalIonLevel.energy
    @printf(">>> resonance %s at %.4f eV above ground;  electron energy = %.6f Ha = %.4f eV\n",
            string(symmetry),
            Defaults.convertUnits("energy: from atomic to eV", iMult.levels[dIdx].energy - initialLevel.energy),
            eRes, Defaults.convertUnits("energy: from atomic to eV", eRes))
    isnothing(windowLo)   &&   (windowLo = eRes - halfWindow)
    isnothing(windowHi)   &&   (windowHi = eRes + halfWindow)
end
(isnothing(windowLo) || isnothing(windowHi))   &&
    error("no pseudostate window: give PROBE_WINDOW_LO/PROBE_WINDOW_HI, since this run found no $symmetry level")

@printf("\n>>> pseudostateWindow = (%.6f, %.6f) Ha,  width = %.4f eV,  PROBE_PROFILE=%s\n", windowLo, windowHi,
        Defaults.convertUnits("energy: from atomic to eV", windowHi - windowLo), doProfile)
flush(stdout)
ppSet = PhotoIonizationPseudostates.Settings(PhotoIonizationPseudostates.Settings(); multipoles=[E1],
            gauges=[UseCoulomb, UseBabushkin], pseudostateWindow=(windowLo, windowHi), pseudostateRbox=probeRbox,
            printBefore=false)

kappas   = [-2, 1]

ladderGrid = stage("ladderGridFor") do
    PhotoIonizationPseudostates.ladderGridFor(grid, ppSet)
end

stage("checkFrozenOrbitalConsistency") do
    PhotoIonizationPseudostates.checkFrozenOrbitalConsistency(initialLevel, finalIonLevel, ladderGrid)
end

laddersByKappa = Dict{Int64,PhotoIonizationPseudostates.KappaLadder}()
for  kappa  in  kappas
    laddersByKappa[kappa] = stage("buildPseudostateLadder, kappa=$kappa") do
        PhotoIonizationPseudostates.buildPseudostateLadder(kappa, finalIonLevel, nModel, ladderGrid, grid, ppSet)
    end
    println("      -> ", length(laddersByKappa[kappa].states), " pseudostate(s) retained for kappa = ", kappa)
    flush(stdout)
end

ladderSubshells = vcat( [collect(keys(laddersByKappa[kappa].states))  for kappa in kappas]... )
println(">>> total pseudostate subshells across both kappas: ", length(ladderSubshells))
flush(stdout)

dominantIdx    = argmax( abs.(finalIonLevel.mc) )
coreCsf        = finalIonLevel.basis.csfs[dominantIdx]
coreOccupation = Dict{Subshell,Int64}( finalIonLevel.basis.subshells[i] => coreCsf.occupation[i]
                                        for i = 1:length(finalIonLevel.basis.subshells)
                                        if  coreCsf.occupation[i] > 0 )

extendedSubshells, paddedBasis, boundCsfs, combinedCsfs, kappaRanges = stage("CSF generation + basis assembly") do
    extendedSubshells = Base.sort( vcat(initialLevel.basis.subshells, ladderSubshells), lt=Base.isless )
    paddedBasis       = ManyElectron.Basis(initialLevel.basis, extendedSubshells)
    boundCsfs         = CsfR[];   for  csf in paddedBasis.csfs
                                      LevelSymmetry(csf.J, csf.parity) == symmetry   &&   push!(boundCsfs, csf)   end
    combinedCsfs = copy(boundCsfs)
    kappaRanges  = Dict{Int64,UnitRange{Int64}}()
    for  kappa  in  kappas
        pseudoRelConfs = ConfigurationR[]
        for  sh  in  keys(laddersByKappa[kappa].states)
            subshells = merge( coreOccupation, Dict(sh => 1) )
            push!( pseudoRelConfs, ConfigurationR(subshells, finalIonLevel.basis.NoElectrons + 1) )
        end
        pseudoCsfs = CsfR[]
        for  relconf in pseudoRelConfs
            newCsfs = Basics.generateCsfRs(relconf, extendedSubshells)
            for  csf in newCsfs    LevelSymmetry(csf.J, csf.parity) == symmetry   &&   push!(pseudoCsfs, csf)    end
        end
        startIdx = length(combinedCsfs) + 1
        append!( combinedCsfs, pseudoCsfs )
        kappaRanges[kappa] = startIdx:length(combinedCsfs)
    end

    return( extendedSubshells, paddedBasis, boundCsfs, combinedCsfs, kappaRanges )
end
println(">>> combined basis: ", length(boundCsfs), " bound CSF(s) + ", length(combinedCsfs) - length(boundCsfs),
        " pseudostate CSF(s) = ", length(combinedCsfs), " total")
flush(stdout)

cacheSize = parse(Int64, get(ENV, "PROBE_MAXCACHE", "64"))
println(">>> LazyLadderOrbitals maxCache = ", cacheSize)
flush(stdout)
combinedOrbitals = PhotoIonizationPseudostates.LazyLadderOrbitals(initialLevel.basis.orbitals, laddersByKappa;
                                                                   maxCache=cacheSize)
coreSubshellList = Subshell[]
for  (k, sh)  in  enumerate(extendedSubshells)
    mocc = Basics.subshell_2j(sh) + 1;    isFilled = true
    for  csf in combinedCsfs    if  csf.occupation[k] != mocc    isFilled = false;   break   end   end
    isFilled   &&   push!(coreSubshellList, sh)
end
combinedBasis = Basis(true, initialLevel.basis.NoElectrons, extendedSubshells, combinedCsfs, coreSubshellList,
                      combinedOrbitals)

gcBefore = Base.gc_num()
mp = stage("Hamiltonian.performCI over the combined basis") do
    if  doProfile
        Profile.clear()
        @profile Hamiltonian.performCI(combinedBasis, nModel, ladderGrid, AsfSettings(); printout=true, writeSummary=false)
    else
        Hamiltonian.performCI(combinedBasis, nModel, ladderGrid, AsfSettings(); printout=true, writeSummary=false)
    end
end
gcDiff = Base.GC_Diff(Base.gc_num(), gcBefore)
@printf(">>> performCI returned %d level(s);  allocations = %d,  bytes = %.3f GB,  GC time = %.1f s\n",
        length(mp.levels), gcDiff.malloc + gcDiff.realloc + gcDiff.poolalloc + gcDiff.bigalloc,
        gcDiff.allocd / 1024^3, gcDiff.total_time / 1e9)
flush(stdout)

if  doProfile
    println("\n>>> CPU PROFILE (flat, self-time, top frames):")
    io = IOBuffer()
    Profile.print(io; format=:flat, sortedby=:count, mincount=200, noisefloor=2.0)
    print(String(take!(io)))
    flush(stdout)
end

sortedLevels = sort(mp.levels, by = lev -> lev.energy)

stage("amplitude loop over all $(length(sortedLevels)) level(s), both gauges") do
    for  (n, lev)  in  enumerate(sortedLevels)
        omega = lev.energy - initialLevel.energy
        for  mp_  in  ppSet.multipoles
            PhotoEmission.amplitude(Basics.Absorption(), mp_, Basics.Coulomb,   omega, lev, initialLevel, ladderGrid; printout=false)
            PhotoEmission.amplitude(Basics.Absorption(), mp_, Basics.Babushkin, omega, lev, initialLevel, ladderGrid; printout=false)
        end
        if  n % 20 == 0  ||  n == length(sortedLevels)
            @printf("      -> amplitude(s) done for %d of %d levels at %s\n", n, length(sortedLevels),
                    Dates.format(Dates.now(), "HH:MM:SS"))
            flush(stdout)
        end
    end
end

println("\n>>> PROBE COMPLETE.")
