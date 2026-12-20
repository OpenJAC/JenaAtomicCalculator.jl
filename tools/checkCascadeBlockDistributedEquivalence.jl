#
# checkCascadeBlockDistributedEquivalence.jl
#
# Stage C of b26.10 (20-Dec-2026): verifies that Cascade.generateBlocks' new pmap-guarded branch
# (module-Cascade-inc-computations.jl) gives the SAME block multiplets as the unchanged sequential loop,
# using LOCAL worker processes only (-p N via Distributed.addprocs) -- no network, no helmtop, no Rule 22
# request needed for this step. Runs generateBlocks TWICE in one process on the IDENTICAL confs/comp/
# initalOrbitals: once before any worker exists (nworkers()==1, the untouched sequential path), once after
# addprocs (nworkers()>1, the new pmap path), and compares every block's total energies to the last printed
# digit.
#
# Usage:   julia --project=. tools/checkCascadeBlockDistributedEquivalence.jl
#
using Distributed
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator

setDefaults("method: continuum, asymptotic Coulomb")
setDefaults("method: normalization, pure sine")

grid  = Radial.Grid(Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=0.6e-2, rbox=10.0)
nm    = Nuclear.Model(12.0)

# A reference configuration whose orbitals seed every block (GlobalOrbitals' "mean field of the initial
# ion"), and three 1s-hole configurations differing only in the M-shell occupation -- cheap, independent
# blocks, exactly the shape Cascade.StepwiseDecayScheme feeds to this function in a real cascade.
refConf  = Configuration("1s^2 2s^2 2p^6 3s^2")
confs    = [ Configuration("1s^1 2s^2 2p^6 3s^2"), Configuration("1s^1 2s^2 2p^6 3s^1"),
             Configuration("1s^1 2s^2 2p^5 3s^2") ]

println(">> building the seed orbitals (one small SCF of the reference configuration) ...")
refMultiplet  = SelfConsistent.performSCF([refConf], nm, grid, AsfSettings(); printout=false)
initalOrbitals = refMultiplet.levels[1].basis.orbitals

scheme = Cascade.StepwiseDecayScheme([Auger(), Radiative()], 1, Dict{Int64,Float64}(), 0, Shell[], Shell[], Shell[])
comp   = Cascade.Computation(Cascade.Computation(); name="checkCascadeBlockDistributedEquivalence",
                              nuclearModel=nm, grid=grid, approach=Cascade.AverageSCA(), scheme=scheme,
                              initialConfigs=[refConf])

@assert nworkers() == 1   "expected to start with no extra worker processes"
println(">> SEQUENTIAL pass (nworkers() == $(nworkers())) ...")
blocksSeq = Cascade.generateBlocks(comp, confs, initalOrbitals; printout=false)

println(">> starting 2 local worker processes and loading JAC on each ...")
addprocs(2)
@everywhere using JenaAtomicCalculator
@everywhere const JAC = JenaAtomicCalculator

@assert nworkers() > 1   "addprocs did not take effect"
println(">> DISTRIBUTED pass (nworkers() == $(nworkers())) ...")
blocksDist = Cascade.generateBlocks(comp, confs, initalOrbitals; printout=false)

println("\n", "="^100)
ok = true
@assert length(blocksSeq) == length(blocksDist) == length(confs)   "block counts disagree"
for  i = 1:length(confs)
    # match blocks by configuration rather than by position -- pmap preserves input order, but the
    # comparison should not rely on that silently holding.
    bs = only(filter(b -> b.confs == [confs[i]], blocksSeq))
    bd = only(filter(b -> b.confs == [confs[i]], blocksDist))
    esSeq  = [ level.energy for level in bs.multiplet.levels ]
    esDist = [ level.energy for level in bd.multiplet.levels ]
    same   = esSeq == esDist
    global ok = ok && same
    println(string(confs[i]), "  nLevels=", length(esSeq), "  energies match exactly: ", same,
            same ? "" : "  SEQ=$(esSeq)  DIST=$(esDist)")
end
println("="^100)
println(ok ? ">> MATCH: every block's energies are bit-identical between the sequential and distributed passes." :
             ">> MISMATCH -- see above.")
exit(ok ? 0 : 1)
