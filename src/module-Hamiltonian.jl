
"""
`module  JAC.Hamiltonian`  
	... a submodel of JAC that contains all structs and methods to efficiently set-up and work
	    with (large) Hamiltonian matrices under different conditions.
"""
module Hamiltonian

using  Printf, LinearAlgebra, JenaAtomicCalculator, ..Basics, ..Bsplines, ..Defaults, ..InteractionStrength,
       ..InteractionStrengthQED, ..ManyElectron, ..Nuclear, ..Radial, ..RadialIntegrals, ..SpinAngular


"""
`Hamiltonian.CI_PARTIAL_DIAG_MIN_DIM`
    ... minimum symmetry-block CI matrix dimension above which Hamiltonian.diagonalizeCiMatrix considers a
        partial (LAPACK syevr-based) diagonalization instead of a full one, when settings.levelSelectionCI
        allows it (see diagonalizeCiMatrix). Below this size, the partial solver's own overhead can make it
        slightly SLOWER than a full diagonalization (confirmed 28-Jul-2026: dense random matrices showed a
        clean, monotonic crossover between not-worth-it and worth-it around n=10-20, with ~1.5x+ speedup
        comfortably established by n=20); chosen as a round, conservative value with margin above that
        crossover, not a hard-measured optimum.
"""
const  CI_PARTIAL_DIAG_MIN_DIM = 20


"""
`Hamiltonian.CI_MATRIX_CHUNK_MIN_PAIRS`
    ... minimum number of CSF pairs in a single symmetry block's upper triangle above which
        Hamiltonian.setupMatrix splits the pair loop into Threads.nthreads()-scaled chunks and builds them
        concurrently (item 17, sized and implemented 17-Nov-2026). Below this, chunking overhead is not worth
        it and the original single serial loop runs unchanged; this only matters at all when
        Threads.nthreads() > 1. Chosen as a round, conservative value with margin, not a measured crossover.
"""
const  CI_MATRIX_CHUNK_MIN_PAIRS = 2000


"""
`Hamiltonian.CI_MATRIX_BUCKETING_MIN_CSF`
    ... minimum symmetry-block CSF count above which Hamiltonian.setupMatrix enumerates CSF pairs via
        Hamiltonian.bucketedPairs (occupation-vector bucketing, so that pairs more than four electron moves apart
        are never enumerated at all) rather than the plain double loop over every (r,s). Below this, the plain
        loop runs unchanged. The crossover where bucketing starts to pay for its own overhead was measured at
        roughly 150-250 CSF (tools/probeCombinedCrossover.jl, 19-Dec-2026, median of 7 repeats per point after a
        JIT warm-up -- a single-shot timing was not trustworthy at this scale); this constant is set with
        deliberate headroom above that measured crossover, not at the crossover itself.
"""
const  CI_MATRIX_BUCKETING_MIN_CSF = 1000


"""
`Hamiltonian.diagonalizeCiMatrix(matrix::Array{Float64,2}, levelSelectionCI::LevelSelection)`
    ... diagonalizes a single symmetry-block CI matrix, automatically choosing between a full and a partial
        (LAPACK syevr-based, via Basics.diagonalize's range keyword) diagonalization. Partial diagonalization
        is used only when levelSelectionCI selects a bounded set of global level INDICES (never symmetries --
        those already keep only whole, fully-wanted blocks via Basics.selectSymmetry, so there is no partial-
        eigenpair opportunity within a kept block) and the matrix is at least CI_PARTIAL_DIAG_MIN_DIM large.
        When used, only the lowest min(n, maximum(levelSelectionCI.indices)) eigenpairs are requested -- this
        is always sufficient and safe: the GLOBAL (energy-sorted, merged-across-blocks) rank of any level can
        never be smaller than its own LOCAL (within-block) rank, so if a level's global index is
        <= maximum(indices), its local index must be too; the true global top-`maximum(indices)` levels are
        therefore guaranteed to survive in the collected per-block partial spectra before the final
        merge-and-sort in performCI/performCIKinkAware. An  eigen::Basics.Eigen  is returned.
"""
function diagonalizeCiMatrix(matrix::Array{Float64,2}, levelSelectionCI::LevelSelection)
    n = size(matrix, 1)
    if  levelSelectionCI.active  &&  !isempty(levelSelectionCI.indices)  &&  n >= CI_PARTIAL_DIAG_MIN_DIM
        k = min(n, maximum(levelSelectionCI.indices))
        return( Basics.fixEigenvectorPhase!(Basics.diagonalize(MatrixWithLinearAlgebra(), matrix; range=1:k)) )
    else
        return( Basics.fixEigenvectorPhase!(Basics.diagonalize(MatrixWithLinearAlgebra(), matrix)) )
    end
end


"""
`Hamiltonian.performCI(basis::Basis, nm::Nuclear.Model, grid::Radial.Grid, settings::AsfSettings; printout::Bool=false,
                   writeSummary::Bool=true)`  
    ... Computes and diagonalizes the Hamiltonian matrix for all CSF in the given basis. It also assigns the
        mixing coefficients to the individual levels. The individual contributions from the Breit or diagonal interaction as well as
        from QED to this matrix are controlled by the settings. A  multiplet::Multiplet  is returned.
        With writeSummary=false, the level table is not written to the summary file even when a summary file is
        open; this is needed by callers that invoke performCI inside a per-configuration loop (Cascade, Plasma)
        and would otherwise append one table per configuration to the .sum file.
"""
function performCI(basis::Basis, nm::Nuclear.Model, grid::Radial.Grid, settings::AsfSettings; printout::Bool=false,
                   writeSummary::Bool=true)
    
    # First determine the number of CSF in each J^P symmetry block
    symmetries = Dict{LevelSymmetry,Int64}()
    for  csf in basis.csfs
        sym = LevelSymmetry(csf.J, csf.parity)
        if     haskey(symmetries, sym)    symmetries[sym] = symmetries[sym] + 1
        else                              symmetries[sym] = 1
        end
    end

    # Test the total number of CSF
    NoCsf = 0;   for (sym,v) in symmetries   NoCsf = NoCsf + v   end
    if  NoCsf != length(basis.csfs)   error("stop b; NoCsf = $NoCsf ")   end

    # The radial-integral cache is created ONCE per performCI call and handed to every symmetry block, not
    # once per block as setupMatrix used to do (28-Jul-2026): its key is rank + subshell labels, which does
    # not depend on which block is being built, so an integral shared across blocks -- very common, since
    # many blocks reference the same subshell set -- is legitimately reusable across the whole computation.
    # OWNING IT HERE is what makes the labels-only key safe (15-Aug-2026): every block of this call shares
    # one BASIS, so a label identifies one orbital throughout, and the cache goes out of scope with the
    # call, so it cannot leak into the next performCI (a successive RAS layer, say) or into another task.
    # Until 15-Aug this was a module global wiped by an XL_*_reset_storage call here, and its correctness
    # rested on that wipe rather than on anything a reader of setupMatrix could see.
    xlCache = InteractionStrength.XLCache()

    # Calculate for each symmetry block the corresponding CI matrix, diagonalize it and append a Multiplet for this block
    multiplets = Multiplet[]
    # Sorted rather than taken in Dict order.  The symmetry blocks are independent, so no NUMBER depends on
    # this, but their order fixes both the progress messages and the order in which the levels below are
    # appended -- and a Dict iterates differently from one process to the next, so two runs of one
    # calculation could not be compared line by line.  The value v is not used in the loop.
    # THREADED OVER SYMMETRY BLOCKS, 29-Aug-2026.  The blocks are independent -- which is what the note above
    # already said -- and building them is where essentially all of the time goes: measured on a 3859-CSF
    # Os^16+ basis, `setupMatrix` took 25.1 s against 0.1 s for `diagonalizeCiMatrix`, i.e. the CI cost is
    # 99.6 % matrix CONSTRUCTION.  BLAS threading, which is on by default, therefore parallelises the 0.4 %.
    # This follows the pattern already used in `AutoIonization`, `PhotoIonization`, `ImpactExcitation`,
    # `PhotoRecombination` and `Cascade`, which thread over LINES; here the loop is over blocks.
    # DETERMINISM IS PRESERVED: results are written into a pre-sized vector at the index of the SORTED
    # symmetry list and assembled in that order afterwards, so the level order does not depend on which
    # thread finishes first.  `:static` scheduling is used so that `threadid()` is stable for a whole
    # iteration, which is what makes the per-thread cache below sound.
    # ONE CACHE PER THREAD, not one shared: `xlCache` is a Dict written during setup, so sharing it across
    # threads would be a data race.  Reuse WITHIN a thread is kept, which is where most of the benefit was.
    symList = filter(s -> Basics.selectSymmetry(s, settings.levelSelectionCI),
                     sort( collect(keys(symmetries)), by = s -> (Basics.twice(s.J), string(s.parity)) ))
    nthr    = Threads.nthreads()
    blockMp = Vector{Union{Nothing,Multiplet}}(nothing, length(symList))
    # DYNAMIC SCHEDULING, LARGEST BLOCK FIRST.  The blocks are very uneven -- on a 3859-CSF Os^16+ basis
    # they ran from 3 to 346 CSFs and from 0.01 s to 2.53 s -- so `@threads :static`, which hands out
    # contiguous chunks, leaves most threads idle waiting for whichever chunk drew the big blocks.
    # `@spawn` inside `@sync` lets the scheduler take the next block as soon as a thread is free, and
    # queueing the expensive ones first keeps the tail short.
    # ONE CACHE PER BLOCK rather than per thread: `xlCache` is a Dict written during setup and cannot be
    # shared across tasks.  The reuse that matters is WITHIN a block, where many CSF pairs need the same
    # radial integral, and that is retained; only the smaller cross-block reuse is given up.  With a single
    # thread the original shared cache is used unchanged, so nothing about the serial path changes.
    order = sortperm([count(c -> LevelSymmetry(c.J, c.parity) == sm, basis.csfs) for sm in symList], rev=true)
    # BLAS OVERSUBSCRIPTION GUARD, 25-Oct-2026.  diagonalizeCiMatrix below reaches LAPACK, which OpenBLAS runs
    # multi-threaded by default (measured: 10 threads on a 20-logical-CPU machine) -- INDEPENDENTLY of
    # Threads.nthreads() and NOT reduced just because Julia itself was started with more threads.  At nthr > 1
    # several symmetry blocks can be diagonalizing AT ONCE, each spawning its OWN BLAS thread pool: up to
    # nthr * 10 OS threads competing for however many cores the machine actually has.  Pin BLAS to one thread
    # for the duration of this loop and restore it afterward.  The matrix CONSTRUCTION above (setupMatrix) is
    # pure Julia and touches no BLAS, so this costs nothing there; diagonalization itself was measured
    # 29-Aug-2026 at ~0.4 % of a Coulomb-only block's cost, so the guard is cheap insurance against contention
    # rather than the main lever on this loop's speed.  At nthr == 1 nothing runs concurrently and BLAS is
    # left exactly as the caller set it.
    blasThreadsBefore = LinearAlgebra.BLAS.get_num_threads()
    nthr > 1  &&  LinearAlgebra.BLAS.set_num_threads(1)
    try
        @sync for isym in order
            Threads.@spawn begin
                sym    = symList[isym]
                xlc    = nthr == 1 ? xlCache : InteractionStrength.XLCache()
                matrix = Hamiltonian.setupMatrix(sym, basis, nm, grid, settings, xlc;
                                                 printout=(printout && nthr == 1))
            eigen  = Hamiltonian.diagonalizeCiMatrix(matrix, settings.levelSelectionCI)

            # Reassign state vectors to levels
            levels = Level[]
            for  ev = 1:length(eigen.values)
                # Construct the eigenvector with regard to the given basis (not w.r.t the symmetry block)
                evSym = eigen.vectors[ev];    vector = zeros( length(basis.csfs) );   ns = 0
                for  r = 1:length(basis.csfs)
                    if LevelSymmetry(basis.csfs[r].J, basis.csfs[r].parity) == sym    ns = ns + 1;   vector[r] = evSym[ns]   end
                end
                newlevel = Level( sym.J, AngularM64(sym.J.num//sym.J.den), sym.parity, 0, eigen.values[ev], 0., true, basis, vector )
                push!( levels, newlevel)
            end
                blockMp[isym] = Multiplet(string(sym) * "+", levels)
            end
        end
    finally
        nthr > 1  &&  LinearAlgebra.BLAS.set_num_threads(blasThreadsBefore)
    end
    for  mpb in blockMp
        if  mpb !== nothing     push!( multiplets, mpb)     end
    end
    
    # Merge all multiplets into a single one
    mp = Basics.merge(multiplets)
    mp = Basics.sortByEnergy(mp)
    
    # Determine the level list to be printed out
    levelNos = Int64[]
    for (ilev, level) in  enumerate(mp.levels)
        if  Basics.selectLevel(level, settings.levelSelectionCI)    push!(levelNos, ilev)    end
    end
    
    # Display all level energies and energy splittings
    if  printout
        Basics.tabulate(stdout, mp, levelNos)
    end
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary  &&  writeSummary
        Basics.tabulate(iostream, mp, levelNos)
    end

    return( mp )
end


"""
`Hamiltonian.performCIKinkAware(basis::Basis, nm::Nuclear.Model, grid::Radial.Grid, settings::AsfSettings; printout::Bool=false)`  
    ... computes and diagonalizes the same CI Hamiltonian matrix as performCI, but via setupMatrixKinkAware (kink-aware
        two-electron Slater integral) instead of setupMatrix. Isolated from performCI; reached from
        SelfConsistent.performSCF when settings.scField = Basics.ALField(), and directly from
        SelfConsistent.solveOptimizedLevelField (EOLField), so that the FINAL reported level energies reflect
        the same kink-aware integral used during SCF orbital optimization, not just the SCF's own internal
        energy tracking. A  multiplet::Multiplet  is returned.
"""
function performCIKinkAware(basis::Basis, nm::Nuclear.Model, grid::Radial.Grid, settings::AsfSettings; printout::Bool=false)

    # First determine the number of CSF in each J^P symmetry block
    symmetries = Dict{LevelSymmetry,Int64}()
    for  csf in basis.csfs
        sym = LevelSymmetry(csf.J, csf.parity)
        if     haskey(symmetries, sym)    symmetries[sym] = symmetries[sym] + 1
        else                              symmetries[sym] = 1
        end
    end

    # Test the total number of CSF
    NoCsf = 0;   for (sym,v) in symmetries   NoCsf = NoCsf + v   end
    if  NoCsf != length(basis.csfs)   error("stop b; NoCsf = $NoCsf ")   end

    # One cache for the whole call, shared by every symmetry block; see performCI for why owning it here
    # is what makes a key of rank + subshell labels legitimate.  All three routes share it, the route being
    # part of the key.
    xlCache = InteractionStrength.XLCache()

    # Calculate for each symmetry block the corresponding CI matrix, diagonalize it and append a Multiplet for this block
    multiplets = Multiplet[]
    # Sorted rather than taken in Dict order.  The symmetry blocks are independent, so no NUMBER depends on
    # this, but their order fixes both the progress messages and the order in which the levels below are
    # appended -- and a Dict iterates differently from one process to the next, so two runs of one
    # calculation could not be compared line by line.  The value v is not used in the loop.
    for  sym  in  sort( collect(keys(symmetries)), by = s -> (Basics.twice(s.J), string(s.parity)) )
        # Skip the symmetry block if it not selected
        if  !Basics.selectSymmetry(sym, settings.levelSelectionCI)     continue    end
        matrix = Hamiltonian.setupMatrixKinkAware(sym, basis, nm, grid, settings, xlCache; printout=printout)
        eigen  = Hamiltonian.diagonalizeCiMatrix(matrix, settings.levelSelectionCI)

        # Reassign state vectors to levels
        levels = Level[]
        for  ev = 1:length(eigen.values)
            # Construct the eigenvector with regard to the given basis (not w.r.t the symmetry block)
            evSym = eigen.vectors[ev];    vector = zeros( length(basis.csfs) );   ns = 0
            for  r = 1:length(basis.csfs)
                if LevelSymmetry(basis.csfs[r].J, basis.csfs[r].parity) == sym    ns = ns + 1;   vector[r] = evSym[ns]   end
            end
            newlevel = Level( sym.J, AngularM64(sym.J.num//sym.J.den), sym.parity, 0, eigen.values[ev], 0., true, basis, vector )
            push!( levels, newlevel)
        end
        wa = Multiplet(string(sym) * "+", levels)
        push!( multiplets, wa)
    end

    # Merge all multiplets into a single one
    mp = Basics.merge(multiplets)
    mp = Basics.sortByEnergy(mp)

    # Determine the level list to be printed out
    levelNos = Int64[]
    for (ilev, level) in  enumerate(mp.levels)
        if  Basics.selectLevel(level, settings.levelSelectionCI)    push!(levelNos, ilev)    end
    end

    # Display all level energies and energy splittings
    if  printout
        Basics.tabulate(stdout, mp, levelNos)
    end
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary
        Basics.tabulate(iostream, mp, levelNos)
    end

    return( mp )
end


"""
`Hamiltonian.performCIwithFrozenOrbitals(configs::Array{Configuration,1}, frozenOrbitals::Dict{Subshell, Orbital},
                                         nuclearModel::Nuclear.Model, grid::Radial.Grid, settings::AsfSettings; printout::Bool=true)`
    ... to generate, from the given frozen orbitals, the CI multiplet for the given configurations: the CSF basis
        is set up for these configurations and the frozen orbitals, and is then diagonalized by Hamiltonian.performCI
        without any further orbital optimization. The e-e interaction that enters the CI matrix is whatever
        settings.eeInteractionCI specifies -- CoulombInteraction() (the AsfSettings() default), CoulombBreit(),
        ..., or DiagonalCoulomb() for the cheap, single-CSF-level approximation this function was once hard-wired
        to. A multiplet::Multiplet, sorted by energy, is returned.
"""
function performCIwithFrozenOrbitals(configs::Array{Configuration,1}, frozenOrbitals::Dict{Subshell, Orbital},
                                     nuclearModel::Nuclear.Model, grid::Radial.Grid, settings::AsfSettings; printout::Bool=true)
    ManyElectron.checkEeInteractionIsHonoured(settings, "Hamiltonian.performCIwithFrozenOrbitals()")
    if  printout    println("\n... in Hamiltonian.perform...: a multiplet from frozen orbitals, CI with $(settings.eeInteractionCI) ...")    end

    # Generate a list of relativistic configurations and determine an ordered list of subshells for these configurations
    relconfList = ConfigurationR[]
    for  conf in configs
        wa = Basics.generateConfigurations(Basics.RelativisticConfigurations(), conf)
        append!( relconfList, wa)
    end
    if  printout    for  i = 1:length(relconfList)    println(">> include ", relconfList[i])    end   end
    subshellList = Basics.generateSubshellList(relconfList)
    Defaults.setDefaults("relativistic subshell list", subshellList; printout=printout)

    # Generate the relativistic CSF's for the given subshell list
    csfList = CsfR[]
    for  relconf in relconfList
        newCsfs = Basics.generateCsfRs(relconf, subshellList)
        append!( csfList, newCsfs)
    end

    # Determine the number of electrons and the list of coreSubshells
    NoElectrons      = sum( csfList[1].occupation )
    coreSubshellList = Subshell[]
    for  k in 1:length(subshellList)
        mocc = Basics.subshell_2j(subshellList[k]) + 1;    is_filled = true
        for  csf in csfList
            if  csf.occupation[k] != mocc    is_filled = false;    break   end
        end
        if   is_filled    push!( coreSubshellList, subshellList[k])    end
    end
    
    # Set-up a basis for calculating the Hamiltonian matrix
    basis = Basis(true, NoElectrons, subshellList, csfList, coreSubshellList, frozenOrbitals)

    # Hand the frozen-orbital basis to the standard CI machinery. NOTE (04-Aug-2026): this function used to
    # build only the DIAGONAL of the Hamiltonian matrix itself and therefore always returned single-CSF levels,
    # silently ignoring settings.eeInteractionCI (while erroring out on the one value, DiagonalCoulomb(), that
    # actually described its behaviour). That cost the genuine CSF mixing: for He-like carbon the two J=1 odd
    # levels came back as the bare jj CSFs (1s2p_1/2)_1 and (1s2p_3/2)_1 split by 1.330 eV, instead of the
    # near-pure LS states 1P1/3P1 split by 3.902 eV -- so the resonance line's strength was shared 1:2 between
    # them and the intercombination line was not reproduced at all (see examples/example-Je.jl, branch a).
    # Hamiltonian.performCI does the same job properly: it blocks the basis by J^P symmetry, assigns each
    # level's J and parity from its symmetry block rather than from a single dominant CSF, and honours
    # settings.eeInteractionCI throughout. The cheap original behaviour is NOT lost -- it is now reached
    # explicitly via settings.eeInteractionCI = DiagonalCoulomb(), which Hamiltonian.setupMatrix implements by
    # skipping every off-diagonal element BEFORE any spin-angular or radial-integral work is done, so its cost
    # is unchanged. Callers that need the cheap path (e.g. the Saha-Boltzmann level generation) simply say so.
    mp = Hamiltonian.performCI(basis, nuclearModel, grid, settings; printout=printout, writeSummary=printout)

    return( mp )
end



"""
`Hamiltonian.projectHamiltonian(subshell::Subshell, matrix::Array{Float64,2}, matrixB::Array{Float64,2}, 
                                bVectors::Dict{Subshell, Vector{Float64}})` 
    ... projects the (single-electron DHF) Hamiltonian matrix of subshell with regard to the B-vectors of the same
        symmetry. This projection is necessary to ensure orthogonality among the various orbitals.
        A (nsL+nsS) x (nsL+nsS) matrix::Array{Float64,2} is returned.
"""
function projectHamiltonian(subshell::Subshell, matrix::Array{Float64,2}, matrixB::Array{Float64,2}, 
                            bVectors::Dict{Subshell, Vector{Float64}})
    nn = size(matrix, 1);   matrixP = deepcopy(matrix);           
    
    matrixI = zeros(nn, nn);   for i = 1:nn   matrixI[i,i] = 1.0   end
    
    for  (subsh, bVector)  in  bVectors
        if  subsh != subshell  &&  subshell.kappa == subsh.kappa  &&  subshell.shape == subsh.shape
            # println(">>> Project $subshell  upon $subsh  vectors")
            bbtMatrix = bVector * transpose(bVector)
            matrixP   = (matrixI - matrixB * bbtMatrix) * matrixP * (matrixI - bbtMatrix * matrixB)
        end
    end

    return( matrixP )
end


"""
`Hamiltonian.setupMatrix(sym::LevelSymmetry, basis::Basis, nm::Nuclear.Model, grid::Radial.Grid, settings::AsfSettings,
                      cache::InteractionStrength.XLCache; printout::Bool=false)`
    ... Set-up (computes) the Hamiltonian matrix for all CSF with symmetry sym in the given basis. The individual contributions
        from the Breit or diagonal interaction as well as from QED to this matrix are controlled by the settings. With
        settings.corePolarization.doApply = true, the polarization of the closed core is added to the one-electron and to
        the Coulomb matrix elements of the valence electrons; cf. InteractionStrength.corePolarization. Above
        CI_MATRIX_CHUNK_MIN_PAIRS CSF pairs and with Threads.nthreads() > 1, the pair loop itself runs concurrently in
        chunks, each with its own radial-integral caches, in addition to performCI's own threading across symmetry
        blocks (item 17, 17-Nov-2026) -- see CI_MATRIX_CHUNK_MIN_PAIRS. The spin-angular coefficients are MEMOISED
        across CSF pairs that share an angular class, which makes the build 1.8x faster at three correlation layers
        (item 4, 10-Dec-2026); the coefficients so reused are the same numbers to machine precision but NOT bitwise,
        so this matrix is reproducible within one build and agrees with an unmemoised one to ~1e-15 relative rather
        than exactly -- see the item-4 note in the body. Above CI_MATRIX_BUCKETING_MIN_CSF, the (r,s) pairs visited
        are found by Hamiltonian.pairsToEvaluate rather than a plain double loop, which never builds a pair more
        than four electron moves apart in the first place -- this changes nothing in the matrix itself, since such
        a pair's entry is exactly zero either way, only how many pairs are visited to reach it (see
        module-Hamiltonian-inc-bucketing.jl). A  matrix::Arrays{Float64,2}  is returned.
"""
function setupMatrix(sym::LevelSymmetry, basis::Basis, nm::Nuclear.Model, grid::Radial.Grid, settings::AsfSettings,
                      cache::InteractionStrength.XLCache; printout::Bool=false)

    # Determine the dimension of the CI matrix and the indices of the CSF with J^P symmetry in the basis
    idx_csf = Int64[]
    for  idx = 1:length(basis.csfs)
        if  basis.csfs[idx].J ==sym.J   &&   basis.csfs[idx].parity == sym.parity    push!(idx_csf, idx)    end
    end
    n = length(idx_csf)
    if printout    print("> Compute CI matrix of dimension $n x $n for the symmetry $(string(sym.J))^$(string(sym.parity)) ...")    end

    # Generate an effective nuclear charge Z(r) on the given grid to add QED contributions, if requested
    potential = Nuclear.nuclearPotential(nm, grid);    corePol = settings.corePolarization
    if  settings.qedModel in [QedPetersburg(), QedSydney()]    
        meanPot = potential
        # meanPot = compute("radial potential: Dirac-Fock-Slater", grid, basis)
        # meanPot = Basics.add(potential, meanPot)   
    end   

    # Compute the Coulomb-(Breit-) interaction matrix. NOTE (28-Jul-2026): the radial-integral cache
    # reset/lifetime is owned by the CALLER (Hamiltonian.performCI), not here -- see that function's own
    # note. Resetting once per BLOCK here would discard cross-block-shared integrals (the same subshell
    # combination very often recurs across different symmetry blocks) for no benefit, since the cache key
    # never depends on which block is being built.

    # Hermitian-symmetry shortcut (28-Jul-2026): only the UPPER triangle (r<=s) is ever computed below. This
    # is not merely safe but exact -- Basics.diagonalize(MatrixWithLinearAlgebra(),...) wraps this matrix in
    # LinearAlgebra.Symmetric(matrix), whose DEFAULT uplo=:U already reads ONLY the upper triangle and
    # completely ignores the lower one (confirmed: Symmetric([1 2 3; 999 5 6; 999 999 9]) == the honest
    # symmetric matrix, garbage lower-left included) -- so the lower triangle was always discarded even
    # before this change; no mirroring step is needed, only skipping the redundant r>s work.
    # ITEM 17.  THE ANGULAR COEFFICIENTS ASK FOR THE SAME RADIAL INTEGRAL OVER AND OVER, and until 09-Nov-2026 every
    # request re-indexed `basis.orbitals` BEFORE anything was evaluated, because those lookups are function ARGUMENTS.
    # Measured on ordinary CI bases with `tools/probeCiCoefficientReuse.jl`: the average one-particle integral is asked
    # for 12.0x (17 CSFs), 20.4x (27) and 71.9x (72), and the average two-particle one 6.2x, 12.1x and 67.5x -- and the
    # ratio GROWS with the CSF count, since the DISTINCT integrals saturate with the SUBSHELL count while the
    # coefficients grow as O(N^2).
    #
    # For an ordinary `Dict` of orbitals a repeated lookup is free, and only the integral was worth memoising -- which
    # `InteractionStrength.XLCache` already did for the two-particle strengths.  But that cache is consulted INSIDE the
    # callee, so with a LAZY orbital dictionary -- `PhotoIonizationPseudostates.LazyLadderOrbitals`, whose `getindex`
    # re-materializes an orbital over an 850465-point grid on an LRU miss -- a cache HIT still paid the full
    # materialization and then threw it away.  That is why enlarging the LRU could not have helped, and why the fix is
    # an ORDERING one: the memos below are keyed on SUBSHELLS and are consulted BEFORE any orbital is touched, the
    # lookups now sitting inside the `get!` closure so that they run only on a miss.  The one-particle integral had no
    # memo at all, and at 71.9x reuse that cost every CI matrix in JAC, not only the pseudostate case.
    # ITEM 4, 10-Dec-2026.  THE ANGULAR COEFFICIENTS DO NOT DEPEND ON THE PRINCIPAL QUANTUM NUMBERS, SO MOST PAIRS
    # ASK FOR A CALCULATION THAT HAS ALREADY BEEN DONE.  `SpinAngular`'s whole angular path contains ZERO reads of a
    # subshell's `n` (established by reading all 148 kB of it, 15-Nov-2026):  it reads KAPPA, the occupations, the
    # seniorities and the couplings, and touches a subshell only to write the LABEL of a coefficient back out.  Two
    # pairs that agree in all of those therefore produce the same coefficient VALUES and differ only in those labels.
    # Measured with `tools/probeAngularRadialSplit.jl`, Ne-like Fe, largest block:  the angular pass is 39.6 % of one
    # `setupMatrix` call at one correlation layer, 63.9 % at two and 74.8 % at three -- it GROWS with the layer count,
    # because the distinct integrals saturate with the SUBSHELL count while the pairs grow as O(N^2), so a verdict read
    # off a small block understates it.  The reuse among pairs is 1.00x / 1.42x / 2.77x over the same three.
    #
    # THE KEY IS A PER-CSF CLASS ID PLUS TWO UNION-RELATIVE BIT MASKS, and each half of that was chosen against a
    # measured alternative:
    #   * the class id below is O(N) and costs 5 ms for 1724 CSFs.  A memo keyed on the full angular CONTENT of a pair
    #     costs 26 us/pair against the 20-45 us call it would save, i.e. SLOWER than no memo at all.
    #   * the masks are UNION-RELATIVE -- slot k is the k-th subshell occupied by EITHER member -- and not absolute
    #     positions.  Keying on absolute positions treats a 2s->3p pair as unlike a 2s->4p one, which is the very
    #     equivalence being exploited, and understates the reuse as 1.2x instead of 2.77x.
    # Together they cost 0.12 us/pair, i.e. 2.3 % of the angular pass, which is the question that killed two earlier
    # attempts at this.
    #
    # THE VALUES ARE IDENTICAL BY CONSTRUCTION AND THAT CLAIM HAS BEEN CHECKED RATHER THAN ASSERTED:
    # `tools/checkAngularMemoEquivalence.jl` rebuilds every pair both ways over four cases, 2 346 884 pairs and
    # 1 298 297 coefficient values, and finds the ranks, the LABELS and the ORDER of the coefficient lists exact in
    # every single one, with ZERO genuinely different values.  What it also found, and what a reader needs to know:
    # 32.8 % of the values are NOT BITWISE identical.  The algebra reaches the same quantity by a different sequence
    # of multiplications when the subshell indices differ, so the last bits move -- worst 1.55e-15 ABSOLUTE, on
    # coefficients of order one such as sqrt(2), and the worst RELATIVE figure (1.7e-13) belongs to a coefficient of
    # 4.07e-05 whose own recoupling chain cancels, i.e. 6.9e-18 absolute.  That is machine precision, which the
    # maintainer's ruling of 15-Sep-2026 accepts, but it is NOT a byte-identical matrix and it is said here rather
    # than discovered later.
    subshellList = basis.subshells;    nsub = length(subshellList)
    occupationOf = Array{Array{Int64,1},1}(undef, n)
    for  r = 1:n
        csf = basis.csfs[idx_csf[r]]
        occupationOf[r] = Int64[ i <= length(csf.occupation) ? csf.occupation[i] : 0   for i = 1:nsub ]
    end
    classOf = Dict{Array{Int64,1},Int32}();    classId = zeros(Int32, n)
    for  r = 1:n
        csf   = basis.csfs[idx_csf[r]]
        parts = Int64[ Basics.twice(csf.J), csf.parity == plus ? 1 : -1 ]
        for  p = 1:nsub
            occupationOf[r][p] == 0   &&   continue
            push!(parts, subshellList[p].kappa, occupationOf[r][p], csf.seniorityNr[p],
                         Basics.twice(csf.subshellJ[p]), Basics.twice(csf.subshellX[p]))
        end
        classId[r] = get!(classOf, parts, Int32(length(classOf)+1))
    end
    positionOf = Dict{Subshell,Int64}( subshellList[i] => i   for i = 1:nsub )

    # Build the pair set once, rather than filtering inside two nested loops, so that it can be split into
    # independent chunks below. Hamiltonian.pairsToEvaluate (module-Hamiltonian-inc-bucketing.jl) leaves out
    # every pair with occupation-vector distance d>4 -- exactly the pairs a one- or two-particle operator cannot
    # connect, so the matrix entry at such a pair is EXACTLY zero either way (see that file's header) -- and
    # keeps the DiagonalCoulomb() off-diagonal skip exactly as before.
    pairs = pairsToEvaluate(occupationOf, n, settings.eeInteractionCI == DiagonalCoulomb())

    matrix = zeros(Float64, n, n)

    # Returns the two coefficient lists for the pair (r,s), from `memo` where the pair's angular class has been seen
    # before and from `SpinAngular` otherwise -- see the item-4 note above for why the two are the same numbers.  The
    # memo stores a coefficient's subshells as UNION-RELATIVE SLOT INDICES, which is the whole point:  the stored list
    # is reusable precisely because it carries no absolute subshell, and the labels are put back from the slot table
    # of whichever pair is asking.
    #
    # A PAIR MORE THAN FOUR ELECTRON MOVES APART IS NOT MEMOISED.  Such a pair is orthogonal for a two-body operator
    # and JAC already exits it in 0.6 us against the 20-45 us a contributing pair costs, so there is nothing to save
    # -- and they are the MAJORITY of pairs, which would otherwise fill the memo with empty lists and cost real
    # memory.  This is memo hygiene and NOT the pre-filter that was measured at 2 % and rejected as an optimisation
    # in its own right;  the distinction matters, because that rejection is on the record and must not look retried.
    angularCoefficients(r, s, memo) = begin
        oR = occupationOf[r];    oS = occupationOf[s]
        slots = Int64[];    maskL = UInt32(0);    maskR = UInt32(0);    slot = 0;    moves = 0
        @inbounds for  i = 1:nsub
            moves += abs(oR[i] - oS[i])
            (oR[i] == 0  &&  oS[i] == 0)   &&   continue
            push!(slots, i)
            oR[i] > 0   &&   (maskL |= UInt32(1) << slot)
            oS[i] > 0   &&   (maskR |= UInt32(1) << slot)
            slot += 1
        end

        opa  = SpinAngular.OneParticleOperator(0, plus)
        if  moves > 4  ||  length(slots) > 32
            # Above 32 slots the two UInt32 masks could not address every slot, so the key would stop being unique;
            # the direct call is always available and is what a basis that large simply gets.
            waG1 = SpinAngular.computeCoefficients(opa, basis.csfs[idx_csf[r]], basis.csfs[idx_csf[s]], subshellList)
            opa  = SpinAngular.TwoParticleOperator(0, plus)
            waG2 = SpinAngular.computeCoefficients(opa, basis.csfs[idx_csf[r]], basis.csfs[idx_csf[s]], subshellList)
            return( (waG1, waG2) )
        end

        key    = (classId[r], classId[s], maskL, maskR)
        stored = get(memo, key, nothing)
        if  stored !== nothing
            (enc1, enc2) = stored
            waG1 = SpinAngular.Coefficient1p{SpinAngular.OrdinaryKind}[
                       SpinAngular.Coefficient1p{SpinAngular.OrdinaryKind}(e[1], subshellList[slots[e[2]]],
                                                                           subshellList[slots[e[3]]], e[4])
                       for e in enc1 ]
            waG2 = SpinAngular.Coefficient2p{SpinAngular.EffectiveStrengthKind}[
                       SpinAngular.Coefficient2p{SpinAngular.EffectiveStrengthKind}(e[1], subshellList[slots[e[2]]],
                                                                                   subshellList[slots[e[3]]],
                                                                                   subshellList[slots[e[4]]],
                                                                                   subshellList[slots[e[5]]], e[6])
                       for e in enc2 ]
            return( (waG1, waG2) )
        end

        waG1 = SpinAngular.computeCoefficients(opa, basis.csfs[idx_csf[r]], basis.csfs[idx_csf[s]], subshellList)
        opa  = SpinAngular.TwoParticleOperator(0, plus)
        waG2 = SpinAngular.computeCoefficients(opa, basis.csfs[idx_csf[r]], basis.csfs[idx_csf[s]], subshellList)

        # Encode for the memo.  Every label a coefficient carries lies inside the pair's union of occupied subshells
        # -- checked on 2 346 884 pairs, not one exception -- but a label that did not would index outside the slot
        # table, so the encoding REFUSES to store the pair rather than guess.  The numbers are unaffected either way:
        # the directly computed lists are what is returned.
        slotOfPosition = zeros(Int64, nsub)
        for  k = 1:length(slots)    slotOfPosition[slots[k]] = k    end
        slotFor(sub) = ( q = get(positionOf, sub, 0);   q == 0 ? 0 : slotOfPosition[q] )
        enc1 = Tuple{Int64,Int64,Int64,Float64}[];    enc2 = Tuple{Int64,Int64,Int64,Int64,Int64,Float64}[]
        storable = true
        for  c in waG1
            ka = slotFor(c.a);    kb = slotFor(c.b)
            (ka == 0  ||  kb == 0)  &&  (storable = false; break)
            push!(enc1, (c.nu, ka, kb, c.T))
        end
        if  storable
            for  c in waG2
                ka = slotFor(c.a);    kb = slotFor(c.b);    kc = slotFor(c.c);    kd = slotFor(c.d)
                (ka == 0 || kb == 0 || kc == 0 || kd == 0)  &&  (storable = false; break)
                push!(enc2, (c.nu, ka, kb, kc, kd, c.V))
            end
        end
        storable  &&  (memo[key] = (enc1, enc2))

        return( (waG1, waG2) )
    end

    # Computes one (r,s) matrix element from the caches given, so the same body serves the serial loop below
    # and every concurrent chunk alike -- each chunk gets its OWN i1c/qedc/i2c/xlc/memo, never a shared one.
    computeElement(r, s, i1c, qedc, i2c, xlc, memo) = begin
        (waG1, waG2) = angularCoefficients(r, s, memo)

        me = 0.
        for  coeff in waG1
            wk = (coeff.a, coeff.b)
            me = me + coeff.T * get!(i1c, wk) do
                    wa = RadialIntegrals.GrantIab(basis.orbitals[coeff.a], basis.orbitals[coeff.b], grid, potential)
                    if  corePol.doApply
                        wa = wa + InteractionStrength.corePolarization(basis.orbitals[coeff.a], basis.orbitals[coeff.b], grid, corePol)
                    end
                    wa
                end
            if  settings.qedModel != NoneQed()
                # The QED radiative potential is a scalar one-particle operator: it carries the same angular
                # coefficient coeff.T as the GrantIab line above (the subshell occupation for diagonal pairs).
                me = me + coeff.T * get!(qedc, wk) do
                    InteractionStrengthQED.qedLocal(basis.orbitals[coeff.a], basis.orbitals[coeff.b], nm,
                                                   settings.qedModel, meanPot, grid)
                end
            end
        end

        for  coeff in waG2
            if  typeof(settings.eeInteractionCI) in [DiagonalCoulomb, CoulombInteraction, CoulombBreit, CoulombGaunt]
                wk = (:Coulomb, coeff.nu, coeff.a, coeff.b, coeff.c, coeff.d)
                me = me + coeff.V * get!(i2c, wk) do
                        wa = InteractionStrength.XL_Coulomb(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                      basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid, xlc)
                        if  corePol.doApply
                            wa = wa + InteractionStrength.XL_CorePolarization(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                 basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid, corePol)
                        end
                        wa
                    end
            end

            if      typeof(settings.eeInteractionCI) in [BreitInteraction, CoulombBreit, CoulombGaunt]
                wk = (:Breit, coeff.nu, coeff.a, coeff.b, coeff.c, coeff.d)
                me = me + coeff.V * get!(i2c, wk) do
                        InteractionStrength.XL_Breit(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                               basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid,
                                                               settings.eeInteractionCI, xlc)
                    end
            end
        end

        return( me )
    end

    # WITHIN-BLOCK PARALLELIZATION, item 17, sized and implemented 17-Nov-2026.  performCI's own threading is
    # ACROSS symmetry blocks only, so a basis that collapses to one large block -- the pooled pseudostate case
    # that motivated this -- saw none of that benefit however many threads were available (confirmed by a
    # statistical profile taken mid-run, 17-Nov-2026: ~50% CPU utilization, the rest spent in `poptask` waiting
    # on the single running block-task).  Below CI_MATRIX_CHUNK_MIN_PAIRS pairs the chunking overhead is not
    # worth it and the ORIGINAL single serial loop runs unchanged, with the single cache handed in by the
    # caller exactly as before.  A chunk-task spawned from inside performCI's own block-task is a nested
    # Threads.@spawn, new to this codebase but standard, documented Julia behaviour.
    nthr = Threads.nthreads()
    if  nthr > 1  &&  length(pairs) >= CI_MATRIX_CHUNK_MIN_PAIRS
        nchunks   = 4 * nthr
        chunkSize = cld(length(pairs), nchunks)
        @sync for chunkStart = 1:chunkSize:length(pairs)
            chunkEnd = min(chunkStart + chunkSize - 1, length(pairs))
            Threads.@spawn begin
                # ONE CACHE PER CHUNK, not one shared: these Dicts are written during setup, so sharing them
                # across tasks would be a data race -- the same convention performCI already uses per block.
                i1c  = Dict{Tuple{Subshell,Subshell},Float64}()
                qedc = Dict{Tuple{Subshell,Subshell},Float64}()
                i2c  = Dict{Tuple{Symbol,Int64,Subshell,Subshell,Subshell,Subshell},Float64}()
                xlc  = InteractionStrength.XLCache()
                # The angular memo is per chunk for the same reason as the caches above -- it is WRITTEN during the
                # loop, so one shared Dict would be a data race.  A chunk sees less reuse than the whole block
                # would, which is the price of the chunking and is paid in missed hits rather than in wrong numbers.
                memo = Dict{Tuple{Int32,Int32,UInt32,UInt32},
                            Tuple{Array{Tuple{Int64,Int64,Int64,Float64},1},
                                  Array{Tuple{Int64,Int64,Int64,Int64,Int64,Float64},1}}}()
                for  idx = chunkStart:chunkEnd
                    (r, s)      = pairs[idx]
                    matrix[r,s] = computeElement(r, s, i1c, qedc, i2c, xlc, memo)
                end
            end
        end
    else
        i1Cache  = Dict{Tuple{Subshell,Subshell},Float64}()
        qedCache = Dict{Tuple{Subshell,Subshell},Float64}()
        i2Cache  = Dict{Tuple{Symbol,Int64,Subshell,Subshell,Subshell,Subshell},Float64}()
        memoCache = Dict{Tuple{Int32,Int32,UInt32,UInt32},
                         Tuple{Array{Tuple{Int64,Int64,Int64,Float64},1},
                               Array{Tuple{Int64,Int64,Int64,Int64,Int64,Float64},1}}}()
        for  (r, s)  in  pairs
            matrix[r,s] = computeElement(r, s, i1Cache, qedCache, i2Cache, cache, memoCache)
        end
    end
    if printout    println("   ... done.")    end

    return( matrix )
end



# ===========================================================================================================
# RE-MEASURED 10-Dec-2026 -- why there is NO iterative (Krylov/Davidson) eigensolver here, and why the caching
# below is already as good as it gets.  Recorded so that neither question has to be re-opened from scratch.
#
# THE FIGURES BELOW WERE RE-DERIVED BECAUSE THE BUILD GOT 18x FASTER UNDERNEATH THEM, AND BOTH HALVES OF THE RATIO
# HAD MOVED.  As first measured on 10-Aug-2026 this block read BUILD 158.1 s against DIAGONALIZE 1.1 s, 138 : 1.
# The radial memoisation of item 17 (09-Nov-2026) and the angular memo of item 4 (10-Dec-2026) together took the
# build to 8.6 s -- and re-timing the diagonalization on the same case gives 0.18 s, not 1.1 s, so the ratio is
# 48.6 : 1 rather than the 7.8 : 1 that carrying the old 1.1 s forward would have suggested.  THE CONCLUSION IS
# THEREFORE UNCHANGED, and that is only knowable because the number nobody suspected was re-measured too.

# Ne-like 1s^2 2s^2 2p^6, single + double excitations into n <= 5: 234 configurations, 19478 CSFs, largest
# symmetry block J = 2+ of dimension 2037 (2075703 upper-triangle pairs), one thread:

#     BUILD             8.6 s      with the item-4 angular memo;  14.2 s without it
#     DIAGONALIZE       0.18 s     dense LAPACK, ALL 2037 eigenvalues
#     ratio            48.6 : 1
#     memory           33.2 MB     sparsity 379637 of 4149369 nonzero (9.1%)

# 1) AN ITERATIVE EIGENSOLVER WOULD NOT HELP AT THESE SIZES, and would usually hurt.  Diagonalization is 2.1% of
#    the cost.  A matrix-free Davidson needs H*v per iteration, and the matrix ELEMENTS are exactly what is
#    expensive: ~30 iterations touching the 9.1% nonzero elements costs roughly 2.7 builds, against one build plus
#    a 0.18 s LAPACK call -- unless every element is cached, which is building the matrix.  That arithmetic is a
#    RATIO of builds and so is untouched by the build having become faster.
#    Build scales as n^2 (pairs), dense diagonalization as n^3.  From the two constants above they cross near
#    n ~ 97000, where the matrix alone would need ~76 GB -- the faster build moved that crossing down from the
#    n ~ 300000 of the August figures, and it is still far outside anything JAC runs.
#    WHICH WALL ARRIVES FIRST HAS INVERTED, AND THE OLD SENTENCE HERE IS NOW WRONG RATHER THAN MERELY STALE: at
#    n = 20000 the build is ~14 MINUTES (it was ~4.2 hours, which is what made the build the binding constraint)
#    against 3.2 GB of matrix and ~3 minutes of diagonalization.  So the BUILD wall has receded and the MEMORY one
#    now arrives first: dense storage, not build time, is what stops JAC above n ~ 50000 (20 GB).
#    An iterative solver is therefore a CAPABILITY enabler for the large-n, memory-bound case and not a speed
#    optimization for anything JAC reaches today.  KrylovKit.jl was considered and deliberately NOT added as a
#    dependency (user decision, 10-Aug-2026): BLAS is enough for now.
#    Basics.AbstractDiagonalizeTheme is the seam if this is ever revisited -- a new member of that family
#    keeps dense LAPACK available for the many JAC paths that want the WHOLE spectrum.

# 2) THE BUILD-LOCAL CACHING OF SLATER INTEGRALS IS ALREADY ~99% EFFECTIVE, so there is nothing to gain
#    there.  Measured over one symmetry block:

#        n <= 3, dim 118:   17632 coefficient terms ->   257 distinct integrals, 98.54% hits (68.6x reuse)
#        n <= 4, dim 684:  286452 coefficient terms ->  3259 distinct integrals, 98.86% hits (87.9x reuse)

#    The two COUNTS above still stand -- they are structural, fixed by the CSF basis rather than by any cache, and
#    the coefficient-term figures re-count exactly (17632 and 286452, 10-Dec-2026).  Note what they count: the
#    DISTINCT figure is the number of genuinely different Slater integrals, which is about HALF the number of
#    distinct i2c cache keys, because that key is not canonicalized under (ab|cd) <-> (ba|dc).
#    THE "~5.4 ms EACH" THAT USED TO STAND HERE IS WITHDRAWN, and it can be refuted from this block's own
#    numbers: 5.4 ms x 3259 distinct integrals is 17.6 s for the dim-684 block, whose WHOLE build measures 1.95 s
#    before the angular memo and 1.73 s after.  Derived instead from the measured radial share of that build, one
#    integral costs ~0.2 ms.  The clause about the kink-aware screened potential being the bulk belongs to
#    setupMatrixKinkAware, not here: this method calls InteractionStrength.XL_Coulomb.
#    AND THE OLD CONCLUSION -- "making the CI build faster means making ONE Slater integral cheaper" -- IS
#    FALSIFIED, by the two items that made this block stale.  Item 17 made the build faster by reordering when an
#    orbital is materialized, and item 4 by memoising the ANGULAR coefficients, 1.8x at three layers; neither
#    touched the cost of a Slater integral.  What is still true is the narrow claim this section actually
#    measures: there is nothing left to gain by caching MORE Slater integrals, at 98.5-98.9% hits already.
# ===========================================================================================================



"""
`Hamiltonian.setupMatrixKinkAware(sym::LevelSymmetry, basis::Basis, nm::Nuclear.Model, grid::Radial.Grid,
                               settings::AsfSettings, cache::InteractionStrength.XLCache; printout::Bool=false)`
    ... sets up the same Hamiltonian matrix as setupMatrix, but using InteractionStrength.XL_CoulombKinkAware (kink-aware)
        instead of InteractionStrength.XL_Coulomb for the Coulomb two-electron contributions. The Breit contribution
        (XL_Breit) and the QED contribution are left untouched -- this bug is specific to the Coulomb Slater
        integral's quadrature, not to those other terms. Isolated from setupMatrix; only used by performCIKinkAware.
        Above Hamiltonian.CI_MATRIX_BUCKETING_MIN_CSF, the (r,s) pairs visited are bucketed exactly as in setupMatrix
        (module-Hamiltonian-inc-bucketing.jl) -- this function carries no class-pair memo (item 4/Route A), only
        bucketing, so the two siblings are NOT at full parity; see the note in the body for why.
        A  matrix::Arrays{Float64,2}  is returned.
"""
function setupMatrixKinkAware(sym::LevelSymmetry, basis::Basis, nm::Nuclear.Model, grid::Radial.Grid,
                               settings::AsfSettings, cache::InteractionStrength.XLCache; printout::Bool=false)

    # Determine the dimension of the CI matrix and the indices of the CSF with J^P symmetry in the basis
    idx_csf = Int64[]
    for  idx = 1:length(basis.csfs)
        if  basis.csfs[idx].J ==sym.J   &&   basis.csfs[idx].parity == sym.parity    push!(idx_csf, idx)    end
    end
    n = length(idx_csf)
    if printout    print("> Compute CI matrix of dimension $n x $n for the symmetry $(string(sym.J))^$(string(sym.parity)) ...")    end

    # Generate an effective nuclear charge Z(r) on the given grid to add QED contributions, if requested
    potential = Nuclear.nuclearPotential(nm, grid);    corePol = settings.corePolarization
    if  settings.qedModel in [QedPetersburg(), QedSydney()]
        meanPot = potential
    end

    # Compute the Coulomb-(Breit-) interaction matrix. NOTE (28-Jul-2026): the radial-integral cache
    # reset/lifetime is owned by the CALLER (Hamiltonian.performCIKinkAware), not here -- identical reasoning to
    # setupMatrix's own note.

    # Hermitian-symmetry shortcut (28-Jul-2026): only the UPPER triangle (r<=s) is ever computed below --
    # see setupMatrix's identical note for why this is exact, not just safe (Symmetric(matrix)'s default
    # uplo=:U already discards the lower triangle in Basics.diagonalize).

    # BUCKETED PAIR ENUMERATION ONLY (b26.09/b26.10, 20-Dec-2026). This function never carried the class-pair
    # memo (item 4/Route A) setupMatrix has: every pair was always handed to SpinAngular.computeCoefficients
    # unconditionally, relying solely on SpinAngular's own internal exit for a non-contributing pair. Adding the
    # memo here as well would be a separate, larger task (a parallel classId/cache build); what is added is only
    # Hamiltonian.pairsToEvaluate's structural skip of every pair with occupation-vector distance d>4, reusing
    # the SAME bucketing machinery already shipped for setupMatrix, since that lever is independent of whether a
    # memo exists downstream -- skipping such a pair leaves its matrix entry at the EXACT zero it already had
    # (see module-Hamiltonian-inc-bucketing.jl's header). The size threshold is the SAME
    # Hamiltonian.CI_MATRIX_BUCKETING_MIN_CSF as setupMatrix's; no separate crossover has been measured for
    # bucketing alone (without the class-pair memo) on this path, and reusing the sibling's already-measured,
    # headroom-padded constant is the conservative choice over inventing an unmeasured one.
    subshellList = basis.subshells;    nsub = length(subshellList)
    occupationOf = Array{Array{Int64,1},1}(undef, n)
    for  r = 1:n
        csf = basis.csfs[idx_csf[r]]
        occupationOf[r] = Int64[ i <= length(csf.occupation) ? csf.occupation[i] : 0   for i = 1:nsub ]
    end
    pairs = pairsToEvaluate(occupationOf, n, settings.eeInteractionCI == DiagonalCoulomb())

    matrix = zeros(Float64, n, n)
    for  (r, s)  in pairs
        # Calculate the spin-angular coefficients
        opa  = SpinAngular.OneParticleOperator(0, plus)
        waG1 = SpinAngular.computeCoefficients(opa, basis.csfs[idx_csf[r]], basis.csfs[idx_csf[s]], subshellList)
        opa  = SpinAngular.TwoParticleOperator(0, plus)
        waG2 = SpinAngular.computeCoefficients(opa, basis.csfs[idx_csf[r]], basis.csfs[idx_csf[s]], subshellList)
        wa   = [waG1, waG2]

        me = 0.
        for  coeff in waG1
            me = me + coeff.T * RadialIntegrals.GrantIab(basis.orbitals[coeff.a], basis.orbitals[coeff.b], grid, potential)
            if  corePol.doApply
                me = me + coeff.T * InteractionStrength.corePolarization(basis.orbitals[coeff.a], basis.orbitals[coeff.b], grid, corePol)
            end
            if  settings.qedModel != NoneQed()
                # same scalar one-particle coefficient coeff.T as the GrantIab line above
                me = me + coeff.T * InteractionStrengthQED.qedLocal(basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                    nm, settings.qedModel, meanPot, grid)
            end
        end

        for  coeff in waG2
            if  typeof(settings.eeInteractionCI) in [DiagonalCoulomb, CoulombInteraction, CoulombBreit, CoulombGaunt]
                me = me + coeff.V * InteractionStrength.XL_CoulombKinkAware(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                    basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid, cache)
                if  corePol.doApply
                    me = me + coeff.V * InteractionStrength.XL_CorePolarization(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                      basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid, corePol)
                end
            end

            if      typeof(settings.eeInteractionCI) in [BreitInteraction, CoulombBreit, CoulombGaunt]
                me = me + coeff.V * InteractionStrength.XL_Breit(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                           basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid,
                                                                           settings.eeInteractionCI, cache)
            end
        end
        matrix[r,s] = me
    end
    if printout    println("   ... done.")    end

    return( matrix )
end

include("module-Hamiltonian-inc-secondorder.jl")
include("module-Hamiltonian-inc-bucketing.jl")

end # module
