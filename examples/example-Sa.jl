println("Sa) PhotoIonizationRmatrix: a FIRST, density-of-states photoionization cross section from the inner-region")
println("    B-spline R-matrix engine (Rmatrix.jl, Stages R-1 through R-7) -- Be^+ (1s^2 2s) -> Be^2+ (1s^2) + e-.")

setDefaults("print summary: open", "zzz-PhotoIonizationRmatrix.sum")

if  true
    # Last visit:  25-Dec-2026
    # Last successful:  unknown ... see the report below.
    #
    # Branch a (THE BASIC CASE, single open channel): the bound (N+1)-electron system Be^+ (1s^2 2s, J=1/2,
    #   parity +) is photoionized by an E1 photon into Be^2+ (1s^2, J=0, parity +) plus a free p1/2 electron
    #   (kappa = 1), reaching the final symmetry (J=1/2, parity -). The target's own orbital IS the bound
    #   level's own 1s orbital -- a deliberate frozen-core simplification (see the module's own docstring),
    #   so no biorthogonal transformation is needed.
    #
    #   WHY THIS IS THE RIGHT FIRST CASE.  A two-electron target with only ONE open ionization channel at
    #   these photon energies keeps every piece of the pipeline (channel determination, the Bloch-corrected
    #   Hamiltonian, the pole diagonalization, the dipole matrix element to each pole, and the density-of-
    #   states conversion to a cross section) exercisable without yet needing multichannel coupling at the
    #   boundary -- exactly the scope PhotoIonizationRmatrix's own first version is built for.
    grid  = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 20.0)
    nm    = Nuclear.Model(4.)

    initialMultiplet = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(), name="Be+ 1s^2 2s", grid=grid, nuclearModel=nm,
                configs=[Configuration("1s^2 2s")]); output=true)[ResultKeys.Multiplet]
    end
    initialLevel = initialMultiplet.levels[1]

    sh1s         = Subshell(1,-1)
    targetCsfs   = filter( csf -> csf.J==AngularJ64(0) && csf.parity==Basics.plus,
                            Basics.generateCsfRs( ConfigurationR(Dict(sh1s => 2), 2), [sh1s] ) )
    targetBasis  = Basis(true, 2, [sh1s], targetCsfs, Subshell[], Dict(sh1s => initialLevel.basis.orbitals[sh1s]))
    targetEnergy = Hamiltonian.setupMatrix(LevelSymmetry(AngularJ64(0), Basics.plus), targetBasis, nm, grid,
                                           AsfSettings(), InteractionStrength.XLCache())[1,1]
    targetLevel  = Level(AngularJ64(0), AngularM64(0), Basics.plus, 1, targetEnergy, 0., true, targetBasis, [1.0])

    finalSymmetry = LevelSymmetry(AngularJ64(1//2), Basics.minus)
    settings      = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings(), kappaList=[1],
                                                       continuumEnergyCutoff=5.0, printBefore=true )
    results       = PhotoIonizationRmatrix.computeCrossSections(initialLevel, [targetLevel], finalSymmetry, nm, grid, settings)

    threshold = targetEnergy - initialLevel.energy
    println("\n  Be^+ (1s^2 2s) -> Be^2+ (1s^2) + e-(p1/2):  threshold = $threshold Ha ($(threshold*27.2114) eV)")
    println("  omega [Ha]        sigma_Coulomb [a.u.]     sigma_Babushkin [a.u.]")
    for  r  in  results[1:min(8,end)]
        println("  $(round(r.photonEnergy,digits=4))            $(round(r.crossSection.Coulomb,sigdigits=5))" *
                "                 $(round(r.crossSection.Babushkin,sigdigits=5))")
    end
    #
    #   REPORT.  Run once, 22-Dec-2026: threshold = 0.66730 Ha (18.16 eV), close to the real Be^+ -> Be^2+
    #   ionization potential (18.21 eV, NIST); first point sigma_Coulomb = 1.3186e-02 a.u., sigma_Babushkin
    #   = 1.4154e-02 a.u. (7 % gauge spread -- a single-CSF frozen-core target and a modest 20 a.u. box are
    #   NOT expected to reach the sub-percent gauge agreement a fully converged calculation would); the cross
    #   section falls smoothly and monotonically over the first 10 poles, exactly as an above-threshold
    #   photoionization cross section with no nearby resonance should. No approved reference exists yet for
    #   this number; a maintainer judgement of "Last successful" is what is missing here, not a re-run.

elseif  false
    # Last visit:  25-Dec-2026
    #
    # Branch b (THE OTHER DIPOLE-ALLOWED PARTIAL WAVE): the SAME Be^+ -> Be^2+ transition, but via kappa = -2
    #   (p3/2) instead of kappa = 1 (p1/2), reaching the final symmetry (J=3/2, parity -) -- the second of the
    #   two partial waves an E1 photon can reach from a J=1/2 initial level and a J=0 target. Demonstrates
    #   that the whole pipeline generalizes to a different channel without any code change, only a different
    #   finalSymmetry/kappaList pair -- the mechanism Rmatrix.determineChannels itself exists to decide.
    grid  = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 20.0)
    nm    = Nuclear.Model(4.)

    initialMultiplet = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(), name="Be+ 1s^2 2s", grid=grid, nuclearModel=nm,
                configs=[Configuration("1s^2 2s")]); output=true)[ResultKeys.Multiplet]
    end
    initialLevel = initialMultiplet.levels[1]

    sh1s         = Subshell(1,-1)
    targetCsfs   = filter( csf -> csf.J==AngularJ64(0) && csf.parity==Basics.plus,
                            Basics.generateCsfRs( ConfigurationR(Dict(sh1s => 2), 2), [sh1s] ) )
    targetBasis  = Basis(true, 2, [sh1s], targetCsfs, Subshell[], Dict(sh1s => initialLevel.basis.orbitals[sh1s]))
    targetEnergy = Hamiltonian.setupMatrix(LevelSymmetry(AngularJ64(0), Basics.plus), targetBasis, nm, grid,
                                           AsfSettings(), InteractionStrength.XLCache())[1,1]
    targetLevel  = Level(AngularJ64(0), AngularM64(0), Basics.plus, 1, targetEnergy, 0., true, targetBasis, [1.0])

    finalSymmetry = LevelSymmetry(AngularJ64(3//2), Basics.minus)
    settings      = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings(), kappaList=[-2],
                                                       continuumEnergyCutoff=5.0, printBefore=true )
    results       = PhotoIonizationRmatrix.computeCrossSections(initialLevel, [targetLevel], finalSymmetry, nm, grid, settings)

    threshold = targetEnergy - initialLevel.energy
    println("\n  Be^+ (1s^2 2s) -> Be^2+ (1s^2) + e-(p3/2):  threshold = $threshold Ha (same target, same as branch a)")
    println("  omega [Ha]        sigma_Coulomb [a.u.]     sigma_Babushkin [a.u.]")
    for  r  in  results[1:min(8,end)]
        println("  $(round(r.photonEnergy,digits=4))            $(round(r.crossSection.Coulomb,sigdigits=5))" *
                "                 $(round(r.crossSection.Babushkin,sigdigits=5))")
    end
    #
    #   REPORT.  Run once, 22-Dec-2026: first point sigma_Coulomb = 2.6361e-02 a.u., about 2x branch a's
    #   1.3186e-02 at the SAME threshold and nearby omega -- matching the 2j+1 statistical-weight ratio
    #   between p3/2 (degeneracy 4) and p1/2 (degeneracy 2), a sensible cross-check that costs nothing extra
    #   since both branches share the same target and initial level.

elseif  false
    # Last visit:  22-Dec-2026
    #
    # Branch c (THE DENSITY-OF-STATES CAVEAT, MADE VISIBLE): the SAME branch-a case, run twice at two
    #   different continuumEnergyCutoff values (a sparser and a denser ladder), to show DIRECTLY what this
    #   module's own docstring already states in words -- the density-of-states approximation is sensitive
    #   to how finely the pole ladder samples the energy axis near the photon energy of interest, and that
    #   sensitivity is exactly the gap between this module and a true R-matrix outer-region normalization
    #   (b26.11). Compares the cross section nearest to a FIXED photon energy between the two runs.
    grid  = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 20.0)
    nm    = Nuclear.Model(4.)

    initialMultiplet = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(), name="Be+ 1s^2 2s", grid=grid, nuclearModel=nm,
                configs=[Configuration("1s^2 2s")]); output=true)[ResultKeys.Multiplet]
    end
    initialLevel = initialMultiplet.levels[1]

    sh1s         = Subshell(1,-1)
    targetCsfs   = filter( csf -> csf.J==AngularJ64(0) && csf.parity==Basics.plus,
                            Basics.generateCsfRs( ConfigurationR(Dict(sh1s => 2), 2), [sh1s] ) )
    targetBasis  = Basis(true, 2, [sh1s], targetCsfs, Subshell[], Dict(sh1s => initialLevel.basis.orbitals[sh1s]))
    targetEnergy = Hamiltonian.setupMatrix(LevelSymmetry(AngularJ64(0), Basics.plus), targetBasis, nm, grid,
                                           AsfSettings(), InteractionStrength.XLCache())[1,1]
    targetLevel  = Level(AngularJ64(0), AngularM64(0), Basics.plus, 1, targetEnergy, 0., true, targetBasis, [1.0])
    finalSymmetry = LevelSymmetry(AngularJ64(1//2), Basics.minus)

    targetOmega = 1.5
    for  cutoff  in  [2.0, 8.0]
        settingsC = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings(), kappaList=[1],
                                                       continuumEnergyCutoff=cutoff )
        resultsC  = PhotoIonizationRmatrix.computeCrossSections(initialLevel, [targetLevel], finalSymmetry, nm, grid, settingsC)
        nearest   = resultsC[ argmin([abs(r.photonEnergy - targetOmega)   for  r  in  resultsC]) ]
        println("  continuumEnergyCutoff = $cutoff Ha:  $(length(resultsC)) poles, nearest to omega = $targetOmega Ha " *
                "is omega = $(round(nearest.photonEnergy,digits=4)) Ha, sigma_Coulomb = " *
                "$(round(nearest.crossSection.Coulomb,sigdigits=5)) a.u.")
    end
    #
    #   WHAT TO LOOK FOR.  The two sigma_Coulomb values should agree reasonably well (same smooth physics,
    #   far from any resonance) while the pole COUNT and the exact omega sampled differ -- the signature of a
    #   density-of-states approximation that is converging, not of a sharp feature being resolved differently.
    #   A LARGE disagreement here would mean the ladder is too sparse for this energy, not that the physics
    #   changed.
    #
    #   REPORT.  Run once, 22-Dec-2026: continuumEnergyCutoff=2.0 Ha gave 10 poles, nearest sample omega =
    #   1.4969 Ha, sigma_Coulomb = 5.1998e-03 a.u.; continuumEnergyCutoff=8.0 Ha gave 22 poles, nearest
    #   sample omega = 1.4949 Ha, sigma_Coulomb = 5.1079e-03 a.u. -- a 1.8 % difference between a sparse and
    #   a more than twice-as-dense ladder, consistent with CONVERGING rather than resolving a feature.
end

setDefaults("print summary: close", "")
