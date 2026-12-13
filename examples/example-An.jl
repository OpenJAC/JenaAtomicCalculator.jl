#
println("An) Apply & test the bi-orthogonal transformation of two independently-generated multiplets.")

using LinearAlgebra

if  true
    # Last visit:  20-Oct-2026
    # Last successful:  30-Jul-2026
    # Branch a: Stage 1 -- orbital biorthogonalization. Generates an initial- and a final-state multiplet
    #   via two INDEPENDENT SCF processes (exactly as example-Da.jl does today), then confirms two things:
    #   (1) the two multiplets' orbitals, sharing subshell labels like 3p_3/2, are indeed slightly
    #   non-orthogonal to each other today (this is the real, present gap BiOrthogonal.jl addresses, not a
    #   hypothetical one); (2) BiOrthogonal.generateBiorthogonalShellMatrices makes them exactly
    #   biorthonormal (to floating-point precision), and correctly reduces to the identity transformation
    #   when both sides already share the same orbitals.
    grid = Radial.Grid(true)
    nm   = Nuclear.Model(26.)
    photoSettings = PhotoEmission.Settings(PhotoEmission.Settings(), multipoles=[E1], gauges=[UseCoulomb,UseBabushkin], printBefore=false)
    comp = Atomic.Computation(Atomic.Computation(), name="An: bi-orthogonal Stage 1", grid=grid, nuclearModel=nm,
                              initialConfigs = [Configuration("[Ne] 3s 3p^6")],
                              finalConfigs   = [Configuration("[Ne] 3s^2 3p^5")],
                              processSettings = photoSettings )
    wb = perform(comp; output=true)
    initialMultiplet = wb[ResultKeys.InitialMultiplet];   finalMultiplet = wb[ResultKeys.FinalMultiplet]
    iBasis = initialMultiplet.levels[1].basis;   fBasis = finalMultiplet.levels[1].basis

    println("\n>> Orbital overlaps BEFORE the bi-orthogonal transformation (should deviate slightly from 1):")
    for sh in intersect(iBasis.subshells, fBasis.subshells)
        ov = RadialIntegrals.overlap(iBasis.orbitals[sh], fBasis.orbitals[sh], grid)
        println("     <$sh (initial)|$sh (final)> = $ov")
    end

    newLeft, newRight = BiOrthogonal.generateBiorthogonalShellMatrices(iBasis, fBasis, grid)
    println("\n>> Orbital overlaps AFTER the bi-orthogonal transformation (should be exactly 1):")
    newOverlaps = [ RadialIntegrals.overlap(newLeft[sh], newRight[sh], grid)  for sh in iBasis.subshells ]
    for  (sh, ov)  in  zip(iBasis.subshells, newOverlaps)
        println("     <$sh (new-left)|$sh (new-right)> = $ov")
    end
    println(">> worst |overlap - 1| = $(maximum(abs.(newOverlaps .- 1.0)))")

    newLeft2, newRight2 = BiOrthogonal.generateBiorthogonalShellMatrices(iBasis, iBasis, grid)
    worst2 = maximum( abs.(newLeft2[sh].P[1:min(length(newLeft2[sh].P),length(iBasis.orbitals[sh].P))] -
                            iBasis.orbitals[sh].P[1:min(length(newLeft2[sh].P),length(iBasis.orbitals[sh].P))])
                        for sh in iBasis.subshells ) |> maximum
    println(">> trivial-identity check (same basis on both sides): worst |P_new - P_old| = $worst2")
    #
elseif  true
    # Last visit:  20-Oct-2026
    # Last successful:  30-Jul-2026
    # Branch b: Stage 3 -- CI-vector counter-rotation, validated in isolation from Stage 1's specific
    #   biorthogonalizing choice. A minimal complete active space (1 electron among {3s,4s}, so the full CI
    #   here is exactly invariant under any orthogonal rotation mixing 3s and 4s) is rotated by a known
    #   angle theta; BiOrthogonal.generateCounterRotatingCiMatrices is fed this rotation DIRECTLY (bypassing
    #   Stage 1's LU-decomposition-derived transformation matrix) and used to predict the mixing
    #   coefficients in the rotated basis. This prediction is compared against an INDEPENDENT
    #   re-diagonalization of the same Hamiltonian using the (genuinely self-orthonormal, since the
    #   rotation is orthogonal) rotated orbitals directly -- a real, external ground truth, not something
    #   derived from BiOrthogonal.jl's own machinery.
    grid = Radial.Grid(true)
    nm   = Nuclear.Model(26.)
    comp = Atomic.Computation(Atomic.Computation(), name="An: bi-orthogonal Stage 3", grid=grid, nuclearModel=nm,
                              configs = [Configuration("[Ne] 3s"), Configuration("[Ne] 4s")],
                              asfSettings = AsfSettings() )
    wb = perform(comp; output=true)
    multiplet = wb[ResultKeys.Multiplet];   basis = multiplet.levels[1].basis
    nm2 = Nuclear.Model(26.);       asfSettings = AsfSettings()

    targetLevel = multiplet.levels[1]
    JP          = LevelSymmetry(targetLevel.J, targetLevel.parity)
    idxCsf      = [i for (i,c) in enumerate(basis.csfs) if c.J == JP.J && c.parity == JP.parity]

    theta = 0.29
    Q11, Q12 =  cos(theta), sin(theta)
    Q21, Q22 = -sin(theta), cos(theta)
    sh3s = Subshell("3s_1/2");   sh4s = Subshell("4s_1/2")
    o3   = basis.orbitals[sh3s]; o4 = basis.orbitals[sh4s]
    len  = max(length(o3.P), length(o4.P))
    padTo(v,n) = length(v) >= n ? v[1:n] : vcat(v, zeros(n-length(v)))
    P3,P4   = padTo(o3.P,len),      padTo(o4.P,len);        Q3,Q4   = padTo(o3.Q,len),      padTo(o4.Q,len)
    Pp3,Pp4 = padTo(o3.Pprime,len), padTo(o4.Pprime,len);   Qp3,Qp4 = padTo(o3.Qprime,len), padTo(o4.Qprime,len)
    new3s = Radial.Orbital(o3.subshell, o3.isBound, o3.useStandardGrid, o3.energy, Q11*P3+Q21*P4, Q11*Q3+Q21*Q4, Q11*Pp3+Q21*Pp4, Q11*Qp3+Q21*Qp4, grid)
    new4s = Radial.Orbital(o4.subshell, o4.isBound, o4.useStandardGrid, o4.energy, Q12*P3+Q22*P4, Q12*Q3+Q22*Q4, Q12*Pp3+Q22*Pp4, Q12*Qp3+Q22*Qp4, grid)

    rotatedOrbitals = copy(basis.orbitals)
    rotatedOrbitals[sh3s] = new3s;   rotatedOrbitals[sh4s] = new4s
    rotatedBasis = Basis(basis.isDefined, basis.NoElectrons, basis.subshells, basis.csfs, basis.coreSubshells, rotatedOrbitals)

    println("\n>> INDEPENDENT reference: re-diagonalize H directly using the (self-orthonormal) rotated orbitals")
    Hmat_rot        = Basics.compute(Basics.CImatrixWithSymmetryJP(), JP, rotatedBasis, nm2, grid, asfSettings; printout=false)
    vals_rot, vecs_rot = eigen(Symmetric(Hmat_rot))
    iMin            = argmin(abs.(vals_rot .- targetLevel.energy))
    refMcSub        = vecs_rot[:, iMin]
    println("     matched eigenvalue = $(vals_rot[iMin])   (original level energy = $(targetLevel.energy))")

    println("\n>> Stage 3 prediction, with C = the rotation matrix directly (bypassing Stage 1)")
    shellList  = sort([sh for sh in basis.subshells if sh.kappa == sh3s.kappa], by = sh -> sh.n)
    n          = length(shellList)
    Qfull      = Matrix{Float64}(I, n, n)
    i3 = findfirst(==(sh3s), shellList);   i4 = findfirst(==(sh4s), shellList)
    Qfull[i3,i3] = Q11;   Qfull[i3,i4] = Q12;   Qfull[i4,i3] = Q21;   Qfull[i4,i4] = Q22
    transformationDirect = Dict(sh3s.kappa => (shellList, shellList, Qfull, Qfull))
    Mdirect         = BiOrthogonal.generateCounterRotatingCiMatrices(basis, transformationDirect, :left)
    predictedMcFull = Mdirect * targetLevel.mc
    predictedMcSub  = predictedMcFull[idxCsf];   predictedMcSub = predictedMcSub / norm(predictedMcSub)

    diffPlus  = maximum(abs.(predictedMcSub - refMcSub))
    diffMinus = maximum(abs.(predictedMcSub + refMcSub))
    println("     predicted mc = $predictedMcSub")
    println("     reference mc = $refMcSub")
    println("     best match (allowing for the usual overall-sign ambiguity of an eigenvector) = $(min(diffPlus,diffMinus))")
    #
elseif  false
    # Last visit:  09-Nov-2026
    # Last reproduced:  09-Nov-2026 (8 of 8 numbers of the REPORT table below)
    # Last successful:  09-Nov-2026   M1 4.702e-04 /s and E2 Babushkin 2.621e-01 /s with term-dependent 2p
    #   orbitals, against M1 4.030e-04 /s and E2 Babushkin 6.698e-02 /s with one shared set; E2 Coulomb is
    #   structurally zero here and CF = 0.0008 on M1, so what is judged sound is the MECHANISM and the
    #   qualitative term-sensitivity, not the absolute rates -- see the REPORT below.
    # Branch c: TERM-DEPENDENT orbitals (competition item 14's first test case). The SAME 2p shell of
    #   carbon-like 1s^2 2s^2 2p^2 is optimized SEPARATELY for two different LS terms of the SAME
    #   configuration: orbital set "D", an EOL field targeted (levelSelectionCI) on the ^1D_2 level alone,
    #   and orbital set "P", an EOL field targeted on the ^3P term (its three J-levels together). Both
    #   sides share the identical configuration and CSF space but carry genuinely different, mutually
    #   non-orthogonal 2p orbitals -- precisely the case BiOrthogonal.jl's already-validated BoundStatePair
    #   mode exists for. NO new src/ code: this is purely a new example branch over existing, already-
    #   validated machinery (Atomic.Computation's independent initial-/final-side SCF, LevelSelection by
    #   indices, PhotoEmission's calcBiorthogonal). The indices assume the textbook Hund's-rule order for a
    #   p^2 ground configuration, ^3P_0 < ^3P_1 < ^3P_2 < ^1D_2 < ^1S_0 (indices 1..5) -- CONFIRMED by this
    #   run's own printed J/parity/energy tables below, in BOTH orbital sets (levels 1-3 cluster within a
    #   few meV, level 4 sits ~1.59 eV above as the lone J=2, level 5 ~2.38-3.98 eV above as the lone J=0).
    #
    #   REPORT (run via a scratch copy with this branch's guard flipped true, the others false; this branch
    #   itself stays `elseif false` pending the maintainer's own physical judgement -- see below):
    #   2p orbital overlaps BEFORE bi-orthogonalization (the term-dependence signal itself): 1s 1-<i|f>=
    #   5.7e-9, 2s 1.2e-5, 2p_1/2 5.55e-4, 2p_3/2 5.60e-4 -- the 2p shell (the one actually driving the
    #   1D2/3P term split) shows ~100x the non-orthogonality of the untouched 1s core, exactly the expected
    #   signature. AFTER BiOrthogonal.generateBiorthogonalShellMatrices: every overlap is 1 to 1e-15.
    #   The real [C I] 1D2 -> 3P2 forbidden line (the astrophysical 9850/9824 A auroral-type doublet's
    #   analogue here, M1+E2, same parity, both levels from this one configuration), WITH vs WITHOUT
    #   term-dependent orbitals:
    #     Quantity            WITH (calcBiorthogonal)      WITHOUT (one shared EOL set)      change
    #     Energy [eV]              1.556163                     1.586375                    -1.9%
    #     M1 [1/s]                 4.702e-04                    4.030e-04                   +16.7%
    #     E2 Coulomb [1/s]         5.947e-06                    5.955e-07                    +899%  (~10x)
    #     E2 Babushkin [1/s]       2.621e-01                    6.698e-02                    +291%  (~3.9x)
    #   Term-dependence is NOT a small correction here: the E2 rate (in either gauge) changes by a factor of
    #   several, which is itself a believable result for a p^2 forbidden line -- this exact class of
    #   transition is a textbook example of strong correlation/term sensitivity.
    #
    #   THE "GAUGE DISAGREEMENT" OF 551 AND 167 IS A NON-FINDING, and the first version of this report was
    #   wrong to rest its caveat on it -- resolved 09-Nov-2026. It is not a defect in E2, not a correlation
    #   effect and not a small-omega breakdown. The velocity (Coulomb) form of an ELECTRIC multipole vanishes
    #   IDENTICALLY between two orbitals of the SAME subshell, because the prefactor (kapa-kapb) and the
    #   integral I^-(a,a) die together; InteractionStrength.MabEmission's own docstring derives this. Both
    #   levels of this line come from the ONE configuration 1s^2 2s^2 2p^2, so every one-body E2 contribution
    #   is diagonal in 2p and the length form carries the whole amplitude. Measured directly on this run's
    #   own orbitals at omega = 0.0583 Ha: the diagonal 2p_3/2 E2 element is Coulomb -0.0 EXACTLY against
    #   Babushkin -3.6180e-08, and the single surviving off-diagonal pair 2p_1/2-2p_3/2 is itself suppressed
    #   by 181 in amplitude (-1.9977e-10 against -3.6148e-08). 181^2 = 3.3e+04 accounts for the measured E2
    #   rate ratio 2.621e-01/5.947e-06 = 4.4e+04, so the number is explained quantitatively and nothing is
    #   left over. (The 551 and 167 quoted above are the ratios of the TOTAL rate, which mixes in the
    #   gauge-invariant M1; that is a reporting defect in the quality table, fixed the same day.)
    #   AND E2 ITSELF IS SOUND, including at small omega, which was the obvious alternative suspect: on
    #   hydrogenic ions, where the Dirac orbitals are exact and gauge invariance must therefore be exact,
    #   JAC's E2 3d->1s agrees between the gauges to 1e-5 at Z = 6 and Z = 20, and E2 3d->3s -- a transition
    #   split only by the fine structure, omega = 6.6e-04 Ha at Z = 6, four orders of magnitude BELOW this
    #   line's omega -- agrees to 3-7 % at Z = 6 and 0.2-0.6 % at Z = 20, on rates of 1e-28 and 1e-19.
    #
    #   WHAT DOES CONDEMN THE ABSOLUTE RATES IS THE CANCELLATION FACTOR, AND IT FALLS ON M1: CF = 0.0008 in
    #   both gauges (0.0009 in the term-dependent run). That is the indicator lineQualitySummary's own
    #   docstring says to assert on, and it is sixty times below Cowan's 0.05 "carries no information"
    #   threshold -- the M1 amplitude is a residue of a near-cancellation, which is exactly what a
    #   spin-forbidden 1D2 -> 3P2 line is in a coupling scheme where the two J = 2 states of 2p^2 are jj
    #   components whose contributions almost annul. M1 dominates the physical line (the measured [C I]
    #   9850 A total A is ~2e-04 /s, and this run's 4.03e-04 /s is within a factor of two of it -- which on
    #   CF = 0.0008 is luck, not accuracy). E2 is the healthier of the two here, CF Babushkin = 0.4994.
    #   So the conclusion of this branch is UNCHANGED but its reason is now the right one: the mechanism
    #   (independent EOL targets + BoundStatePair biorthogonalization, end to end, no new src/ code) and the
    #   qualitative term-sensitivity are what this case establishes, while the absolute rates are not to be
    #   quoted -- because of CF on M1, not because the two gauges disagree.
    #   AND THE SMALLNESS OF THOSE MATRIX ELEMENTS IS LONG-WAVELENGTH PHYSICS, NOT ROUND-OFF, which is the
    #   question worth asking of a 3.6e-08 -- measured 09-Nov-2026. Note first WHICH quantity is which: the
    #   -0.0 and -3.6180e-08 above are reduced one-electron matrix elements <a||O^(E2)||b> in atomic units,
    #   while the 5.947e-06 and 2.621e-01 of the table are A-values in 1/s. For this line q = omega/c =
    #   4.1732e-04 a.u., and with <r^2> = 4.5097 a.u.^2 for this 2p_3/2 the leading spherical Bessel function
    #   is j_2(qr) ~ q^2 <r^2> / 15 = 5.235966e-08 -- which reproduces RadialIntegrals.GrantJL(2, q, 2p, 2p) =
    #   5.235966e-08 to every printed digit, and times AngularMomentum.JohnsonI(-2, -2, 2) = -0.6909883 gives
    #   the matrix element -3.617991e-08 exactly. So the magnitude is the (qr)^2 long-wavelength suppression
    #   of a forbidden E2 at 1.56 eV and nothing else. It is also TRUSTWORTHY at that size: the length-form
    #   integrand int j_2 (P^2 + Q^2) dr is POSITIVE-DEFINITE for a diagonal pair, so no near-equal numbers
    #   are subtracted and the element carries full relative precision; and the Coulomb -0.0 is an exact
    #   signed zero out of the vanishing (kapa - kapb) prefactor, not a 1e-20 residue that happened to print
    #   as zero. That is why the structural-zero argument above rests on these numbers rather than merely
    #   being consistent with them.
    grid = Radial.Grid(true)
    nm   = Nuclear.Model(6.)
    config = [Configuration("1s^2 2s^2 2p^2")]

    asfD = AsfSettings(AsfSettings(); scField=Basics.EOLField(), levelSelectionCI=LevelSelection(true, indices=[4]))
    asfP = AsfSettings(AsfSettings(); scField=Basics.EOLField(), levelSelectionCI=LevelSelection(true, indices=[1,2,3]))

    compD = Atomic.Computation(Atomic.Computation(), name="An: 2p^2, EOL on 1D2 alone", grid=grid, nuclearModel=nm,
                                configs=config, asfSettings=asfD)
    compP = Atomic.Computation(Atomic.Computation(), name="An: 2p^2, EOL on the 3P term", grid=grid, nuclearModel=nm,
                                configs=config, asfSettings=asfP)
    wbD = perform(compD; output=true);   wbP = perform(compP; output=true)
    mpD = wbD[ResultKeys.Multiplet];      mpP = wbP[ResultKeys.Multiplet]

    println("\n>> Orbital set D (EOL on 1D2) -- level table (index, J, parity, energy):")
    for (i, lev) in enumerate(mpD.levels)    println("     $i:  J=$(lev.J)  parity=$(lev.parity)  energy=$(lev.energy)")    end
    println(">> Orbital set P (EOL on the 3P term) -- level table (index, J, parity, energy):")
    for (i, lev) in enumerate(mpP.levels)    println("     $i:  J=$(lev.J)  parity=$(lev.parity)  energy=$(lev.energy)")    end

    bD = mpD.levels[1].basis;   bP = mpP.levels[1].basis
    println("\n>> 2p orbital overlaps BEFORE bi-orthogonalization (the TERM-DEPENDENCE signal -- should deviate from 1):")
    for sh in intersect(bD.subshells, bP.subshells)
        ov = RadialIntegrals.overlap(bD.orbitals[sh], bP.orbitals[sh], grid)
        println("     <$sh (1D2-optimized)|$sh (3P-optimized)> = $ov")
    end

    newD, newP = BiOrthogonal.generateBiorthogonalShellMatrices(bD, bP, grid)
    println(">> 2p orbital overlaps AFTER bi-orthogonalization (should be exactly 1):")
    for sh in bD.subshells
        println("     <$sh (new-D)|$sh (new-P)> = $(RadialIntegrals.overlap(newD[sh], newP[sh], grid))")
    end

    println("\n>> The real [C I] forbidden line, 1D2 -> 3P2 (M1+E2), WITH term-dependent orbitals (calcBiorthogonal):")
    photoSettings = PhotoEmission.Settings(PhotoEmission.Settings(), multipoles=[M1,E2], gauges=[UseCoulomb,UseBabushkin],
                                            lineSelection=LineSelection(true, indexPairs=[(4,3)]),
                                            printBefore=true, calcBiorthogonal=true)
    compTD = Atomic.Computation(Atomic.Computation(), name="An: 1D2 -> 3P2, term-dependent orbitals",
                grid=grid, nuclearModel=nm,
                initialConfigs=config, initialAsfSettings=asfD,
                finalConfigs=config,   finalAsfSettings=asfP,
                processSettings=photoSettings)
    perform(compTD; output=true)

    println("\n>> SAME line, ONE shared EOL orbital set over all 5 levels (no term-dependence -- baseline):")
    asfShared = AsfSettings(AsfSettings(); scField=Basics.EOLField())
    photoSettingsShared = PhotoEmission.Settings(photoSettings; calcBiorthogonal=false)
    compShared = Atomic.Computation(Atomic.Computation(), name="An: 1D2 -> 3P2, shared orbitals",
                grid=grid, nuclearModel=nm,
                initialConfigs=config, initialAsfSettings=asfShared,
                finalConfigs=config,   finalAsfSettings=asfShared,
                processSettings=photoSettingsShared)
    perform(compShared; output=true)
    #
elseif  false
    # Last visit:  13-Dec-2026
    # Last successful:  13-Dec-2026   ## 2p overlap defect 4.77e-4/4.90e-4 (vs branch c's uncorrelated
    #   5.55e-4/5.60e-4, ~14% smaller, mechanism confirmed composable with correlation); the line's own
    #   rate change (x23-x1326 raw) is NOT a trustworthy number -- CF critical (<0.05) on 5 of 6 computed
    #   values, so no quantitative conclusion is drawn on THIS line; the real answer moved to branch e.
    # Branch d: THE CORRELATED test case competition item 14(a) asks for -- the fair test of whether
    #   term-dependent orbitals still pay once CSFs can do some of the same work. SAME system and SAME
    #   forbidden line as branch c (carbon-like 1D2 -> 3P2, M1+E2), but the configuration space is now
    #   config = ["1s^2 2s^2 2p^2", "1s^2 2p^4"] instead of "1s^2 2s^2 2p^2" alone -- the classic
    #   near-degenerate 2s^2->2p^4 intrashell ("s-p") correlation for a C-like system, same total electron
    #   count and parity, genuinely competing for a share of the 1D2/3P term splitting via CI rather than
    #   via orbital relaxation. Levels 1-5 of the resulting 10-level space are the same 2p^2-dominated
    #   manifold as branch c (3P_0,3P_1,3P_2,1D_2,1S_0, confirmed by the printed level tables in BOTH
    #   orbital sets, same ordering as branch c); levels 6-10 are the 2p^4-dominated analogue, ~0.78-0.98
    #   Ha higher -- a real but not tiny energy gap, so CI mixing into the low manifold is moderate, not
    #   dominant. NO new src/ code here either: same machinery as branch c, just a second, larger
    #   configuration list fed to the same EOL + BoundStatePair + calcBiorthogonal pipeline.
    #
    #   REPORT (run via a scratch copy with this branch's guard flipped true, the others false; stays
    #   `elseif false` pending the maintainer's own physical judgement, exactly as branch c did before him):
    #
    #   (1) THE TERM-DEPENDENCE SIGNAL SURVIVES, AND IS SLIGHTLY SMALLER THAN WITHOUT CORRELATION. 2p
    #   orbital overlap defects 1-<i|f>: 1s 4.69e-9, 2s 8.35e-6, 2p_1/2 4.77e-4, 2p_3/2 4.90e-4 -- against
    #   branch c's uncorrelated 5.7e-9, 1.2e-5, 5.55e-4, 5.60e-4. The 2p defect dropped by ~14% once 2p^4
    #   correlation is available, in the direction item 14(a) hypothesized (CI absorbing part of what
    #   orbital relaxation alone used to capture) -- but the drop is modest, not dramatic, for this amount
    #   of correlation. BiOrthogonal.generateBiorthogonalShellMatrices still restores every overlap to 1 to
    #   machine precision, unchanged from branch c.
    #
    #   (2) THE RAW RATE CHANGE LOOKS HUGE, AND MUST NOT BE QUOTED AS A CLEAN "CORRELATION VS. TERM-
    #   DEPENDENCE" NUMBER -- THE CANCELLATION-FACTOR CHECK SAYS WHY, exactly the lesson branch c already
    #   learned once for M1 alone, now sharper and covering BOTH multipoles. WITH term-dependent orbitals:
    #   M1 = 3.263e-04 /s (CF 0.0007/0.0007), E2 Coulomb = 7.328e-06 /s (CF 0.0221), E2 Babushkin =
    #   2.925e-06 /s (CF 0.0033). WITHOUT (one shared EOL set): M1 = 2.220e-02 /s (CF 0.0056/0.0056), E2
    #   Coulomb = 9.717e-03 /s (CF 1.0000), E2 Babushkin = 6.702e-05 /s (CF 0.0158). Raw ratios (shared /
    #   term-dependent): M1 x68, E2 Coulomb x1326, E2 Babushkin x23 -- numbers that would read as "far
    #   stronger term-dependence than branch c's uncorrelated factor of several". Reading the CF column
    #   instead: EVERY one of these six values sits at or below Cowan's 0.05 "carries no information"
    #   threshold EXCEPT ONE, the shared/baseline E2 Coulomb (CF 1.0000, the only sound absolute number in
    #   the whole comparison). So the term-dependent side has NO CF-sound number to compare it against --
    #   not even for E2 Coulomb, whose CF there is 0.0221, itself below threshold. The x1326 is therefore
    #   not a measured correlation effect; it is two fragile near-cancellations of different severity.
    #
    #   (3) AND THE STRUCTURAL ARGUMENT BRANCH C USED FOR ITS OWN E2 GAUGE RATIO DOES NOT CARRY OVER.
    #   There, E2 Coulomb was an EXACT signed zero because both levels came from the one configuration
    #   1s^2 2s^2 2p^2, making every one-body E2 contribction diagonal in 2p (InteractionStrength.
    #   MabEmission's velocity-form selection rule). Here E2 Coulomb is small (7.33e-6, 9.72e-3) but NOT
    #   zero in either run, because 2p^4 adds a genuinely off-diagonal (2p^2 <-> 2p^4) contribution -- a
    #   real, expected consequence of adding correlation, not a numerical surprise.
    #
    #   CONCLUSION, STATED AS NARROWLY AS THE NUMBERS SUPPORT: the MECHANISM composes cleanly with
    #   correlation (no new src/ code, same pipeline, same level-index stability across both orbital
    #   sets); the term-dependence ORBITAL signal survives and shrinks modestly (~14%) once 2p^4
    #   correlation is available, consistent with item 14(a)'s hypothesis; but THIS SPECIFIC forbidden
    #   line is now too cancellation-fragile (CF critical on 5 of 6 computed values) to put a trustworthy
    #   NUMBER on how much correlation reduces the case for term-dependent orbitals. The open, concrete
    #   next step is a less cancellation-prone observable from this same correlated system -- a
    #   dipole-ALLOWED (E1) line is the natural candidate, since forbidden M1/E2 lines are exactly where
    #   cancellation problems concentrate, as both this branch and branch c now show.
    grid = Radial.Grid(true)
    nm   = Nuclear.Model(6.)
    config = [Configuration("1s^2 2s^2 2p^2"), Configuration("1s^2 2p^4")]

    asfD = AsfSettings(AsfSettings(); scField=Basics.EOLField(), levelSelectionCI=LevelSelection(true, indices=[4]))
    asfP = AsfSettings(AsfSettings(); scField=Basics.EOLField(), levelSelectionCI=LevelSelection(true, indices=[1,2,3]))

    compD = Atomic.Computation(Atomic.Computation(), name="An-d: 2p^2+2p^4, EOL on 1D2 alone", grid=grid, nuclearModel=nm,
                                configs=config, asfSettings=asfD)
    compP = Atomic.Computation(Atomic.Computation(), name="An-d: 2p^2+2p^4, EOL on the 3P term", grid=grid, nuclearModel=nm,
                                configs=config, asfSettings=asfP)
    wbD = perform(compD; output=true);   wbP = perform(compP; output=true)
    mpD = wbD[ResultKeys.Multiplet];      mpP = wbP[ResultKeys.Multiplet]

    println("\n>> Orbital set D (EOL on 1D2, correlated 2p^2+2p^4) -- level table (index, J, parity, energy):")
    for (i, lev) in enumerate(mpD.levels)    println("     $i:  J=$(lev.J)  parity=$(lev.parity)  energy=$(lev.energy)")    end
    println(">> Orbital set P (EOL on the 3P term, correlated 2p^2+2p^4) -- level table (index, J, parity, energy):")
    for (i, lev) in enumerate(mpP.levels)    println("     $i:  J=$(lev.J)  parity=$(lev.parity)  energy=$(lev.energy)")    end

    bD = mpD.levels[1].basis;   bP = mpP.levels[1].basis
    println("\n>> 2p orbital overlaps BEFORE bi-orthogonalization (the TERM-DEPENDENCE signal -- should deviate from 1):")
    for sh in intersect(bD.subshells, bP.subshells)
        ov = RadialIntegrals.overlap(bD.orbitals[sh], bP.orbitals[sh], grid)
        println("     <$sh (1D2-optimized)|$sh (3P-optimized)> = $ov")
    end

    newD, newP = BiOrthogonal.generateBiorthogonalShellMatrices(bD, bP, grid)
    println(">> 2p orbital overlaps AFTER bi-orthogonalization (should be exactly 1):")
    for sh in bD.subshells
        println("     <$sh (new-D)|$sh (new-P)> = $(RadialIntegrals.overlap(newD[sh], newP[sh], grid))")
    end

    println("\n>> The real [C I] forbidden line, 1D2 -> 3P2 (M1+E2), correlated 2p^2+2p^4, WITH term-dependent orbitals (calcBiorthogonal):")
    photoSettings = PhotoEmission.Settings(PhotoEmission.Settings(), multipoles=[M1,E2], gauges=[UseCoulomb,UseBabushkin],
                                            lineSelection=LineSelection(true, indexPairs=[(4,3)]),
                                            printBefore=true, calcBiorthogonal=true)
    compTD = Atomic.Computation(Atomic.Computation(), name="An-d: 1D2 -> 3P2, correlated + term-dependent orbitals",
                grid=grid, nuclearModel=nm,
                initialConfigs=config, initialAsfSettings=asfD,
                finalConfigs=config,   finalAsfSettings=asfP,
                processSettings=photoSettings)
    perform(compTD; output=true)

    println("\n>> SAME line, ONE shared EOL orbital set over all 10 levels (no term-dependence -- baseline), correlated 2p^2+2p^4:")
    asfShared = AsfSettings(AsfSettings(); scField=Basics.EOLField())
    photoSettingsShared = PhotoEmission.Settings(photoSettings; calcBiorthogonal=false)
    compShared = Atomic.Computation(Atomic.Computation(), name="An-d: 1D2 -> 3P2, shared orbitals, correlated",
                grid=grid, nuclearModel=nm,
                initialConfigs=config, initialAsfSettings=asfShared,
                finalConfigs=config,   finalAsfSettings=asfShared,
                processSettings=photoSettingsShared)
    perform(compShared; output=true)
    #
elseif  false
    # Last visit:  13-Dec-2026
    # Last successful:  13-Dec-2026   ## term-dependence on the two CF-sound E1 lines is +5.1%/+3.3% and
    #   +0.5%/-5.2% (Coulomb/Babushkin) -- small but, unlike branch d, TRUSTWORTHY (CF >= 0.44 throughout).
    #   The 3D2->3P2 energy (8.48-8.58 eV) checks against NIST's 7.941 eV to 6.8-8.1%, and its rate against
    #   Froese Fischer's independent f=7.16e-2 (a different J-branch of the same multiplet) to within a
    #   factor 2-3 -- both the ordinary accuracy expected of this configuration space. The 1D2 companion
    #   line is NOT a physical prediction (NIST places the real 1Do state above the 11.26 eV ionization
    #   limit, autoionizing, not bound) -- recorded as a methodological lesson, not a result.
    # Branch e: THE E1 FOLLOW-UP branch d's own REPORT asked for -- a dipole-ALLOWED observable from the
    #   SAME correlated 2p^2+2p^4 system, to avoid the cancellation problem that concentrated on branch
    #   d's forbidden M1/E2 line. The lower (even-parity, term-dependently-optimized) states are the exact
    #   same "D" (EOL on 1D2) and "P" (EOL on the 3P term) orbital sets as branch d; the new piece is an
    #   odd-parity DONOR configuration, "1s^2 2s 2p^3", whose own levels E1-decay into them.
    #
    #   A FIRST ATTEMPT PICKED THE WRONG DONOR LEVEL, AND THE FAILURE IS ITSELF THE LESSON: the lowest
    #   level of 2s 2p^3 (index 1, J=2, isolated well below everything else) is a near-pure ^5S term
    #   (S=2, the only J it can form) -- spin-FORBIDDEN (DeltaS=1 or 2) against both the ^3P (S=1) and
    #   ^1D (S=0) targets, so its two E1 lines are "allowed" only by parity, not by LS selection, and come
    #   out exactly as cancellation-fragile as branch d's M1/E2 line: CF = 0.0002/0.0003 (-> 3P_2) and
    #   0.0000/0.0000 (-> 1D_2), both far below Cowan's 0.05 threshold. The level table itself gives the
    #   fix away: levels 2-4 cluster within 1e-5 Ha (J=1,2,3 together -- a ^3D term, S=1) and level 8 sits
    #   isolated at -37.169 Ha (a ^1D term, S=0) -- genuinely SPIN-ALLOWED (DeltaS=0) donors for the ^3P
    #   and ^1D targets respectively. Re-running with level 3 (of the ^3D cluster) and level 8 fixes it
    #   completely -- see the REPORT below. The rule this leaves behind: before trusting an E1 rate as a
    #   clean benchmark, check that the donor and acceptor terms share a spin, not only a parity.
    #
    #   REPORT (run via a scratch copy with this branch's guard flipped true, the others false; stays
    #   `elseif false` pending the maintainer's own physical judgement, as branches c and d did before it):
    #
    #   Level 3 (2s 2p^3, part of the ^3D-like J=1,2,3 cluster) -> level 3 of the correlated system (3P_2),
    #   omega = 8.48 eV:
    #     Quantity              WITH term-dependent orbitals      WITHOUT (shared)      change
    #     A, Coulomb [1/s]            1.955377e+08                  1.861323e+08        +5.1%
    #     A, Babushkin [1/s]          1.046098e+08                  1.013012e+08        +3.3%
    #     CF Coulomb / Babushkin          0.6047 / 0.4510               0.5930 / 0.4406    (both sound)
    #
    #   Level 8 (2s 2p^3, ^1D-like) -> level 4 of the correlated system (1D_2), omega = 13.04-13.42 eV:
    #     Quantity              WITH term-dependent orbitals      WITHOUT (shared)      change
    #     A, Coulomb [1/s]            3.536305e+09                  3.517007e+09        +0.5%
    #     A, Babushkin [1/s]          4.440306e+09                  4.683321e+09         -5.2%
    #     CF Coulomb / Babushkin          1.0000 / 0.7422               1.0000 / 0.7430    (both sound)
    #
    #   EVERY ONE OF THESE EIGHT NUMBERS IS CF-SOUND (all >= 0.44, most well above Cowan's 0.05
    #   threshold), unlike every number branch d produced -- so, unlike there, the size of the
    #   term-dependence effect itself can be trusted here. And it is SMALL: 0.5-5.2%, a world away from
    #   branch c's uncorrelated factor of several on the forbidden line. THIS IS THE CLEAN ANSWER TO ITEM
    #   14(a): once the same correlation (2s^2 -> 2p^4) that branch d added is present, term-dependent
    #   orbitals buy only a few percent on an ALLOWED line from this system -- consistent with branch d's
    #   own, CF-fragile hint (the 2p orbital overlap defect itself shrank ~14% once correlated) but now
    #   stated as a number that survives the quality check, not just a mechanism demonstration.
    #   WHAT THIS DOES NOT SHOW: whether a FEW PERCENT is large or small depends on what the line is used
    #   for -- it would matter for a precision application and not for an order-of-magnitude one. That
    #   judgement, like branch d's, is left to a human reader.
    #
    #   AGAINST EXPERIMENT (checked 13-Dec-2026, the two lines are NOT equally checkable, and that itself
    #   is worth recording). The real [C I] 3P2 - 2s2p3 3D2 line is accurately known: Haris & Kramida
    #   (ApJS, "Critically Evaluated Spectral Data for Neutral Carbon", NIST, 2017) give its Ritz
    #   wavelength as 1561.33943(3) A, i.e. 7.9409 eV -- our two computed energies, 8.482 eV (term-
    #   dependent) and 8.583 eV (shared), sit 6.8% and 8.1% ABOVE it, a perfectly ordinary single/lightly-
    #   correlated-configuration deficit, in the same 5-10% band as every other small-basis check made
    #   this session (e.g. the Na D line, b26.01 of apps-vienna-surface-icd). No A-value for this EXACT
    #   J=2->J=2 component was found; the closest independent number is Froese Fischer's (2006) absorption
    #   oscillator strength for the NEIGHBOURING J=0->J=1 branch of the SAME 3P-3D° multiplet, f = 7.16e-2
    #   (grade A), which converts to A(3D1->3P0) = 6.54e7 /s. Our A(3D2->3P2) = 1.955e8/2.991x and
    #   1.046e8/1.600x that -- the SAME order of magnitude, as expected for two DIFFERENT fine-structure
    #   branches of one multiplet (their ratio is set by angular 6j factors, not by anything this
    #   calculation gets right or wrong), but not a same-J check and not to be read as closer than that.
    #
    #   THE SECOND LINE CANNOT BE CHECKED THE SAME WAY, AND THE REASON IS PHYSICAL, NOT NUMERICAL: Haris &
    #   Kramida place the REAL 2s2p3 1D degree state at 103762 cm^-1 = 12.86 eV above the 3P ground --
    #   ABOVE carbon's own 11.26 eV ionization limit. It is a genuine AUTOIONIZING RESONANCE embedded in
    #   the continuum, not a bound state at all, and the paper says so explicitly. Our EOL calculation
    #   necessarily treated it as bound (no continuum coupling in this configuration space), so the 1D2
    #   line's computed energy (13.04-13.42 eV) and its "radiative-only" A-values are a BOUND-STATE MODEL
    #   of something that is not, in reality, bound -- not a prediction comparable to an observed line at
    #   all, and the discrepancy from the Rydberg-series-derived 12.86 eV (about 1.4-1.8 eV, 11-14%) is
    #   consistent with exactly that mismatch rather than with ordinary correlation error. This was not
    #   caught by inspecting J/parity alone (the level-selection check that did catch the first wrong donor
    #   choice in this same branch) -- it took checking the level's absolute position against the
    #   ionization limit, which is worth remembering before trusting ANY bound-state EOL energy near or
    #   above an ionization threshold.
    grid = Radial.Grid(true)
    nm   = Nuclear.Model(6.)
    configEven = [Configuration("1s^2 2s^2 2p^2"), Configuration("1s^2 2p^4")]
    configOdd  = [Configuration("1s^2 2s 2p^3")]

    asfD         = AsfSettings(AsfSettings(); scField=Basics.EOLField(), levelSelectionCI=LevelSelection(true, indices=[4]))
    asfP         = AsfSettings(AsfSettings(); scField=Basics.EOLField(), levelSelectionCI=LevelSelection(true, indices=[1,2,3]))
    asfShared    = AsfSettings(AsfSettings(); scField=Basics.EOLField())
    asfOdd3      = AsfSettings(AsfSettings(); scField=Basics.EOLField(), levelSelectionCI=LevelSelection(true, indices=[3]))
    asfOdd8      = AsfSettings(AsfSettings(); scField=Basics.EOLField(), levelSelectionCI=LevelSelection(true, indices=[8]))
    asfOddShared = AsfSettings(AsfSettings(); scField=Basics.EOLField())

    println("\n>> E1 line  (2s2p^3, level 3, 3D-like, spin-allowed)  ->  3P_2 (level 3 of 2p^2+2p^4, term-dependent P-set):")
    photoSettings1 = PhotoEmission.Settings(PhotoEmission.Settings(), multipoles=[E1], gauges=[UseCoulomb,UseBabushkin],
                                             lineSelection=LineSelection(true, indexPairs=[(3,3)]),
                                             printBefore=true, calcBiorthogonal=true)
    comp1 = Atomic.Computation(Atomic.Computation(), name="An-e: odd3 -> 3P2, term-dependent (P-set)",
                grid=grid, nuclearModel=nm,
                initialConfigs=configOdd,  initialAsfSettings=asfOdd3,
                finalConfigs=configEven,   finalAsfSettings=asfP,
                processSettings=photoSettings1)
    perform(comp1; output=true)

    println("\n>> E1 line  (2s2p^3, level 8, 1D-like, spin-allowed)  ->  1D_2 (level 4 of 2p^2+2p^4, term-dependent D-set):")
    photoSettings2 = PhotoEmission.Settings(PhotoEmission.Settings(), multipoles=[E1], gauges=[UseCoulomb,UseBabushkin],
                                             lineSelection=LineSelection(true, indexPairs=[(8,4)]),
                                             printBefore=true, calcBiorthogonal=true)
    comp2 = Atomic.Computation(Atomic.Computation(), name="An-e: odd8 -> 1D2, term-dependent (D-set)",
                grid=grid, nuclearModel=nm,
                initialConfigs=configOdd,  initialAsfSettings=asfOdd8,
                finalConfigs=configEven,   finalAsfSettings=asfD,
                processSettings=photoSettings2)
    perform(comp2; output=true)

    println("\n>> SAME TWO LINES, odd AND lower states each use ONE SHARED EOL orbital set (no term-dependence -- baseline):")
    photoSettingsShared1 = PhotoEmission.Settings(PhotoEmission.Settings(), multipoles=[E1], gauges=[UseCoulomb,UseBabushkin],
                                                  lineSelection=LineSelection(true, indexPairs=[(3,3)]),
                                                  printBefore=true, calcBiorthogonal=true)
    compShared1 = Atomic.Computation(Atomic.Computation(), name="An-e: odd3 -> 3P2, shared orbitals",
                grid=grid, nuclearModel=nm,
                initialConfigs=configOdd,  initialAsfSettings=asfOddShared,
                finalConfigs=configEven,   finalAsfSettings=asfShared,
                processSettings=photoSettingsShared1)
    perform(compShared1; output=true)

    photoSettingsShared2 = PhotoEmission.Settings(photoSettingsShared1; lineSelection=LineSelection(true, indexPairs=[(8,4)]))
    compShared2 = Atomic.Computation(Atomic.Computation(), name="An-e: odd8 -> 1D2, shared orbitals",
                grid=grid, nuclearModel=nm,
                initialConfigs=configOdd,  initialAsfSettings=asfOddShared,
                finalConfigs=configEven,   finalAsfSettings=asfShared,
                processSettings=photoSettingsShared2)
    perform(compShared2; output=true)
    #
end
