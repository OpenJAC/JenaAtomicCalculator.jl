# THE RATIP2013 ANGULAR-COEFFICIENT ROUTE WAS RETIRED HERE ON 30-Aug-2026.
# Three Basics.compute methods stood at the top of this file -- for AngularCoeffsEeRatip2013,
# AngularCoeffs1pRatip2013 and AngularCoeffs1pGrasp92 -- and all three called into the module
# AngularCoefficients-Ratip2013, a Julia wrapper around the old Fortran implementation. That module's
# source was already ABSENT from src/ and its include already commented out of JenaAtomicCalculator.jl,
# so each of them raised UndefVarError if it was ever reached. Nothing reached them: every call site in
# src/ sat behind Defaults.saRatip(), which was hardcoded false. The Julia route -- SpinAngular and
# SpinAngularGaigalas -- is what the package actually uses.


"""
`Basics.compute(::CImatrixWithSymmetryJP, JP::LevelSymmetry, basis::Basis, nuclearModel::Nuclear.Model, grid::Radial.Grid,`
                settings::AsfSettings; printout::Bool=true)
    ... to compute the CI matrix for a given J^P symmetry block of basis and by making use of the nuclear model and the grid;
        a matrix::Array{Float64,2} is returned.
"""
function Basics.compute(::CImatrixWithSymmetryJP, JP::LevelSymmetry, basis::Basis, nuclearModel::Nuclear.Model, grid::Radial.Grid,
                        settings::AsfSettings; printout::Bool=true)

    # Determine the dimension of the CI matrix and the indices of the CSF with J^P symmetry in the basis
    idx_csf = Int64[]
    for  idx = 1:length(basis.csfs)
        if  basis.csfs[idx].J == JP.J   &&   basis.csfs[idx].parity == JP.parity    push!(idx_csf, idx)    end
    end
    n = length(idx_csf)
    if printout    print("Compute CI matrix of dimension $n x $n for the symmetry $(string(JP.J))^$(string(JP.parity)) ...")    end

    # Generate an effective nuclear charge Z(r) on the given grid
    potential = Nuclear.nuclearPotential(nuclearModel, grid)
    if  settings.qedModel in [QedPetersburg(), QedSydney()]    
        meanPot = potential
    end   

    matrix = zeros(Float64, n, n)
    # One radial-integral cache for this matrix, created here and gone when the function returns; see
    # InteractionStrength.XLCache for why owning it beats the module global this replaced (15-Aug-2026).
    xlCache = InteractionStrength.XLCache()
    for  r = 1:n
        for  s = 1:n
            if  settings.eeInteractionCI == DiagonalCoulomb()  &&  r != s    continue    end
            # Calculate the spin-angular coefficients
            if  Defaults.saGG()
                subshellList = basis.subshells
                opa  = SpinAngular.OneParticleOperator(0, plus)
                waG1 = SpinAngular.computeCoefficients(opa, basis.csfs[idx_csf[r]], basis.csfs[idx_csf[s]], subshellList) 
                opa  = SpinAngular.TwoParticleOperator(0, plus)
                waG2 = SpinAngular.computeCoefficients(opa, basis.csfs[idx_csf[r]], basis.csfs[idx_csf[s]], subshellList)
                wa   = [waG1, waG2]
            end
            me = 0.
            for  coeff in wa[1]
                me = me + coeff.T * RadialIntegrals.GrantIab(basis.orbitals[coeff.a], basis.orbitals[coeff.b], grid, potential)
                if  settings.qedModel != NoneQed()
                    # same scalar one-particle coefficient coeff.T as the GrantIab line above
                    me = me + coeff.T * InteractionStrengthQED.qedLocal(basis.orbitals[coeff.a], basis.orbitals[coeff.b], nuclearModel,
                                                                settings.qedModel, meanPot, grid)
                end
            end

            for  coeff in wa[2]
                if  typeof(settings.eeInteractionCI) in [DiagonalCoulomb, CoulombInteraction, CoulombBreit, CoulombGaunt]
                    me = me + coeff.V * InteractionStrength.XL_Coulomb(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                    basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid, xlCache)
                # The two disabled branches below are the REFERENCE CROSS-CHECK for the optimized Coulomb strength: flip a false to true to
                # compare XL_Coulomb against the literal, unoptimized XL_CoulombReference, or to run the whole CI on the reference version.
                # The matching pair for Breit was removed on 13-Aug-2026: it called XL_Breit_WO, which HAS NEVER EXISTED, so that half of
                # the check could not have run at all.
                elseif  false
                    xl1 = InteractionStrength.XL_Coulomb(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                            basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid)
                    xl2 = InteractionStrength.XL_CoulombReference(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                                basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid)
                    if abs(xl1 - xl2) > 1.0e-12  println("XL_Coulomb differ: $xl1   $xl2")      end
                elseif  false 
                    me = me + coeff.V * InteractionStrength.XL_CoulombReference(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                    basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid)   
                end
                                                                                        
                if      typeof(settings.eeInteractionCI) in [BreitInteraction, CoulombBreit, CoulombGaunt]
                    me = me + coeff.V * InteractionStrength.XL_Breit(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid,
                                                                                settings.eeInteractionCI, xlCache)     
                end
            end
            matrix[r,s] = me
        end
    end 
    if printout    println("   ... done.")    end

    return( matrix )
end


"""
`Basics.compute(JP::LevelSymmetry, basis::Basis, nuclearModel::Nuclear.Model, grid::Radial.Grid,
                settings::AsfSettings, plasmaModel::Basics.AbstractPlasmaModel; printout::Bool=true)`  
    ... to compute the CI matrix for a given J^P symmetry block of basis and by making use of the nuclear model and the grid; 
        a matrix::Array{Float64,2} is returned.
"""
function Basics.compute(JP::LevelSymmetry, basis::Basis, nuclearModel::Nuclear.Model, grid::Radial.Grid,
                        settings::AsfSettings, plasmaModel::Basics.AbstractPlasmaModel; printout::Bool=true)    

    # Determine the dimension of the CI matrix and the indices of the CSF with J^P symmetry in the basis
    idx_csf = Int64[]
    for  idx = 1:length(basis.csfs)
        if  basis.csfs[idx].J == JP.J   &&   basis.csfs[idx].parity == JP.parity    push!(idx_csf, idx)    end
    end
    n = length(idx_csf)
    
    if  typeof(settings.eeInteractionCI) in [BreitInteraction, CoulombBreit]              
                                         error("No Breit interaction supported for plasma computations; use breitCI=false  in the asfSettings.")    end   
    if  settings.qedModel != NoneQed()   error("No QED estimates supported for plasma computations; use qedModel=NoneQed()  in the asfSettings.")   end   
    
    # Now distinguis the CI matrix for different plasma models
    if  typeof(plasmaModel) == Basics.DebyeHueckelModel
        if printout    print("Compute DebyeHueckel-CI matrix of dimension $n x $n for the symmetry $(string(JP.J))^$(string(JP.parity)) ...")    end

        # Generate an effective nuclear charge Z(r) for a screened Debye-Hueckel potential on the given grid
        potential = Nuclear.nuclearPotentialDH(nuclearModel, grid, 1/plasmaModel.debyeLength)

        matrix = zeros(Float64, n, n)
        # Hermitian-symmetry shortcut (28-Jul-2026): only the UPPER triangle (r<=s) is computed -- this
        # matrix is returned to Basics.compute(JP::LevelSymmetry,...)'s own caller
        # (Plasma-inc-line-shifts.jl), which passes it straight to
        # Basics.diagonalize(MatrixWithLinearAlgebra(),...); Symmetric(matrix)'s default uplo=:U already
        # discards the lower triangle. See Hamiltonian.setupMatrix's identical note for the confirming test.
        for  r = 1:n
            for  s = r:n
                # Calculate the spin-angular coefficients
                if  Defaults.saGG()
                    subshellList = basis.subshells
                    opa  = SpinAngular.OneParticleOperator(0, plus)
                    waG1 = SpinAngular.computeCoefficients(opa, basis.csfs[idx_csf[r]], basis.csfs[idx_csf[s]], subshellList) 
                    opa  = SpinAngular.TwoParticleOperator(0, plus)
                    waG2 = SpinAngular.computeCoefficients(opa, basis.csfs[idx_csf[r]], basis.csfs[idx_csf[s]], subshellList)
                    wa   = [waG1, waG2]
                end
                me = 0.
                for  coeff in wa[1]
                    me = me + coeff.T * RadialIntegrals.GrantIab(basis.orbitals[coeff.a], basis.orbitals[coeff.b], grid, potential)
                end

                for  coeff in wa[2]
                    if  typeof(settings.eeInteractionCI)  in  [CoulombInteraction, CoulombBreit]
                        me = me + coeff.V * InteractionStrength.XL_Coulomb_DH(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                        basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid, 
                                                                                        1/plasmaModel.debyeLength)   end
                end
                matrix[r,s] = me
            end
        end 
    else
        error("Unsupported plasma model = $(plasmaModel)  (only Basics.DebyeHueckelModel is currently supported " *
              "for the screened CI matrix).")
    end
    
    if printout    println("   ... done.")    end

    return( matrix )
end

# THE RadialOrbital* START-ORBITAL THEMES ARE GONE, retired 13-Aug-2026. Four of them once existed -- Bunge1993, McLean1981, Hydrogenic and
# ThomasFermi -- reached as Basics.compute(theme, subshell, Z). NONE ever worked and NONE ever had a caller: each called a function of
# Radial that either was never defined or could not run. The first two went when it emerged that their data tables had never been part of
# JAC; these last two go because they name the wrong thing. A start orbital is not chosen per subshell through a compute theme. It is chosen
# per computation through ManyElectron.AbstractStartOrbitals -- StartFromHydrogenic, StartFromThomasFermi, StartFromPrevious -- which is
# what AsfSettings carries and what SelfConsistent dispatches on, and the orbitals themselves come from Bsplines.generateOrbitals(subshells,
# pot, nm, primitives), which works in ANY potential. Thomas-Fermi accordingly arrived as Basics.ThomasFermiField, a screened POTENTIAL
# beside DFSField and its siblings, with the orbitals following from machinery that already existed. Keeping a parallel per-subshell route
# that had never been called would have been a third way to say the same thing.


"""
`Basics.computeDensity(level::Level, grid::Radial.Grid)`  
    ... computes the electronic density of level; a rho::Array{Float64,1} is returned.
"""
function Basics.computeDensity(level::Level, grid::Radial.Grid)
    basis = level.basis;    npoints = grid.NoPoints;    wx = zeros( npoints );    rho = zeros( npoints )
    # Sum_a ...
    for  a in basis.subshells
        occa = Basics.computeMeanSubshellOccupation(a, [level])
        orba = basis.orbitals[a];   nrho = length(orba.P);      rhoaa  = zeros(nrho)
        for  i = 1:nrho    rhoaa[i] = orba.P[i]^2 + orba.Q[i]^2    end
        for  i = 1:nrho    rho[i]   = rho[i] + occa * rhoaa[i]     end
    end
    
    return( rho )
end


"""
`Basics.computeDiracEnergy(sh::Subshell, Z::Float64; mass::Float64=1.0)`  
    ... computes the Dirac energy for the hydrogenic subshell sh and for a point-like nucleus with nuclear charge Z; 
        a energy::Float64 in atomic units and without the rest energy of the particle is returned. That is the binding 
        energy of a 1s_1/2 electron for Z=1 is -0.50000665.

        `mass` is the mass of the bound particle in units of the electron mass, so mass = 1.0 (the default) is an
        electron and Defaults.getDefaults("mass: muon") = 206.7683 is a muon.  It enters ONLY as an overall factor:
        the expression below is m c^2 f(Z alpha), and the fine-structure constant does not depend on which particle
        is bound.  So for a POINT nucleus a muon level is exactly 206.7683 times the corresponding electron level,
        which is a known-answer test of any mass-dependent machinery and is used as such in example-En.jl.
"""
function Basics.computeDiracEnergy(sh::Subshell, Z::Float64; mass::Float64=1.0)
    if  Z <= 0.1    error("Requires nuclear charge Z >= 0.1")    end
    # Compute the energy from the Dirac formula
    jPlusHalf = (Basics.subshell_2j(sh) + 1) / 2;   nr = sh.n - jPlusHalf;    alpha = Defaults.getDefaults("alpha") 
    wa = sqrt(jPlusHalf^2 - Z^2 * alpha^2 )  
    wa = sqrt(1.0 + Z^2 * alpha^2 / (nr + wa)^2)
    wa = mass * Defaults.getDefaults("speed of light: c")^2 * (1/wa - 1.0)

    return( wa )
end


"""
`Basics.computeMeanSubshellOccupation(sh::Subshell, basis::Basis)`  
    ... computes the mean subshell occupation for the subshell sh and for the given CSF in the basis; a q::Float64 is returned.
"""
function Basics.computeMeanSubshellOccupation(sh::Subshell, basis::Basis)
    # The loop below runs over the CSFs ONCE. An additional, outer loop over basis.csfs used to enclose it (10-Aug-2026); since the inner
    # loop already sums over every CSF, that outer loop repeated the full sum length(basis.csfs) times while the division below removes only
    # one such factor -- so this function returned the SUM over CSFs instead of their mean, i.e. a result too large by exactly the number of
    # CSFs. For a 12-CSF [Ar] 4p 4d basis the subshell occupations then summed to 240 rather than 20 electrons. Only the DFS potential built
    # from a Basis and ImpactIonization use this method; every other caller passes an Array{Level,1} to the method above, which was never
    # affected.
    q = 0.;    subshells = basis.subshells;    nsh = 0
    for  i = 1:length(basis.subshells)    if  sh == subshells[i]   nsh = i;   break   end    end
    if   nsh == 0   error("Subshell not found in CSF basis.")   end
    for  i = 1:length(basis.csfs)   q = q + basis.csfs[i].occupation[nsh]    end

    return( q/length(basis.csfs) )
end


"""
`Basics.computeMeanSubshellOccupation(sh::Subshell, levels::Array{Level,1})`  
    ... computes the mean subshell occupation for the subshell sh and for the given levels; a q::Float64 is returned.
        EACH LEVEL'S CONTRIBUTION IS DIVIDED BY ITS OWN `sum |mc|^2`, so that the occupations of one level sum to its
        electron count whether or not its CI vector is self-normalised. An ordinary level's departs from 1 by less than
        `NORM_RENORMALISE_TOL` and the division is skipped, leaving every existing call bit-identical.
"""
function Basics.computeMeanSubshellOccupation(sh::Subshell, levels::Array{Level,1})
    q = 0.
    if  length(levels) < 1   error("stop a")    end
    for  level in levels
        subshells = level.basis.subshells;    nsh = 0
        for  i = 1:length(level.basis.subshells)    if  sh == subshells[i]   nsh = i;   break   end    end
        if   nsh == 0   error("Subshell not found in CSF basis.")   end
        qLevel = 0.
        for  i = 1:length(level.basis.csfs)   qLevel = qLevel + abs(level.mc[i])^2 * level.basis.csfs[i].occupation[nsh]    end
        # A BI-ORTHOGONALLY TRANSFORMED LEVEL'S CI VECTOR IS NOT SELF-NORMALISED, AND IS NOT MEANT TO BE: the counter-
        # rotation `BiOrthogonal.generateCounterRotatingCiMatrices` applies is `exp(-Ghat)` built from `G = log(C)`, and
        # that is orthogonal only where `G` is antisymmetric, i.e. only for a PURE ROTATION.  JAC's symmetric (Loewdin)
        # split makes `Cleft` symmetric, so its logarithm is symmetric and the exponential is symmetric positive
        # definite instead -- measured 08-Dec-2026 on Be-like C, `max|M'M - I|` 2.2e-03 and `det M` 0.9751.  What a
        # bi-orthogonal pair preserves is the AMPLITUDE <left|O|right>, not either vector's own norm.
        # Summing this function over every subshell gives `N * sum |mc|^2` identically, since every CSF of the basis
        # carries exactly N electrons -- so WITHOUT the division below the occupations of a transformed level sum to
        # 3.996873 rather than 4 on that case, and `Basics.computePotential(DFSField, grid, level)` then builds the
        # core that the FREE electron is generated in with that much too little charge.  The orbital-norm half of the
        # same line is handled where the density is built; this is the CI-norm half.
        mcNorm = sum( abs(c)^2 for c in level.mc )
        mcNorm > 0.  &&  abs(mcNorm - 1.0) > NORM_RENORMALISE_TOL   &&   (qLevel = qLevel / mcNorm)
        q = q + qLevel
    end

    return( q/length(levels) )
end


"""
`Basics.computeMultipletForGreenApproach(approach::AtomicState.SingleCSFwithoutCI, basis::Basis, nModel::Nuclear.Model, grid::Radial.Grid, 
                                            asfSettings::AsfSettings, greenSettings::GreenSettings; printout::Bool=false)`  
    ... computes the (Green channel) multiplet from the given basis with the SingleCSFwithoutCI approach.
"""
function Basics.computeMultipletForGreenApproach(approach::AtomicState.SingleCSFwithoutCI, basis::Basis, nModel::Nuclear.Model, 
                                                    grid::Radial.Grid, asfSettings::AsfSettings, greenSettings::GreenSettings; printout::Bool=false)
    print("Compute a Green function multiplet in $approach approach ... ")
    # In the SingleCSFwithoutCI, only the diagonal ME are included into the Hamiltonian matrix
    # (1) Check that all CSF have same (level) symmetry; issue an error if not
    sym = LevelSymmetry(0, Basics.plus)
    for  (r, csf)  in enumerate(basis.csfs)
        if     r == 1   sym  = LevelSymmetry( csf.J, csf.parity )
        elseif          sym != LevelSymmetry( csf.J, csf.parity )  error("stop a")
        end
    end
    
    # (2) Compute Hamiltonian matrix with only diagonal ME with given settings; issue a message which flags are considered.
    if  asfSettings.qedModel != NoneQed()   println("   ++ No QED terms included for this Green function approach.")               end
    if  asfSettings.jjLS.makeIt             println("   ++ No jj-LS transformation included for this Green function approach.")    end
    eeint       = asfSettings.eeInteractionCI
    withCoulomb = typeof(eeint) in [DiagonalCoulomb, CoulombInteraction, CoulombBreit, CoulombGaunt]
    withBreit   = typeof(eeint) in [BreitInteraction, CoulombBreit, CoulombGaunt]
    withCoulomb  ||  withBreit  ||  error("$approach: the electron-electron interaction eeInteractionCI = $eeint is not supported.")
    potential = Nuclear.nuclearPotential(nModel, grid)
    ncsf      = length(basis.csfs);    matrix = zeros(Float64, ncsf, ncsf)
    for  (r, csf)  in enumerate(basis.csfs)
        # Calculate the spin-angular coefficients
        if  Defaults.saGG()
            subshellList = basis.subshells
            opa  = SpinAngular.OneParticleOperator(0, plus)
            waG1 = SpinAngular.computeCoefficients(opa, basis.csfs[r], basis.csfs[r], subshellList) 
            opa  = SpinAngular.TwoParticleOperator(0, plus)
            waG2 = SpinAngular.computeCoefficients(opa, basis.csfs[r], basis.csfs[r], subshellList)
            wa   = [waG1, waG2]
        end
        me = 0.
        for  coeff in wa[1]
            me = me + coeff.T * RadialIntegrals.GrantIab(basis.orbitals[coeff.a], basis.orbitals[coeff.b], grid, potential)
        end

        for  coeff in wa[2]
            if  withCoulomb
                me = me + coeff.V * InteractionStrength.XL_Coulomb(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid)   end
            if  withBreit
                me = me + coeff.V * InteractionStrength.XL_Breit(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                            basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid,
                                                                            eeint)     end
        end
        matrix[r,r] = me
    end
    
    # (3) Diagonalize matrix with Julia;   assign a multiplet 
    eigen  = Basics.fixEigenvectorPhase!( Basics.diagonalize(MatrixWithLinearAlgebra(), matrix) )
    levels = Level[]
    for  ev = 1:length(eigen.values)
        level = Level( sym.J, AngularM64(sym.J.num//sym.J.den), sym.parity, 0, eigen.values[ev], 0., true, basis, eigen.vectors[ev] ) 
        push!( levels, level)
    end
    println("done with $(length(levels)) levels")
    
    multiplet = Multiplet("SingleCSFwithoutCI multiplet for $sym", levels)

    return( multiplet )
end


"""
`Basics.computeMultipletForGreenApproach(approach::AtomicState.CoreSpaceCI, basis::Basis, nModel::Nuclear.Model, grid::Radial.Grid, 
                                            asfSettings::AsfSettings, greenSettings::GreenSettings; printout::Bool=false)`  
    ... computes the (Green channel) multiplet from the given basis with the CoreSpaceCI approach in which the electron-electron 
        interaction is taken into account only between the bound-state orbitals. An electron in an unbound orbital (orbital.energy >= 0)
        contributes its orbital energy, i.e. the energy in the mean field in which this orbital was generated.
"""
function Basics.computeMultipletForGreenApproach(approach::AtomicState.CoreSpaceCI, basis::Basis, nModel::Nuclear.Model, 
                                                    grid::Radial.Grid, asfSettings::AsfSettings, greenSettings::GreenSettings; printout::Bool=false)
    print("Compute a Green function multiplet in $approach approach ... ")
    # In the CoreSpaceCI, the e-e interaction is included for the bound-state orbitals only
    # (1) Check that all CSF have same (level) symmetry; issue an error if not
    sym = LevelSymmetry(0, Basics.plus)
    for  (r, csf)  in enumerate(basis.csfs)
        if     r == 1   sym  = LevelSymmetry( csf.J, csf.parity )
        elseif          sym != LevelSymmetry( csf.J, csf.parity )  error("stop a")
        end
    end
    
    # (2) Compute Hamiltonian matrix with given settings; issue a message which flags are considered.
    if  asfSettings.qedModel != NoneQed()   println("   ++ No QED terms included for this Green function approach.")               end
    if  asfSettings.jjLS.makeIt             println("   ++ No jj-LS transformation included for this Green function approach.")    end
    eeint       = asfSettings.eeInteractionCI
    withCoulomb = typeof(eeint) in [CoulombInteraction, CoulombBreit, CoulombGaunt]
    withBreit   = typeof(eeint) in [BreitInteraction, CoulombBreit, CoulombGaunt]
    withCoulomb  ||  withBreit  ||  error("$approach: the electron-electron interaction eeInteractionCI = $eeint is not supported.")
    potential = Nuclear.nuclearPotential(nModel, grid)
    ncsf      = length(basis.csfs);    matrix = zeros(Float64, ncsf, ncsf)
    # Hermitian-symmetry shortcut (28-Jul-2026): only the UPPER triangle (r<=s) is computed -- exact, not
    # just safe, since this matrix feeds Basics.diagonalize(MatrixWithLinearAlgebra(),...), whose
    # Symmetric(matrix) wrapper (default uplo=:U) already discards the lower triangle. See
    # Hamiltonian.setupMatrix's identical note for the confirming test.
    for  r = 1:ncsf
        for  s = r:ncsf
            # Calculate the spin-angular coefficients
            if  Defaults.saGG()
                subshellList = basis.subshells
                opa  = SpinAngular.OneParticleOperator(0, plus)
                waG1 = SpinAngular.computeCoefficients(opa, basis.csfs[r], basis.csfs[s], subshellList)
                opa  = SpinAngular.TwoParticleOperator(0, plus)
                waG2 = SpinAngular.computeCoefficients(opa, basis.csfs[r], basis.csfs[s], subshellList)
                wa   = [waG1, waG2]
            end
            me = 0.
            for  coeff in wa[1]
                if  basis.orbitals[coeff.a].isBound   &&   basis.orbitals[coeff.b].isBound
                    me = me + coeff.T * RadialIntegrals.GrantIab(basis.orbitals[coeff.a], basis.orbitals[coeff.b], grid, potential)
                elseif  coeff.a == coeff.b
                    # An unbound orbital is an eigenfunction of the mean field, which already contains the screening of the nucleus.
                    # Until 01-Jan-2027, this term was missing and all levels with an unbound electron came out at the energy of the ion.
                    me = me + coeff.T * basis.orbitals[coeff.a].energy
                end
            end

            for  coeff in wa[2]
                if  basis.orbitals[coeff.a].isBound   &&   basis.orbitals[coeff.b].isBound   &&
                    basis.orbitals[coeff.c].isBound   &&   basis.orbitals[coeff.d].isBound
                    if  withCoulomb
                        me = me + coeff.V * InteractionStrength.XL_Coulomb(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                        basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid)   end
                    if  withBreit
                        me = me + coeff.V * InteractionStrength.XL_Breit(coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                    basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid,
                                                                                    eeint)                                    end
                end
            end
            matrix[r,s] = me
        end
    end

    # (3) Diagonalize matrix with Julia;   assign a multiplet
    eigen  = Basics.fixEigenvectorPhase!( Basics.diagonalize(MatrixWithLinearAlgebra(), matrix) )
    levels = Level[]
    for  ev = 1:length(eigen.values)
        level = Level( sym.J, AngularM64(sym.J.num//sym.J.den), sym.parity, 0, eigen.values[ev], 0., true, basis, eigen.vectors[ev] )
        push!( levels, level)
    end
    println("done with $(length(levels)) levels")

    multiplet = Multiplet("CoreSpaceCI multiplet for $sym", levels)

    return( multiplet )
end


"""
`Basics.computeMultipletForGreenApproach(approach::AtomicState.DampedSpaceCI, basis::Basis, nModel::Nuclear.Model, grid::Radial.Grid,
                                            asfSettings::AsfSettings, greenSettings::GreenSettings; printout::Bool=false)`  
    ... computes the (Green channel) multiplet from the given basis with the DampedSpaceCI approach in which the electron-electron 
        interaction strength are all damped by the factor exp(- dampingTau * r).
"""
function Basics.computeMultipletForGreenApproach(approach::AtomicState.DampedSpaceCI, basis::Basis, nModel::Nuclear.Model, 
                                                    grid::Radial.Grid, asfSettings::AsfSettings, greenSettings::GreenSettings; 
                                                    printout::Bool=false)
    print("Compute a Green function multiplet in $approach approach ... ")
    # In the SingleCSFwithoutCI, only the diagonal ME are included into the Hamiltonian matrix
    # (1) Check that all CSF have same (level) symmetry; issue an error if not
    sym = LevelSymmetry(0, Basics.plus)
    for  (r, csf)  in enumerate(basis.csfs)
        if     r == 1   sym  = LevelSymmetry( csf.J, csf.parity )
        elseif          sym != LevelSymmetry( csf.J, csf.parity )  error("stop a")
        end
    end
    
    # (2) Compute Hamiltonian matrix with only diagonal ME with given settings; issue a message which flags are considered.
    if  asfSettings.qedModel != NoneQed()   println("   ++ No QED terms included for this Green function approach.")               end
    if  asfSettings.jjLS.makeIt             println("   ++ No jj-LS transformation included for this Green function approach.")    end
    eeint       = asfSettings.eeInteractionCI
    withCoulomb = typeof(eeint) in [CoulombInteraction, CoulombBreit, CoulombGaunt]
    withBreit   = typeof(eeint) in [BreitInteraction, CoulombBreit, CoulombGaunt]
    withCoulomb  ||  withBreit  ||  error("$approach: the electron-electron interaction eeInteractionCI = $eeint is not supported.")
    potential = Nuclear.nuclearPotential(nModel, grid)
    ncsf      = length(basis.csfs);    matrix = zeros(Float64, ncsf, ncsf);    tau = greenSettings.dampingTau
    # Hermitian-symmetry shortcut (28-Jul-2026): only the UPPER triangle (r<=s) is computed -- see
    # CoreSpaceCI's identical note above / Hamiltonian.setupMatrix's for the confirming test.
    for  r = 1:ncsf
        for  s = r:ncsf
            # Calculate the spin-angular coefficients
            if  Defaults.saGG()
                subshellList = basis.subshells
                opa  = SpinAngular.OneParticleOperator(0, plus)
                waG1 = SpinAngular.computeCoefficients(opa, basis.csfs[r], basis.csfs[s], subshellList) 
                opa  = SpinAngular.TwoParticleOperator(0, plus)
                waG2 = SpinAngular.computeCoefficients(opa, basis.csfs[r], basis.csfs[s], subshellList)
                wa   = [waG1, waG2]
            end
            me = 0.
            for  coeff in wa[1]
                me = me + coeff.T * RadialIntegrals.GrantIabDamped(tau, basis.orbitals[coeff.a], basis.orbitals[coeff.b], grid, potential)
            end

            for  coeff in wa[2]
                if  withCoulomb
                    me = me + coeff.V * InteractionStrength.XL_CoulombDamped(tau, coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                            basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid)   end
                if  withBreit
                    me = me + coeff.V * InteractionStrength.XL_BreitDamped(tau, coeff.nu, basis.orbitals[coeff.a], basis.orbitals[coeff.b],
                                                                                            basis.orbitals[coeff.c], basis.orbitals[coeff.d], grid,
                                                                                            eeint)                                  end
            end
            matrix[r,s] = me
        end
    end
    
    # (3) Diagonalize matrix with Julia;   assign a multiplet 
    eigen  = Basics.fixEigenvectorPhase!( Basics.diagonalize(MatrixWithLinearAlgebra(), matrix) )
    levels = Level[]
    for  ev = 1:length(eigen.values)
        level = Level( sym.J, AngularM64(sym.J.num//sym.J.den), sym.parity, 0, eigen.values[ev], 0., true, basis, eigen.vectors[ev] ) 
        push!( levels, level)
    end
    println("done with $(length(levels)) levels")
    
    multiplet = Multiplet("DampedSpaceCI multiplet for $sym", levels)

    return( multiplet )
end


"""
`Basics.computePotential(scField::Basics.AaDFSField, grid::Radial.Grid, orbitals::Dict{Subshell, Orbital}, mu::Float64, temp::Float64)`  
    ... to compute a (radial) average-atom DFS-type potential for  the density as modeled by the given set of orbital
        and their occupation numbers in the atomic-average model; a potential::RadialPotential is returned. 
        The atomic-average DFS potential is defined by

                                                            [   3                   ]^(1/3)
            V_DFS(r) = int_0^infty dr'  rho_t(r') / r_>  -- [-----------   rho_t(r) ]
                                                            [ 4 pi^2 r^2            ]

        but with the occupation numbers (2j_a+1) / [exp(eps-mu/kT) + 1]
        with r_> = max(r,r')  and  rho_t(r) = sum_a (Pa^2(r) + Qa^2(r))   ... charge density of all electrons.  
        An Radial.Potential with -r * V_DFS(r)  is returned to be consistent with an effective charge Z(r).
"""
function Basics.computePotential(scField::Basics.AaDFSField, grid::Radial.Grid, orbitals::Dict{Subshell, Orbital}, mu::Float64, temp::Float64)
    npoints = grid.NoPoints;    rhot = zeros( npoints );    rhoMtp = 0
    # Compute the charge density with the average-atom occupation numbers
    for (k,v)  in  orbitals
        occ  = Basics.twice( Basics.subshell_j(k)) + 1
        occ  = occ * Basics.FermiDirac(v.energy, mu, temp)
        nrho = length(v.P);    rhoMtp = max(rhoMtp, nrho)
        for    i = 1:nrho   rhot[i] = rhot[i] + occ * (v.P[i]^2 + v.Q[i]^2)    end
    end
    # rhot is EXACTLY zero past rhoMtp (item 7), so Y^0(r)/r = int dr' rhot(r')/max(r,r') is the k=0 case of
    # Bsplines.ykOnGrid's split-kernel sum -- O(npoints) once, rather than the O(npoints^2) double loop this
    # used to run (confirmed killed at npoints ~ 850000, ~7e11 operations, while wiring PhotoIonizationPseudostates).
    wb = Bsplines.ykOnGrid(0, rhot, 1, rhoMtp, npoints, grid)
    for i = 1:npoints
        wb[i] = wb[i] - (3 /(4*pi^2 * grid.r[i]^2) * rhot[i])^(1/3)
    end
    # Define the potential with regard to Z(r)
    for i = 2:npoints    wb[i] = - wb[i] * grid.r[i]   end;    wb[1] = 0.
    wc = Radial.Potential("average-atom DFS", wb, grid)

    return( wc )
end


"""
`Basics.computePotential(scField::Basics.AaHSField, grid::Radial.Grid, orbitals::Dict{Subshell, Orbital}, mu::Float64, temp::Float64)`  
    ... to compute a (radial) Hartree-Slater-type potential for the density as modeled by the given set of orbital
        and their occupation numbers in the atomic-average model; a potential::RadialPotential is returned. 
        Here, the atomic-average HS potential is defined by
                                                    
                                        (2ja+1)                       3  [     3          ]^1/3      r
            V_HS(r) = = - Sum_a  --------------------  Y0_aa(r)  +  -  [ ---------  rho ]       *  -
                                    [exp(eps-mu/kT) + 1]               2  [ 4pi^2 r^2      ]          2

        with rho(r) = Sum_a  (2j_a+1) * (Pa^2(r) + Qa^2(r)) / [1 + exp(epsilon-mu)/kT]   ... charge density of all electrons.  
        An Radial.Potential with V_aa_HS(r)  is returned that is consistent with an effective charge Z(r).
"""
function Basics.computePotential(scField::Basics.AaHSField, grid::Radial.Grid, orbitals::Dict{Subshell, Orbital}, mu::Float64, temp::Float64)
    npoints = grid.NoPoints;    wx = zeros( npoints );    rho = zeros( npoints )
    # Sum_a ...
    for (k,v)  in  orbitals 
        occa = Basics.twice( Basics.subshell_j(k)) + 1
        occa = occa * Basics.FermiDirac(v.energy, mu, temp)
        nrho = length(v.P);      rhoaa  = zeros(nrho)
        for  i = 1:nrho    rhoaa[i] = v.P[i]^2 + v.Q[i]^2    end
        for  i = 1:nrho    wx[i]    = wx[i]  - occa * RadialIntegrals.Yk_ab(0, grid.r[i], rhoaa, nrho, grid)   end
        for  i = 1:nrho    rho[i]   = rho[i] + occa * rhoaa[i]     end
        Yk = RadialIntegrals.Yk_ab(0, grid.r[nrho], rhoaa, nrho, grid)
        for  i = nrho+1:npoints       wx[i] = wx[i] - occa * Yk    end
    end
    # for i = 2:npoints rho[i] = rho[i] / (4pi * grid.r[i]) end; rho[1] = 0.
    for  i = 2:npoints     wx[i]    = wx[i] + (3/2) * (3/(4pi^2 * grid.r[i]^2) * rho[i])^(1/3) * grid.r[i] / 2   end
    wc = Radial.Potential("average-atom HS", wx, grid)

    return( wc )
end


"""
`Basics.computePotential(scField::Basics.CHField, grid::Radial.Grid, level::Level)`  
    ... to compute a (radial) core-Hartree potential for the given level; a potential::RadialPotential is returned. 
        The core-Hartree potential is defined by

            V_CH(r) = int_0^infty dr'  rho_c(r') / r_>                 
            
        with r_> = max(r,r')  and  rho_c(r) =  sum_a (Pa^2(r) + Qa^2(r)) the charge density of the core-electrons.  
        An Radial.Potential with -r * V_CH(r)  is returned to be consistent with an effective charge Z(r).

        **WHAT IT IS FOR, and why `performSCF` refuses it -- written 14-Oct-2026 on making this usable.**  A
        core-Hartree potential is a FROZEN-CORE object: the core orbitals are held at their converged values
        and the valence electron moves in their Hartree field, with no exchange and NO self-interaction.  That
        is not a self-consistent field, so `SelfConsistent.performSCF` is right to refuse it;  its use is to be
        BUILT FROM an already-converged level and handed to response work as a local potential --

            pot = Basics.add( Nuclear.nuclearPotential(nm, grid),
                              Basics.computePotential(Basics.CHField(), grid, level) )

        which matters because `ALField` and `EOLField` have NO local potential of their own, being SCF routes:
        this is how orbitals from the better field reach a `DalgarnoLewis.solve`, which needs one.

        **THE ONE-LINE CORRECTNESS CHECK, since it is cheap and catches a wrong core.**  At large r the core's
        Hartree potential tends to N_core/r, so the returned `Zr` tends to **-N_core**.  Measured for Li
        [He]2s: -2.000 at r = 5 a.u. against two core electrons, with nucleus + core-Hartree therefore giving
        Z_eff = 3 - 2 = 1, correct for a neutral atom's valence electron.

        **AND THE FROZEN-CORE ERROR IS LARGE -- MEASURED 14-Oct-2026, NOT ASSUMED, AND IT DISQUALIFIES THIS
        PAIRING FOR QUANTITATIVE WORK.**  A valence orbital from an AL or EOL calculation is not an eigenstate
        of V_CH, and `DalgarnoLewis.solve` now reports how far off it is.  On Li [He]2s, static E1:

            pairing                             eigenstate residual    alpha_0 [a.u.]
            DFS orbitals + DFS potential             4.01e-06            224.1740
            AL  orbitals + core-Hartree              2.16e-01            164.0547
            DFS orbitals + core-Hartree              6.05e-01           -256.6837
            AL  orbitals + DFS potential             1.52e+00             63.2594

        **READ THE SECOND ROW WITH THE THIRD.**  AL + core-Hartree lands on 164.0547 against Puchalski et
        al.'s 164.0740 -- agreement to 0.012 %, which looks like a triumph and is a COINCIDENCE: the operator
        carries a 22 % error, and the SAME pairing with DFS orbitals returns -256.68, which no acceptable
        method does.  Without the residual that number would have been published.

        **SO: do not use this for a quantitative valence polarizability.**  The usable combination would be a
        good field AND a consistent operator, and it does not exist today -- a consistent pair (DFS + DFS)
        gives 224.17, i.e. +37 %, because DFS underbinds the valence electron, while the good field has no
        local potential at all.  A response calculation for AL/EOL orbitals has to be built on the same
        orbital set and energy functional as the SCF, not on a local potential.  V_CH remains appropriate for
        a CORE response, where the frozen core IS the physics and DFS-quality core orbitals are adequate.
"""
function Basics.computePotential(scField::Basics.CHField, grid::Radial.Grid, level::Level)
    basis = level.basis;    npoints = grid.NoPoints
    # **THE CORE MUST ACTUALLY BE DEFINED, or this returns a potential that is identically ZERO and the caller
    # silently gets the bare nucleus.** `basis.coreSubshells` is populated from a configuration's core notation
    # (`Configuration("[He] 2s")` gives [1s_1/2]), so an empty list means the level was built without one --
    # which is a caller error rather than a physical statement, and is named here instead of returning a
    # plausible-looking zero.  Checked 14-Oct-2026 while making this field usable for response work.
    isempty(basis.coreSubshells)  &&
        error("Basics.computePotential(::CHField, ...): this level has NO coreSubshells, so a core-Hartree "  *
              "potential is not defined for it -- the result would be identically zero and indistinguishable " *
              "from the bare nucleus. Build the level from a configuration carrying a core, e.g. " *
              "Configuration(\"[He] 2s\") rather than Configuration(\"1s^2 2s\").")
    rhoc = zeros( npoints );    rhoMtp = 0
    # Compute the charge density of the core orbitals for the given level
    for  sh in basis.coreSubshells
        orb  = basis.orbitals[sh]
        occ  = Basics.computeMeanSubshellOccupation(sh, [level])    # (Basics.subshell_2j(sh) + 1.0)  for closed-shells
        nrho = length(orb.P);    rhoMtp = max(rhoMtp, nrho)
        for    i = 1:nrho   rhoc[i] = rhoc[i] + occ * (orb.P[i]^2 + orb.Q[i]^2)    end
    end
    # rhoc is EXACTLY zero past rhoMtp (item 7); see AaDFSField above for the ykOnGrid identity this uses.
    wb = Bsplines.ykOnGrid(0, rhoc, 1, rhoMtp, npoints, grid)
    # Define the potential with regard to Z(r)
    for i = 1:npoints    wb[i] = - wb[i] * grid.r[i]   end
    wc = Radial.Potential("CoreHartree", wb, grid)

    return( wc )
end


const  NORM_RENORMALISE_TOL = 1.0e-10   # below this, a shell's norm-squared is treated as exactly 1

"""
`Basics.computePotential(scField::Basics.DFSField, grid::Radial.Grid, level::Level)`
    ... to compute a (radial) Dirac-Fock-Slater potential for the given level; a potential::RadialPotential is returned.
        The Dirac-Fock-Slater potential is defined by

                                                            [   3                   ]^(1/3)
            V_DFS(r) = int_0^infty dr'  rho_t(r') / r_>  -- [-----------   rho_t(r) ]
                                                            [ 4 pi^2 r^2            ]

        with r_> = max(r,r')  and  rho_t(r) = sum_a (Pa^2(r) + Qa^2(r))   ... charge density of all electrons.
        An Radial.Potential with -r * V_DFS(r)  is returned to be consistent with an effective charge Z(r).

        EACH SHELL'S CONTRIBUTION IS RESCALED BY ITS OWN NORM, SO THE TOTAL CHARGE IS THE OCCUPATION COUNT
        REGARDLESS OF WHETHER THE ORBITAL ITSELF INTEGRATES TO 1. An ordinary SCF orbital's norm departs from 1
        by less than `NORM_RENORMALISE_TOL` and the rescaling is skipped, leaving every existing call
        bit-identical. A `BiOrthogonal.computeTransformation`-produced orbital does not carry norm 1 by
        construction -- biorthogonality excludes normalisation, see `BiOrthogonal.appendixB`'s own docstring --
        so `level` built from a transformed basis (`AutoIonization`/`PhotoIonization` with
        `calcBiorthogonal = true`) previously had its core integrate to a few per mille off the true electron
        count, measured on five Ho-163 Auger channels as 64.0638/64.0578/64.0382/64.0382/64.0068 electrons
        instead of 64. The free electron was then generated in the field of a core carrying the wrong charge.
"""
function Basics.computePotential(scField::Basics.DFSField, grid::Radial.Grid, level::Level)
    basis = level.basis;    npoints = grid.NoPoints
    rhot = zeros( npoints );    rhoMtp = 0
    # Compute the charge density of the core orbitals for the given level
    for  sh in basis.subshells
        orb  = basis.orbitals[sh]
        occ  = Basics.computeMeanSubshellOccupation(sh, [level])
        nrm2 = RadialIntegrals.overlap(orb, orb, grid)
        abs(nrm2 - 1.0) > NORM_RENORMALISE_TOL   &&   (occ = occ / nrm2)
        nrho = length(orb.P);    rhoMtp = max(rhoMtp, nrho)
        for    i = 1:nrho   rhot[i] = rhot[i] + occ * (orb.P[i]^2 + orb.Q[i]^2)    end
    end
    # rhot is EXACTLY zero past rhoMtp (item 7); see AaDFSField above for the ykOnGrid identity this uses.
    # println(">>>>> wy = $(scField.strength) * DFS potential");
    wy = scField.strength
    wb = Bsplines.ykOnGrid(0, rhot, 1, rhoMtp, npoints, grid)
    for i = 1:npoints
        wb[i] = wb[i] - (3 /(4*pi^2 * grid.r[i]^2) * rhot[i])^(1/3) * wy
    end
    # wb = 1.02 * wb
    # Define the potential with regard to Z(r)
    for i = 2:npoints    wb[i] = - wb[i] * grid.r[i]   end;    wb[1] = 0.
    wc = Radial.Potential("DFS", wb, grid)

    return( wc )
end


"""
`Basics.computePotential(scField::Basics.DFSField, grid::Radial.Grid, basis::Basis)`  
    ... to compute the same but for the mean occupation of the orbitals in the given basis.
"""
function Basics.computePotential(scField::Basics.DFSField, grid::Radial.Grid, basis::Basis)
    npoints = grid.NoPoints
    rhot = zeros( npoints );    rhoMtp = 0
    # Compute the charge density of the core orbitals for the given level
    for  sh in basis.subshells
        orb  = basis.orbitals[sh]
        occ  = Basics.computeMeanSubshellOccupation(sh, basis)
        nrho = length(orb.P);    rhoMtp = max(rhoMtp, nrho)
        for    i = 1:nrho   rhot[i] = rhot[i] + occ * (orb.P[i]^2 + orb.Q[i]^2)    end
    end
    # rhot is EXACTLY zero past rhoMtp (item 7); see AaDFSField above for the ykOnGrid identity this uses.
    wb = Bsplines.ykOnGrid(0, rhot, 1, rhoMtp, npoints, grid)
    for i = 1:npoints
        wb[i] = wb[i] - (3 /(4*pi^2 * grid.r[i]^2) * rhot[i])^(1/3) * scField.strength
    end
    # Define the potential with regard to Z(r)
    for i = 2:npoints    wb[i] = - wb[i] * grid.r[i]   end;    wb[1] = 0.
    wc = Radial.Potential("DFS for CSF basis", wb, grid)

    return( wc )
end


"""
`Basics.computePotential(scField::Basics.HSField, grid::Radial.Grid, level::Level)`  
    ... to compute a (radial) Hartree-Slater potential for the given level; a potential::RadialPotential is returned. 
        Here, the Hartree-Slater potential is defined by
                                                    
                                                    3  [     3          ]^1/3      r
            V_HS(r) = = - Sum_a  q_a^bar  Y0_aa(r)  +  -  [ ---------  rho ]       *  -
                                                    2  [ 4pi^2 r^2      ]          2

        with rho(r) = Sum_a  q_a^bar * (Pa^2(r) + Qa^2(r))   ... charge density of all electrons.  
        An Radial.Potential with V_HS(r)  is returned that is consistent with an effective charge Z(r).
"""
function Basics.computePotential(scField::Basics.HSField, grid::Radial.Grid, level::Level)
    basis = level.basis;    npoints = grid.NoPoints;    wx = zeros( npoints );    rho = zeros( npoints )
    # Sum_a ...
    for  a in basis.subshells
        occa = Basics.computeMeanSubshellOccupation(a, [level])
        orba = basis.orbitals[a];   nrho = length(orba.P);      rhoaa  = zeros(nrho)
        for  i = 1:nrho    rhoaa[i] = orba.P[i]^2 + orba.Q[i]^2    end
        for  i = 1:nrho    wx[i]    = wx[i]  - occa * RadialIntegrals.Yk_ab(0, grid.r[i], rhoaa, nrho, grid)   end
        for  i = 1:nrho    rho[i]   = rho[i] + occa * rhoaa[i]     end
        Yk = RadialIntegrals.Yk_ab(0, grid.r[nrho], rhoaa, nrho, grid)
        for  i = nrho+1:npoints       wx[i] = wx[i] - occa * Yk    end
    end
    # for i = 2:npoints rho[i] = rho[i] / (4pi * grid.r[i]) end; rho[1] = 0.
    for  i = 2:npoints     wx[i]    = wx[i] + (3/2) * (3/(4pi^2 * grid.r[i]^2) * rho[i])^(1/3) * grid.r[i] / 2   end
    wc = Radial.Potential("Hartree-Slater", wx, grid)

    return( wc )
end


"""
`Basics.computePotential(scField::Basics.KSField, grid::Radial.Grid, level::Level)`  
    ... to compute a (radial) Kohn-Sham potential for the given level; a potential::RadialPotential is returned. 
        The Kohn-Sham potential is defined by

                                                            2     [   81                   ]^(1/3)
            V_KS(r) =  int_0^infty dr'  rho_t(r') / r_>  --  ---  [--------   r * rho_t(r) ]
                                                            3 r   [ 32 pi^2                ]

        with r_> = max(r,r')  and  rho_t(r) = sum_a (Pa^2(r) + Qa^2(r))   ... charge density of all electrons.  
        An Radial.Potential with -r * V_KS(r)  is returned to be consistent with an effective charge Z(r).
"""
function Basics.computePotential(scField::Basics.KSField, grid::Radial.Grid, level::Level)
    basis = level.basis;       npoints = grid.NoPoints
    rhot = zeros( npoints );   rhoMtp = 0
    # Compute the charge density of the core orbitals for the given level
    for  sh in basis.subshells
        orb  = basis.orbitals[sh]
        occ  = Basics.computeMeanSubshellOccupation(sh, [level])
        nrho = length(orb.P);    rhoMtp = max(rhoMtp, nrho)
        for    i = 1:nrho   rhot[i] = rhot[i] + occ * (orb.P[i]^2 + orb.Q[i]^2)    end
    end
    # rhot is EXACTLY zero past rhoMtp (item 7); see AaDFSField above for the ykOnGrid identity this uses.
    wb = Bsplines.ykOnGrid(0, rhot, 1, rhoMtp, npoints, grid)
    for i = 1:npoints
        wb[i] = wb[i] - 2 / (3grid.r[i]) * (81 /(32 * pi^2) * grid.r[i] * rhot[i])^(1/3)
    end
    # Define the potential with regard to Z(r)
    for i = 2:npoints    wb[i] = - wb[i] * grid.r[i]   end;    wb[1] = 0.
    wc = Radial.Potential("Kohn-Sham", wb, grid)

    return( wc )
end


"""
`Basics.computePotential(scField::Basics.ThomasFermiField, grid::Radial.Grid, Z::Float64, noElectrons::Int64)`
    ... computes the electronic screening part of a Thomas-Fermi potential for nuclear charge Z and the given
        number of electrons; a potential::Radial.Potential is returned, whose Zr is the SCREENING alone and is
        therefore <= 0, to be added to the nuclear potential exactly as the other members of this family are.

        THIS IS THE ONE MEMBER OF AbstractScField THAT NEEDS NO DENSITY.  All its siblings take a Level or a
        Basis, because they are built from orbitals that already exist; the Thomas-Fermi field is a statistical
        model of the electron cloud and asks only for Z and the electron number.  That is precisely why it is
        useful as a STARTING potential, where no orbitals exist yet.

        The screening function is the Moliere three-exponential fit to the solution of the Thomas-Fermi
        equation,

            phi(x) = 0.35 exp(-0.3 x) + 0.55 exp(-1.2 x) + 0.10 exp(-6.0 x),      x = r / b,
            b      = 0.8853 Z^(-1/3)   [a.u.],

        which reproduces the numerical Thomas-Fermi function to about a percent and needs no ODE solve.  Note
        phi(0) = 0.35 + 0.55 + 0.10 = 1 exactly, so Z(r) -> Z at the origin as it must.

        THE LATTER TAIL CORRECTION is applied: the effective charge is not allowed to fall below Z - N + 1,
        the charge an electron still sees once it is outside the others.  Without it the Thomas-Fermi charge
        decays to zero and the potential loses its asymptotic Coulomb tail, so the outer orbitals come out
        unbound.  For a neutral atom this floor is 1; for a one-electron ion it is Z, so the screening
        vanishes identically and the potential reduces to the bare nuclear one -- a useful check.
"""
function Basics.computePotential(scField::Basics.ThomasFermiField, grid::Radial.Grid, Z::Float64, noElectrons::Int64)
    Z < 0.1              &&  error("Basics.computePotential(::ThomasFermiField, ...): Z = $Z must be >= 0.1.")
    noElectrons < 1      &&  error("Basics.computePotential(::ThomasFermiField, ...): noElectrons = $noElectrons must be >= 1.")
    noElectrons > Z + 1  &&  error("Basics.computePotential(::ThomasFermiField, ...): noElectrons = $noElectrons " *
                                   "exceeds Z + 1 = $(Z+1); the Thomas-Fermi model does not describe such an ion.")
    npoints = grid.NoPoints;    wb = zeros( npoints )
    bTF     = 0.8853 * Z^(-1/3)                 # Thomas-Fermi length [a.u.]
    zFloor  = Z - noElectrons + 1.0             # Latter tail: the charge seen from outside the electron cloud
    for  i = 2:npoints
        x    = grid.r[i] / bTF
        phi  = 0.35 * exp(-0.3x) + 0.55 * exp(-1.2x) + 0.10 * exp(-6.0x)
        zEff = max( Z * phi, zFloor )
        wb[i] = zEff - Z                        # the SCREENING part only; <= 0, as for the other fields
    end
    wb[1] = 0.
    wc = Radial.Potential("Thomas-Fermi screening", wb, grid)

    return( wc )
end


"""
`Basics.densityAtNucleus(orbital::Radial.Orbital, grid::Radial.Grid, nm::Nuclear.Model)`
    ... computes the electron density of a SINGLE orbital at the nucleus, averaged over the nuclear volume; a
        density::Float64 in atomic units (electrons per bohr^3, for one electron in that orbital) is returned.

        WHY AN AVERAGE AND NOT A LIMIT.  The quantity wanted is |psi(0)|^2, and one is tempted to take
        (P/r)^2 as r -> 0.  That works for s_1/2, whose large component behaves as P ~ r, but it is
        numerically hopeless for p_1/2: there the large component vanishes as r^2 and the density is carried
        by the SMALL component, Q ~ r, which a logarithmic grid resolves poorly near the origin.  Measured on
        Ho on 04-Sep-2026, (P/r)^2 for the s orbitals was flat to 0.2-1.6 % across the innermost grid points
        while (Q/r)^2 for the p_1/2 ones varied by 36 %, by a factor 8 and by a factor 20.  An INTEGRAL over
        the nuclear volume is stable where a limit is not, and it is also the physically right object: a
        nucleus has a finite size and the capture samples the electron density across it.

        THE DEFINITION.  With the nucleus taken as a homogeneously charged sphere of radius R = nm.radius,
        the volume density (P^2 + Q^2)/(4 pi r^2) averaged over that sphere is

            <|psi|^2>  =  int_0^R [ P(r)^2 + Q(r)^2 ] dr   /   ( 4 pi  int_0^R r^2 dr )

        since the 4 pi r^2 of the volume element cancels the 1/r^2 of the density.  BOTH integrals are formed
        with the same quadrature over the same points, so that the error of stopping at the last grid point
        inside R cancels between them; dividing by the analytic 4 pi R^3/3 instead leaves the result several
        percent low.  The p_1/2 contribution
        enters through Q and is a purely relativistic effect -- non-relativistically a p electron has no
        density at the nucleus at all, which is why p_1/2 orbitals take part in electron capture only in a
        relativistic treatment.

        A GUARD IS APPLIED rather than a silent result: if fewer than three grid points fall inside the
        nucleus the integral is meaningless and the function raises, naming the radius and the count.
"""
function Basics.densityAtNucleus(orbital::Radial.Orbital, grid::Radial.Grid, nm::Nuclear.Model)
    R = Defaults.convertUnits("length: from fm to atomic", nm.radius)
    R <= 0.   &&   error("Basics.densityAtNucleus(): the nuclear radius is $(nm.radius) fm; a point nucleus " *
                         "has no volume to average over, so use a uniform or Fermi model instead.")
    mtp = 0
    for  i = 1:min(length(orbital.P), grid.NoPoints)
        grid.r[i] <= R   &&   (mtp = i)
    end
    mtp < 3   &&   error("Basics.densityAtNucleus(): only $mtp grid points lie inside the nucleus " *
                         "(R = $R a.u.); refine rnt and h before trusting an integral over that region.")
    # THE NORMALISATION IS TAKEN FROM THE SAME QUADRATURE, not from the analytic R^3/3, and that is the whole trick. The volume average is
    # int (P^2+Q^2) dr / (4 pi int r^2 dr) over the nuclear interior; if both integrals are formed with the SAME weights over the SAME
    # points, the error made by stopping at the last grid point inside R cancels between them. Dividing instead by the exact 4 pi R^3/3 left
    # the hydrogenic anchor 5 % LOW, and hand-adding the missing sliver then overshot by 5-10 %, because grid.wr already covers part of it;
    # the self-normalised form needs no such correction.
    num = 0.;   den = 0.
    for  i = 1:mtp
        num = num + (orbital.P[i]^2 + orbital.Q[i]^2) * grid.wr[i]
        den = den + grid.r[i]^2 * grid.wr[i]
    end
    den <= 0.   &&   error("Basics.densityAtNucleus(): the nuclear-volume normalisation came out non-positive.")

    return( num / (4pi * den) )
end

