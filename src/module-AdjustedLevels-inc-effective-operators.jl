
"""
`AdjustedLevels.buildTreesOperatorMatrix(basis::Basis, idxCsf::Array{Int64,1})`
    ... builds the matrix of the TREES CORRECTION operator, alpha*L(L+1) (Trees, Phys. Rev. 83, 756 (1951)),
        the first and most commonly needed of the "effective second-order" operators used in complex-
        spectra fits (Cowan's RCE, and the broader Uylings/Raassen "orthogonal operator" family it belongs
        to -- see this module's own top docstring on where that family is heading) to model configuration-
        interaction and core-polarization effects WITHOUT an explicit, larger CSF space.

        L(L+1) is the eigenvalue of the TOTAL orbital angular momentum operator L^2. Rather than writing new
        angular-recoupling code for it, this builds it by transforming into JAC's own already-validated,
        LS-coupled (nonrelativistic) basis via `LSjj.generateNonrelativisticCsfList` and
        `LSjj.expandCsfRintoNonrelativisticBasis` -- the SAME building blocks `LSjj.expandLevelsIntoLS` and
        `DeepLearning.computeLSjjMultiplet` already use for the unrelated purpose of printing a level's LS
        character. L^2 is EXACTLY diagonal in that basis, with eigenvalue L(L+1) read off the total L that
        every `LSjj.CsfNR` carries as `shellLX[end]` -- the orbital coupling accumulated after ALL shells,
        closed ones included, have been coupled in, in `LSjj.generateNonrelativisticCsfList`'s own build-up
        order, so it is the TOTAL L of the whole CSF and not merely one shell's own. The matrix in the
        ORIGINAL (jj-coupled, relativistic) CSF basis is then the similarity transform
        `M[r,s] = sum_k U[r,k]*U[s,k]*L_k*(L_k+1)`, where `U[r,k]` is CSF r's (of `idxCsf`) own expansion
        coefficient onto the k-th nonrelativistic CSF -- automatically symmetric, and NEEDING NO RADIAL
        INTEGRAL AT ALL, unlike every class `buildParameterMatrices` itself builds: L^2 depends only on the
        shells' l-values and how they are coupled, never on the radial wavefunctions, which is exactly why
        this function's own signature carries no `nm::Nuclear.Model` or `grid::Radial.Grid` argument where
        `buildParameterMatrices` needs both.

        A single matrix is returned, upper-triangular by convention (only `r<=s` is filled; the caller reads
        it through `LinearAlgebra.Symmetric`, as every other two-body-class matrix in this file is):
        m::Array{Float64,2}.
"""
function  buildTreesOperatorMatrix(basis::Basis, idxCsf::Array{Int64,1})
    n = length(idxCsf)

    shellList = Basics.extractNonrelativisticShellList(basis.subshells)
    confList  = Basics.extractConfigurations(Basics.FromBasis(), basis)
    csfsNR    = LSjj.generateNonrelativisticCsfList(confList, shellList)
    basisNR   = LSjj.BasisNR(basis.NoElectrons, shellList, csfsNR)
    ncsfs     = length(basisNR.csfs)

    totalLL1 = zeros(Float64, ncsfs)
    for  k = 1:ncsfs
        Lval        = Basics.twice(basisNR.csfs[k].shellLX[end]) / 2.0
        totalLL1[k] = Lval * (Lval + 1.0)
    end

    U = zeros(Float64, n, ncsfs)
    for  r = 1:n
        csfR       = basis.csfs[idxCsf[r]]
        conf       = Basics.extractConfiguration(Basics.FromBasis(), basis, csfR)
        openShells = Basics.extractFromConfiguration(Basics.OpenShellNumber(), conf)
        U[r,:]     = LSjj.expandCsfRintoNonrelativisticBasis(openShells, csfR, basis, basisNR)
    end

    M = zeros(Float64, n, n)
    for  r = 1:n
        for  s = r:n
            M[r,s] = sum( U[r,k]*U[s,k]*totalLL1[k]  for  k = 1:ncsfs )
        end
    end

    return( M )
end


"""
`AdjustedLevels.fitWithTreesCorrection(sym::LevelSymmetry, basis::Basis, nm::Nuclear.Model, grid::Radial.Grid,
                                         targets::Array{Tuple{Int64,Float64},1}, source::String;
                                         determinacyThreshold::Float64=1.0e-6, maxIterations::Int64=20,
                                         tolerance::Float64=1.0e-6)`
    ... `fitOrthogonalParameters`, extended by ONE further parameter: `alpha`, the strength of the Trees
        correction `alpha*L(L+1)` built by `buildTreesOperatorMatrix`. THE TREES PARAMETER IS NOT A SCALE
        FACTOR AND MUST NOT BE WARM-STARTED LIKE ONE -- this is the one point where simply appending the
        Trees matrix to `buildParameterMatrices`'s own class list and handing it to `fitOrthogonalParameters`
        unchanged would be WRONG. Every ordinary Cowan class (F^k, G^k, R^k) already has an AB INITIO value
        in `basis`'s own Hamiltonian, so a scale factor of 1 on that class means "keep the ab initio value",
        and `fitOrthogonalParameters` warm-starts its whole uniform fit by bracketing that factor near 1 for
        exactly this reason. The Trees operator has NO ab initio counterpart at all -- `oneBody` and the
        ordinary classes do not contain it in any amount -- so its only physically honest starting point is
        alpha = 0 (no correction), not alpha = 1 (as much correction as an ab initio Coulomb integral, a
        value with no meaning here). This function therefore warm-starts the ORDINARY classes exactly as
        `fitOrthogonalParameters` does (a 1-D golden-section search for their shared uniform factor, bracketed
        near 1), but starts `alpha` at 0 and lets the full, multi-dimensional Gauss-Newton iteration move it
        from there -- which needs no separate bracket, unlike a 1-D golden-section search, since Gauss-Newton
        is told the local sensitivity (the Jacobian column for alpha) at every step rather than having to
        guess a search interval for a parameter with no natural scale.
        Raises an error if the Trees matrix is a multiple of the identity on this symmetry block (only one
        orbital L is possible here, so `alpha` has nothing to split) rather than returning a degenerate fit
        that pins alpha to a meaningless value -- the caller should use `fitOrthogonalParameters` instead in
        that case. A fm::AdjustedLevels.FittedMultipletOrthogonal is returned, exactly as from
        `fitOrthogonalParameters`: the Trees parameter appears in it as an ordinary `RadialParameter` carrying
        the class label `"alpha(Trees:L(L+1))"`, and its OWN orthogonal-mode composition and determinacy are
        read off the SAME converged sensitivity matrix as every other class, with no special-casing needed
        there, since the TOTAL SHIFT subtracts each class's own reference point (1 for the ordinary classes,
        0 for alpha) rather than a single shared one.
"""
function  fitWithTreesCorrection(sym::LevelSymmetry, basis::Basis, nm::Nuclear.Model, grid::Radial.Grid,
                                   targets::Array{Tuple{Int64,Float64},1}, source::String;
                                   determinacyThreshold::Float64=1.0e-6, maxIterations::Int64=20,
                                   tolerance::Float64=1.0e-6)
    isempty(targets)   &&   error("AdjustedLevels.fitWithTreesCorrection(): need at least one target level to fit against.")
    idxCsf, oneBody, parameterClasses, matrices = buildParameterMatrices(sym, basis, nm, grid)
    n = length(idxCsf)

    treesMatrix = buildTreesOperatorMatrix(basis, idxCsf)
    diagVals    = [ treesMatrix[i,i] for i = 1:n ]
    scale       = max(1.0, maximum(abs.(diagVals)))
    offDiag     = n > 1 ? maximum( abs(treesMatrix[i,j])  for i = 1:n  for j = i+1:n ) : 0.0
    if  (maximum(diagVals) - minimum(diagVals)) < 1.0e-10*scale   &&   offDiag < 1.0e-10*scale
        error("AdjustedLevels.fitWithTreesCorrection(): the Trees operator alpha*L(L+1) is a multiple of the " *
              "identity on this symmetry block -- only one orbital L occurs here, so alpha has nothing to " *
              "split. Use AdjustedLevels.fitOrthogonalParameters() instead.")
    end

    nOrdinary          = length(matrices)
    parameterClasses   = vcat(parameterClasses, "alpha(Trees:L(L+1))")
    matrices           = vcat(matrices, [treesMatrix])
    c0                 = vcat(ones(Float64, nOrdinary), [0.0])
    nParam             = length(matrices)
    auPerKayser        = 1.0 / Defaults.convertUnits("energy: from atomic to Kayser", 1.0)
    nTargets           = length(targets)

    function  rmsAt(cVecTrial::Array{Float64,1})
        total = copy(oneBody);   for  p = 1:nParam   total .+= cVecTrial[p] .* matrices[p]   end
        eig = Hamiltonian.diagonalizeCiMatrix(total, LevelSelection())
        rel = (sort(eig.values) .- sort(eig.values)[1]) ./ auPerKayser
        s = 0.0;   for  (idx, measured) in targets   s = s + (rel[idx] - measured)^2   end
        return( sqrt(s/length(targets)) )
    end
    cUniform, _ = nOrdinary == 0   ?   (1.0, 0.0)   :
                  goldenSectionMinimize(c -> rmsAt(vcat(fill(c, nOrdinary), [0.0])), 0.5, 1.5)

    cVec     = vcat(fill(cUniform, nOrdinary), [0.0])
    rmsPrev  = Inf
    bestCVec = copy(cVec);   bestRms = Inf
    bestEigC = nothing;   bestOrderC = nothing;   bestRelKayserC = Float64[]

    for  iteration = 1:maxIterations
        totalC = copy(oneBody);   for  p = 1:nParam   totalC .+= cVec[p] .* matrices[p]   end
        eigC   = Hamiltonian.diagonalizeCiMatrix(totalC, LevelSelection())
        orderC = sortperm(eigC.values)
        energiesC  = eigC.values[orderC]
        relKayserC = (energiesC .- energiesC[1]) ./ auPerKayser

        J = zeros(Float64, nTargets, nParam);   residual = zeros(Float64, nTargets)
        for  (row, (idx, measured)) in enumerate(targets)
            vec = eigC.vectors[orderC[idx]]
            for  p = 1:nParam   J[row, p] = (vec' * Symmetric(matrices[p]) * vec) / auPerKayser   end
            residual[row] = measured - relKayserC[idx]
        end
        rmsNow = sqrt(sum(residual.^2)/nTargets)

        if  rmsNow < bestRms
            bestRms = rmsNow;   bestCVec = copy(cVec)
            bestEigC = eigC;    bestOrderC = orderC;   bestRelKayserC = relKayserC
        end

        ( rmsNow < tolerance   ||   ( iteration > 1   &&   rmsNow >= rmsPrev - tolerance * max(rmsPrev, 1.0) ) )   &&   break
        rmsPrev = rmsNow

        F    = svd(J)
        sMax = isempty(F.S) ? 0.0 : maximum(F.S)
        deltaC = zeros(Float64, nParam)
        for  k = 1:length(F.S)
            F.S[k] <= determinacyThreshold * max(sMax, 1.0)   &&   continue
            deltaC .+= ( (F.U[:,k]' * residual) / F.S[k] ) .* F.V[:,k]
        end
        cVec = cVec .+ deltaC
    end

    cVec   = bestCVec;   eigC = bestEigC;   orderC = bestOrderC;   relKayserC = bestRelKayserC
    rmsBest = bestRms

    levels = Level[]
    for  (pos, ev) in enumerate(orderC)
        vector = zeros( length(basis.csfs) );   ns = 0
        for  r = 1:length(basis.csfs)
            if  LevelSymmetry(basis.csfs[r].J, basis.csfs[r].parity) == sym    ns = ns + 1;   vector[r] = eigC.vectors[ev][ns]   end
        end
        push!( levels, Level(sym.J, AngularM64(sym.J.num//sym.J.den), sym.parity, pos, eigC.values[orderC[pos]], 0., true, basis, vector) )
    end

    radialParameters = [ RadialParameter(parameterClasses[p], cVec[p]) for p = 1:nParam ]

    Jfinal = zeros(Float64, nTargets, nParam);   residualFinal = zeros(Float64, nTargets)
    for  (row, (idx, measured)) in enumerate(targets)
        vec = eigC.vectors[orderC[idx]]
        for  p = 1:nParam   Jfinal[row, p] = (vec' * Symmetric(matrices[p]) * vec) / auPerKayser   end
        residualFinal[row] = measured - relKayserC[idx]
    end
    Ffinal     = svd(Jfinal)
    totalShift = cVec .- c0

    orthogonalParameters = OrthogonalParameter[]
    for  k = 1:length(Ffinal.S)
        composition = [ (parameterClasses[p], Ffinal.V[p,k]) for p = 1:nParam ]
        push!( orthogonalParameters, OrthogonalParameter("mode $k", dot(Ffinal.V[:,k], totalShift), composition, Ffinal.S[k]) )
    end

    fitTargets = [ FitTarget(idx, measured, relKayserC[idx]) for (idx, measured) in targets ]

    return( FittedMultipletOrthogonal(Multiplet(string(sym)*"+ (fitted, Trees)", levels), radialParameters,
                                        orthogonalParameters, fitTargets, rmsBest, nTargets - nParam, source) )
end
