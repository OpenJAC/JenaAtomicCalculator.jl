
# Double photoionization of two active electrons outside a closed core.
#
# The two electrons move in the nonrelativistic field of the nucleus and of a frozen closed-shell core with exact exchange. Their mutual
# interaction is treated to all orders. The driven equation  (E - H) Psi = D Psi_0  is solved on a two-electron radial grid with exterior
# complex scaling, and the amplitudes for two free electrons follow from a surface integral over the real part of this grid.
#
# The photon acts on electron 1 only,  Psi = (1 + P12) F  with  (E - H) F = D_1 Psi_0,  so that the exchange of the two electrons is exact.


"""
`struct  PhotoDoubleIonization.RadialSpace`
    ... defines the one-electron radial basis: Lobatto shape functions in finite elements, with a complex-scaled part beyond the box.

    + lMax         ::Int64                          ... Maximum orbital angular momentum of each electron.
    + boxRadius    ::Float64                        ... Radius of the real part of the grid.
    + noReal       ::Int64                          ... Number of basis functions up to and including the box radius.
    + r            ::Array{ComplexF64,1}            ... Radial points.
    + sqrtWeight   ::Array{ComplexF64,1}            ... Square roots of the integration weights.
    + kinetic      ::Array{ComplexF64,2}            ... Matrix of -1/2 d^2/dr^2.
    + gradient     ::Array{ComplexF64,2}            ... Matrix of d/dr.
    + kernels      ::Array{Array{ComplexF64,2},1}   ... Values of r_<^k / r_>^(k+1) for k = 0, 1, ..., 2*lMax.
    + edgeDerivative ::Array{Float64,1}             ... Weights of the last points up to the box radius for the derivative at this radius.
    + edgeWeight   ::Float64                        ... Integration weight of the last real point, from the real side only.
"""
struct  RadialSpace
    lMax           ::Int64
    boxRadius      ::Float64
    noReal         ::Int64
    r              ::Array{ComplexF64,1}
    sqrtWeight     ::Array{ComplexF64,1}
    kinetic        ::Array{ComplexF64,2}
    gradient       ::Array{ComplexF64,2}
    kernels        ::Array{Array{ComplexF64,2},1}
    edgeDerivative ::Array{Float64,1}
    edgeWeight     ::Float64
end


"""
`struct  PhotoDoubleIonization.ActiveHamiltonian`
    ... defines the one-electron Hamiltonians of an active electron for l = 0, 1, ..., lMax.

    + coreShells   ::Array{Shell,1}                 ... Closed shells of the core; empty for a two-electron ion.
    + charge       ::Float64                        ... Charge of the nucleus and the core together.
    + core         ::Array{Array{ComplexF64,2},1}   ... Hamiltonians in the field of the core.
    + projectors   ::Array{Array{ComplexF64,2},1}   ... Projectors upon the space without the filled shells.
    + free         ::Array{Array{ComplexF64,2},1}   ... Hamiltonians in this space; the filled shells are moved to very high energies.
"""
struct  ActiveHamiltonian
    coreShells     ::Array{Shell,1}
    charge         ::Float64
    core           ::Array{Array{ComplexF64,2},1}
    projectors     ::Array{Array{ComplexF64,2},1}
    free           ::Array{Array{ComplexF64,2},1}
end


"""
`struct  PhotoDoubleIonization.Spectrum`
    ... defines the spectral representation  h = vectors * diag(energies) * inverse  of a one-electron Hamiltonian.
"""
struct  Spectrum
    energies       ::Array{ComplexF64,1}
    vectors        ::Array{ComplexF64,2}
    inverse        ::Array{ComplexF64,2}
end


"""
`PhotoDoubleIonization.Spectrum(h::Array{ComplexF64,2})`  ... constructor for the spectral representation of the matrix h.
"""
function Spectrum(h::Array{ComplexF64,2})
    wa = eigen(h)
    Spectrum(wa.values, wa.vectors, inv(wa.vectors))
end


"""
`struct  PhotoDoubleIonization.Repulsion`
    ... defines the electron-electron interaction for a given total L between all pairs (l1,l2) of angular momenta.

    + pairs        ::Array{Tuple{Int64,Int64},1}                         ... Pairs (l1,l2) of the two electrons.
    + blocks       ::Dict{Tuple{Int64,Int64}, Array{ComplexF64,2}}       ... Values at the grid points for each nonzero block of pairs.
"""
struct  Repulsion
    pairs          ::Array{Tuple{Int64,Int64},1}
    blocks         ::Dict{Tuple{Int64,Int64}, Array{ComplexF64,2}}
end


# A two-electron function is given by one matrix F[i,j] for each pair (l1,l2); i belongs to electron 1 and j to electron 2.
const TwoElectronFunction = Array{Array{ComplexF64,2},1}

addScaled(a, F::TwoElectronFunction, G::TwoElectronFunction) = [F[i] .+ a .* G[i]  for i = 1:length(F)]
bilinear(F::TwoElectronFunction, G::TwoElectronFunction)     = sum( sum(F[i] .* G[i])  for i = 1:length(F) )
hermitian(F::TwoElectronFunction, G::TwoElectronFunction)    = sum( dot(F[i], G[i])    for i = 1:length(F) )


"""
`PhotoDoubleIonization.lobattoElement(n::Int64)`
    ... to determine the n Lobatto points and weights in the interval [-1,1] as well as the derivative matrix of the Lagrange functions,
        D[i,j] = L_j'(x_i); a tuple (points::Array{Float64,1}, weights::Array{Float64,1}, D::Array{Float64,2}) is returned.
"""
function lobattoElement(n::Int64)
    wa = SymTridiagonal(zeros(n-2), [sqrt(k*(k+2) / ((2k+1)*(2k+3)))  for k = 1:n-3])
    x  = [-1.; eigvals(wa); 1.]
    w  = zeros(n);      D = zeros(n,n)
    for  i = 1:n
        pa = 1.;    pb = x[i]
        for  k = 2:n-1    pa, pb = pb, ((2k-1)*x[i]*pb - (k-1)*pa) / k    end
        w[i] = 2 / (n*(n-1)*pb^2)
    end
    c = [prod(x[j] - x[k]  for k = 1:n if k != j)  for j = 1:n]
    for  i = 1:n,  j = 1:n    if  i != j    D[i,j] = c[i] / (c[j] * (x[i] - x[j]))    end    end
    for  i = 1:n              D[i,i] = -sum(D[i,:])                                    end

    return( x, w, D )
end


"""
`PhotoDoubleIonization.generateElements(Z::Float64, charge::Float64, boxRadius::Float64, maxEnergy::Float64)`
    ... to determine the edges of the radial elements, see generateRadialSpace(); a tuple (edges::Array{Float64,1}, noInner::Int64) is
        returned, where noInner is the number of elements within the box.
"""
function generateElements(Z::Float64, charge::Float64, boxRadius::Float64, maxEnergy::Float64)
    # Eleven points resolve a phase of about 6 within one element
    maxWidth = min(5. / charge, 6. / sqrt(2*maxEnergy))
    edges    = [0.];    width = 0.8 / Z
    while  width < maxWidth  &&  edges[end] + width < boxRadius    push!(edges, edges[end] + width);    width = 2*width    end
    noOuter  = ceil(Int64, (boxRadius - edges[end]) / maxWidth)
    append!(edges, range(edges[end], boxRadius, length=noOuter+1)[2:end])
    noInner  = length(edges) - 1
    append!(edges, boxRadius .+ [3., 8., 16., 28., 45.] .* (2. / charge))

    return( edges, noInner )
end


"""
`PhotoDoubleIonization.generateRadialSpace(Z::Float64, charge::Float64, lMax::Int64, boxRadius::Float64, maxEnergy::Float64)`
    ... to generate the radial basis for a nucleus with charge Z and an ion with the given charge. The elements grow with r until their
        width resolves an electron with maxEnergy [Hartree]; a space::RadialSpace is returned.
"""
function generateRadialSpace(Z::Float64, charge::Float64, lMax::Int64, boxRadius::Float64, maxEnergy::Float64)
    n = 11;     angle = 30*pi/180;      x, w, D = lobattoElement(n)
    edges, noInner = generateElements(Z, charge, boxRadius, maxEnergy)
    noElements = length(edges) - 1;     N = noElements*(n-1) + 1
    r = zeros(ComplexF64, N);    wt = zeros(ComplexF64, N);    T = zeros(ComplexF64, N, N);    G = zeros(ComplexF64, N, N)
    for  e = 1:noElements
        phase = e > noInner ? cis(angle) : complex(1.);      h = (edges[e+1] - edges[e]) / 2;      o = (e-1)*(n-1)
        start = e > noInner ? boxRadius + phase*(edges[e] - boxRadius) : complex(edges[e])
        for  i = 1:n    r[o+i] = start + phase*h*(x[i]+1);       wt[o+i] = wt[o+i] + phase*h*w[i]    end
        for  i = 1:n,  j = 1:n
            T[o+i,o+j] = T[o+i,o+j] + sum(w[q]*D[q,i]*D[q,j]  for q = 1:n) / (2*phase*h)
            G[o+i,o+j] = G[o+i,o+j] + w[i]*D[i,j]
        end
    end
    # All functions vanish at the origin and at the end of the grid
    keep = 2:N-1;      sq = sqrt.(wt[keep]);      r = r[keep];      rEnd = boxRadius + cis(angle)*(edges[end] - boxRadius)
    T    = T[keep,keep] ./ (sq .* transpose(sq));      G = G[keep,keep] ./ (sq .* transpose(sq))
    # The Coulomb kernels follow from the Poisson equation in this basis, which is more accurate than their values at the points
    kernels = Array{ComplexF64,2}[]
    for  k = 0:2*lMax
        A  = inv(2 .* T + Diagonal(k*(k+1) ./ r.^2))
        rk = (r ./ rEnd).^k
        push!(kernels, (2k+1) .* A ./ ((r .* sq) .* transpose(r .* sq)) .+ (rk .* transpose(rk)) ./ rEnd)
    end
    hLast = (edges[noInner+1] - edges[noInner]) / 2

    return( RadialSpace(lMax, boxRadius, noInner*(n-1), r, sq, T, G, kernels, D[n,:] ./ hLast, hLast*w[n]) )
end


"""
`PhotoDoubleIonization.lowestStates(h::Array{ComplexF64,2}, n::Int64)`
    ... to determine the n lowest states of a one-electron Hamiltonian; an Array{Tuple{Float64,Array{ComplexF64,1}},1} of energies and
        normalized coefficients is returned.
"""
function lowestStates(h::Array{ComplexF64,2}, n::Int64)
    wa = eigen(h);      idx = sortperm(real.(wa.values))[1:n]
    return( [(real(wa.values[i]), wa.vectors[:,i] ./ sqrt(sum(wa.vectors[:,i].^2)))  for i in idx] )
end


"""
`PhotoDoubleIonization.directPotential(c::Array{ComplexF64,1}, space::RadialSpace)`
    ... to compute the electrostatic potential of an electron with coefficients c at all grid points; an Array{ComplexF64,1} is returned.
"""
directPotential(c::Array{ComplexF64,1}, space::RadialSpace) = space.kernels[1] * (c.^2)


"""
`PhotoDoubleIonization.nuclearHamiltonian(l::Int64, Z::Float64, space::RadialSpace)`
    ... to compute the matrix of -1/2 d^2/dr^2 + l(l+1)/(2r^2) - Z/r; an Array{ComplexF64,2} is returned.
"""
nuclearHamiltonian(l::Int64, Z::Float64, space::RadialSpace) = space.kinetic + Diagonal(l*(l+1) ./ (2 .* space.r.^2) .- Z ./ space.r)


"""
`PhotoDoubleIonization.coreHamiltonian(l::Int64, Z::Float64, orbitals::Dict{Shell,Array{ComplexF64,1}}, space::RadialSpace)`
    ... to compute the Hartree-Fock Hamiltonian of an electron with angular momentum l in the field of closed shells, including the
        nonlocal exchange; an Array{ComplexF64,2} is returned.
"""
function coreHamiltonian(l::Int64, Z::Float64, orbitals::Dict{Shell,Array{ComplexF64,1}}, space::RadialSpace)
    h = nuclearHamiltonian(l, Z, space)
    for  (sh, c)  in  orbitals
        h = h + Diagonal(2*(2*sh.l+1) .* directPotential(c, space))
        for  k = abs(l-sh.l):2:l+sh.l
            f = (2*sh.l+1) * AngularMomentum.Wigner_3j(l, k, sh.l, 0, 0, 0)^2
            h = h - f .* (c .* space.kernels[k+1] .* transpose(c))
        end
    end
    return( h )
end


"""
`PhotoDoubleIonization.generateCoreOrbitals(coreShells::Array{Shell,1}, Z::Float64, space::RadialSpace)`
    ... to generate the self-consistent orbitals of the closed-shell core; a tuple (orbitals::Dict{Shell,Array{ComplexF64,1}},
        energies::Dict{Shell,Float64}, totalEnergy::Float64) is returned.
"""
function generateCoreOrbitals(coreShells::Array{Shell,1}, Z::Float64, space::RadialSpace)
    orbitals = Dict{Shell,Array{ComplexF64,1}}();       energies = Dict{Shell,Float64}();       change = 1.
    lValues  = unique([sh.l  for sh in coreShells]);    screening = 0.8 .* (Z-1) .* (1 .- exp.(-1.2*Z^(1/3) .* space.r)) ./ space.r
    for  it = 0:100
        change = it == 0 ? 1. : 0.;     oldOrbitals = copy(orbitals)
        for  l in lValues
            shells = sort([sh  for sh in coreShells if sh.l == l],  by = sh -> sh.n)
            h      = it == 0 ? nuclearHamiltonian(l, Z, space) + Diagonal(screening) : coreHamiltonian(l, Z, oldOrbitals, space)
            for  (sh, (energy, c))  in  zip(shells, lowestStates(h, length(shells)))
                energies[sh] = energy
                if   it == 0    orbitals[sh] = c
                else            c      = sign(real(sum(c .* oldOrbitals[sh]))) .* c
                                change = max(change, maximum(abs.(c - oldOrbitals[sh])))
                                c      = 0.6 .* c + 0.4 .* oldOrbitals[sh];      orbitals[sh] = c ./ sqrt(sum(c.^2))
                end
            end
        end
        if  change < 1.0e-9    break    end
    end
    change < 1.0e-9   ||   error("PhotoDoubleIonization.generateCoreOrbitals(): the field of the core $(coreShells) did not converge; " *
                                 "the last change of the orbitals is $change.")
    totalEnergy = 0.
    for  (sh, c)  in  orbitals
        totalEnergy = totalEnergy + (2*sh.l+1) * (energies[sh] + real(sum(c .* (nuclearHamiltonian(sh.l, Z, space) * c))))
    end

    return( orbitals, energies, totalEnergy )
end


"""
`PhotoDoubleIonization.generateActiveHamiltonian(coreShells::Array{Shell,1}, Z::Float64, approach::TwoActiveElectrons, space::RadialSpace)`
    ... to generate the Hamiltonians of an active electron outside the closed core, including the core polarization if requested; the filled
        shells are excluded. A tuple (hamiltonian::ActiveHamiltonian, coreEnergies::Dict{Shell,Float64}, coreEnergy::Float64) is returned.
"""
function generateActiveHamiltonian(coreShells::Array{Shell,1}, Z::Float64, approach::TwoActiveElectrons, space::RadialSpace)
    N = length(space.r);    charge = Z - sum([2*(2*sh.l+1)  for sh in coreShells]; init=0)
    orbitals, coreEnergies, coreEnergy = generateCoreOrbitals(coreShells, Z, space)
    core = Array{ComplexF64,2}[];    projectors = Array{ComplexF64,2}[];    free = Array{ComplexF64,2}[]
    # The cutoff of the polarization potential is one far outside the core, also on the complex part of the grid
    cutoff(r) = real(r) > 8*approach.polarizationRadius ? 1. : 1. - exp(-(r/approach.polarizationRadius)^6)
    for  l = 0:space.lMax
        h = coreHamiltonian(l, Z, orbitals, space)
        if  approach.corePolarizability > 0.
            h = h - Diagonal(approach.corePolarizability .* cutoff.(space.r) ./ (2 .* space.r.^4))
        end
        noFilled = count(sh -> sh.l == l, coreShells);      filled = zeros(ComplexF64, N, N)
        if  noFilled > 0
            for  (energy, c)  in  lowestStates(h, noFilled)    filled = filled + c * transpose(c)    end
        end
        Q = Matrix{ComplexF64}(I, N, N) - filled
        push!(core, h);    push!(projectors, Q);    push!(free, noFilled > 0 ? Q*h*Q + 1.0e7 .* filled : h)
    end

    return( ActiveHamiltonian(coreShells, charge, core, projectors, free), coreEnergies, coreEnergy )
end


"""
`PhotoDoubleIonization.generateRepulsion(L::Int64, space::RadialSpace)`
    ... to generate the electron-electron interaction for the total orbital angular momentum L = 0 or 1; a Repulsion is returned.
"""
function generateRepulsion(L::Int64, space::RadialSpace)
    N      = length(space.r);     blocks = Dict{Tuple{Int64,Int64}, Array{ComplexF64,2}}()
    pairs  = [(la,lb)  for la = 0:space.lMax  for lb = 0:space.lMax  if  (L == 0 && la == lb) || (L == 1 && abs(la-lb) == 1)]
    for  i = 1:length(pairs),  j = 1:length(pairs)
        a, b = pairs[i];     c, d = pairs[j];     wa = zeros(ComplexF64, N, N);     nonzero = false
        for  k = 0:2*space.lMax
            f = reducedC(a,k,c) * reducedC(b,k,d);      if  f == 0.   continue   end
            f = f * (-1)^(c+b+L) * AngularMomentum.Wigner_6j(L, b, a, k, c, d)
            if  abs(f) > 1.0e-12    wa .+= f .* space.kernels[k+1];     nonzero = true    end
        end
        if  nonzero    blocks[(i,j)] = wa    end
    end

    return( Repulsion(pairs, blocks) )
end


"""
`PhotoDoubleIonization.reducedC(la::Int64, k::Int64, lb::Int64)`  ... to compute <la || C^(k) || lb>; a value::Float64 is returned.
"""
function reducedC(la::Int64, k::Int64, lb::Int64)
    if  isodd(la+k+lb)  ||  k < abs(la-lb)  ||  k > la+lb    return( 0. )    end
    return( (-1)^la * sqrt((2la+1)*(2lb+1)) * AngularMomentum.Wigner_3j(la, k, lb, 0, 0, 0) )
end


"""
`PhotoDoubleIonization.applyRepulsion(V::Repulsion, F::TwoElectronFunction)`  ... to compute V F; a TwoElectronFunction is returned.
"""
function applyRepulsion(V::Repulsion, F::TwoElectronFunction)
    G = [zeros(ComplexF64, size(f))  for f in F]
    for  ((i,j), block)  in  V.blocks    G[i] .+= block .* F[j]    end
    return( G )
end


"""
`PhotoDoubleIonization.applyGreen(E::Float64, first::Array{Spectrum,1}, second::Array{Spectrum,1}, pairs, F::TwoElectronFunction)`
    ... to compute  (E - h_1 - h_2)^-1 F  for two electrons without mutual interaction; a TwoElectronFunction is returned.
"""
function applyGreen(E::Float64, first::Array{Spectrum,1}, second::Array{Spectrum,1}, pairs::Array{Tuple{Int64,Int64},1},
                    F::TwoElectronFunction)
    G = Array{ComplexF64,2}[]
    for  (i, (la,lb))  in  enumerate(pairs)
        A = first[la+1];     B = second[lb+1]
        X = A.inverse * F[i] * transpose(B.inverse)
        X = X ./ (E .- A.energies .- transpose(B.energies))
        push!(G, A.vectors * X * transpose(B.vectors))
    end
    return( G )
end


"""
`PhotoDoubleIonization.solveLinear(A::Function, b::TwoElectronFunction; accuracy::Float64=1.0e-7, maxSteps::Int64=120)`
    ... to solve the linear equation  A(X) = b  iteratively by the generalized minimal residual method; X::TwoElectronFunction is returned.
"""
function solveLinear(A::Function, b::TwoElectronFunction; accuracy::Float64=1.0e-7, maxSteps::Int64=120)
    norm0 = sqrt(real(hermitian(b,b)));     Q = [[f ./ norm0  for f in b]];     H = zeros(ComplexF64, maxSteps+1, maxSteps)
    for  step = 1:maxSteps
        w = A(Q[step])
        for  i = 1:step    H[i,step] = hermitian(Q[i], w);      w = addScaled(-H[i,step], w, Q[i])    end
        H[step+1,step] = sqrt(real(hermitian(w,w)))
        rhs = zeros(ComplexF64, step+1);     rhs[1] = norm0;     Hs = H[1:step+1,1:step];     y = Hs \ rhs
        if  norm(Hs*y - rhs) < accuracy * norm0
            X = [zeros(ComplexF64, size(f))  for f in b]
            for  i = 1:step    X = addScaled(y[i], X, Q[i])    end
            return( X )
        end
        push!(Q, [f ./ H[step+1,step]  for f in w])
    end
    error("PhotoDoubleIonization.solveLinear(): no convergence within $maxSteps steps. This happens for photon energies very close to " *
          "the threshold; use a higher photon energy.")
end


"""
`PhotoDoubleIonization.generateInitialState(free::Array{Spectrum,1}, V::Repulsion, c::Array{ComplexF64,1}, energy::Float64,
                                            space::RadialSpace)`
    ... to generate the lowest ^1S state of two active electrons, starting from two electrons in the lowest state c of the ion with the
        given energy; a tuple (energy::Float64, F::TwoElectronFunction) is returned.
"""
function generateInitialState(free::Array{Spectrum,1}, V::Repulsion, c::Array{ComplexF64,1}, energy::Float64, space::RadialSpace)
    F      = [i == 1 ? c * transpose(c) : zeros(ComplexF64, length(c), length(c))  for i = 1:length(V.pairs)]
    # The trial energy lies below the state, since the correlation energy is smaller than one tenth of the independent-electron energy
    trialE = 1.1 * (2*energy + real(sum(c.^2 .* directPotential(c, space))));       E0 = 0.;     change = 1.
    for  it = 1:30
        b  = applyGreen(trialE, free, free, V.pairs, F)
        X  = solveLinear(f -> addScaled(-1., f, applyGreen(trialE, free, free, V.pairs, applyRepulsion(V, f))), b; accuracy=1.0e-9)
        En = trialE - real(bilinear(F,F) / bilinear(F,X));      change = abs(En - E0);      E0 = En
        F  = [f ./ sqrt(bilinear(X,X))  for f in X]
        if  change < 1.0e-9    break    end
    end
    change < 1.0e-9   ||   error("PhotoDoubleIonization.generateInitialState(): the energy of the initial state did not converge.")

    return( E0, F )
end


"""
`PhotoDoubleIonization.applyDipole(gauge::EmGauge, hamiltonian::ActiveHamiltonian, V0::Repulsion, V1::Repulsion, F::TwoElectronFunction,
                                   space::RadialSpace)`
    ... to apply the dipole operator of electron 1 to the initial state F. The length form is used for gauge = Babushkin, and the commutator
        [h, r] for gauge = Coulomb. This commutator is the velocity form if there is no core; for a core it contains also the current due to
        the nonlocal exchange, without which the two forms differ by about 10 % for beryllium. A TwoElectronFunction is returned.
"""
function applyDipole(gauge::EmGauge, hamiltonian::ActiveHamiltonian, V0::Repulsion, V1::Repulsion, F::TwoElectronFunction,
                     space::RadialSpace)
    N = length(space.r);     G = [zeros(ComplexF64, N, N)  for i = 1:length(V1.pairs)]
    for  (i, (a,b))  in  enumerate(V1.pairs),   (j, (c,d))  in  enumerate(V0.pairs)
        if  d != b  ||  abs(a-c) != 1    continue    end
        f = (-1)^(a+b+1) * AngularMomentum.Wigner_6j(a, 1, b, 0, c, 1) * reducedC(a, 1, c)
        if       gauge == Basics.Babushkin
            X = space.r .* F[j]
        elseif   gauge == Basics.Coulomb
            X = hamiltonian.core[a+1] * (space.r .* F[j]) - space.r .* (hamiltonian.core[c+1] * F[j])
        else
            error("PhotoDoubleIonization.applyDipole(): unsupported gauge $gauge.")
        end
        G[i] = G[i] + f .* (hamiltonian.projectors[a+1] * X)
    end
    return( G )
end


"""
`PhotoDoubleIonization.generateFreeWave(energy::Float64, l::Int64, hamiltonian::ActiveHamiltonian, space::RadialSpace)`
    ... to generate the regular wave of a free electron in the field of the core within the box, normalized per unit energy; a tuple
        (values::Array{Float64,1}, derivative::Float64) with the values at the real points and the derivative at the box radius is returned.
"""
function generateFreeWave(energy::Float64, l::Int64, hamiltonian::ActiveHamiltonian, space::RadialSpace)
    n  = space.noReal;     h = hamiltonian.free[l+1];     R0 = space.boxRadius
    # The wave has the value one at the box radius and is normalized afterwards
    A  = real.(h[1:n-1,1:n-1]) - energy*I;      c = -(A \ real.(h[1:n-1,n] .* space.sqrtWeight[n]))
    u  = [c ./ real.(space.sqrtWeight[1:n-1]); 1.];      nq = length(space.edgeDerivative);     du = dot(space.edgeDerivative, u[n-nq+1:n])
    # Amplitude y of the Coulomb wave from the Milne equation, integrated inwards from large r
    q(r)   = 2*energy + 2*hamiltonian.charge/r - l*(l+1)/r^2;       acc(r,y) = 1/y^3 - q(r)*y
    r  = max(4000., 2*R0);      y = 1 / sqrt(sqrt(q(r)));      yp = 0.;      k = sqrt(2*energy)
    while  r > R0 + 1.0e-9
        s  = max(-0.15/k, -0.002*max(1., r/20), R0-r)
        k1 = yp;             l1 = acc(r, y);              k2 = yp + s/2*l1;    l2 = acc(r+s/2, y+s/2*k1)
        k3 = yp + s/2*l2;    l3 = acc(r+s/2, y+s/2*k2);   k4 = yp + s*l3;      l4 = acc(r+s, y+s*k3)
        y  = y + s/6*(k1+2*k2+2*k3+k4);      yp = yp + s/6*(l1+2*l2+2*l3+l4);      r = r + s
    end
    norm0 = sqrt(2/pi) / sqrt( (u[n]/y)^2 + (y*du - yp*u[n])^2 )

    return( norm0 .* u, norm0*du )
end


"""
`PhotoDoubleIonization.emissionStrength(energy1::Float64, energy2::Float64, Psi::TwoElectronFunction, V::Repulsion,
                                        hamiltonian::ActiveHamiltonian, space::RadialSpace)`
    ... to compute the sum over all pairs (l1,l2) of |amplitude|^2 for two free electrons with the given energies. The amplitudes are
        integrals over the surface where one of the electrons is at the box radius; a value::Float64 is returned.
"""
function emissionStrength(energy1::Float64, energy2::Float64, Psi::TwoElectronFunction, V::Repulsion, hamiltonian::ActiveHamiltonian,
                          space::RadialSpace)
    n      = space.noReal;     nq = length(space.edgeDerivative);     last = n-nq+1:n;     sq = space.sqrtWeight[1:n];     strength = 0.
    waves1 = [generateFreeWave(energy1, l, hamiltonian, space)  for l = 0:space.lMax]
    waves2 = [generateFreeWave(energy2, l, hamiltonian, space)  for l = 0:space.lMax]
    weight = real.(sq.^2);     weight[n] = space.edgeWeight
    for  (i, (la,lb))  in  enumerate(V.pairs)
        f, df = waves1[la+1];      g, dg = waves2[lb+1];      P = Psi[i][1:n,1:n] ./ (sq .* transpose(sq))
        dP1   = transpose(P[last,:]) * space.edgeDerivative;      dP2 = P[:,last] * space.edgeDerivative
        amp   = 0.5 * sum(weight .* g .* (f[n] .* dP1 .- df .* P[n,:]))  +  0.5 * sum(weight .* f .* (g[n] .* dP2 .- dg .* P[:,n]))
        strength = strength + abs2(amp)
    end

    return( strength )
end


"""
`PhotoDoubleIonization.determineCoreShells(initialLevel::Level, finalLevel::Level)`
    ... to determine the closed shells of the final ion and to check that the initial level has just two more electrons in the lowest
        ^1S state outside these shells. An error is raised otherwise; an Array{Shell,1} is returned.
"""
function determineCoreShells(initialLevel::Level, finalLevel::Level)
    sa = "PhotoDoubleIonization with TwoActiveElectrons(): "
    initialLevel.basis.NoElectrons == finalLevel.basis.NoElectrons + 2   ||
        error(sa * "the final ion must have two electrons less than the initial level.")
    (LevelSymmetry(initialLevel.J, initialLevel.parity) == LevelSymmetry(0, Basics.plus)  &&
     LevelSymmetry(finalLevel.J, finalLevel.parity)     == LevelSymmetry(0, Basics.plus))   ||
        error(sa * "the initial and the final level must both have the symmetry 0+.")
    # Occupation of the nonrelativistic shells in the leading CSF of a level
    function occupation(level::Level)
        occ = Dict{Shell,Int64}();      if  level.basis.NoElectrons == 0    return( occ )    end
        csf = level.basis.csfs[ argmax(abs.(level.mc)) ]
        for  (i, subsh)  in  enumerate(level.basis.subshells)
            sh = Shell(subsh.n, Basics.subshell_l(subsh));      occ[sh] = get(occ, sh, 0) + csf.occupation[i]
        end
        return( occ )
    end
    finalOcc = occupation(finalLevel);      initialOcc = occupation(initialLevel)
    shells   = sort([sh  for (sh, q) in finalOcc if q > 0],  by = sh -> (sh.n, sh.l))
    for  sh in shells
        finalOcc[sh] == 2*(2*sh.l+1)   ||
            error(sa * "the shell $sh of the final ion is open. This approach needs a final ion with closed shells only; use " *
                       "SecondOrderSum() for open shells.")
        get(initialOcc, sh, 0) == finalOcc[sh]   ||
            error(sa * "the closed shell $sh of the final ion is not filled in the initial level.")
    end
    for  l in unique([sh.l  for sh in shells])
        ns = [sh.n  for sh in shells if sh.l == l]
        sort(ns) == collect(l+1:l+length(ns))   ||
            error(sa * "the core must contain the lowest shells for each orbital angular momentum.")
    end

    return( shells )
end


"""
`PhotoDoubleIonization.determineBoxRadius(approach::TwoActiveElectrons, charge::Float64, minEnergy::Float64)`
    ... to determine the radius of the box for two free electrons with the total energy minEnergy [Hartree]; slow electrons need a large
        box. The value of approach.boxRadius is taken if it is given; a value::Float64 is returned.
"""
function determineBoxRadius(approach::TwoActiveElectrons, charge::Float64, minEnergy::Float64)
    if  approach.boxRadius > 0.    return( approach.boxRadius )    end
    return( 120. / charge * clamp(charge / sqrt(8*minEnergy), 1/3, 1.) )
end


"""
`PhotoDoubleIonization.determineGridSize(approach::TwoActiveElectrons, Z::Float64, charge::Float64, minEnergy::Float64, maxEnergy::Float64)`
    ... to determine the number of radial functions of a grid that serves all total energies [Hartree] of the two free electrons between
        minEnergy and maxEnergy; a value::Int64 is returned.
"""
function determineGridSize(approach::TwoActiveElectrons, Z::Float64, charge::Float64, minEnergy::Float64, maxEnergy::Float64)
    edges, noInner = generateElements(Z, charge, determineBoxRadius(approach, charge, minEnergy), maxEnergy)
    return( 10 * (length(edges) - 1) - 1 )
end


"""
`PhotoDoubleIonization.groupEnergies(approach::TwoActiveElectrons, Z::Float64, charge::Float64, energies::Array{Float64,1})`
    ... to group the total energies [Hartree] of the two free electrons such that each group can share one radial grid. Slow electrons need
        a large box and fast electrons narrow elements, and both together a much larger grid than each of them alone. Neighboured energies
        are put together as long as the common grid is at most 20 % larger than the smallest grid of a single energy in this group. An
        Array{Array{Int64,1},1} with the indices of the energies in each group is returned.
"""
function groupEnergies(approach::TwoActiveElectrons, Z::Float64, charge::Float64, energies::Array{Float64,1})
    groups = Array{Int64,1}[];     smallest = 0
    for  i in sortperm(energies)
        single = determineGridSize(approach, Z, charge, energies[i], energies[i])
        if  length(groups) > 0  &&
            determineGridSize(approach, Z, charge, energies[groups[end][1]], energies[i]) <= 1.2 * min(smallest, single)
            push!(groups[end], i);     smallest = min(smallest, single)
        else
            push!(groups, [i]);        smallest = single
        end
    end

    return( groups )
end


"""
`PhotoDoubleIonization.estimateMemory(approach::TwoActiveElectrons, Z::Float64, charge::Float64, minEnergy::Float64, maxEnergy::Float64)`
    ... to estimate the memory [GB] of a computation with one grid for all total energies [Hartree] of the two free electrons between
        minEnergy and maxEnergy. All steps of the iterative solution are kept, and their number increases for a large box and slow
        electrons; it has been fitted to computations for helium with 13 to 80 steps. This is a lower limit, since Julia may use two to
        three times more as long as memory is free. A value::Float64 is returned.
"""
function estimateMemory(approach::TwoActiveElectrons, Z::Float64, charge::Float64, minEnergy::Float64, maxEnergy::Float64)
    boxRadius  = determineBoxRadius(approach, charge, minEnergy)
    noSteps    = min(120., 12. + 0.23 * charge * boxRadius * (minEnergy / charge^2)^(-0.3))
    noPairs    = 2 * approach.maxL
    noMatrices = (approach.maxL + 1)^2 + noPairs^2 + 50 + noPairs * (noSteps + 12)

    return( 1.3 * noMatrices * 16. * determineGridSize(approach, Z, charge, minEnergy, maxEnergy)^2 / 2^30 )
end


"""
`PhotoDoubleIonization.checkMemory(approach::TwoActiveElectrons, memory::Float64, available::Float64)`
    ... to check that the estimated memory [GB] is available; an error is raised otherwise, before the computation starts, unless this check
        is switched off by approach.checkMemory = false. Nothing is returned.
"""
function checkMemory(approach::TwoActiveElectrons, memory::Float64, available::Float64)
    if  memory <= available  ||  !approach.checkMemory    return( nothing )    end
    toGB(x) = @sprintf("%.1f", x)
    error("\n\nPhotoDoubleIonization with TwoActiveElectrons(): STOPPED before the computation, since it needs at least " *
          "$(toGB(memory)) GB of memory, but only $(toGB(available)) GB are available.\n"                              *
          ">>> Reduce maxL = $(approach.maxL) or boxRadius, omit the lowest photon energy, or close other programs.\n" *
          ">>> Use  checkMemory = false  in TwoActiveElectrons(..) in order to try it nevertheless.\n")
end


"""
`PhotoDoubleIonization.availableMemory()`
    ... to determine the memory [GB] that is available for a computation. The free memory is known reliably only for Linux; 70 % of the
        total memory are assumed otherwise. A value::Float64 is returned.
"""
function availableMemory()
    return( (Sys.islinux()  ?  Sys.free_memory()  :  0.7 * Sys.total_memory()) / 2^30 )
end


"""
`PhotoDoubleIonization.computeLines(approach::TwoActiveElectrons, finalMultiplet::Multiplet, initialMultiplet::Multiplet,
                                    nm::Nuclear.Model, grid::Radial.Grid, settings::PhotoDoubleIonization.Settings)`
    ... to compute the cross sections by solving the equation of two active electrons. The levels of the two multiplets only select the
        lines and define the core; all energies, orbitals and the initial state are generated on a separate radial grid, and the energies of
        the two electrons refer to the threshold obtained there. An Array{PhotoDoubleIonization.Line,1} is returned.
"""
function computeLines(approach::TwoActiveElectrons, finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model,
                      grid::Radial.Grid, settings::PhotoDoubleIonization.Settings)
    checkApproach(approach, nm, settings)
    newLines = PhotoDoubleIonization.Line[]
    omegas   = [Defaults.convertUnits("energy: to atomic", omega)  for omega in settings.photonEnergies]
    toUser(energy) = @sprintf("%.4f ", Defaults.convertUnits("energy: from atomic", energy)) * TableStrings.inUnits("energy")
    for  iLevel in initialMultiplet.levels,   fLevel in finalMultiplet.levels
        if  !Basics.selectLevelPair(iLevel, fLevel, settings.lineSelection)    continue    end
        coreShells = determineCoreShells(iLevel, fLevel)
        for  level in initialMultiplet.levels
            (level.J == iLevel.J  &&  level.parity == iLevel.parity  &&  level.energy < iLevel.energy - 1.0e-8)   &&
                error("PhotoDoubleIonization with TwoActiveElectrons(): only the lowest level 0+ can be ionized, but level " *
                      "$(iLevel.index) was selected.")
        end
        threshold = fLevel.energy - iLevel.energy;      indices = [i  for i = 1:length(omegas)  if  omegas[i] > threshold]
        if  length(indices) == 0
            println(">> No photon energy lies above the threshold $(toUser(threshold)) of line $(iLevel.index) - $(fLevel.index).")
            continue
        end
        charge    = nm.Z - fLevel.basis.NoElectrons;    energies = omegas[indices] .- threshold
        groups    = groupEnergies(approach, nm.Z, charge, energies)
        memory    = maximum( estimateMemory(approach, nm.Z, charge, extrema(energies[group])...)  for group in groups )
        available = availableMemory()
        println("\n>> Two active electrons: $(length(energies)) photon energies are computed on $(length(groups)) radial grid(s); " *
                "at least $(@sprintf("%.1f", memory)) GB of memory are needed, $(@sprintf("%.1f", available)) GB are available.")
        checkMemory(approach, memory, available)
        lines     = PhotoDoubleIonization.Line[]
        for  group in groups
            append!(lines, computeLinesOnGrid(approach, iLevel, fLevel, coreShells, omegas[indices[group]], nm, settings))
        end
        # Return the lines in the sequence of the given photon energies
        for  i in indices    append!(newLines, splice!(lines, findall(line -> line.photonEnergy == omegas[i], lines)))    end
    end

    return( newLines )
end


"""
`PhotoDoubleIonization.computeLinesOnGrid(approach::TwoActiveElectrons, iLevel::Level, fLevel::Level, coreShells::Array{Shell,1},
                                          omegas::Array{Float64,1}, nm::Nuclear.Model, settings::PhotoDoubleIonization.Settings)`
    ... to compute the cross sections of one line for all photon energies omegas [Hartree] with the same radial grid, cf. groupEnergies().
        An Array{PhotoDoubleIonization.Line,1} is returned.
"""
function computeLinesOnGrid(approach::TwoActiveElectrons, iLevel::Level, fLevel::Level, coreShells::Array{Shell,1},
                            omegas::Array{Float64,1}, nm::Nuclear.Model, settings::PhotoDoubleIonization.Settings)
    newLines  = PhotoDoubleIonization.Line[];           threshold = fLevel.energy - iLevel.energy
    toUser(energy) = @sprintf("%.4f ", Defaults.convertUnits("energy: from atomic", energy)) * TableStrings.inUnits("energy")
    charge    = nm.Z - fLevel.basis.NoElectrons
    boxRadius = determineBoxRadius(approach, charge, minimum(omegas) - threshold)
    space     = generateRadialSpace(nm.Z, charge, approach.maxL, boxRadius, maximum(omegas) - threshold)
    hamiltonian, coreEnergies, coreEnergy = generateActiveHamiltonian(coreShells, nm.Z, approach, space)
    ionStates = lowestStates(hamiltonian.free[1], 1);       eIon, cIon = ionStates[1]
    field     = Diagonal(directPotential(cIon, space))
    free      = [Spectrum(h)  for h in hamiltonian.free]
    # The slow electron shields the core for electron 1; this is only a start since the full interaction is iterated to convergence
    shielded  = [Spectrum(h + Q * field * Q)  for (h, Q) in zip(hamiltonian.free, hamiltonian.projectors)]
    V0        = generateRepulsion(0, space);      V1 = generateRepulsion(1, space)
    E0, Psi0  = generateInitialState(free, V0, cIon, eIon, space)
    coreName  = isempty(coreShells) ? "(none)" : join(string.(coreShells), " ")
    println("\n>> Two active electrons outside the core $coreName with charge $charge, maxL = $(approach.maxL), box radius = " *
            "$(@sprintf("%.1f", boxRadius)) a.u. and $(length(space.r)) radial functions:")
    println(">>   total energy of the core:                   $(@sprintf("%.5f", coreEnergy)) a.u.")
    println(">>   ionization energy of the singly-charged ion: $(toUser(-eIon))")
    println(">>   threshold for double ionization:            $(toUser(-E0))  ... from the given levels: $(toUser(threshold))")
    if  settings.printBefore    PhotoDoubleIonization.displaySharings(stdout, omegas, E0, settings)    end
    for  omega in omegas
        E = omega + E0
        if  E <= 0.
            println(">>   photon energy $(toUser(omega)) lies below the threshold for double ionization and is omitted.")
            continue
        end
        for  (sh, energy)  in  coreEnergies
            if  omega > -energy
                println(">>   WARNING: the photon energy $(toUser(omega)) can also ionize the core shell $sh, which is not included.")
            end
        end
        eSharings = Basics.determineEnergySharings(E, settings.NoEnergySharings);        dcs = Dict{EmGauge,Array{Float64,1}}()
        alpha     = Defaults.getDefaults("alpha");                                       total = Dict{EmGauge,Float64}()
        for  gauge in [Basics.Coulomb, Basics.Babushkin]
            D1    = applyDipole(gauge, hamiltonian, V0, V1, Psi0, space)
            green = F -> applyGreen(E, shielded, free, V1.pairs, F)
            shift = F -> addScaled(-1., applyRepulsion(V1, F), [field * f  for f in F])
            F     = solveLinear(X -> addScaled(-1., X, green(shift(X))), green(D1))
            Psi   = [F[i] + transpose(F[findfirst(==((lb,la)), V1.pairs)])  for (i, (la,lb)) in enumerate(V1.pairs)]
            factor       = gauge == Basics.Babushkin ? omega : 1/omega
            # The absorption by both electrons is twice that of electron 1. The differential cross section refers to the full range of
            # epsilon1, so that the total cross section is one half of its integral, as for the second-order sum.
            total[gauge] = -8*pi * alpha * factor * imag(bilinear(D1, Psi))
            dcs[gauge]   = [8*pi^2 * alpha * factor * emissionStrength(es[1], es[2], Psi, V1, hamiltonian, space)  for es in eSharings]
        end
        sharings  = PhotoDoubleIonization.Sharing[]
        for  (i, es)  in  enumerate(eSharings)
            differentialCs = EmProperty(dcs[Basics.Coulomb][i], dcs[Basics.Babushkin][i])
            push!(sharings, PhotoDoubleIonization.Sharing(omega, es[1], es[2], es[3], differentialCs,
                                                          PhotoDoubleIonization.PartialWavePair[]))
        end
        crossSection = EmProperty(0., 0.)
        for  sh in sharings    crossSection = crossSection + 0.5 * sh.weight * sh.differentialCs    end
        single    = EmProperty(total[Basics.Coulomb] - crossSection.Coulomb, total[Basics.Babushkin] - crossSection.Babushkin)
        push!(newLines, PhotoDoubleIonization.Line(iLevel, fLevel, omega, crossSection, single, sharings))
    end

    return( newLines )
end


"""
`PhotoDoubleIonization.checkApproach(approach::TwoActiveElectrons, nm::Nuclear.Model, settings::PhotoDoubleIonization.Settings)`
    ... to check that the parameters are within the domain of this approach; an error is raised otherwise and nothing is returned.
"""
function checkApproach(approach::TwoActiveElectrons, nm::Nuclear.Model, settings::PhotoDoubleIonization.Settings)
    sa = "PhotoDoubleIonization with TwoActiveElectrons(): "
    nm.Z <= 20.                                ||  error(sa * "this approach is nonrelativistic and restricted to nuclear charges Z <= 20.")
    settings.multipoles == [E1]                ||  error(sa * "only multipoles = [E1] is supported.")
    settings.NoEnergySharings > 0              ||  error(sa * "NoEnergySharings must be positive.")
    approach.maxL >= 1                         ||  error(sa * "maxL must be at least 1.")
    approach.boxRadius >= 0.                   ||  error(sa * "boxRadius must not be negative; 0. selects it automatically.")
    approach.corePolarizability >= 0.          ||  error(sa * "corePolarizability must not be negative.")
    approach.polarizationRadius > 0.           ||  error(sa * "polarizationRadius must be positive.")

    return( nothing )
end


"""
`PhotoDoubleIonization.displaySharings(stream::IO, omegas::Array{Float64,1}, E0::Float64, settings::PhotoDoubleIonization.Settings)`
    ... to display the photon energies and the energies of the two free electrons for an initial state with energy E0 with regard to the
        core; nothing is returned.
"""
function displaySharings(stream::IO, omegas::Array{Float64,1}, E0::Float64, settings::PhotoDoubleIonization.Settings)
    println(stream, "\n  Selected photon energies and energy sharings, all in " * TableStrings.inUnits("energy") * ":\n")
    println(stream, "        omega        epsilon_1      epsilon_2")
    for  omega in omegas
        if  omega + E0 <= 0.    continue    end
        for  es in Basics.determineEnergySharings(omega + E0, settings.NoEnergySharings)
            energies = [Defaults.convertUnits("energy: from atomic", en)  for en in (omega, es[1], es[2])]
            println(stream, "    ", join([@sprintf("%.5e", en)  for en in energies], "    "))
        end
    end

    return( nothing )
end
