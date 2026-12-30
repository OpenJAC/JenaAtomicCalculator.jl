
# Determinants, matrix elements and intermediate states for the double Auger decay.

# All electrons move in one local potential, and the bound (active) electrons are described by Slater determinants, i.e. by lists of
# electrons (i, 2m), where i numbers the orbitals of the workspace. The free electrons have the numbers noActive+1 and noActive+2, while the
# orbitals of the complete spectrum are never listed as electrons, since a sum over all of them is taken for each pair of matrix elements.


"""
`struct  DoubleAutoIonization.RadialOrbital`
    ... defines a type for a one-electron orbital whose components are given at all points of the grid.

    + kappa      ::Int64               ... relativistic angular quantum number.
    + P, Q       ::Array{Float64,1}    ... large and small component.
    + energy     ::Float64             ... orbital energy in the common potential [a.u.].
"""
struct  RadialOrbital
    kappa        ::Int64
    P            ::Array{Float64,1}
    Q            ::Array{Float64,1}
    energy       ::Float64
end


"""
`struct  DoubleAutoIonization.IonStates`
    ... defines a type for the eigenstates of the bound electrons with given numbers of electrons in the shells n, given 2M and parity.

    + determinants   ::Array{Array{Tuple{Int64,Int64},1},1}    ... determinants of these states.
    + vectors        ::Array{Float64,2}                        ... eigenvectors, one per column.
    + energies       ::Array{Float64,1}                        ... eigenvalues [a.u.].
"""
struct  IonStates
    determinants     ::Array{Array{Tuple{Int64,Int64},1},1}
    vectors          ::Array{Float64,2}
    energies         ::Array{Float64,1}
end


"""
`struct  DoubleAutoIonization.ModelLevel`
    ... defines a type for an initial or final level of the bound electrons in the common potential.

    + twoJ, parity   ::Int64                          ... twice the total angular momentum, and the parity as +1 or -1.
    + energy         ::Float64                        ... energy of the level in the common potential [a.u.].
    + states         ::Dict{Int64,IonStates}          ... one state for each 2M, as a single column.
"""
struct  ModelLevel
    twoJ             ::Int64
    parity           ::Int64
    energy           ::Float64
    states           ::Dict{Int64,IonStates}
end


"""
`mutable struct  DoubleAutoIonization.Workspace`
    ... defines a type for all orbitals in the common potential together with the integrals and states computed so far.

    + grid           ::Radial.Grid                    ... radial grid.
    + potential      ::Radial.Potential               ... common potential of the nucleus and the electrons.
    + screening      ::Array{Float64,1}               ... potential energy of an electron in the field of the other electrons.
    + subshells      ::Array{Subshell,1}              ... active subshells.
    + orbitals       ::Array{RadialOrbital,1}         ... active orbitals, followed by those of the two free electrons.
    + spectrum       ::Dict{Int64,...}                ... for each kappa, the components (as rows) and energies of all other orbitals.
    + primitives, storage                             ... B-splines and matrices for the free electrons.
    + angular, kernels, slater, fields, projections, sums   ... angular factors and integrals computed so far.
    + ions           ::Dict{Any,IonStates}            ... states of the bound electrons computed so far.
"""
mutable struct  Workspace
    grid             ::Radial.Grid
    potential        ::Radial.Potential
    screening        ::Array{Float64,1}
    subshells        ::Array{Subshell,1}
    orbitals         ::Array{RadialOrbital,1}
    spectrum         ::Dict{Int64, Tuple{Array{Float64,2},Array{Float64,2},Array{Float64,1}}}
    primitives       ::Bsplines.Primitives
    storage          ::Dict{String,Array{Float64,2}}
    angular          ::Dict{NTuple{5,Int64},Float64}
    kernels          ::Dict{NTuple{3,Int64},Array{Float64,1}}
    slater           ::Dict{NTuple{5,Int64},Float64}
    fields           ::Dict{NTuple{2,Int64},Float64}
    projections      ::Dict{NTuple{5,Int64},Array{Float64,1}}
    sums             ::Dict{Any,Array{ComplexF64,1}}
    ions             ::Dict{Any,IonStates}
end


"""
`DoubleAutoIonization.Workspace(subshells::Array{Subshell,1}, potential::Radial.Potential, nm::Nuclear.Model, grid::Radial.Grid,
                                maxKappa::Int64)`
    ... to compute the complete spectrum of one electron in the given potential for all |kappa| <= maxKappa, and to separate the active
        orbitals from all others. An error is raised if an active orbital is not bound. A workspace::DoubleAutoIonization.Workspace is
        returned.
"""
function Workspace(subshells::Array{Subshell,1}, potential::Radial.Potential, nm::Nuclear.Model, grid::Radial.Grid, maxKappa::Int64)
    levels    = KramersHeisenberg.oneElectronSpectrum(potential, AngularJ64(2*maxKappa - 1, 2), grid).levels
    nuclear   = Nuclear.nuclearPotential(nm, grid)
    screening = [i == 1  ?  0.  :  -(potential.Zr[i] - nuclear.Zr[i]) / grid.r[i]  for i = 1:grid.NoPoints]
    orbitals  = RadialOrbital[];    others = Dict{Int64,Array{RadialOrbital,1}}()
    for  subshell in subshells
        position = findfirst(level -> level.basis.subshells[1] == subshell, levels)
        if  isnothing(position)  ||  levels[position].energy >= 0.
            error("DoubleAutoIonization: the subshell $subshell is not bound in settings.potential.")
        end
        push!( orbitals, DoubleAutoIonization.radialOrbital(levels[position], grid) )
    end
    for  level in levels
        subshell = level.basis.subshells[1]
        # The negative-energy states, n > 5000, are left out.
        if  subshell in subshells  ||  subshell.n > 5000    continue    end
        push!( get!(others, subshell.kappa, RadialOrbital[]), DoubleAutoIonization.radialOrbital(level, grid) )
    end
    spectrum = Dict( kappa => (Matrix(reduce(hcat, [orb.P for orb in orbs])'), Matrix(reduce(hcat, [orb.Q for orb in orbs])'),
                               [orb.energy for orb in orbs])   for (kappa, orbs) in others )

    return( Workspace(grid, potential, screening, subshells, orbitals, spectrum, Bsplines.generatePrimitives(grid),
                      Dict{String,Array{Float64,2}}(), Dict{NTuple{5,Int64},Float64}(), Dict{NTuple{3,Int64},Array{Float64,1}}(),
                      Dict{NTuple{5,Int64},Float64}(), Dict{NTuple{2,Int64},Float64}(), Dict{NTuple{5,Int64},Array{Float64,1}}(),
                      Dict{Any,Array{ComplexF64,1}}(), Dict{Any,IonStates}()) )
end


"""
`DoubleAutoIonization.radialOrbital(level::Level, grid::Radial.Grid)`
    ... to extract the orbital of a level with one electron; the components are set to zero at all points beyond their given length. An
        orbital::DoubleAutoIonization.RadialOrbital is returned.
"""
function radialOrbital(level::Level, grid::Radial.Grid)
    orbital = level.basis.orbitals[level.basis.subshells[1]]
    function extend(component)
        values = zeros(grid.NoPoints);    n = min(grid.NoPoints, length(component));    values[1:n] = component[1:n]
        return( values )
    end

    return( RadialOrbital(orbital.subshell.kappa, extend(orbital.P), extend(orbital.Q), orbital.energy) )
end


"""
`DoubleAutoIonization.setFreeElectrons!(ws::Workspace, orbital1::RadialOrbital, orbital2::RadialOrbital)`
    ... to replace the orbitals of the two free electrons and to remove all integrals that depend on them. Nothing is returned.
"""
function setFreeElectrons!(ws::Workspace, orbital1::RadialOrbital, orbital2::RadialOrbital)
    na = length(ws.subshells);    resize!(ws.orbitals, na);    push!(ws.orbitals, orbital1, orbital2)
    filter!(pair -> all(i <= na  for i in pair.first[2:3]),  ws.kernels)
    filter!(pair -> all(i <= na  for i in pair.first[2:5]),  ws.slater)
    filter!(pair -> all(i <= na  for i in pair.first),       ws.fields)
    filter!(pair -> all(i <= na  for i in pair.first[2:4]),  ws.projections)
    empty!(ws.sums)

    return( nothing )
end


#################################################################################################################################
#################################################################################################################################


# One-electron quantities; twoj is 2j, and paritySign the parity of an orbital as +1 or -1.
orbitalL(kappa::Int64)   = kappa < 0  ?  -kappa - 1  :  kappa
twoj(kappa::Int64)       = 2 * abs(kappa) - 1
paritySign(kappa::Int64) = iseven(orbitalL(kappa))  ?  1  :  -1

density(ws::Workspace, a::Int64, b::Int64) = ws.orbitals[a].P .* ws.orbitals[b].P  .+  ws.orbitals[a].Q .* ws.orbitals[b].Q

# Ranks k for which the reduced matrix element <kappa_a || C^(k) || kappa_b> can be different from zero.
ranks(ka::Int64, kb::Int64) = abs(orbitalL(ka) - orbitalL(kb)) : 2 : (orbitalL(ka) + orbitalL(kb))


"""
`DoubleAutoIonization.angularFactor(ws::Workspace, ka::Int64, ma::Int64, k::Int64, kb::Int64, mb::Int64)`
    ... to compute the matrix element  <kappa_a m_a | C^(k)_q | kappa_b m_b>  with q = m_a - m_b and with ma, mb twice the magnetic quantum
        numbers. A value::Float64 is returned.
"""
function angularFactor(ws::Workspace, ka::Int64, ma::Int64, k::Int64, kb::Int64, mb::Int64)
    return( get!(ws.angular, (ka, ma, k, kb, mb)) do
        ja = twoj(ka);    jb = twoj(kb)
        if  isodd(orbitalL(ka) + k + orbitalL(kb))  ||  abs(ma - mb) > 2k  ||  !(abs(ja - jb) <= 2k <= ja + jb)
            0.
        else
            w3(m1, m2, m3) = AngularMomentum.Wigner_3j(ja//2, k, jb//2, m1//2, m2//2, m3//2)
            phase = iseven( div(ja - ma, 2) + div(ja + 1, 2) )  ?  1.  :  -1.
            phase * sqrt((ja+1.) * (jb+1.)) * w3(1, 0, -1) * w3(-ma, ma - mb, mb)
        end
    end )
end


# Kernel y^k_ab(r) / r of the Coulomb interaction, Slater integral R^k(ab;de), and matrix element of the screening potential.
function kernel(ws::Workspace, k::Int64, a::Int64, b::Int64)
    return( get!(() -> Bsplines.ykOnGrid(k, density(ws, a, b), 2, ws.grid.NoPoints, ws.grid.NoPoints, ws.grid), ws.kernels,
                 (k, minmax(a, b)...)) )
end

function slaterIntegral(ws::Workspace, k::Int64, a::Int64, b::Int64, d::Int64, e::Int64)
    return( get!(() -> sum(density(ws, b, e) .* ws.grid.wr .* kernel(ws, k, a, d)), ws.slater, (k, a, b, d, e)) )
end

function screeningIntegral(ws::Workspace, a::Int64, b::Int64)
    if  ws.orbitals[a].kappa != ws.orbitals[b].kappa    return( 0. )    end
    return( get!(() -> sum(density(ws, a, b) .* ws.grid.wr .* ws.screening), ws.fields, minmax(a, b)) )
end


"""
`DoubleAutoIonization.coulombElement(ws::Workspace, a::Tuple{Int64,Int64}, b::Tuple{Int64,Int64}, d::Tuple{Int64,Int64},
                                     e::Tuple{Int64,Int64})`
    ... to compute the antisymmetric matrix element  <a b | 1/r_12 | d e> - <a b | 1/r_12 | e d>  of the Coulomb interaction. A
        value::Float64 is returned.
"""
function coulombElement(ws::Workspace, a::Tuple{Int64,Int64}, b::Tuple{Int64,Int64}, d::Tuple{Int64,Int64}, e::Tuple{Int64,Int64})
    function direct(a, b, d, e)
        if  a[2] + b[2] != d[2] + e[2]    return( 0. )    end
        ka, kb, kd, ke = (ws.orbitals[x[1]].kappa  for x in (a, b, d, e));    value = 0.
        for  k in ranks(ka, kd)
            if  !(k in ranks(kb, ke))    continue    end
            factor = angularFactor(ws, ka, a[2], k, kd, d[2]) * angularFactor(ws, kb, b[2], k, ke, e[2])
            if  factor == 0.             continue    end
            value  = value + (iseven( div(a[2] - d[2], 2) ) ? factor : -factor) * slaterIntegral(ws, k, a[1], b[1], d[1], e[1])
        end
        return( value )
    end

    return( direct(a, b, d, e) - direct(a, b, e, d) )
end


# One-electron part: orbital energy minus the screening potential, which is replaced by the interaction with all other electrons.
function oneElectronElement(ws::Workspace, a::Tuple{Int64,Int64}, b::Tuple{Int64,Int64})
    if  a[2] != b[2]  ||  ws.orbitals[a[1]].kappa != ws.orbitals[b[1]].kappa    return( 0. )    end
    return( (a[1] == b[1] ? ws.orbitals[a[1]].energy : 0.) - screeningIntegral(ws, a[1], b[1]) )
end


"""
`DoubleAutoIonization.permutationSign(list::Array{Tuple{Int64,Int64},1}, reference::Array{Tuple{Int64,Int64},1})`
    ... to determine the sign +1 or -1 of the permutation that brings the electrons of list into the sequence of the reference, and 0 if the
        two lists contain different electrons.
"""
function permutationSign(list::Array{Tuple{Int64,Int64},1}, reference::Array{Tuple{Int64,Int64},1})
    positions = [findfirst(==(electron), list)  for electron in reference]
    if  any(isnothing, positions)    return( 0 )    end
    sign = 1
    for  i = 1:length(positions),  j = i+1:length(positions)
        if  positions[i] > positions[j]    sign = -sign    end
    end

    return( sign )
end


"""
`DoubleAutoIonization.determinantElement(ws::Workspace, da::Array{Tuple{Int64,Int64},1}, db::Array{Tuple{Int64,Int64},1})`
    ... to compute the matrix element  <da | H | db>  of the many-electron Dirac-Coulomb Hamiltonian by the Slater-Condon rules; it includes
        the difference between the common potential and the interaction with the other electrons. Free electrons that occur in both
        determinants are allowed only if they differ in another electron, since the diagonal element is not defined for them. A
        value::Float64 is returned.
"""
function determinantElement(ws::Workspace, da::Array{Tuple{Int64,Int64},1}, db::Array{Tuple{Int64,Int64},1})
    onlyA = filter(x -> !(x in db), da);    onlyB = filter(x -> !(x in da), db);    n = length(onlyA)
    if  n > 2    return( 0. )    end
    replaced = copy(db)
    for  (a, b) in zip(onlyA, onlyB)    replaced[findfirst(==(b), replaced)] = a    end
    sign = permutationSign(replaced, da)
    if      n == 2
        return( sign * coulombElement(ws, onlyA[1], onlyA[2], onlyB[1], onlyB[2]) )
    elseif  n == 1
        a = onlyA[1];    b = onlyB[1]
        return( sign * (oneElectronElement(ws, a, b) + sum((coulombElement(ws, a, x, b, x)  for x in db  if x != b); init=0.)) )
    else
        pairs = sum((coulombElement(ws, da[i], da[j], da[i], da[j])  for i = 1:length(da)  for j = i+1:length(da)); init=0.)
        return( sign * (sum((oneElectronElement(ws, x, x)  for x in da); init=0.) + pairs) )
    end
end


"""
`DoubleAutoIonization.spectrumElements(ws::Workspace, da::Array{Tuple{Int64,Int64},1}, kappa::Int64, m::Int64,
                                       db::Array{Tuple{Int64,Int64},1})`
    ... to compute the matrix elements  <da, x | H | db>  for all orbitals x = (kappa m) of the complete spectrum at once, where x is the
        last electron of the determinant and is always changed by the interaction. The elements are a sum of terms  factor * projection[x],
        and a terms::Array{Tuple{Float64,NTuple{5,Int64}},1} is returned with the factors and the keys of the projections; see
        DoubleAutoIonization.projection().
"""
function spectrumElements(ws::Workspace, da::Array{Tuple{Int64,Int64},1}, kappa::Int64, m::Int64, db::Array{Tuple{Int64,Int64},1})
    terms = Tuple{Float64,NTuple{5,Int64}}[]
    onlyA = filter(x -> !(x in db), da);    onlyB = filter(x -> !(x in da), db)
    # If all electrons of da belong to db, x would be reached by a single excitation, which does not occur for any double Auger decay.
    if  length(onlyA) != 1    return( terms )    end
    x = (0, 0);    a = onlyA[1];    replaced = copy(db)
    replaced[findfirst(==(onlyB[1]), replaced)] = a;    replaced[findfirst(==(onlyB[2]), replaced)] = x
    sign = permutationSign(replaced, vcat(da, [x]))
    for  (d, e, phase) in ((onlyB[1], onlyB[2], sign), (onlyB[2], onlyB[1], -sign))
        # <a x | 1/r_12 | d e>
        if  a[2] + m != d[2] + e[2]      continue    end
        ka, kd, ke = (ws.orbitals[y[1]].kappa  for y in (a, d, e))
        for  k in ranks(ka, kd)
            if  !(k in ranks(kappa, ke))    continue    end
            factor = angularFactor(ws, ka, a[2], k, kd, d[2]) * angularFactor(ws, kappa, m, k, ke, e[2])
            if  factor == 0.             continue    end
            push!( terms, (phase * (iseven( div(a[2] - d[2], 2) ) ? factor : -factor), (k, minmax(a[1], d[1])..., e[1], kappa)) )
        end
    end

    return( terms )
end


# Radial integrals  <x | y^k_ab / r | d>  for all orbitals x of the complete spectrum with the given kappa.
function projection(ws::Workspace, key::NTuple{5,Int64})
    return( get!(ws.projections, key) do
        k, a, b, d, kappa = key
        wa = kernel(ws, k, a, b) .* ws.grid.wr;    P, Q, _ = ws.spectrum[kappa]
        P * (wa .* ws.orbitals[d].P)  .+  Q * (wa .* ws.orbitals[d].Q)
    end )
end


#################################################################################################################################
#################################################################################################################################


"""
`DoubleAutoIonization.determinants(ws::Workspace, occupation::Dict{Int64,Int64}, twoM::Int64, parity::Int64)`
    ... to generate all determinants of the active subshells with the given numbers of electrons in the shells n, with total projection
        twoM/2 and the given parity. An Array{Array{Tuple{Int64,Int64},1},1} is returned.
"""
function determinants(ws::Workspace, occupation::Dict{Int64,Int64}, twoM::Int64, parity::Int64)
    combinations(list, n) = n == 0  ?  [Tuple{Int64,Int64}[]]  :
                            [vcat(list[i:i], rest)  for i = 1:length(list)  for rest in combinations(list[i+1:end], n-1)]
    products = [Tuple{Int64,Int64}[]]
    for  n in sort(collect(keys(occupation)))
        electrons = [(i, m)  for (i, subshell) in enumerate(ws.subshells)  if subshell.n == n
                             for m = -twoj(subshell.kappa):2:twoj(subshell.kappa)]
        products  = [vcat(first, second)  for first in products  for second in combinations(electrons, occupation[n])]
    end
    fits(det) = sum((x[2]  for x in det); init=0) == twoM  &&
                prod((paritySign(ws.orbitals[x[1]].kappa)  for x in det); init=1) == parity

    return( filter(fits, products) )
end


"""
`DoubleAutoIonization.ionStates(ws::Workspace, occupation::Dict{Int64,Int64}, twoM::Int64, parity::Int64)`
    ... to diagonalize the Hamiltonian for all determinants with the given numbers of electrons in the shells n. The states are kept in the
        workspace. A states::DoubleAutoIonization.IonStates is returned, which is empty if there are no such determinants.
"""
function ionStates(ws::Workspace, occupation::Dict{Int64,Int64}, twoM::Int64, parity::Int64)
    return( get!(() -> DoubleAutoIonization.diagonalize(ws, DoubleAutoIonization.determinants(ws, occupation, twoM, parity)), ws.ions,
                 (sort(collect(occupation)), twoM, parity)) )
end


function diagonalize(ws::Workspace, dets::Array{Array{Tuple{Int64,Int64},1},1})
    if  isempty(dets)    return( IonStates(dets, zeros(0,0), Float64[]) )    end
    n = length(dets);    matrix = zeros(n, n)
    for  i = 1:n,  j = i:n    matrix[i,j] = matrix[j,i] = DoubleAutoIonization.determinantElement(ws, dets[i], dets[j])    end
    eigen = LinearAlgebra.eigen( LinearAlgebra.Symmetric(matrix) )

    # Degenerate states belong to different magnetic substates of the determinants and shall have exactly the same energy.
    return( IonStates(dets, eigen.vectors, round.(eigen.values, digits=9)) )
end


"""
`DoubleAutoIonization.modelLevels(ws::Workspace, multiplet::Multiplet)`
    ... to find for each level of the given multiplet the corresponding level in the common potential. The Hamiltonian is diagonalized for
        the same configurations as in the multiplet, and the levels are identified by J, parity and their sequence in energy. A
        levels::Array{DoubleAutoIonization.ModelLevel,1} is returned in the sequence of the multiplet.
"""
function modelLevels(ws::Workspace, multiplet::Multiplet)
    # Configurations as the numbers of electrons in the shells (n, l)
    shellOf(subshell) = (subshell.n, orbitalL(subshell.kappa))
    function shellOccupation(pairs)
        wa = Dict{Tuple{Int64,Int64},Int64}()
        for  (subshell, occ) in pairs    if  occ > 0    wa[shellOf(subshell)] = get(wa, shellOf(subshell), 0) + occ    end    end
        return( wa )
    end
    configs     = unique( [shellOccupation(zip(level.basis.subshells, csf.occupation))
                           for level in multiplet.levels  for csf in level.basis.csfs] )
    occupations = DoubleAutoIonization.shellNumbers(multiplet)
    spaces      = Dict{Tuple{Int64,Int64},IonStates}()
    function space(twoM, parity)
        return( get!(spaces, (twoM, parity)) do
            dets = reduce(vcat, [DoubleAutoIonization.determinants(ws, occupation, twoM, parity)  for occupation in occupations])
            dets = filter(det -> shellOccupation([(ws.subshells[x[1]], 1)  for x in det]) in configs, dets)
            DoubleAutoIonization.diagonalize(ws, dets)
        end )
    end
    # A level J appears for all M <= J; its energy is thus found for M = J but not for M = J + 1.
    function energies(twoJ, parity)
        values = copy( space(twoJ, parity).energies )
        for  energy in space(twoJ + 2, parity).energies    deleteat!( values, argmin(abs.(values .- energy)) )    end
        return( values )
    end

    levels = ModelLevel[]
    for  level in multiplet.levels
        twoJ     = Basics.twice(level.J);    parity = level.parity == Basics.plus  ?  1  :  -1
        same     = sort( [lev.energy  for lev in multiplet.levels  if lev.J == level.J  &&  lev.parity == level.parity] )
        position = findfirst(==(level.energy), same);    values = energies(twoJ, parity)
        if  position > length(values)
            error("DoubleAutoIonization: level $(level.index) with J = $(level.J) was not found in the common potential.")
        end
        states   = Dict{Int64,IonStates}()
        for  twoM = -twoJ:2:twoJ
            wa = space(twoM, parity);    found = findall(energy -> abs(energy - values[position]) < 1.0e-7, wa.energies)
            if  length(found) != 1
                error("DoubleAutoIonization: level $(level.index) with J = $(level.J) is degenerate with another level.")
            end
            states[twoM] = IonStates(wa.determinants, wa.vectors[:,found], wa.energies[found])
        end
        push!( levels, ModelLevel(twoJ, parity, values[position], states) )
    end

    return( levels )
end


"""
`DoubleAutoIonization.shellNumbers(multiplet::Multiplet)`
    ... to determine all different numbers of electrons in the shells n that occur in the given multiplet. An Array{Dict{Int64,Int64},1} is
        returned.
"""
function shellNumbers(multiplet::Multiplet)
    occupations = Dict{Int64,Int64}[]
    for  level in multiplet.levels,  csf in level.basis.csfs
        occupation = Dict{Int64,Int64}()
        for  (subshell, occ) in zip(level.basis.subshells, csf.occupation)
            if  occ > 0    occupation[subshell.n] = get(occupation, subshell.n, 0) + occ    end
        end
        push!( occupations, occupation )
    end

    return( unique(occupations) )
end


# Numbers of electrons in the shells n for a single determinant.
function shellNumbers(ws::Workspace, det::Array{Tuple{Int64,Int64},1})
    return( Dict( n => count(x -> ws.subshells[x[1]].n == n, det)  for n in unique([ws.subshells[x[1]].n  for x in det]) ) )
end


"""
`DoubleAutoIonization.shellDistributions(ws::Workspace, number::Int64)`
    ... to determine all possibilities to distribute the given number of electrons over the active shells n. An
        Array{Dict{Int64,Int64},1} is returned.
"""
function shellDistributions(ws::Workspace, number::Int64)
    capacity(n) = sum( twoj(subshell.kappa) + 1  for subshell in ws.subshells  if subshell.n == n )
    function distributions(number, list)
        if  isempty(list)    return( number == 0  ?  [Dict{Int64,Int64}()]  :  Dict{Int64,Int64}[] )    end
        return( [merge(Dict(list[1] => occ), rest)  for occ = 0:min(number, capacity(list[1]))
                                                    for rest in distributions(number - occ, list[2:end])] )
    end

    return( distributions(number, sort( unique([subshell.n  for subshell in ws.subshells]) )) )
end


"""
`DoubleAutoIonization.intermediateOccupations(ws::Workspace, initial::Array{Dict{Int64,Int64},1}, final::Array{Dict{Int64,Int64},1})`
    ... to determine the numbers of electrons in the shells n for all intermediate states that can be reached from an initial level and
        from which a final level can be reached, in both cases by an interaction that changes at most two electrons. For a decay with N
        electrons, the five types of states are

            :B  N   bound electrons;
            :K  N-1 bound electrons and one in the complete spectrum;             :S  N-1 bound electrons and one of the free electrons;
            :D  N-2 bound electrons, one free electron and one in the spectrum;   :Q  N-2 bound electrons and both free electrons.

        A Dict{Symbol,Array{Dict{Int64,Int64},1}} is returned. An error is raised if the initial and final levels do not differ by three
        electrons, since the decay is then not of second order.
"""
function intermediateOccupations(ws::Workspace, initial::Array{Dict{Int64,Int64},1}, final::Array{Dict{Int64,Int64},1})
    shells      = sort( unique([subshell.n  for subshell in ws.subshells]) )
    # Number of electrons in a that have to be removed or changed in order to obtain b
    lost(a, b)  = sum( max(0, get(a, n, 0) - get(b, n, 0))  for n in shells )
    for  a in initial,  b in final
        if  lost(a, b) < 3
            error("DoubleAutoIonization: the initial and final configurations must differ by three electrons.")
        end
    end
    number = sum( values(initial[1]) );    result = Dict{Symbol,Array{Dict{Int64,Int64},1}}()
    # The spectrum orbital is always changed in the second step, together with not more than one bound electron.
    for  (type, removed, changes) in ((:B, 0, 2), (:K, 1, 1), (:S, 1, 2), (:D, 2, 1), (:Q, 2, 2))
        result[type] = filter(occ -> any(lost(a, occ) <= 2  for a in initial)  &&  any(lost(occ, b) <= changes  for b in final),
                              DoubleAutoIonization.shellDistributions(ws, number - removed))
    end

    return( result )
end


#################################################################################################################################
#################################################################################################################################


"""
`DoubleAutoIonization.firstStep(ws::Workspace, det::Array{Tuple{Int64,Int64},1}, initial::IonStates)`
    ... to compute the matrix element  <det | H | initial>  for a determinant of the intermediate states. A value::Float64 is returned.
"""
function firstStep(ws::Workspace, det::Array{Tuple{Int64,Int64},1}, initial::IonStates)
    return( sum(initial.vectors[i,1] * determinantElement(ws, det, initial.determinants[i])  for i = 1:length(initial.determinants)) )
end


"""
`DoubleAutoIonization.spectatorAmplitude(ws::Workspace, states::IonStates, free::Array{Tuple{Int64,Int64},1}, energy::Float64,
                                         initial::IonStates, final::IonStates, active::Array{Tuple{Int64,Int64},1})`
    ... to compute the second-order amplitude for intermediate states with the given bound electrons, while the free electrons, if any, were
        emitted in the first step and take no part in the second one. The energy is that of the initial level minus the kinetic energies
        of these free electrons, and active is the list of the free electrons that are emitted in the second step. A value::Float64 is
        returned.
"""
function spectatorAmplitude(ws::Workspace, states::IonStates, free::Array{Tuple{Int64,Int64},1}, energy::Float64,
                            initial::IonStates, final::IonStates, active::Array{Tuple{Int64,Int64},1})
    if  isempty(states.determinants)    return( 0. )    end
    second  = [sum(final.vectors[f,1] * determinantElement(ws, vcat(final.determinants[f], active), det)
                   for f = 1:length(final.determinants))   for det in states.determinants]
    if  all(iszero, second)             return( 0. )    end
    first   = [firstStep(ws, vcat(det, free), initial)  for det in states.determinants]

    return( sum( (states.vectors' * second) .* (states.vectors' * first) ./ (energy .- states.energies) ) )
end


"""
`DoubleAutoIonization.spectrumWeights(ws::Workspace, states::IonStates, first::Array, second::Array)`
    ... to combine the terms of the first and second step for intermediate states with one electron in the complete spectrum. For each
        energy of the bound electrons, all pairs of projections are listed with their weight. An array of tuples (energy, weights) is
        returned with weights::Dict{Tuple{NTuple{5,Int64},NTuple{5,Int64}},Float64}.
"""
function spectrumWeights(ws::Workspace, states::IonStates, first::Array, second::Array)
    result = Tuple{Float64,Dict{Tuple{NTuple{5,Int64},NTuple{5,Int64}},Float64}}[];    noDets = length(states.determinants)
    # Components of each projection in the eigenstates of the bound electrons
    function components(steps)
        wa = Dict{NTuple{5,Int64},Array{Float64,1}}()
        for  p = 1:noDets,  (factor, key) in steps[p]
            wb = get!(() -> zeros(noDets), wa, key)
            for  s = 1:noDets    wb[s] += factor * states.vectors[p,s]    end
        end
        return( wa )
    end
    firstComponents = components(first);    secondComponents = components(second)
    for  energy in unique(states.energies)
        same    = findall(==(energy), states.energies)
        weights = Dict{Tuple{NTuple{5,Int64},NTuple{5,Int64}},Float64}()
        for  (u, cu) in firstComponents,  (v, cv) in secondComponents
            weight = sum(cu[s] * cv[s]  for s in same)
            if  abs(weight) > 1.0e-13    weights[(u, v)] = weight    end
        end
        if  !isempty(weights)    push!( result, (energy, weights) )    end
    end

    return( result )
end


"""
`DoubleAutoIonization.amplitude(ws::Workspace, occupations::Dict{Symbol,Array{Dict{Int64,Int64},1}}, energy::Float64, initial::IonStates,
                                parityi::Int64, final::IonStates, m1::Int64, m2::Int64; types=[:B, :K, :S, :D, :Q])`
    ... to compute the second-order amplitude

            Sum_n  <final, e1 m1, e2 m2 | H | n> <n | H | initial> / (E_i - E_n)

        for the two free electrons in the workspace with twice the projections m1 and m2, where energy = E_i. All types of intermediate
        states contribute; see DoubleAutoIonization.intermediateOccupations(). For :K, the electron in the complete spectrum can itself be
        free, and the sum over this spectrum is taken at complex energies and continued to the real axis. The types can be restricted for
        tests. An amplitude::ComplexF64 is returned.
"""
function amplitude(ws::Workspace, occupations::Dict{Symbol,Array{Dict{Int64,Int64},1}}, energy::Float64, initial::IonStates,
                   parityi::Int64, final::IonStates, m1::Int64, m2::Int64; types=[:B, :K, :S, :D, :Q])
    na       = length(ws.subshells);    e1 = (na+1, m1);    e2 = (na+2, m2);    value = ComplexF64(0.)
    twoM     = sum(x[2]  for x in initial.determinants[1])
    parity(electron) = paritySign(ws.orbitals[electron[1]].kappa);    kinetic(electron) = ws.orbitals[electron[1]].energy
    # <final, free | H | det, x>  for all orbitals x of the spectrum
    function secondStep(det, kappa, m, free)
        return( reduce(vcat, [[(final.vectors[f,1] * factor, key)
                               for (factor, key) in spectrumElements(ws, det, kappa, m, vcat(final.determinants[f], free))]
                              for f = 1:length(final.determinants)]) )
    end
    # <det, x | H | initial>
    function firstStepSpectrum(det, kappa, m)
        return( reduce(vcat, [[(initial.vectors[i,1] * factor, key)
                               for (factor, key) in spectrumElements(ws, det, kappa, m, initial.determinants[i])]
                              for i = 1:length(initial.determinants)]) )
    end

    if  :B in types
        for  occ in occupations[:B]
            value += spectatorAmplitude(ws, ionStates(ws, occ, twoM, parityi), Tuple{Int64,Int64}[], energy, initial, final, [e1, e2])
        end
    end
    if  :K in types
        totals = Dict{Float64,Array{ComplexF64,1}}()
        for  occ in occupations[:K],  kappa in keys(ws.spectrum),  m = -twoj(kappa):2:twoj(kappa)
            states = ionStates(ws, occ, twoM - m, parityi * paritySign(kappa))
            if  isempty(states.determinants)    continue    end
            second = [secondStep(det, kappa, m, [e1, e2])   for det in states.determinants]
            if  all(isempty, second)            continue    end
            first  = [firstStepSpectrum(det, kappa, m)      for det in states.determinants]
            for  (ionEnergy, weights) in spectrumWeights(ws, states, first, second)
                points = energy > ionEnergy  ?  KramersHeisenberg.continuationEnergies(energy - ionEnergy, ws.grid)  :
                                                [ComplexF64(energy - ionEnergy)]
                total  = get!(() -> zeros(ComplexF64, length(points)), totals, ionEnergy)
                for  ((u, v), weight) in weights
                    total .+= weight .* get!(ws.sums, (:K, ionEnergy, u, v)) do
                        products = projection(ws, u) .* projection(ws, v);    energies = ws.spectrum[kappa][3]
                        [sum(products ./ (z .- energies))  for z in points]
                    end
                end
            end
        end
        for  (ionEnergy, total) in totals
            available = energy - ionEnergy
            value    += available <= 0.  ?  total[1]  :
                        KramersHeisenberg.continueToRealAxis(available, KramersHeisenberg.continuationEnergies(available, ws.grid), total)
        end
    end
    # One of the free electrons, ea, is emitted in the first step and eb in the second one. The sign arises from the sequence of electrons.
    for  (ea, eb, sign) in ((e1, e2, -1), (e2, e1, 1))
        if  :S in types
            for  occ in occupations[:S]
                states = ionStates(ws, occ, twoM - ea[2], parityi * parity(ea))
                value += sign * spectatorAmplitude(ws, states, [ea], energy - kinetic(ea), initial, final, [eb])
            end
        end
        if  :D in types
            for  occ in occupations[:D],  kappa in keys(ws.spectrum),  m = -twoj(kappa):2:twoj(kappa)
                states = ionStates(ws, occ, twoM - ea[2] - m, parityi * parity(ea) * paritySign(kappa))
                if  isempty(states.determinants)    continue    end
                second = [secondStep(det, kappa, m, [eb])   for det in states.determinants]
                if  all(isempty, second)            continue    end
                # [det, ea, x] = - [det, x, ea]
                first  = [[(-factor, key)  for (factor, key) in firstStepSpectrum(vcat(det, [ea]), kappa, m)]
                          for det in states.determinants]
                for  (ionEnergy, weights) in spectrumWeights(ws, states, first, second),  ((u, v), weight) in weights
                    wa = get!(ws.sums, (:D, ea[1], ionEnergy, u, v)) do
                        products = projection(ws, u) .* projection(ws, v);    energies = ws.spectrum[kappa][3]
                        [ComplexF64( sum(products ./ (energy - ionEnergy - kinetic(ea) .- energies)) )]
                    end
                    value += sign * weight * wa[1]
                end
            end
        end
    end
    if  :Q in types
        for  occ in occupations[:Q]
            states = ionStates(ws, occ, twoM - m1 - m2, parityi * parity(e1) * parity(e2))
            value += spectatorAmplitude(ws, states, [e1, e2], energy - kinetic(e1) - kinetic(e2), initial, final, Tuple{Int64,Int64}[])
        end
    end

    return( value )
end
