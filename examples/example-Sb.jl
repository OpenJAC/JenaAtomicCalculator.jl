println("Sb) PhotoIonizationRmatrix: the 2s2p ^1P^o autoionizing resonance of helium, with two open and several closed channels,")
println("    and the absolute photoionization cross section of helium below it, both compared with published calculations.")

setDefaults("print summary: open", "zzz-PhotoIonizationRmatrix.sum")

using LinearAlgebra: Symmetric, eigen, norm

# REFERENCES used below, both non-relativistic and converged:
#   [1] Rost, Schulz, Domke, Kaindl, J. Phys. B 30, 4663 (1997), Table A1, complex rotation.  2s2p ^1P^o:  E = -0.693134920 Ha,
#       Gamma/2 = 6.86625e-04 Ha,  q = -2.77;  i.e. 60.153 eV above the ground state (-2.903724 Ha) and Gamma = 37.4 meV.
#   [2] arXiv:1008.4165, Table 1, total cross section of the He ground state in length form.

# Resonance parameters: sigma = c [ rho2 (q+e)^2/(1+e^2) + 1-rho2 ] with a linear background c, where e = 2 (E-Er)/Gamma. The model is
# linear in all parameters but Er and Gamma, for which a grid is refined around the best point.
function fitFanoProfile(energies, sigma)
    function solve(Er, Gamma)
        e = 2 .* (energies .- Er) ./ Gamma
        M = hcat( ones(length(e)), energies .- Er, e ./ (1 .+ e.^2), 1 ./ (1 .+ e.^2) )
        c = M \ sigma
        return( norm(M*c - sigma) / norm(sigma), c )
    end
    # The resonance may be a peak or a dip: search the whole range of energies first.
    best(candidates) = candidates[ argmin( [solve(x...)[1]   for  x in candidates] ) ]
    Er, Gamma = best( [ (e, g)   for  e in energies, g in 4.0e-4 .* 1.3 .^ (0:8) ] )
    dE = energies[2] - energies[1];    ratio = 1.3
    for  it = 1:60
        Er, Gamma = best( [ (Er + i*dE/2, Gamma * ratio^(j/2))   for  i = -3:3, j = -3:3 ] )
        dE = 0.75 * dE;    ratio = 1 + 0.8 * (ratio - 1)
    end
    residual, c = solve(Er, Gamma);    A = c[3]/c[1];    B = c[4]/c[1]
    q = (B + sqrt(A^2 + B^2)) / A
    return( (Er=Er, Gamma=Gamma, q=q, rho2=A/(2q), residual=residual) )
end


if  true
    # Last visit:  24-Dec-2026
    # Last successful:  unknown ... see the report below.
    #
    # Branch a (THE FULL CASE):  He 1s^2 ^1S_0 + photon -> He^+ (1s) + e^-(p1/2, p3/2), J = 1, odd parity.
    #
    #   TWO OPEN CHANNELS.  In jj coupling, the ^1P^o continuum is a fixed mixture of 1s p1/2 and 1s p3/2, so both are needed.
    #   With p1/2 alone, singlet and triplet mix and the resonance lies 5 eV too low.
    #
    #   THREE KINDS OF CSF in the final state, and what each one is good for:
    #     (1) 1s + p:            the open channels;
    #     (2) 2s + p, 2p + s, d: the closed channels, which carry the resonance;
    #     (3) all further pairs with l <= 2 and a sum of one-electron energies below `pairCutoff`: the short-range correlation.
    #         It lowers the resonance by 0.09 eV and its width by 6 meV.
    #   The ground state is expanded in pairs of the same orbitals. A bare 1s^2 ground state gives q = -0.2 instead of -2.8.
    #
    #   ONE SET OF ORBITALS.  The target, the ladder and the ground state all use the eigenfunctions of the bare nucleus in the box,
    #   with one label per function. For He^+ these are the exact target orbitals. With two labels for one function, the
    #   amplitude would miss contributions, since functions with different labels are taken as orthogonal.
    #   PhotoIonizationRmatrix.computeCrossSectionsResolved does not provide this yet; the branch therefore calls the functions of
    #   the module Rmatrix directly.
    box  = 14.0;    cutoff = 5.0;    pairCutoff = 4.0;    lPair = 2
    hartree_eV = 27.211386;    aToMb = 28.00285;    exactGround = -2.903724
    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = box)
    nm   = Nuclear.Model(2.)
    primitives = Bsplines.generatePrimitives(grid)
    target     = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(), name="He+ 1s", grid=grid, nuclearModel=nm,
                configs=[Configuration("1s")]); output=true)[ResultKeys.Multiplet].levels[1]
    end
    sh1s     = Subshell(1,-1)
    channels = [ Rmatrix.Channel(target, kappa, Subshell(1000,kappa), target.energy)   for  kappa in (1, -2, -1, 2, -3) ]
    openIdx  = [1, 2]
    settings = Rmatrix.Settings( Rmatrix.Settings(); continuumEnergyCutoff=cutoff )
    basis    = Rmatrix.generateContinuumBasis(channels, settings, nm, primitives)

    # The common set of orbitals, labelled nl_j in the order of their energy.
    orbitals = Dict{Subshell,Orbital}();    vectors = Dict{Subshell,Vector{Float64}}();    energyOf = Dict{Subshell,Float64}()
    for  (kappa, eig) in basis,  j in eachindex(eig.values)
        sh           = Subshell( j + Basics.subshell_l(Subshell(9,kappa)), kappa )
        orbitals[sh] = Bsplines.generateOrbitalFromVector(sh, eig.values[j], eig.vectors[j], primitives; canonicalize=false)
        vectors[sh]  = eig.vectors[j];    energyOf[sh] = eig.values[j]
    end
    subshells = sort( collect(keys(orbitals)), lt=Base.isless )

    # All CSF of the pairs (a,b) that are accepted by `take`, in the given symmetry.
    function pairCsfs(symmetry, take)
        csfs = CsfR[]
        for  (i, a) in enumerate(subshells),  b in subshells[i:end]
            take(a, b)   ||   continue
            conf = ConfigurationR( a == b  ?  Dict(a => 2)  :  Dict(a => 1, b => 1), 2 )
            append!( csfs, filter( csf -> LevelSymmetry(csf.J, csf.parity) == symmetry, Basics.generateCsfRs(conf, subshells) ) )
        end
        return( csfs )
    end
    l(sh)      = Basics.subshell_l(sh)
    pair(a, b) = l(a) <= lPair   &&   l(b) <= lPair   &&   energyOf[a] + energyOf[b] <= pairCutoff
    isTarget(sh) = sh in (sh1s, Subshell(2,-1), Subshell(2,1), Subshell(2,-2))

    # The ground state.
    even     = LevelSymmetry(AngularJ64(0), Basics.plus);    odd = LevelSymmetry(AngularJ64(1), Basics.minus)
    csfsI    = pairCsfs(even, (a, b) -> a.kappa == b.kappa  &&  energyOf[a] + energyOf[b] <= cutoff)
    matrixI  = Rmatrix.setupHamiltonianMatrix(even, channels, subshells, orbitals, vectors, csfsI, settings, nm, primitives)
    eigenI   = eigen(Symmetric(matrixI), 1:1)
    groundLevel = Level(AngularJ64(0), AngularM64(0), Basics.plus, 1, eigenI.values[1], 0., true,
                        Basis(true, 2, subshells, csfsI, Subshell[], orbitals), eigenI.vectors[:,1])

    # The final states of the inner region and their surface amplitudes in the two open channels.
    csfsF    = pairCsfs(odd, (a, b) -> isTarget(a)  ||  isTarget(b)  ||  pair(a, b))
    matrixF  = Rmatrix.setupHamiltonianMatrix(odd, channels, subshells, orbitals, vectors, csfsF, settings, nm, primitives)
    poles    = eigen(Symmetric(matrixF))
    i1s      = findfirst(isequal(sh1s), subshells)
    surface  = Dict( i => zeros(length(csfsF))   for  i in openIdx )
    for  (r, csf) in enumerate(csfsF)
        csf.occupation[i1s] == 1   ||   continue
        sh = subshells[ findfirst( k -> k != i1s  &&  csf.occupation[k] == 1, eachindex(subshells) ) ]
        for  i in openIdx
            channels[i].kappa == sh.kappa   &&   (surface[i] .+= poles.vectors[r,:] .* vectors[sh][primitives.grid.nsL])
        end
    end

    # The dipole amplitudes of the CSF at two photon energies; in between, they are interpolated linearly. Both gauges must be taken at
    # the photon energy and not at the energy of the pole.
    omegas = [1.1, 2.3];    gauges = [Basics.Coulomb, Basics.Babushkin]
    dipole = [ zeros(ComplexF64, length(csfsF))   for  g in gauges, w in omegas ]
    for  (iw, omega) in enumerate(omegas),  (ig, gauge) in enumerate(gauges),  r in eachindex(csfsF)
        level = Level(AngularJ64(1), AngularM64(1), Basics.minus, 1, groundLevel.energy + omega, 0., true,
                      Basis(true, 2, subshells, [csfsF[r]], Subshell[], orbitals), [1.0])
        dipole[ig,iw][r] = PhotoEmission.amplitude(Basics.Absorption(), Basics.E1, gauge, omega, level, groundLevel, grid)
    end
    dipole = [ transpose(poles.vectors) * d   for  d in dipole ]

    # The total cross section [Mb] in the two gauges at a total energy of the two electrons.
    function crossSection(energy)
        omega  = energy - groundLevel.energy
        buttle = [ Rmatrix.computeButtleCorrection(energy - target.energy, channels[i].kappa, basis[channels[i].kappa],
                                                   primitives, settings, nm.Z)   for  i in openIdx ]
        A      = Rmatrix.computeEnergyNormalizedMixing(energy, openIdx, channels, poles.values, surface, primitives, settings, 1.0, buttle)
        x      = (omega - omegas[1]) / (omegas[2] - omegas[1])
        factor = 8 * pi^3 / Defaults.getDefaults("alpha") / omega * aToMb
        return( [ factor * sum(abs2, transpose(A) * ((1-x) .* dipole[ig,1] .+ x .* dipole[ig,2]))   for  ig in 1:2 ] )
    end

    println("\n  He ground state:  $(round(groundLevel.energy, digits=5)) Ha  (exact, non-relativistic: $exactGround),  " *
            "$(length(csfsI)) CSF;   J=1 odd:  $(length(csfsF)) CSF")

    # (1) The resonance. Energies refer to the exact ground state, as the computed one lies 0.3 eV too high.
    energies = filter( e -> minimum(abs.(poles.values .- e)) > 2.0e-6, collect(range(-0.704, -0.680, length=49)) )
    sigma    = reduce(hcat, crossSection.(energies))
    println("\n  2s2p ^1P^o              E_r [eV]    Gamma [meV]       q       rho^2    residual")
    for  ig in 1:2
        f = fitFanoProfile(energies, sigma[ig,:])
        println("  $(rpad(gauges[ig],20))   $(rpad(round((f.Er - exactGround) * hartree_eV, digits=3), 6, '0'))" *
                "       $(round(f.Gamma * hartree_eV * 1000, digits=2))      $(round(f.q, digits=3))     $(round(f.rho2, digits=4))" *
                "   $(round(f.residual, sigdigits=1))")
    end
    println("  Rost et al. (1997)     60.153       37.37      -2.77")

    # (2) The absolute cross section below the resonance.
    println("\n  omega [eV]    sigma_Coulomb [Mb]   sigma_Babushkin [Mb]   published [Mb]")
    for  (w, reference) in [(30., 5.386), (35., 4.095), (40., 3.181), (45., 2.524), (50., 2.043),
                             (55., 1.696), (57., 1.597), (59., 1.577)]
        cs = crossSection(w / hartree_eV + exactGround)
        println("     $w           $(rpad(round(cs[1], digits=3), 5, '0'))                $(rpad(round(cs[2], digits=3), 5, '0'))" *
                "                $reference")
    end
    #
    #   REPORT.  Run on 24-Dec-2026, 2.5 min:  E_r = 60.179 eV, Gamma = 37.99 meV, q = -2.876 (Coulomb), -2.851 (Babushkin), against
    #   60.153 eV, 37.37 meV and -2.77 in [1]. The absolute cross section between 30 and 59 eV agrees with [2] within 1 % in Babushkin
    #   gauge and within 2 % in Coulomb gauge. Nothing was adjusted.
    #
    #   CONVERGENCE, one change at a time (Coulomb gauge; q in Babushkin gauge is closer to zero by 0.02 to 0.10):
    #                                                        E_r [eV]   Gamma [meV]     q
    #     targets n <= 2, no further pairs, box 20, 5 Ha      60.274       44.40      -2.71
    #       cutoff 20 Ha instead of 5 Ha                      60.274       43.76      -2.75
    #       box 14 instead of 20                              60.272       43.84      -2.76
    #       targets n <= 3 / n <= 5 (l <= 2)                  60.192 / 60.179   40.93 / 40.32   -2.76 / -2.77
    #     with all further pairs l <= 2, box 14 (this branch) 60.179       37.99      -2.88
    #       box 18                                            60.180       38.23      -2.86
    #       pairs l <= 3                                      60.161       38.21      -2.87
    #       pairs l <= 3, all cutoffs 8 Ha (2051 CSF, 3 min)  60.161       37.92      -2.81   (-2.81 also in Babushkin gauge)
    #   The box and the cutoff of the ladder hardly matter; the correlation of the two electrons near the nucleus does.

elseif  false
    # Last visit:  24-Dec-2026
    # Last successful:  unknown ... see the report below.
    #
    # Branch b (THE SAME RESONANCE THROUGH THE DRIVER, WITH A BARE 1s^2 GROUND STATE):  position and width belong to the final state
    #   and come out reasonably with the closed channels alone, although without the short-range correlation of branch a. The shape
    #   does NOT:  1s^2 -> 2s2p needs two electrons to move, and without correlation in the ground state this happens only through
    #   the overlap of the frozen orbitals. q is therefore wrong by an order of magnitude, and its sign depends on the gauge. This is the
    #   point of the branch: a good energy and width say nothing about the profile.
    #
    #   THE BOX is larger than in branch a: the targets are self-consistent orbitals that must vanish at the box edge. At 14 a.u., the 2s
    #   orbital does not, and the run stops with an overlap of 3e-4 between 2s and the ladder.
    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 20.0)
    nm   = Nuclear.Model(2.)
    levels = redirect_stdout(devnull) do
        [ perform(Atomic.Computation(Atomic.Computation(), name="He+ " * conf, grid=grid, nuclearModel=nm,
                  configs=[Configuration(conf)]); output=true)[ResultKeys.Multiplet].levels   for  conf in ["1s", "2s", "2p"] ]
    end
    # The two 2p levels come from one multiplet; each target must carry its own configuration only.
    targets = [ Basics.generateLevelWithSymmetryReducedBasis(level, level.basis.subshells)   for  level in reduce(vcat, levels) ]

    sh1s        = Subshell(1,-1);    even = LevelSymmetry(AngularJ64(0), Basics.plus)
    csfs        = filter( csf -> LevelSymmetry(csf.J, csf.parity) == even,
                          Basics.generateCsfRs(ConfigurationR(Dict(sh1s => 2), 2), [sh1s]) )
    basis       = Basis(true, 2, [sh1s], csfs, Subshell[], Dict(sh1s => targets[1].basis.orbitals[sh1s]))
    energy      = Hamiltonian.setupMatrix(even, basis, nm, grid, AsfSettings(), InteractionStrength.XLCache())[1,1]
    groundLevel = Level(AngularJ64(0), AngularM64(0), Basics.plus, 1, energy, 0., true, basis, [1.0])

    settings = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings(), kappaList=[1, -2, -1, 2, -3],
                                                 continuumEnergyCutoff=5.0 )
    energies = collect(range(-0.7, -0.677, length=48)) .+ 1.3e-6
    results  = PhotoIonizationRmatrix.computeCrossSectionsResolved(groundLevel, targets, LevelSymmetry(AngularJ64(1), Basics.minus),
                                                                   nm, grid, energies .- groundLevel.energy, settings)
    println("\n  2s2p ^1P^o, bare 1s^2 ground state      E_r [eV]    Gamma [meV]      q      residual")
    for  (gauge, sigma) in [("Coulomb  ", [r.crossSection.Coulomb for r in results]),
                            ("Babushkin", [r.crossSection.Babushkin for r in results])]
        f = fitFanoProfile(energies, sigma)
        println("  $gauge                               $(round((f.Er + 2.903724) * 27.211386, digits=3))       " *
                "$(round(f.Gamma * 27.211386 * 1000, digits=2))       $(round(f.q, digits=3))     $(round(f.residual, sigdigits=1))")
    end
    println("  Rost et al. (1997)                       60.153       37.37       -2.77")
    #
    #   REPORT.  Run on 24-Dec-2026, 2.3 min:  E_r = 60.274 eV and Gamma = 44.40 meV in both gauges, but q = -0.153 (Coulomb) and
    #   +0.162 (Babushkin) instead of -2.77.
end

setDefaults("print summary: close", "")
