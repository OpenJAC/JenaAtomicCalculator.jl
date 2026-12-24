println("Sb) PhotoIonizationRmatrix: the 2s2p ^1P^o autoionizing resonance of helium, with two open and several closed channels,")
println("    and the absolute photoionization cross section of helium below it, both compared with published calculations.")

setDefaults("print summary: open", "zzz-PhotoIonizationRmatrix.sum")

using LinearAlgebra: norm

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
    #     (3) all further pairs with l <= 2 and a sum of one-electron energies below `correlationCutoff`: the short-range correlation.
    #         It lowers the resonance by 0.09 eV and its width by 6 meV.
    #   The ground state is expanded in pairs of the same orbitals. A bare 1s^2 ground state gives q = -0.2 instead of -2.8.
    #
    #   ONE SET OF ORBITALS.  The target, the free electron and the ground state all use the eigenfunctions of the bare nucleus in the
    #   box, with one label per function. For He^+ these are the exact target orbitals.
    hartree_eV = 27.211386;    aToMb = 28.00285;    exactGround = -2.903724
    grid    = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 14.0)
    nm      = Nuclear.Model(2.)
    levels  = redirect_stdout(devnull) do
        [ perform(Atomic.Computation(Atomic.Computation(), name="He+ " * conf, grid=grid, nuclearModel=nm,
                  configs=[Configuration(conf)]); output=true)[ResultKeys.Multiplet].levels   for  conf in ["1s", "2s", "2p"] ]
    end
    # The two 2p levels come from one multiplet; each target must carry its own configuration only.
    targets = [ Basics.generateLevelWithSymmetryReducedBasis(level, level.basis.subshells)   for  level in reduce(vcat, levels) ]

    settings    = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings(), kappaList=[1, -2, -1, 2, -3],
                                                   continuumEnergyCutoff=5.0, correlationCutoff=5.0, correlationMaxL=2 )
    groundLevel = PhotoIonizationRmatrix.generateCorrelatedLevel(LevelSymmetry(AngularJ64(0), Basics.plus), targets, nm, grid, settings)
    println("\n  He ground state:  $(round(groundLevel.energy, digits=5)) Ha  (exact, non-relativistic: $exactGround)")

    # Total energies of the two electrons: 48 across the resonance, and those of the published photon energies. They refer to the exact
    # ground state, as the computed one lies 0.3 eV too high.
    energies  = collect(range(-0.704, -0.680, length=48)) .+ 1.3e-6
    published = [(30., 5.386), (35., 4.095), (40., 3.181), (45., 2.524), (50., 2.043), (55., 1.696), (57., 1.597), (59., 1.577)]
    omegas    = vcat( energies, [ w / hartree_eV + exactGround   for  (w, cs) in published ] )  .-  groundLevel.energy
    results   = PhotoIonizationRmatrix.computeCrossSectionsResolved(groundLevel, targets, LevelSymmetry(AngularJ64(1), Basics.minus),
                                                                    nm, grid, omegas, settings)

    # (1) The resonance.
    println("\n  2s2p ^1P^o              E_r [eV]    Gamma [meV]       q       rho^2    residual")
    for  (gauge, sigma) in [("Coulomb  ", [r.crossSection.Coulomb for r in results]),
                            ("Babushkin", [r.crossSection.Babushkin for r in results])]
        f = fitFanoProfile(energies, sigma[1:length(energies)])
        println("  $gauge              $(rpad(round((f.Er - exactGround) * hartree_eV, digits=3), 6, '0'))" *
                "       $(round(f.Gamma * hartree_eV * 1000, digits=2))      $(round(f.q, digits=3))     $(round(f.rho2, digits=4))" *
                "   $(round(f.residual, sigdigits=1))")
    end
    println("  Rost et al. (1997)     60.153       37.37      -2.77")

    # (2) The absolute cross section below the resonance.
    println("\n  omega [eV]    sigma_Coulomb [Mb]   sigma_Babushkin [Mb]   published [Mb]")
    for  (r, (w, cs)) in zip(results[length(energies)+1:end], published)
        println("     $w           $(rpad(round(aToMb * r.crossSection.Coulomb, digits=3), 5, '0'))                " *
                "$(rpad(round(aToMb * r.crossSection.Babushkin, digits=3), 5, '0'))                $cs")
    end
    #
    #   REPORT.  Run on 24-Dec-2026, 2.4 min:  E_r = 60.179 eV, Gamma = 37.84 meV, q = -2.877 (Coulomb), -2.858 (Babushkin), against
    #   60.153 eV, 37.37 meV and -2.77 in [1]. The absolute cross section between 30 and 59 eV agrees with [2] within 1 % in Babushkin
    #   gauge and within 2 % in Coulomb gauge. Nothing was adjusted.
    #
    #   CONVERGENCE, one change at a time (Coulomb gauge; q in Babushkin gauge is closer to zero by 0.02 to 0.10):
    #                                                        E_r [eV]   Gamma [meV]     q
    #     targets n <= 2, no further pairs, box 20, 5 Ha      60.274       44.40      -2.71
    #       cutoff 20 Ha instead of 5 Ha                      60.274       43.76      -2.75
    #       box 14 instead of 20                              60.272       43.84      -2.76
    #       targets n <= 3 / n <= 5 (l <= 2)                  60.192 / 60.179   40.93 / 40.32   -2.76 / -2.77
    #     with all further pairs l <= 2, box 14, pairs 4 Ha   60.179       37.99      -2.88
    #       pairs up to 5 Ha (this branch)                    60.179       37.84      -2.88
    #       box 18                                            60.180       38.23      -2.86
    #       pairs l <= 3                                      60.161       38.21      -2.87
    #       pairs l <= 3, all cutoffs 8 Ha (2051 CSF, 3 min)  60.161       37.92      -2.81   (-2.81 also in Babushkin gauge)
    #   The box and the cutoff of the ladder hardly matter; the correlation of the two electrons near the nucleus does.

elseif  false
    # Last visit:  24-Dec-2026
    # Last successful:  unknown ... see the report below.
    #
    # Branch b (THE SAME RESONANCE WITH A BARE 1s^2 GROUND STATE):  position and width belong to the final state
    #   and come out reasonably with the closed channels alone, although without the short-range correlation of branch a. The shape
    #   does NOT:  1s^2 -> 2s2p needs two electrons to move, and without correlation in the ground state this happens only through
    #   the overlap of the frozen orbitals. q is therefore wrong by an order of magnitude, and its sign depends on the gauge. This is the
    #   point of the branch: a good energy and width say nothing about the profile.
    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 14.0)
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
    #   REPORT.  Run on 24-Dec-2026, 2 min:  E_r = 60.272 eV and Gamma = 43.85 meV in both gauges, but q = -0.174 (Coulomb) and
    #   +0.148 (Babushkin) instead of -2.77.
end

setDefaults("print summary: close", "")
