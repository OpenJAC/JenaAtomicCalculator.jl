println("Sc) PhotoIonizationRmatrix: the photoionization of beryllium with its 2pns and 2pnd ^1P^o autoionizing resonances below the")
println("    2p threshold of Be^+, compared with experiment and with a published R-matrix calculation.")

setDefaults("print summary: open", "zzz-PhotoIonizationRmatrix.sum")

using LinearAlgebra: norm

# REFERENCES used below:
#   [1] Wehlitz, Lukic, Bluett, Phys. Rev. A 68, 052708 (2003), experiment, Table I:  2p3s at 10.889 eV, Gamma = 0.531(10) eV,
#       q = -0.93(10);  2p4s at 12.112 eV, i.e. 2.789 eV above the 2s threshold, Gamma = 0.174(10) eV, q = -0.52(10).
#   [2] arXiv:1205.5590, Fig. 3, Breit-Pauli R-matrix, read from the figure: 0.85 Mb at threshold, a maximum of 3.55 Mb at 10.68 eV and a
#       zero near 11.1 eV, i.e. 1.36 eV and 1.8 eV above the threshold at 9.32 eV. The experiment [1] is shown there as well.
#   Measured thresholds: 9.3227 eV for Be^+ 2s, and 2p at 3.959 eV above it.
#   2p3d is listed at 11.840(6) eV in [1], but this is the highest point of a mesh with steps of 20 meV and not a fitted position. The two
#   highest points, at 11.840 and 11.860 eV, and their neighbours are best described with 2p3d at 11.853 eV, if the profile of branch d is
#   folded with 12 meV and laid on them. This is 1.424 eV below the 2p limit of 13.277 eV, to which the energies of [1] were shifted. The
#   earlier experiments quoted in [1] have 2p3d at 11.862 eV (1969) and 11.855 eV (1972), i.e. 1.419 and 1.426 eV below the 2p limit.

# Resonance parameters: sigma = c [ rho2 (q+e)^2/(1+e^2) + 1-rho2 ] with a linear background c, where e = 2 (E-Er)/Gamma. The model is
# linear in all parameters but Er and Gamma, for which a grid is refined around the best point; `widths` lists the first values of Gamma.
# rho2 may exceed 1 slightly, since the background below these broad resonances is not really linear.
function fitFanoProfile(energies, sigma, widths)
    function solve(Er, Gamma)
        e = 2 .* (energies .- Er) ./ Gamma
        M = hcat( ones(length(e)), energies .- Er, e ./ (1 .+ e.^2), 1 ./ (1 .+ e.^2) )
        c = M \ sigma
        return( norm(M*c - sigma) / norm(sigma), c )
    end
    best(candidates) = candidates[ argmin( [solve(x...)[1]   for  x in candidates] ) ]
    Er, Gamma = best( [ (e, g)   for  e in energies, g in widths ] )
    dE = energies[2] - energies[1];    ratio = 1.3
    for  it = 1:60
        Er, Gamma = best( [ (Er + i*dE/2, Gamma * ratio^(j/2))   for  i = -3:3, j = -3:3 ] )
        dE = 0.75 * dE;    ratio = 1 + 0.8 * (ratio - 1)
    end
    residual, c = solve(Er, Gamma);    A = c[3]/c[1];    B = c[4]/c[1]
    q = (B + sqrt(A^2 + B^2)) / A
    return( (Er=Er, Gamma=Gamma, q=q, rho2=A/(2q), residual=residual) )
end

# The levels 1s^2 nl of Be^+ with one common set of orbitals and ONE configuration each, as the R-matrix needs them. The orbitals come
# from a mean-field computation for all `shells` together; ALField makes 1s and 2s Hartree-Fock-like, while the default is not.
# With `compact`, one further orbital 4s, 4p, ... is added for each kappa of the settings: the lowest state of the bare nucleus that is
# orthogonal to all others. These are no levels of Be^+, but describe how the two outer electrons avoid each other.
function berylliumTargets(shells, nm, grid, settings; compact=false)
    multiplet = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(), name="Be+", grid=grid, nuclearModel=nm,
                                   configs=[Configuration("1s^2 " * shell)   for  shell in shells],
                                   asfSettings=AsfSettings(AsfSettings(), scField=Basics.ALField())); output=true)[ResultKeys.Multiplet]
    end
    orbitals = copy(multiplet.levels[1].basis.orbitals);    core = Subshell(1,-1);    targets = Level[]
    if  compact
        primitives = Bsplines.generatePrimitives(grid);    occupied = collect(values(orbitals))
        channels   = [ Rmatrix.Channel(multiplet.levels[1], kappa, Subshell(1001,kappa), 0.)   for  kappa in settings.kappaList ]
        states     = Rmatrix.generateContinuumBasis(channels, PhotoIonizationRmatrix.innerRegionSettings(settings), nm, primitives;
                                                    orthogonalTo=occupied)
        for  kappa in settings.kappaList
            sh = Subshell(4, kappa);    energy = states[kappa].values[1]
            orbitals[sh] = Bsplines.generateOrbitalFromVector(sh, energy, states[kappa].vectors[1], primitives; canonicalize=false)
        end
    end
    for  sh in keys(orbitals)
        sh == core   &&   continue
        symmetry = LevelSymmetry( AngularJ64(Basics.subshell_2j(sh)//2), iseven(Basics.subshell_l(sh)) ? Basics.plus : Basics.minus )
        csfs     = filter( csf -> LevelSymmetry(csf.J, csf.parity) == symmetry,
                           Basics.generateCsfRs(ConfigurationR(Dict(core => 2, sh => 1), 3), [core, sh]) )
        basis    = Basis(true, 3, [core, sh], csfs, Subshell[], Dict(core => orbitals[core], sh => orbitals[sh]))
        energy   = Hamiltonian.setupMatrix(symmetry, basis, nm, grid, AsfSettings(), InteractionStrength.XLCache())[1,1]
        push!( targets, Level(symmetry.J, AngularM64(symmetry.J), symmetry.parity, 1, energy, 0., true, basis, [1.0]) )
    end
    return( sort(targets, by = level -> level.energy) )
end

# The ground state 2s^2 + 2p^2 + ... as the lowest J=0 state of the same inner region: it vanishes at the edge of the box, and its
# orbitals are those of the final state.
function berylliumGroundLevel(targets, nm, grid, settings)
    region = PhotoIonizationRmatrix.generateInnerRegion(targets, LevelSymmetry(AngularJ64(0), Basics.plus), nm, grid, settings)
    return( Level(AngularJ64(0), AngularM64(0), Basics.plus, 1, region.eigen.values[1], 0., true, region.basis, region.eigen.vectors[1]) )
end

hartree_eV = 27.211386;    aToMb = 28.00285;    nm = Nuclear.Model(4.)
# coreExchange adds two terms to the Coulomb amplitude, which the Babushkin gauge does not need: the exchange with the frozen 1s^2 core and,
# since 29-Dec-2026, the orthogonality of the outer electrons to this core. The second term changes the Coulomb values by about 1 % here.
settings   = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings(), kappaList=[-1, 1, -2, 2, -3], continuumEnergyCutoff=4.0,
                                              coreExchange=true )


if  true
    # Last visit:  29-Dec-2026
    # Last successful:  29-Dec-2026   0.83 / 0.86 Mb at 0.05 eV and 3.58 / 3.54 Mb at the maximum, 2p3s with q = -0.88 / -0.87
    #
    # Branch a (THE CROSS SECTION FROM THRESHOLD ACROSS 2p3s):  Be 1s^2 2s^2 ^1S_0 + photon -> Be^+ (1s^2 2s) + e^-(p1/2, p3/2), J = 1.
    #
    #   The 1s^2 core is frozen. The targets 1s^2 nl with n <= 3 describe the two outer electrons in both states:
    #     (1) 2s + p             the open channels;
    #     (2) 2p + s, d          the closed channels, which carry the resonances;
    #     (3) 3s, 3p, 3d + ...   closed channels far above, for the correlation of the two electrons.
    #   The box contains 2p3s, but not the higher resonances; for these see the branches b and d.
    grid        = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 25.0)
    targets     = berylliumTargets(["2s", "2p", "3s", "3p", "3d"], nm, grid, settings)
    groundLevel = berylliumGroundLevel(targets, nm, grid, settings)
    println("\n  Ionization energy:  $(round((targets[1].energy - groundLevel.energy) * hartree_eV, digits=3)) eV  (measured: 9.323)")
    println("  2p threshold:       $(round((targets[2].energy - targets[1].energy) * hartree_eV, digits=3)) eV above 2s  (measured: 3.959)")

    # Energies of the free electron in eV, i.e. above the 2s threshold.
    epsilons = collect(range(0.05, 2.35, length=70))
    results  = PhotoIonizationRmatrix.computeCrossSectionsResolved(groundLevel, targets, LevelSymmetry(AngularJ64(1), Basics.minus),
                   nm, grid, targets[1].energy - groundLevel.energy .+ epsilons ./ hartree_eV, settings)
    println("\n                 sigma(0.05 eV)    maximum [Mb]  at [eV]    zero at [eV]    2p3s:  E_r [eV]   Gamma [eV]     q")
    for  (gauge, sigma) in [("Coulomb  ", [aToMb * r.crossSection.Coulomb for r in results]),
                            ("Babushkin", [aToMb * r.crossSection.Babushkin for r in results])]
        window = findall(epsilons .> 0.9);    f = fitFanoProfile(epsilons[window], sigma[window], 0.1 .* 1.3 .^ (0:8))
        println("  $gauge         $(round(sigma[1], digits=2))             $(round(maximum(sigma), digits=2))        " *
                "$(round(epsilons[argmax(sigma)], digits=2))         $(round(epsilons[argmin(sigma)], digits=2))                    " *
                "$(round(f.Er, digits=3))      $(round(f.Gamma, digits=3))     $(round(f.q, digits=2))")
    end
    println("  published         0.85 [2]         3.55 [2]    1.36 [2]     1.8 [2]                                         -0.93(10) [1]")
    #
    #   REPORT.  Run on 29-Dec-2026, 6 min:  the cross section is 0.83 Mb (Coulomb) and 0.86 Mb (Babushkin) at 0.05 eV, and 3.58 and
    #   3.54 Mb at the maximum, in agreement with [2] within 3 %. The two gauges agree within 4 % at 0.05 eV and 1 % at the maximum. 2p3s
    #   has q = -0.88 (Coulomb) and -0.87 (Babushkin), against the measured -0.93(10). The maximum and the zero lie about 0.06 eV too
    #   high; 0.03 eV of this is the 2p threshold of the frozen core. Nothing was adjusted.
    #
    #   THE EXCHANGE WITH THE FROZEN 1s^2 CORE is nonlocal and gives a further term in the Coulomb amplitude (coreExchange=true). Without
    #   it, Coulomb gauge gives 0.71 Mb at 0.05 eV, 3.49 Mb at the maximum and q = -0.93; the Babushkin values do not change. The agreement
    #   with the published 0.85 Mb is partly fortuitous: with free f waves and compact 4s, 4p, 4d orbitals, the cross section at 0.05 eV
    #   rises to 0.92 / 0.94 Mb (Coulomb / Babushkin) and then changes by less than 1 % if a second set of compact orbitals is added. The
    #   maximum changes by 2 % only. The Coulomb values of this paragraph are without the orthogonality to the core.
    #
    #   CONVERGENCE, with a cutoff of 2 Ha, a box of 25 and one change at a time (Coulomb / Babushkin). THE COULOMB VALUES OF THIS TABLE
    #   WERE OBTAINED WITHOUT BOTH CORE TERMS, and the row of this branch thus differs from the report:
    #                                                    E_r(2p3s) [eV]   Gamma [eV]       q               maximum [Mb]
    #     targets n = 2                                   1.726 / 1.722    0.498 / 0.501   -1.02 / -0.87     3.90 / 3.30
    #     targets 2s, 2p, 3s, 3p                          1.676 / 1.675    0.521 / 0.522   -0.94 / -0.88     3.56 / 3.61
    #     targets n <= 3                                  1.676 / 1.675    0.521 / 0.522   -0.93 / -0.86     3.49 / 3.51
    #       with free f waves                             1.675 / 1.674    0.521 / 0.522   -0.93 / -0.86     3.51 / 3.54
    #       cutoff 4 Ha (this branch)                     1.667 / 1.666    0.523 / 0.524   -0.93 / -0.87     3.49 / 3.54
    #       cutoff 12 Ha                                  1.662 / 1.661    0.522 / 0.523   -0.93 / -0.87     3.47 / 3.55
    #       box 40                                        1.676 / 1.675    0.528 / 0.528   -0.96 / -0.88     3.47 / 3.51
    #     targets n <= 4                                  1.664 / 1.663    0.519 / 0.521   -0.92 / -0.83     3.45 / 3.45
    #   The fit depends on its window at the level of 0.03 in q. The warnings about closed channels at the box edge above 2 eV are
    #   justified: up to 2 eV, the two boxes agree within 2 % (apart from the zero), at 2.3 eV within 6 %.

elseif  false
    # Last visit:  29-Dec-2026
    # Last successful:  29-Dec-2026   2p4s with Gamma = 173.5 / 173.2 meV and q = -0.77 / -0.75 (Coulomb / Babushkin)
    #
    # Branch b (2p4s):  the same calculation in a larger box, as 2p4s reaches further out and is disturbed by the box of branch a.
    grid        = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 40.0)
    targets     = berylliumTargets(["2s", "2p", "3s", "3p", "3d"], nm, grid, settings)
    groundLevel = berylliumGroundLevel(targets, nm, grid, settings)

    epsilons = collect(range(2.64, 3.08, length=36))
    results  = PhotoIonizationRmatrix.computeCrossSectionsResolved(groundLevel, targets, LevelSymmetry(AngularJ64(1), Basics.minus),
                   nm, grid, targets[1].energy - groundLevel.energy .+ epsilons ./ hartree_eV, settings)
    println("\n  2p4s ^1P^o           E_r [eV]    Gamma [meV]      q")
    for  (gauge, sigma) in [("Coulomb  ", [r.crossSection.Coulomb for r in results]),
                            ("Babushkin", [r.crossSection.Babushkin for r in results])]
        f = fitFanoProfile(epsilons, sigma, 0.03 .* 1.3 .^ (0:8))
        println("  $gauge            $(round(f.Er, digits=3))        $(round(1000*f.Gamma, digits=1))        $(round(f.q, digits=2))")
    end
    println("  measured [1]         2.789        174          -0.52")
    #
    #   REPORT.  Run on 29-Dec-2026, 20 min:  Gamma = 173.5 meV (Coulomb) and 173.2 meV (Babushkin) against the measured 174 meV, and q =
    #   -0.77 (Coulomb) and -0.75 (Babushkin). The resonance lies 1.165 eV below the 2p threshold, as measured. Without both core terms,
    #   Coulomb gauge gives 174 meV and q = -0.81. Also without these terms, a cutoff of 1.5 Ha gives 2.827 eV, 175 / 174 meV, q = -0.83 /
    #   -0.76, and n = 2 targets with a box of 45 and a cutoff of 2 Ha give 2.851 eV, 175 / 174 meV, q = -0.89 / -0.72.
    #
    #   q = -0.77 and -0.75 is more negative than the published -0.52(10), but q depends on the fit. The points of Fig. 2 in [1], fitted
    #   as here, give q = -0.71(7) and Gamma = 163(9) meV, and between -0.40 and -0.71 with other windows and backgrounds. Fitted as here,
    #   the earlier R-matrix calculations shown in that figure give -0.58 (Kim et al., Phys. Rev. A 61, 062701 (2000)) and -0.83 (Tully
    #   et al., J. Phys. B 23, 3811 (1990)). A smaller difference in shape remains: laid on the points of 2p4s with a free shift and
    #   scale, the rms deviation is 0.18 / 0.17 Mb here, 0.09 Mb for Kim et al. and 0.20 Mb for Tully et al.
    #
    #   2p3d is far narrower than this mesh and hence does not appear here; see branch d.

elseif  false
    # Last visit:  27-Dec-2026
    # Last successful:  28-Dec-2026   2p3s and 2p4s 2.343 and 1.172 eV below the 2p limit, Gamma = 507 and 167 meV
    #
    # Branch c (COMPACT 4l ORBITALS):  2p3s and 2p4s as in the branches a and b, but with one more compact orbital 4s, 4p, 4d and 4f for
    #   each kappa and with free f waves, for the correlation of the two outer electrons.
    #
    #   ADDING TARGETS IS NOT VARIATIONAL AT A FIXED CUTOFF: the functions of the free electron are orthogonal to all target orbitals, and
    #   the cutoff then removes a part of what they described before. Compare with a higher cutoff before trusting such orbitals.
    grid        = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 40.0)
    settings    = PhotoIonizationRmatrix.Settings(settings, kappaList=[-1, 1, -2, 2, -3, 3, -4])
    targets     = berylliumTargets(["2s", "2p", "3s", "3p", "3d"], nm, grid, settings; compact=true)
    groundLevel = berylliumGroundLevel(targets, nm, grid, settings)
    limit       = (targets[2].energy - targets[1].energy) * hartree_eV
    println("\n  Ionization energy:  $(round((targets[1].energy - groundLevel.energy) * hartree_eV, digits=3)) eV  (measured: 9.323)")
    println("  2p threshold:       $(round(limit, digits=3)) eV above 2s  (measured: 3.959)")

    epsilons = vcat( collect(range(0.90, 2.35, length=36)), collect(range(2.64, 3.08, length=36)) )
    results  = PhotoIonizationRmatrix.computeCrossSectionsResolved(groundLevel, targets, LevelSymmetry(AngularJ64(1), Basics.minus),
                   nm, grid, targets[1].energy - groundLevel.energy .+ epsilons ./ hartree_eV, settings)
    println("\n                       E_r [eV]    below the 2p limit [eV]    Gamma [meV]      q")
    for  (name, window, widths) in [("2p3s", 1:36, 0.1 .* 1.3 .^ (0:8)), ("2p4s", 37:72, 0.03 .* 1.3 .^ (0:8))],
         (gauge, sigma) in [("Coulomb  ", [r.crossSection.Coulomb for r in results]),
                            ("Babushkin", [r.crossSection.Babushkin for r in results])]
        f = fitFanoProfile(epsilons[window], sigma[window], widths)
        println("  $name  $gauge      $(round(f.Er, digits=3))             $(round(limit - f.Er, digits=3))                " *
                "$(round(1000*f.Gamma, digits=1))        $(round(f.q, digits=2))")
    end
    println("  measured [1], 2p3s                       2.388                531          -0.93")
    println("  measured [1], 2p4s   2.789               1.165                174          -0.52")
    #
    #   REPORT.  Run on 27-Dec-2026, 56 min and 9 GB of memory:  the energies below the 2p limit increase to 2.343 eV for 2p3s and to 1.172
    #   eV for 2p4s, and the two gauges agree within 0.02 in q. The parameters depend on the fit, see branch b; the points of [1], fitted as
    #   here, give the last line of the table and q = -0.82 for 2p3s, -0.68 for 2p4s. In comparison with these, the compact orbitals improve
    #   on the targets n <= 3 (Coulomb / Babushkin, box 40, cutoff 4 Ha; the Coulomb values of the first line are without the exchange
    #   term):
    #                                  ionization     2p3s:  below limit    Gamma [meV]      2p4s:  below limit    Gamma [meV]
    #     targets n <= 3               9.280 eV       2.328 / 2.329 eV      519 / 520        1.165 / 1.166 eV      173 / 173
    #     with compact 4l orbitals     9.294 eV       2.343 / 2.343 eV      507 / 507        1.172 / 1.172 eV      167 / 167
    #     measured, fitted as here     9.323 eV       2.365 eV              474              1.176 eV              165
    #   The rms deviation from the points of 2p4s, as defined in branch b, decreases to 0.15 / 0.14 Mb.
    #
    #   THE COULOMB VALUES OF THIS BRANCH are still without the orthogonality to the core: a run on 29-Dec-2026 with this term was stopped
    #   at a memory limit of 8 GB before the cross sections were printed. In the branches a and b, the term changes q by 0.01.
    #
    #   STILL MISSING: the polarization of the 1s^2 core, which is frozen here. With the targets n <= 3, a cutoff of 10 Ha instead of 4 Ha
    #   shifts 2p3s by 0.004 eV only; this was not tested with the compact orbitals. The true levels 1s^2 4l of Be^+ instead of the compact
    #   orbitals (cutoff 1.5 Ha) improve 2p3s as well, but shift 2p4s in the wrong direction.

elseif  false
    # Last visit:  29-Dec-2026
    # Last successful:  29-Dec-2026   2p3d 1.418 eV below the 2p limit, Gamma = 0.338 meV, folded maximum 4.63 / 4.73 Mb
    #
    # Branch d (THE NARROW RESONANCE 2p3d):  as branch c, but in a smaller box and with a mesh for a width below 1 meV.
    #
    #   The energies must include the maximum itself. The mesh has steps of 0.02 meV around 2p3d and of 0.5 meV elsewhere; the latter are
    #   needed only to fold the cross section with the experimental resolution. Some of these energies nearly coincide with a pole of the
    #   R-matrix, which does no harm. If the targets or the cutoff are changed, the resonance moves, and the fine mesh must follow.
    grid        = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 32.0)
    settings    = PhotoIonizationRmatrix.Settings(settings, kappaList=[-1, 1, -2, 2, -3, 3, -4])
    targets     = berylliumTargets(["2s", "2p", "3s", "3p", "3d"], nm, grid, settings; compact=true)
    groundLevel = berylliumGroundLevel(targets, nm, grid, settings)
    limit       = (targets[2].energy - targets[1].energy) * hartree_eV

    fine     = collect(2.5700:0.00002:2.5770)
    epsilons = vcat( collect(2.5300:0.0005:2.5695), fine, collect(2.5775:0.0005:2.6150) )
    results  = PhotoIonizationRmatrix.computeCrossSectionsResolved(groundLevel, targets, LevelSymmetry(AngularJ64(1), Basics.minus),
                   nm, grid, targets[1].energy - groundLevel.energy .+ epsilons ./ hartree_eV, settings)

    # The cross section, folded at the energy E with a Gaussian of 12 meV full width at half maximum.
    function fold(E, energies, sigma)
        y = sigma .* exp.( -(energies .- E).^2 ./ (2 * (0.012/2.3548)^2) ) ./ (sqrt(2pi) * 0.012/2.3548)
        return( sum( diff(energies) .* (y[1:end-1] .+ y[2:end]) ./ 2 ) )
    end
    println("\n  2p3d ^1P^o    E_r [eV]    below the 2p limit [eV]    Gamma [meV]      q       maximum [Mb]    folded with 12 meV [Mb]")
    for  (gauge, sigma) in [("Coulomb  ", [aToMb * r.crossSection.Coulomb   for r in results]),
                            ("Babushkin", [aToMb * r.crossSection.Babushkin for r in results])]
        window = findall(e -> fine[1] <= e <= fine[end], epsilons)
        f      = fitFanoProfile(epsilons[window], sigma[window], 0.0001 .* 1.3 .^ (0:8))
        folded = maximum( [fold(E, epsilons, sigma)   for  E in 2.560:0.0005:2.585] )
        println("  $gauge     $(round(f.Er, digits=4))             $(round(limit - f.Er, digits=3))                 " *
                "$(round(1000*f.Gamma, digits=3))       $(round(f.q, digits=2))         $(round(maximum(sigma), digits=1))" *
                "               $(round(folded, digits=2))")
    end
    println("  measured, see above              1.419 ... 1.426                                                       4.6 [2]")
    #
    #   REPORT.  Run on 29-Dec-2026, 16 min and 5 GB of memory:  Gamma = 0.338 meV in both gauges, and q = -4.74 (Coulomb) and -4.85
    #   (Babushkin). The folded maximum of 4.63 / 4.73 Mb agrees with [2] within 3 %, as far as that figure can be read. The resonance lies
    #   1.418 eV below the 2p limit, against the measured 1.419 to 1.426 eV. A mesh twice as coarse gives the same folded maximum.
    #
    #   COMPARED WITH THE POINTS OF [1]:  the profile of this branch, folded with 12 meV, follows the eight points from 11.78 to 11.92 eV
    #   with an rms deviation of 0.03 Mb, if only the position and a linear background are adjusted. With the strength adjusted as well, it
    #   becomes 0.96 of the calculated one. Only two points lie on the resonance, however, and the strength depends on the resolution: a
    #   width of 15 instead of 12 meV gives 0.68.
    #
    #   THE BOX:  the warnings about a closed channel at the box edge are strongest at the resonance itself, where the closed channel is
    #   large everywhere. With a cutoff of 2 Ha and without the compact orbitals, a box of 40 instead of 32 shifts the resonance by 0.7
    #   meV and increases Gamma by 7 % (0.261 to 0.278 meV), but the folded maximum by 1 % only (3.66 / 4.85 to 3.70 / 4.91 Mb).
    #
    #   THE f WAVES AND THE COMPACT ORBITALS are both needed. The values below were obtained by a script with a mesh adapted to the width
    #   (Coulomb / Babushkin, targets n <= 3, cutoff 4 Ha, box 32). In this table, the folded maximum includes the exchange with the frozen
    #   1s^2 core, while the Coulomb values of q do not; all Coulomb values are without the orthogonality to the core:
    #                                                   E_r [eV]    Gamma [meV]         q              folded [Mb]
    #     no f waves, no compact orbitals                2.604        0.027        -7.3 / -11.7      3.07 / 3.65
    #     with free f waves                              2.581        0.26         -3.8 / -5.6       3.67 / 4.87
    #     with free f waves and compact 4l orbitals      2.573        0.34         -4.7 / -4.9       4.66 / 4.72
    #   The f waves thus increase the width by a factor of ten, and the strength needs the compact orbitals as well. Without the exchange
    #   term, the last value is only 4.25 Mb in Coulomb gauge. A second set of compact orbitals gives 4.65 / 4.61 Mb.
    #
    #   CONVERGENCE, by scripts on 28-Dec-2026, one change at a time (Coulomb / Babushkin). The Coulomb values include the exchange with the
    #   core but not the orthogonality to it, so that the first row differs slightly from the report:
    #                                                   below the 2p limit [eV]    Gamma [meV]         q              folded [Mb]
    #     this branch                                           1.418                 0.338        -4.75 / -4.85      4.66 / 4.73
    #     cutoff 10 Ha                                          1.418                 0.333        -4.76 / -4.84      4.65 / 4.72
    #     with free g waves                                     1.420                 0.373        -4.67 / -4.84      4.79 / 4.94
    #     with a second, diffuse set 5s, 5p, 5d, 5f             1.419                 0.333        -4.79 / -4.84      4.66 / 4.68
    #     with a polarization potential of the 1s^2 core        1.419                 0.388        -4.42 / -4.52      4.83 / 4.90
    #   The position is thus converged within 2 meV, the width within about 15 % and the folded maximum within about 5 %. The polarization
    #   potential shifts the ionization energy from 9.294 to 9.322 eV and the 2p threshold from 3.991 to 3.965 eV. It was added by a script
    #   here, but is now part of JAC; see example-Sd.jl.
end

setDefaults("print summary: close", "")
