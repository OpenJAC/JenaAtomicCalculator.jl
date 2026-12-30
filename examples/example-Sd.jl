println("Sd) PhotoIonizationRmatrix: the photoionization of magnesium from threshold across the 3p4s ^1P^o autoionizing resonance,")
println("    compared with experiment and with a published R-matrix calculation.")

setDefaults("print summary: open", "zzz-PhotoIonizationRmatrix.sum")

using LinearAlgebra: norm

# REFERENCES used below:
#   [1] Wehlitz, Lukic, Juranic, J. Phys. B 40, 2385 (2007), experiment:  3p4s at 9.7030(3) eV, i.e. 2.366 eV below the 3p_1/2 limit, with
#       Gamma = 383.3(6) meV (Table 1). Read from Figs. 1 and 2: a maximum of about 1.05 Mb near 9.74 eV and a zero near 9.25 eV. The
#       cross section is relative and was normalized to 2.1(3) Mb at threshold.
#   [2] Kim, Tayal, J. Phys. B 33, 3235 (2000), R-matrix calculation:  2.56 / 2.51 Mb (length / velocity) at threshold and a zero at 9.30
#       eV.
#   [3] Mitroy, Safronova, arXiv:0811.0216:  the dipole polarizability 0.4814 a.u. of the Mg^2+ core.
#   Measured thresholds (NIST): 7.6462 eV for Mg^+ 3s, and 3p_1/2 at 4.4224 eV above it.

# Resonance parameters: sigma = c [ rho2 (q+e)^2/(1+e^2) + 1-rho2 ] with a linear background c, where e = 2 (E-Er)/Gamma, as in
# example-Sc.jl. For 3p4s, only Er and Gamma are well determined; q and rho2 depend entirely on the background and are not printed.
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

# The levels [Ne] nl of Mg^+ with one common set of orbitals and ONE configuration each, as the R-matrix needs them. The core polarization
# must be the same in the orbitals, in the energies of these levels and in the R-matrix settings.
function magnesiumTargets(shells, nm, grid, corePolarization)
    asfSettings = AsfSettings(AsfSettings(), scField=Basics.ALField(), corePolarization=corePolarization)
    core        = Dict(Subshell(1,-1) => 2, Subshell(2,-1) => 2, Subshell(2,1) => 2, Subshell(2,-2) => 4);    targets = Level[]
    multiplet   = redirect_stdout(devnull) do
        perform(Atomic.Computation(Atomic.Computation(), name="Mg+", grid=grid, nuclearModel=nm,
                                   configs=[Configuration("[Ne] " * shell)   for  shell in shells],
                                   asfSettings=asfSettings); output=true)[ResultKeys.Multiplet]
    end
    orbitals = multiplet.levels[1].basis.orbitals
    for  sh in keys(orbitals)
        haskey(core, sh)   &&   continue
        symmetry  = LevelSymmetry( AngularJ64(Basics.subshell_2j(sh)//2), iseven(Basics.subshell_l(sh)) ? Basics.plus : Basics.minus )
        subshells = [Subshell(1,-1), Subshell(2,-1), Subshell(2,1), Subshell(2,-2), sh]
        csfs      = filter( csf -> LevelSymmetry(csf.J, csf.parity) == symmetry,
                            Basics.generateCsfRs(ConfigurationR(merge(core, Dict(sh => 1)), 11), subshells) )
        basis     = Basis(true, 11, subshells, csfs, Subshell[], Dict(s => orbitals[s]   for  s in subshells))
        energy    = Hamiltonian.setupMatrix(symmetry, basis, nm, grid, asfSettings, InteractionStrength.XLCache())[1,1]
        push!( targets, Level(symmetry.J, AngularM64(symmetry.J), symmetry.parity, 1, energy, 0., true, basis, [1.0]) )
    end
    return( sort(targets, by = level -> level.energy) )
end

# The ground state 3s^2 + 3p^2 + ... as the lowest J=0 state of the same inner region, with the orbitals of the final state.
function magnesiumGroundLevel(targets, nm, grid, settings)
    region = PhotoIonizationRmatrix.generateInnerRegion(targets, LevelSymmetry(AngularJ64(0), Basics.plus), nm, grid, settings)
    return( Level(AngularJ64(0), AngularM64(0), Basics.plus, 1, region.eigen.values[1], 0., true, region.basis, region.eigen.vectors[1]) )
end

# Computes and prints the cross section with the given core polarization, up to 2.6 eV above the threshold.
function printCrossSection(corePolarization, nm, settings; rbox=25.0)
    settings    = PhotoIonizationRmatrix.Settings(settings, corePolarization=corePolarization)
    grid        = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = rbox)
    targets     = magnesiumTargets(["3s", "3p", "3d", "4s", "4p"], nm, grid, corePolarization)
    groundLevel = magnesiumGroundLevel(targets, nm, grid, settings)
    ionization  = (targets[1].energy - groundLevel.energy) * hartree_eV
    limit       = (targets[2].energy - targets[1].energy) * hartree_eV
    println("\n  Ionization energy:  $(round(ionization, digits=3)) eV  (measured: 7.646)")
    println("  3p threshold:       $(round(limit, digits=3)) eV above 3s  (measured: 4.422)")

    # Energies of the free electron in eV, i.e. above the 3s threshold.
    epsilons = collect(0.02:0.02:2.60)
    results  = PhotoIonizationRmatrix.computeCrossSectionsResolved(groundLevel, targets, LevelSymmetry(AngularJ64(1), Basics.minus),
                   nm, grid, targets[1].energy - groundLevel.energy .+ epsilons ./ hartree_eV, settings)
    println("\n               sigma(0.02 eV)    zero: photon [eV]    3p4s:  maximum [Mb]    below the 3p limit [eV]    Gamma [meV]")
    for  (gauge, sigma) in [("Coulomb  ", [aToMb * r.crossSection.Coulomb   for r in results]),
                            ("Babushkin", [aToMb * r.crossSection.Babushkin for r in results])]
        window = findall(1.6 .<= epsilons .<= 2.4);    f = fitFanoProfile(epsilons[window], sigma[window], 0.2 .* 1.3 .^ (0:8))
        println("  $gauge         $(round(sigma[1], digits=2))              $(round(ionization + epsilons[argmin(sigma)], digits=2))" *
                "                     $(round(maximum(sigma[window]), digits=2))                  $(round(limit - f.Er, digits=3))" *
                "                 $(round(Int, 1000*f.Gamma))")
    end
    println("  measured [1]      2.1(3)            9.25                     1.05                  2.366                 383")

    return( nothing )
end

hartree_eV = 27.211386;    aToMb = 28.00285;    nm = Nuclear.Model(12.)
# coreExchange completes the Coulomb amplitude for the core 1s^2 2s^2 2p^6, which the Babushkin gauge does not need: the exchange with the
# core and, since 29-Dec-2026, the orthogonality to it and the dipole moment that is induced in a polarizable core.
settings   = PhotoIonizationRmatrix.Settings( PhotoIonizationRmatrix.Settings(), kappaList=[-1, 1, -2, 2, -3, 3, -4],
                                              continuumEnergyCutoff=2.0, coreExchange=true )


if  false
    # Last visit:  29-Dec-2026
    # Last reproduced:  29-Dec-2026 (all numbers on the claim line)
    # Last successful:  28-Dec-2026   # 3p4s, Coulomb / Babushkin: maximum 1.32 / 1.39 Mb, 2.322 eV below the 3p limit, Gamma 388 / 389 meV
    #
    # Branch a (THE CROSS SECTION FROM THRESHOLD ACROSS 3p4s):  Mg [Ne] 3s^2 ^1S_0 + photon -> Mg^+ ([Ne] 3s) + e^-(p1/2, p3/2), J = 1.
    #
    #   The core 1s^2 2s^2 2p^6 is frozen; see branch b for its polarization. The targets 3s, 3p, 3d, 4s and 4p, each with a free
    #   electron, describe the two outer electrons in both states; 3s + p are the open channels, and 3p + s, d carry the resonances.
    #   The energies end below the narrow 3p3d resonance at 2.9 eV, for which the two gauges do not agree yet. 3p5s needs a larger box.
    printCrossSection(CorePolarization(), nm, settings)
    #
    #   REPORT.  Run on 29-Dec-2026, 5 min and 3 GB of memory:  the cross section is 2.49 Mb (Coulomb) and 2.45 Mb (Babushkin) near
    #   threshold, within 5 % of [2] and slightly above the measured range. 3p4s has Gamma = 388 / 389 meV and lies 2.322 eV below the
    #   3p limit. The maximum of 1.32 / 1.39 Mb is about 30 % larger than measured, and the zero lies 0.15 eV too low. Nothing was adjusted.
    #
    #   THE POLARIZATION OF THE CORE is the main missing part and matters much more than for beryllium: in the levels of Mg^+, the frozen
    #   core binds 3s by 294 meV and 3p by 158 meV too weakly. See branch b.
    #
    #   CONVERGENCE, frozen core, compared with cutoff 2 Ha and box 40 (1.33 / 1.40 Mb, 2.321 eV, 385 / 386 meV): one more compact orbital
    #   5s, 5p, 5d and 5f (box 32) and a cutoff of 5 Ha (box 25) change the maximum by less than 0.02 Mb, the position by 2 meV and Gamma by
    #   a few meV. The fit window changes the position by up to 10 meV and Gamma by up to 15 meV. The warnings about closed channels at the
    #   edge of the box are justified above 2.4 eV: the cross sections of the boxes 25 and 40 agree within 4 % up to 2.4 eV, but only within
    #   9 % up to 2.6 eV. The Coulomb values of this paragraph are without the orthogonality to the core, which changes them by about 1 %.
    #
    #   3p3d:  in the same scripts, this resonance lies 1.40 eV below the 3p limit (measured 1.414 eV) with Gamma = 2.0 meV (measured 1.4
    #   meV), but its maximum differs between the gauges, 9.5 Mb (Coulomb) against 5.7 Mb (Babushkin). Neither the polarization, nor the
    #   exchange with the core, the compact orbitals or the cutoff explain this difference. The orthogonality to the core and its induced
    #   dipole moment do not explain it either: with both, the area of 3p3d is still 1.6 to 1.8 times larger in Coulomb gauge.

elseif  true
    # Last visit:  29-Dec-2026
    # Last successful:  29-Dec-2026   # 3p4s: maximum 1.02 / 1.11 Mb, 2.348 / 2.347 eV below the 3p limit, Gamma 374 / 375 meV
    #
    # Branch b (WITH THE POLARIZATION OF THE CORE):  as branch a, but the two outer electrons polarize the core 1s^2 2s^2 2p^6.
    #
    #   The core polarization enters the orbitals and energies of Mg^+, the Hamiltonian of the inner region and the E1 amplitudes of both
    #   gauges. The polarizability is that of [3]. The cutoff radius is fitted to the measured binding energy of 3s in Mg^+ alone;
    #   the levels 3s to 4p of Mg^+ then agree with experiment within about 5 meV. No photoionization data were used.
    corePolarization = CorePolarization(true, 0.4814, 1.0362, [Shell("1s"), Shell("2s"), Shell("2p")])
    printCrossSection(corePolarization, nm, settings)
    #
    #   REPORT.  Run on 29-Dec-2026, 5 min and 3 GB of memory (Coulomb / Babushkin):
    #                              ionization [eV]   sigma(0.02 eV) [Mb]   zero [eV]     maximum [Mb]   below limit [eV]   Gamma [meV]
    #     frozen core, branch a         7.512           2.49 / 2.45       9.09 / 9.09    1.32 / 1.39     2.322 / 2.322      388 / 389
    #     polarized core                7.601           2.06 / 2.02       9.24 / 9.22    1.02 / 1.11     2.348 / 2.347      374 / 375
    #     polarized core, box 40        7.601           2.04 / 2.00       9.24 / 9.22    1.03 / 1.11     2.347 / 2.347      371 / 371
    #     measured [1]                  7.646             2.1(3)             9.25           1.05            2.366             383
    #   The polarization of the core brings the threshold value, the zero and the maximum of 3p4s into agreement with experiment; the two
    #   gauges agree within 2 % at threshold and 8 % at the maximum. The absolute scale of the measurement is known to 14 % only, but the
    #   zero, the position and Gamma do not depend on it.
    #
    #   WHAT REMAINS:  the ionization energy is 45 meV too small, and 3p4s lies 19 meV too close to the 3p limit. The difference of Gamma
    #   from experiment is within the uncertainty of the fit, see branch a.
end

setDefaults("print summary: close", "")
