
println("Se) CloseCoupling: the photoionization of magnesium with its 3p4s and 3p5s ^1P^o autoionizing resonances, computed by a")
println("    CloseCoupling.Computation and compared with experiment.")

setDefaults("print summary: open", "zzz-CloseCoupling.sum")
setDefaults("unit: energy", "eV");    setDefaults("unit: cross section", "Mbarn")

using LinearAlgebra: norm

# A CloseCoupling.Computation combines the process (scheme), the method (approach) and the target ion with its nucleus, grid and
# AsfSettings. JAC then derives the levels of the ion, the partial waves of the free electron, the initial level and the polarization of
# the core from these data; in example-Sd.jl, the same steps are carried out one by one.
#
# REFERENCES used below:
#   [1] Wehlitz, Lukic, Juranic, J. Phys. B 40, 2385 (2007), experiment (Table 1):  3p4s at 9.7030(3) eV with Gamma = 383.3(6) meV and
#       3p5s at 10.921(1) eV with Gamma = 102.6(3) meV, i.e. 2.366 and 1.148 eV below the 3p_1/2 limit. The cross section is relative and
#       was normalized to 2.1(3) Mb at threshold.
#   [2] Mitroy, Safronova, arXiv:0811.0216:  the dipole polarizability 0.4814 a.u. of the Mg^2+ core.
#   Measured thresholds (NIST): 7.6462 eV for Mg^+ 3s, and 3p_1/2 at 4.4224 eV above it.

# Resonance parameters: sigma = c [ rho2 (q+e)^2/(1+e^2) + 1-rho2 ] with a linear background c, where e = 2 (E-Er)/Gamma. Only Er and
# Gamma are well determined; q and rho2 depend on the background and are not printed.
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

# Prints position and width of the resonance between the electron energies eMin and eMax [eV], as obtained from the cross sections; the
# energies within the interval omit, which belong to another resonance, are not used for the fit.
function printResonance(results, eMin, eMax, widths; omit=(0., 0.))
    inUnits(sa, x) = Defaults.convertUnits(sa * ": from atomic", x)
    levels = results[CloseCoupling.TargetLevels]
    limit  = inUnits("energy", levels[2].energy - levels[1].energy)
    window = filter( cs -> eMin <= inUnits("energy", cs.electronEnergy) <= eMax  &&
                           !(omit[1] < inUnits("energy", cs.electronEnergy) < omit[2]), results[CloseCoupling.PhotoIonizationScheme] )
    e      = [inUnits("energy", cs.electronEnergy)   for  cs in window]
    println("\n  3p threshold:  $(round(limit, digits=3)) eV above 3s  (measured: 4.422)")
    for  gauge in [:Coulomb, :Babushkin]
        sigma = [inUnits("cross section", getfield(cs.crossSection, gauge))   for  cs in window]
        f     = fitFanoProfile(e, sigma, widths)
        println("  $(rpad(gauge, 10)) maximum $(round(maximum(sigma), digits=2)) Mb,  " *
                "$(round(limit - f.Er, digits=3)) eV below the 3p limit,  " *
                "Gamma = $(round(1000*f.Gamma, digits=1)) meV,  residual $(round(f.residual, digits=4))")
    end

    return( nothing )
end

# The polarizability of the core is that of [2]. The cutoff radius is fitted to the measured binding energy of 3s in Mg^+ alone.
corePolarization = CorePolarization(true, 0.4814, 1.0362, [Shell("1s"), Shell("2s"), Shell("2p")])

# The computation for both branches. The targets 3s, 3p, 3d, 4s and 4p of Mg^+, each with a free electron, describe the two outer
# electrons in the initial and final states.
magnesium = CloseCoupling.Computation( CloseCoupling.Computation(), name="Photoionization of magnesium", nuclearModel=Nuclear.Model(12.),
                approach      = CloseCoupling.RmatrixApproach( CloseCoupling.RmatrixApproach(), continuumEnergyCutoff=2.0 ),
                targetConfigs = [Configuration("[Ne] " * shell)   for  shell in ["3s", "3p", "3d", "4s", "4p"]],
                asfSettings   = AsfSettings(AsfSettings(), scField=Basics.ALField(), corePolarization=corePolarization) )


if  true
    # Last visit:  30-Dec-2026
    # Last successful:  30-Dec-2026   # 3p4s: maximum 1.02 / 1.11 Mb, 2.347 / 2.347 eV below the 3p limit, Gamma 374 / 374 meV
    #
    # Branch a (FROM THE THRESHOLD ACROSS 3p4s):  Mg [Ne] 3s^2 ^1S_0 + photon -> Mg^+ ([Ne] 3s) + e^-(p1/2, p3/2), J = 1.
    #
    #   The energies are those of the free electron. The initial level ^1S_0, E1 radiation and all partial waves are the default.
    grid    = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 25.0)
    scheme  = CloseCoupling.PhotoIonizationScheme( CloseCoupling.PhotoIonizationScheme(), electronEnergies=collect(0.02:0.02:2.60) )
    comp    = CloseCoupling.Computation( magnesium, grid=grid, scheme=scheme )
    results = perform(comp; output=true)
    printResonance(results, 1.6, 2.4, 0.2 .* 1.3 .^ (0:8))
    #
    #   REPORT.  Run on 30-Dec-2026, 5 min and 2.5 GB of memory (Coulomb / Babushkin):  the ionization energy is 7.601 eV (measured 7.646).
    #   The cross section is 2.06 / 2.02 Mb at 0.02 eV above the threshold (measured 2.1(3) Mb). 3p4s has a maximum of 1.02 / 1.11 Mb, lies
    #   2.347 / 2.347 eV below the 3p limit (measured 2.366 eV) and has Gamma = 374 / 374 meV (measured 383 meV). These are the values of
    #   example-Sd.jl, branch b, where also the convergence and the remaining differences from experiment are discussed.

elseif  false
    # Last visit:  30-Dec-2026
    # Last successful:  30-Dec-2026   # 3p5s: maximum 0.73 / 0.75 Mb, 1.148 / 1.148 eV below the 3p limit, Gamma 102.5 / 102.5 meV
    #
    # Branch b (THE 3p5s RESONANCE):  as branch a, but for the next member of the Rydberg series.
    #
    #   The 5s electron is more diffuse and needs a box of 40 a.u.; apart from this, only the energies differ from branch a.
    grid    = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 40.0)
    scheme  = CloseCoupling.PhotoIonizationScheme( CloseCoupling.PhotoIonizationScheme(), electronEnergies=collect(3.06:0.01:3.50) )
    comp    = CloseCoupling.Computation( magnesium, grid=grid, scheme=scheme )
    results = perform(comp; output=true)
    printResonance(results, 3.10, 3.45, 0.05 .* 1.3 .^ (0:6); omit=(3.195, 3.225))
    #
    #   REPORT.  Run on 30-Dec-2026, 21 min and 3.8 GB of memory (Coulomb / Babushkin):
    #                              below the 3p limit [eV]     Gamma [meV]     maximum [Mb]
    #     box 40                      1.148 / 1.148            102.5 / 102.5     0.73 / 0.75
    #     box 50 (45 min, 5.6 GB)     1.147 / 1.147            103.5 / 103.5     0.73 / 0.75
    #     measured [1]                1.148                    102.6(3)
    #   The two gauges agree within 3 % at the maximum, and the core polarization is the only quantity that was fitted, to the 3s level of
    #   Mg^+. The photon energy of 10.872 eV is 49 meV too low, mainly because the ionization energy is 45 meV too small. The range of the
    #   fit changes Gamma by about 0.6 meV, so that the agreement within 0.1 meV is accidental. The warnings about closed channels at the
    #   edge of the box refer to box 40; near the maximum, both boxes agree within 1 %, but beyond 3.40 eV, where the cross section is
    #   small, they differ by more than 10 %.
    #
    #   A NARROW STRUCTURE at 3.21 eV, i.e. 1.21 eV below the 3p limit, is seen in both boxes and omitted from the fit; with it, Gamma is
    #   105 / 105 meV. Its position is close to that of 3p5s ^3P in [1], 1.222 eV below the limit, but it is much narrower than the measured
    #   32 meV. This assignment has not been verified.
end

setDefaults("print summary: close", "")
