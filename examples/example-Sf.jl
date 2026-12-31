
println("Sf) CloseCoupling: the photoionization of neon by a CloseCoupling.Computation, with the pair correlation of the Ne^+ ion.")

setDefaults("print summary: open", "zzz-CloseCoupling.sum")
setDefaults("unit: energy", "eV");    setDefaults("unit: cross section", "Mbarn")

# In contrast to magnesium in example-Se.jl, the ion Ne^+ 2p^5 has an open shell with several electrons. The correlation of these electrons
# must then be described not only in the atom but also in the ion. This is done in three steps:
#
#   (1) TARGETS. The configurations 2s^2 2p^5 and 2s 2p^6 of Ne^+, each with a free electron, describe the final states.
#   (2) COMPACT ORBITALS 3s, 3p, ... replace ONE electron in the 2p shell of both targets. Together with the free electron, these
#       configurations describe how two electrons of the ATOM avoid each other at short distances.
#   (3) ION CORRELATION. TWO electrons of both targets are replaced as well, so that the pairs of the ION are described in the same way.
#       Without this step, only the atom gains energy, and its ionization energy becomes too large.
#
# REFERENCES:  the measured ionization energy of neon is 21.565 eV (NIST). The cross sections are measured with an accuracy of 1 to 3 %
#              [Samson, Stolte, J. Electron Spectrosc. Relat. Phenom. 123, 265 (2002), Table 2] and are calculated with the B-spline
#              R-matrix method and up to 38 levels of the ion [Bondy et al., J. Phys. B 59, 105002 (2026)].

neonTargets = [Configuration("1s^2 2s^2 2p^5"), Configuration("1s^2 2s 2p^6")]

# The computation for both branches, which differ only in the compact orbitals, i.e. in the largest orbital angular momentum maxL.
function neonComputation(maxL::Int64)
    approach = CloseCoupling.RmatrixApproach( CloseCoupling.RmatrixApproach(), continuumEnergyCutoff=4.0, compactOrbitals=1,
                                              correlationMaxL=maxL, compactShells=[Shell("2p")], ionCorrelation=neonTargets )
    scheme   = CloseCoupling.PhotoIonizationScheme( CloseCoupling.PhotoIonizationScheme(), electronEnergies=[2.0, 5.0, 10.0, 20.0] )
    grid     = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 10.0)

    return( CloseCoupling.Computation( CloseCoupling.Computation(), name="Photoionization of neon", nuclearModel=Nuclear.Model(10.),
                                       grid=grid, targetConfigs=neonTargets, approach=approach, scheme=scheme ) )
end

# Prints the ionization energy and the cross sections in both gauges.
function printNeon(results)
    inUnits(sa, x) = Defaults.convertUnits(sa * ": from atomic", x)
    levels  = results[CloseCoupling.TargetLevels];    initial = results[CloseCoupling.InitialLevel]
    println("\n  $(length(levels)) levels of the ion, $(length(initial.basis.csfs)) CSF of the atom")
    println("  ionization energy:  $(round(inUnits("energy", levels[1].energy - initial.energy), digits=2)) eV  (measured: 21.565)")
    println("  electron energy [eV]    Coulomb [Mb]    Babushkin [Mb]    ratio")
    for  cs in results[CloseCoupling.PhotoIonizationScheme]
        values = ( round(inUnits("energy", cs.electronEnergy), digits=1),
                   round(inUnits("cross section", cs.crossSection.Coulomb), digits=2),
                   round(inUnits("cross section", cs.crossSection.Babushkin), digits=2),
                   round(cs.crossSection.Coulomb / cs.crossSection.Babushkin, digits=2) )
        println("  $(lpad(values[1], 12))    $(lpad(values[2], 16))  $(lpad(values[3], 16))  $(lpad(values[4], 9))")
    end

    return( nothing )
end


if  true
    # Last visit:  31-Dec-2026
    # Last successful:  unknown ... see the report below.
    #
    # Branch a (A SMALL CASE):  Ne 1s^2 2s^2 2p^6 ^1S_0 + photon -> Ne^+ (2s^2 2p^5) + e^-, with one compact orbital 3s only.
    #
    results = perform(neonComputation(0); output=true)
    printNeon(results)
    #
    #   REPORT.  Run on 31-Dec-2026, 71 s and 1.5 GB of memory:  the ionization energy is 21.74 eV. The cross sections are 6.47 / 7.85,
    #   7.09 / 8.85, 7.43 / 9.66 and 6.94 / 9.46 Mb (Coulomb / Babushkin) at the electron energies 2, 5, 10 and 20 eV, i.e. the two gauges
    #   differ by 18 to 27 %. The Coulomb values are 14 to 18 % below the measured ones, the Babushkin values 4 to 11 % above. One 3s
    #   orbital is not enough to describe the correlation; compare the tables in branch b.

elseif  false
    # Last visit:  31-Dec-2026
    # Last successful:  31-Dec-2026   # Coulomb 7.10, 7.98, 8.61, 8.32 and Babushkin 7.58, 8.52, 9.24, 8.95 Mb; ionization energy 21.66 eV
    #
    # Branch b (THE COMPACT ORBITALS 3s, 3p AND 3d):  as branch a, but with a realistic description of the correlation.
    #
    #   THIS COMPUTATION NEEDS 20 GB OF MEMORY and more than one hour with 16 threads.
    results = perform(neonComputation(2); output=true)
    printNeon(results)
    #
    #   REPORT.  Run on 31-Dec-2026 with the same settings, 72 min and 20 GB of memory (Coulomb / Babushkin):
    #     electron energy [eV]              2              5             10             20        ionization energy [eV]
    #     branch a, 3s only            6.47 / 7.85    7.09 / 8.85    7.43 / 9.66    6.94 / 9.46         21.74
    #     3s, 3p, 3d, step (3) for
    #       2s^2 2p^5 only             6.80 / 7.56    7.67 / 8.50    8.31 / 9.24    8.07 / 8.96         22.22
    #     3s, 3p, 3d (this branch)     7.10 / 7.58    7.98 / 8.52    8.61 / 9.24    8.32 / 8.95         21.66
    #   THE GAUGES differ by 6 to 7 % here, but by 18 to 27 % in branch a. The ionization energy of branch a is close to the measured one by
    #   accident; it varies by several tenths of an eV with the chosen configurations.
    #
    #   COMPARISON WITH EXPERIMENT, in Mb. The photon energy is the electron energy plus the measured ionization energy; the measured values
    #   are interpolated linearly in Table 2 of Samson and Stolte:
    #     photon energy [eV]              23.57          26.57          31.57          41.57
    #     measured, 1 to 3 %               7.52           8.52           9.09           8.50
    #     Coulomb                      7.10 (-6 %)    7.98 (-6 %)    8.61 (-5 %)    8.32 (-2 %)
    #     Babushkin                    7.58 (+1 %)    8.52 ( 0 %)    9.24 (+2 %)    8.95 (+5 %)
    #     mean of both gauges          7.34 (-2 %)    8.25 (-3 %)    8.92 (-2 %)    8.63 (+2 %)
    #   The calculation with 38 levels by Bondy et al. shows the same pattern above about 30 eV: the length form lies above and the velocity
    #   form below the measured values, by a similar amount (read from their Figure 1).
    #
    #   THE BALANCE OF ATOM AND ION:  if step (3) is applied to 2s^2 2p^5 only, the atom gains correlation of its 2s and 2p electrons that
    #   the ion lacks. The missing configurations 2s 2p^4 3l 3l' lower the ion by 0.73 eV, but the atom by 0.17 eV only.
    #
    #   NOT TESTED:  compact orbitals 4l, partial waves beyond d and a larger box.
end

setDefaults("print summary: close", "")
