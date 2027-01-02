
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
#              R-matrix method and up to 38 levels of the ion [Bondy et al., J. Phys. B 59, 105002 (2026)]. The autoionizing resonance
#              2s 2p^6 3p of branch c is measured at 45.546 eV, with a width of 13 meV and q = -1.58 (quoted in arXiv:1404.0733).

neonTargets = [Configuration("1s^2 2s^2 2p^5"), Configuration("1s^2 2s 2p^6")]

# The computation for all branches. They differ in the compact orbitals, i.e. in the largest orbital angular momentum maxL, and branch c
# also in the electron energies [eV], the radius of the box [a.u.] and the largest energy of the continuum orbitals [Hartree].
function neonComputation(maxL::Int64; electronEnergies=[2.0, 5.0, 10.0, 20.0], rbox=10.0, cutoff=4.0)
    approach = CloseCoupling.RmatrixApproach( CloseCoupling.RmatrixApproach(), continuumEnergyCutoff=cutoff, compactOrbitals=1,
                                              correlationMaxL=maxL, compactShells=[Shell("2p")], ionCorrelation=neonTargets )
    scheme   = CloseCoupling.PhotoIonizationScheme( CloseCoupling.PhotoIonizationScheme(), electronEnergies=electronEnergies )
    grid     = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = rbox)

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


# Fits sigma = smooth * (1 + A e/(1+e^2) + B/(1+e^2)) with e = 2 (E-position)/width, where `smooth` is linear in the energy, and returns the
# position, the width, the shape parameter q and the strength rho^2 of the resonance. The position and width are refined step by step.
function fitResonance(energies, sigma)
    function misfit(position, width)
        e = 2 .* (energies .- position) ./ width;    d = 1 .+ e.^2
        M = hcat(ones(length(e)), energies .- position, e ./ d, 1 ./ d);    c = M \ sigma
        return( sum(abs2, M * c - sigma), c )
    end
    best(list) = list[argmin([misfit(x...)[1]  for x in list])]
    position, width = best([(e, w)  for e in energies, w in 0.004 .* 1.3 .^ (0:10)])
    step = energies[2] - energies[1];    factor = 1.3
    for  it = 1:60
        position, width = best([(position + i * step / 2, width * factor^(j/2))  for i = -3:3, j = -3:3])
        step = 0.75 * step;    factor = 1 + 0.8 * (factor - 1)
    end
    c = misfit(position, width)[2];    A = c[3] / c[1];    B = c[4] / c[1];    q = (B + sqrt(A^2 + B^2)) / A

    return( (position=position, width=width, q=q, rho2=A/(2q)) )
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

elseif  false
    # Last visit:  02-Jan-2027
    # Last successful:  unknown ... with maxL = 2, q agrees in both gauges, but the width is 20 % too small and the limit 0.77 eV too high.
    #
    # Branch c (THE AUTOIONIZING RESONANCE 2s 2p^6 3p):  Ne + photon -> Ne^+ (2s 2p^6) 3p -> Ne^+ (2s^2 2p^5) + e^-. The resonance is the 3p
    #   electron bound to the target 2s 2p^6 and lies about 2.9 eV below the energy of this target. It is not put in by hand but follows
    #   from the coupling of the two targets. The 3p electron needs a larger box, and a smaller cutoff keeps the number of CSF moderate.
    #
    #   WITH maxL = 2, the computation needs 32 GB of memory and about two hours with 8 threads. Julia should then be started with the
    #   option --heap-size-hint=25G.
    maxL     = 0
    energies = maxL == 0  ?  collect(26.700:0.005:26.825)  :  collect(24.700:0.005:24.820)
    results  = perform(neonComputation(maxL; electronEnergies=energies, rbox=20.0, cutoff=1.8); output=true)
    inEv(x)  = Defaults.convertUnits("energy: from atomic", x)
    levels   = results[CloseCoupling.TargetLevels];    even = levels[findfirst(level -> level.parity == Basics.plus, levels)]
    ionization = inEv(levels[1].energy - results[CloseCoupling.InitialLevel].energy);    limit = inEv(even.energy - levels[1].energy)
    css        = results[CloseCoupling.PhotoIonizationScheme]
    println("\n  ionization energy $(round(ionization, digits=2)) eV,  " *
            "limit 2s 2p^6 at the photon energy $(round(ionization + limit, digits=2)) eV")
    for  gauge in (:Coulomb, :Babushkin)
        f = fitResonance(energies, [getfield(cs.crossSection, gauge)  for cs in css])
        println("  $(rpad(gauge, 10)) 2s 2p^6 3p at $(round(ionization + f.position, digits=2)) eV, " *
                "$(round(limit - f.position, digits=3)) eV below the limit, " *
                "width $(round(1000 * f.width, digits=1)) meV, q = $(round(f.q, digits=2)), rho^2 = $(round(f.rho2, digits=2))")
    end
    #
    #   REPORT.  Run on 01-Jan-2027 (maxL = 2) and 02-Jan-2027 (maxL = 0), box 20 a.u.;  q and rho^2 are given for Coulomb / Babushkin:
    #                        photon energy    below the limit    width            q             rho^2       CSF     time and memory
    #     3s   (maxL = 0)      48.48 eV          2.845 eV       13.5 meV    -1.03 / -0.32    0.84 / 0.87      461     64 s,   2 GB
    #     3s, 3p, 3d  (2)      46.37 eV          2.883 eV       10.4 meV    -1.72 / -1.73    0.78 / 0.79    12888    128 min, 32 GB
    #     experiment           45.546 eV         2.93  eV       13   meV        -1.58
    #
    #   THE SHAPE:  with the 3d orbital, both gauges give the same q, and it agrees with the measured one within 10 %. Without it, the two
    #   gauges describe different shapes, although the position below the limit and the width look reasonable already.
    #
    #   THE POSITION is 0.82 eV too high, but the limit 2s 2p^6 itself is 0.77 eV too high (49.25 instead of 48.48 eV). Below the limit, the
    #   error is only 0.05 eV.
    #
    #   THE WIDTH is 20 % too small with all orbitals. The small cutoff is not the reason:  for 3s only, the cutoff 4.0 in a box of 25 a.u.
    #   gives 12.7 instead of 13.5 meV. The better agreement with 3s only is probably an accident, since the shape is wrong there.
    #
    #   THE BOX:  without compact orbitals, the boxes of 20, 25 and 35 a.u. give the same position below the limit within 1 meV, but a box
    #   of 15 a.u. is too small.
end

setDefaults("print summary: close", "")
