#
println("Af) Generate, normalize & test for continuum orbitals in a local potential.")

using Printf

# REWRITTEN 28-Dec-2026. The three former branches needed the package PyPlot, which JAC does not depend on, and branches b and c needed
# the potential of branch a; none of them could be run alone. They now print tables and build the potential themselves. The former target
# was 1s^2 2s at Z = 2, i.e. He^-, whose field REPELS the electron at large distance; now it is neutral lithium and Be^+.

grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 20.0)

# The nuclear potential and the field of all electrons (without exchange) for 1s^2 2s at the given nuclear charge
function  buildPotential(Z::Float64)
    wa    = Atomic.Computation(Atomic.Computation(), name="1s^2 2s + 1s^2 2p", grid=grid, nuclearModel=Nuclear.Model(Z),
                               configs=[Configuration("1s^2 2s"), Configuration("1s^2 2p")],
                               asfSettings=AsfSettings(AsfSettings(), scField=Basics.DFSField()) )
    level = perform(wa, output=true)[ResultKeys.Multiplet].levels[1]

    return( Basics.add(Nuclear.nuclearPotential(Nuclear.Model(Z), grid), Basics.computePotential(Basics.DFSField(0.0), grid, level)) )
end

normalizations = ["pure sine", "pure Coulomb", "Ong-Russek", "Coulomb functions"]
contSettings   = Continuum.Settings(false, grid.NoPoints - 100)

orbitalQuietly(energy, sh, pot) = redirect_stdout(devnull) do
    Continuum.generateOrbitalLocalPotential(energy, sh, pot, contSettings)
end


if  false
    # Last visit:  28-Dec-2026
    # Last successful:  unknown
    # Branch a: the effective charge Z(r) = -r V(r) of neutral lithium and of Be^+. It must fall from the nuclear charge to 0 and to 1.
    potLi = buildPotential(3.0);    potBe = buildPotential(4.0)
    println("\n      r [a.u.]        Z(r), Li        Z(r), Be^+")
    for  r  in  [0.001, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 15.0]
        i = findfirst(x -> x >= r, grid.r);    @printf("  %12.5f   %12.5f   %12.5f\n", grid.r[i], potLi.Zr[i], potBe.Zr[i])
    end
    #
elseif  true
    # Last visit:  28-Dec-2026
    # Last successful:  unknown
    # Branch b: the largest amplitude and the phase of an s_1/2 orbital for the four normalizations, against the energy.
    #   In the field of a neutral atom, all of them must agree. In the field of an ion, "pure sine" and "pure Coulomb" set the
    #   amplitude of the outer region to its value at infinite distance, sqrt( 2/(pi k) ). This is 1.6 % too large at 1 a.u. for Be^+, since
    #   the kinetic energy at the end of the box is still increased by the ion.
    #   The phases refer to different asymptotic forms and are not to be compared with each other.
    for  (Z, ion)  in  [(3.0, "neutral Li"), (4.0, "Be^+")]
        pot = buildPotential(Z)
        println("\n  $ion:   largest amplitude | phase")
        println("   E [a.u.]" * join([@sprintf("%26s", n)  for n in normalizations]))
        for  energy  in  [1.0, 5.0, 25.0, 49.0]
            sa = @sprintf("  %8.2f ", energy)
            for  n  in  normalizations
                setDefaults("method: continuum, Galerkin");    setDefaults("method: normalization, " * n)
                orbital, phase, _ = orbitalQuietly(energy, Subshell(1000, -1), pot)
                sa = sa * @sprintf("     %10.5f |%9.4f", maximum(abs, orbital.P), phase)
            end
            println(sa)
        end
    end
    #
elseif  false
    # Last visit:  28-Dec-2026
    # Last successful:  unknown
    # Branch c: the large component of a single continuum orbital, eps g_7/2 at 0.5 a.u. in the field of Be^+, for the four normalizations.
    pot = buildPotential(4.0);    orbitals = Radial.Orbital[]
    for  n  in  normalizations
        setDefaults("method: continuum, Galerkin");    setDefaults("method: normalization, " * n)
        orbital, _, _ = orbitalQuietly(0.5, Subshell("1000g_7/2"), pot)
        push!(orbitals, orbital)
    end
    println("\n      r [a.u.] " * join([@sprintf("%19s", n)  for n in normalizations]))
    for  r  in  2.0:2.0:18.0
        i = findfirst(x -> x >= r, grid.r)
        println(@sprintf("  %12.4f ", grid.r[i]) * join([@sprintf("%19.6f", o.P[i])  for o in orbitals]))
    end
    #
end
