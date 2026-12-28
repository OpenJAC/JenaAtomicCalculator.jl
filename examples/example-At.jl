#
println("At) Apply & test the RandomPhase module: orchestrating one DalgarnoLewis solve per active electron.")
#
# RandomPhase is the many-electron layer built on top of DalgarnoLewis (example-As.jl) -- it is where the
# self-consistent, many-electron physics the name is for belongs, since DalgarnoLewis itself knows nothing about
# more than one electron. See the module's own docstring for the full architectural reasoning.
#
# `settings.couplingEnabled = false` (the default, branch a) is the INDEPENDENT-PARTICLE limit: one
# `DalgarnoLewis.solve` per active electron, each driven by the external operator alone. `couplingEnabled =
# true` (branch b) iterates instead, each electron's source gaining the DIRECT (Hartree, "ring") induced
# potential of every OTHER active electron's current chi (`RadialIntegrals.Yk_ab` at the external operator's
# own multipole rank, projected through `DalgarnoLewis.solve`'s `extraSource` keyword) -- SEE THE MODULE'S OWN
# DOCSTRING for exactly what this has, and has not yet, been checked against before trusting a coupled number.
#
# BRANCH (b) IS DELIBERATELY MODEST ABOUT WHAT IT CLAIMS. The one thing proved RIGOROUSLY there is that a
# SINGLE active electron has no "other" electron to induce anything, so couplingEnabled = true must reproduce
# couplingEnabled = false EXACTLY -- and does. A genuine two-electron case is shown running and returning
# finite numbers, but its CONVERGENCE on this particular toy system (H's own 1s/2s, which has no mean field
# between them to begin with) is explicitly NOT claimed; see the long comment in branch (b) itself.

if  true
    # Last visit:  27-Dec-2026
    # Last successful:  11-Oct-2026
    # Branch (a): the orchestration adds no physics of its own. Two active electrons of the SAME H-like 1s/2s
    # basis are both driven by an E1 operator at omega = 0.3 a.u. into the SAME 2p_1/2 target channel, through
    # ONE RandomPhase.solve call -- and each returned chi must be bit-identical to what a bare DalgarnoLewis.solve
    # call for that one electron, alone, would have returned.
    ni   = Nuclear.Model(1.0, Nuclear.PointNucleus())
    asfSettings = AsfSettings(AsfSettings(); scField = Basics.NuclearField())
    grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 3.0e-2, rbox = 40.0)

    basis = SelfConsistent.performSCF([Configuration("1s 2s")], ni, grid, asfSettings; printout=false).levels[1].basis
    orb_1s = basis.orbitals[Subshell("1s_1/2")];   orb_2s = basis.orbitals[Subshell("2s_1/2")]
    primitives = Bsplines.generatePrimitives(grid)
    potential  = Nuclear.nuclearPotential(ni, grid)
    omega = 0.3;   target = Subshell("2p_1/2")

    activeOrbitals = Dict(Subshell("1s_1/2") => orb_1s, Subshell("2s_1/2") => orb_2s)
    targetSubshells = Dict(Subshell("1s_1/2") => target, Subshell("2s_1/2") => target)
    settings = RandomPhase.Settings(RandomPhase.Settings();
                   activeSubshells = [Subshell("1s_1/2"), Subshell("2s_1/2")], targetSubshells = targetSubshells)
    response = RandomPhase.solve(E1, Basics.Coulomb, omega, activeOrbitals, potential, primitives; settings=settings)
    println(">> RandomPhase.solve():  nIterations = $(response.nIterations), converged = $(response.converged)")

    for  sh  in  (Subshell("1s_1/2"), Subshell("2s_1/2"))
        direct = DalgarnoLewis.solve(E1, Basics.Coulomb, omega, targetSubshells[sh], activeOrbitals[sh], potential, primitives)
        viaRP  = response.perturbedOrbitals[sh]
        println(">> $sh:  max|P_direct - P_viaRandomPhase| = $(maximum(abs.(direct.P - viaRP.P))), " *
                "max|Q_direct - Q_viaRandomPhase| = $(maximum(abs.(direct.Q - viaRP.Q)))   (both must be exactly 0.0)")
    end
    #
elseif  true
    # Last visit:  25-Dec-2026
    # Last successful:  11-Oct-2026
    # Branch (b): THE COUPLED PATH. Part 1 is RIGOROUS: a single active electron has no coupling partner, so
    # couplingEnabled=true must reproduce couplingEnabled=false to the last bit. Part 2 runs the SAME toy
    # two-electron system as branch (a) with coupling switched on, and reports what is ACTUALLY measured, not
    # a hoped-for number: the induced SOURCE starts small (a fraction of a percent of the external one) but
    # the damped fixed-point iteration (Settings.mixing) only creeps toward self-consistency on this case,
    # tens of percent relative change still after many iterations -- not divergent, but not practically
    # convergent in a modest budget either. THE LIKELY READING, not hidden: `Basics.NuclearField` orbitals
    # carry NO mean field between 1s and 2s at all, so this toy case asks the coupling term to supply the
    # ENTIRE electron-electron interaction by itself, with the full (2j_b+1)=2 statistical weight on top -- an
    # unusually stiff fixed point, and quite possibly not representative of a real multi-electron SCF system,
    # where the orbitals already carry a mean field and the induced term is a CORRECTION to it rather than the
    # whole interaction. A genuine multi-electron SCF system with a known RPA/polarizability correction to
    # check against is the natural next validation step -- not attempted here.
    ni   = Nuclear.Model(1.0, Nuclear.PointNucleus())
    asfSettings = AsfSettings(AsfSettings(); scField = Basics.NuclearField())
    grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 3.0e-2, rbox = 40.0)

    basis = SelfConsistent.performSCF([Configuration("1s 2s")], ni, grid, asfSettings; printout=false).levels[1].basis
    orb_1s = basis.orbitals[Subshell("1s_1/2")];   orb_2s = basis.orbitals[Subshell("2s_1/2")]
    primitives = Bsplines.generatePrimitives(grid)
    potential  = Nuclear.nuclearPotential(ni, grid)
    omega = 0.3;   target = Subshell("2p_1/2")
    activeOrbitals  = Dict(Subshell("1s_1/2") => orb_1s, Subshell("2s_1/2") => orb_2s)
    targetSubshells = Dict(Subshell("1s_1/2") => target, Subshell("2s_1/2") => target)

    # Part 1: the rigorous, decisive check.
    oneActive  = Dict(Subshell("2s_1/2") => target)
    settings1U = RandomPhase.Settings(RandomPhase.Settings(); activeSubshells=[Subshell("2s_1/2")], targetSubshells=oneActive)
    settings1C = RandomPhase.Settings(settings1U; couplingEnabled=true, maxIterations=5, accuracy=1.0e-10)
    r1U = RandomPhase.solve(E1, Basics.Coulomb, omega, activeOrbitals, potential, primitives; settings=settings1U)
    r1C = RandomPhase.solve(E1, Basics.Coulomb, omega, activeOrbitals, potential, primitives; settings=settings1C)
    c1u = r1U.perturbedOrbitals[Subshell("2s_1/2")];   c1c = r1C.perturbedOrbitals[Subshell("2s_1/2")]
    println(">> ONE active electron: couplingEnabled=true converged = $(r1C.converged) in $(r1C.nIterations) " *
            "iteration(s); max|P_coupled - P_uncoupled| = $(maximum(abs.(c1u.P - c1c.P)))   (must be exactly 0.0)")

    # Part 2: the honest, two-electron toy case.
    settings2 = RandomPhase.Settings(RandomPhase.Settings();
                    activeSubshells = [Subshell("1s_1/2"), Subshell("2s_1/2")], targetSubshells = targetSubshells,
                    couplingEnabled = true, maxIterations = 15, printBefore = true)
    respC = RandomPhase.solve(E1, Basics.Coulomb, omega, activeOrbitals, potential, primitives; settings=settings2)
    println(">> TWO active electrons (toy case): converged = $(respC.converged) after $(respC.nIterations) iterations " *
            "-- see this branch's own comment for why that is not yet expected to be true.")
elseif  false
    # Last visit:  28-Dec-2026
    # Last successful:  unknown ... dated on 16-Oct-2026 and withdrawn on 28-Dec-2026, see below.
    #
    # Branch c: THE COUPLED RESPONSE OF A REAL ATOM, Ne 1s^2 2s^2 2p^6 in its own DFS field, E1. In the branches a and b, nothing is
    #   screened because hydrogen has only one electron; here the electrons respond to the field and screen each other.
    #
    #   The branch computes the dipole polarizability  alpha = 2/3 sum_{a,t} (2j_a+1) <a|| t^(E1) ||chi_(a->t)>  from the responses chi,
    #   once without (alpha_0) and once with (alpha) the field that is induced by the other electrons. The SCREENING FACTOR is alpha /
    #   alpha_0. This sum gives the exact 4.5 a.u. for hydrogen 1s. It must run over all channels (`channelOrbitals`), and not only over the
    #   primary ones. For omega > 0, only the response at the energy e_a + omega is included, so that alpha is no complete dynamic
    #   polarizability.
    #
    # RESULT, 28-Dec-2026, static drive and all four subshells (the three outer subshells alone give the same within 0.0003):
    #     omega [a.u.]          0.00       0.05       0.10       0.20       0.30
    #     alpha_0 [a.u.]        3.75924    4.15767    4.60012    5.69710    7.36679
    #     alpha   [a.u.]        2.97595    3.25689    3.56611    4.32422    5.46936
    #     screening factor      0.79163    0.78335    0.77522    0.75902    0.74243
    #
    #   COMPARISON at omega = 0:  the exact polarizability of neon is 2.661 a.u., i.e. a factor of 0.708 is needed for the DFS value
    #   alpha_0. The screened value 2.976 a.u. is thus still 12 % too large. Exchange is missing in the induced field and in the DFS
    #   response, and both change alpha strongly. This comparison is therefore no confirmation of the screening.
    #
    # WHY THE DATE WAS WITHDRAWN:  on 16-Oct-2026 this branch gave a factor of 0.744 at omega = 0.05, and 5 % agreement with 0.708 was first
    #   read as a confirmation. The repair of the induced potential (18-Oct-2026) changed the value to 0.839. Moreover, the sum over the
    #   channels was wrong in both cases: it contained the angular factor of each channel three times instead of twice, and hence with a
    #   wrong sign for some channels. The sum above replaces it.
    #
    grid = Radial.Grid(Radial.Grid(false), rnt = 2.0e-6, h = 5.0e-2, hp = 2.0e-2, rbox = 25.0)
    prim = Bsplines.generatePrimitives(grid)
    nm   = Nuclear.Model(10.0, 20.18)
    asf  = AsfSettings(AsfSettings(); scField = Basics.DFSField(), scfRoute = Basics.MeanFieldRoute(40))
    mp   = SelfConsistent.performSCF([Configuration("1s^2 2s^2 2p^6")], nm, grid, asf; printout=false)
    pot  = Basics.add( Nuclear.nuclearPotential(nm, grid),
                       Basics.computePotential(Basics.DFSField(), grid, mp.levels[1].basis) )
    subs = [Subshell("1s_1/2"), Subshell("2s_1/2"), Subshell("2p_1/2"), Subshell("2p_3/2")]
    act  = Dict( a => mp.levels[1].basis.orbitals[a]   for a in subs )
    occ  = Dict( a => Basics.subshell_2j(a) + 1.0      for a in subs )
    tgt  = Dict(Subshell("1s_1/2") => Subshell("2p_1/2"), Subshell("2s_1/2") => Subshell("2p_1/2"),
                Subshell("2p_1/2") => Subshell("2s_1/2"), Subshell("2p_3/2") => Subshell("2s_1/2"))

    # alpha for a given response, i.e. the sum over all channels.
    function polarizability(response)
        alpha = 0.
        for  ((a, t), chi)  in  response.channelOrbitals
            chiOrbital = Radial.Orbital(chi.subshell, false, true, chi.targetEnergy, chi.P, chi.Q,
                                        zeros(length(chi.P)), zeros(length(chi.Q)), Radial.Grid())
            alpha      = alpha + 2/3 * occ[a] * InteractionStrength.eMultipole(1, act[a], chiOrbital, grid)
        end
        return( alpha )
    end

    # Without any iteration, the coupled solver returns the unscreened response of the same channels.
    setCoupled    = RandomPhase.Settings(RandomPhase.Settings(); activeSubshells=subs, targetSubshells=tgt, couplingEnabled=true,
                                         maxIterations=150, accuracy=1.0e-10)
    setUnscreened = RandomPhase.Settings(setCoupled; maxIterations=0)
    println("\n>>> Ne 1s^2 2s^2 2p^6:  dipole response without and with the induced field\n")
    @printf("%-14s %-10s %-18s %-18s %s\n", "omega [a.u.]", "channels", "alpha_0 [a.u.]", "alpha [a.u.]", "screening factor")
    for  omega  in  (0., 0.05, 0.10, 0.20, 0.30)
        r0, r = [ RandomPhase.solve(E1, Basics.Babushkin, omega, act, pot, prim; settings=set, occupiedOrbitals=act, occupations=occ,
                                    staticDrive=true)   for  set in (setUnscreened, setCoupled) ]
        alpha0 = polarizability(r0);    alpha = polarizability(r)
        @printf("%-14.2f %-10d %-18.5f %-18.5f %.5f\n", omega, length(r.channelOrbitals), alpha0, alpha, alpha/alpha0)
    end
end
