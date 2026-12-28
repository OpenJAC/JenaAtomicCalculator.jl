#
println("Ji) Apply & test the Plasma.KineticChargeBalanceScheme: a kinetic (rate-based, non-LTE) population balance")
println("    across several adjacent charge states, the cross-charge-state sibling to CollisionalRadiativeScheme.")

setDefaults("print summary: open", "zzz-KineticChargeBalanceScheme.sum")


# THE PHYSICS: a 3-stage carbon chain, Li-like C^3+ -- He-like C^4+ -- H-like C^5+. Within each stage, PhotoEmission
# (excited -> ground) and ImpactExcitation (both directions, by detailed balance) connect the stage's own 2-level
# reference multiplet; between adjacent stages, ImpactIonization (up) and PhotoRecombination + ThreeBodyRecombination
# (down, summed into the same matrix entry) connect the two stages' GROUND levels only. DielectronicRecombination is
# deliberately excluded. EACH of these five legs selects its OWN Plasma.AbstractRateTreatment -- an Empirical
# (tabulated/fitted) formula or JAC's own structure-based computation -- so the two branches below are not two
# different physical models, but the SAME rate equations evaluated with two different qualities of input.


if  false
    # Last visit:  28-Dec-2026
    #
    # Branch a: every leg left at its Plasma.KineticChargeBalanceScheme() default, i.e. Plasma.EmpiricalTreatment for
    #   all five legs (PE: ScaledHydrogenic; IE: VanRegemorter1962; EII: Lotz1967; RR: ScaledHydrogenic; TBR: Lotz1967).
    #   No SCF or CI is performed anywhere in this branch -- every rate comes from a Configuration-level formula --
    #   which is exactly the "quick computation for a first test" this scheme is built to offer.
    #
    # GROUND-LEVEL POPULATIONS (28-Dec-2026):
    #     Te [K]     C^3+ (Li-like)   C^4+ (He-like)   C^5+ (H-like)
    #     1.0e4         1.0000           4.93e-30         1.88e-226
    #     1.0e5         0.1034           0.8966           2.37e-18
    #     1.0e6         8.77e-07         0.0608           0.9392
    #   At this density, three-body recombination is negligible, and the ratio of neighbouring stages is given by the ratio of
    #   the ionization and the radiative recombination coefficients (coronal limit).
    #
    # Results of this file from before 28-Dec-2026 are wrong: the three-body recombination was too strong by 7e14 and kept carbon in
    # C^3+ up to 1e6 K, the ionization rates of branch b were too large by 1.6e8 (both were errors in the units), and the empirical
    # rates of branches a to c used the thresholds of the neutral atom.
    ni   = Nuclear.Model(6.)
    grid = Radial.Grid(true)

    stages = [ Plasma.ChargeStage(Configuration("1s^2 2s^1"), Configuration("1s^2 2p^1")),    # C^3+, Li-like
               Plasma.ChargeStage(Configuration("1s^2"),      Configuration("1s^1 2p^1")),    # C^4+, He-like
               Plasma.ChargeStage(Configuration("1s^1"),      Configuration("2p^1"))      ]   # C^5+, H-like

    scheme = Plasma.KineticChargeBalanceScheme(Plasma.KineticChargeBalanceScheme();
                 chargeStages=stages, electronTemperatures=[1.0e4, 1.0e5, 1.0e6])

    computation = Plasma.Computation(Plasma.Computation(), scheme=scheme, nuclearModel=ni, grid=grid,
                                     settings=Plasma.Settings(0., 1.0e10, true))
    wa = perform(computation, output=true)
    #
elseif false
    # Last visit:  28-Dec-2026
    #
    # Branch b: MIXED USE -- ImpactIonization and ThreeBodyRecombination are upgraded to Plasma.StructureBasedTreatment
    #   (real computed levels, BEBmodel), while PhotoEmission, ImpactExcitation and PhotoRecombination stay at their
    #   cheap Empirical defaults. This is the direct, same-rate-equations comparison the scheme exists to make: ONLY
    #   the two upgraded legs can move, so any population shift at Te=1e4 K is attributable to them alone.
    #
    # FINDING: at Te = 1e4 K, the ground-level population of C^4+ is 7.93e-25, compared with 4.93e-30 in branch a. This factor of 1.6e5 is
    #   not due to the cross sections: at 1e6 K, both ionization coefficients agree within a factor of 1.4 (2.47e-9 and 1.72e-9 cm^3/s). At
    #   1e4 K, kT = 0.86 eV is much smaller than the threshold, and the rate depends on it exponentially. The BEB model takes the
    #   orbital energy of the 2s electron (53.9 eV in the DFS field) as threshold, whereas the ionization potential is 64.5 eV (65.2 eV
    #   from the computed levels): exp(10.6 eV / 0.86 eV) = 2e5. The value of branch a is therefore the better one at low
    #   temperatures.
    ni   = Nuclear.Model(6.)
    grid = Radial.Grid(true)

    stages = [ Plasma.ChargeStage(Configuration("1s^2 2s^1"), Configuration("1s^2 2p^1")),
               Plasma.ChargeStage(Configuration("1s^2"),      Configuration("1s^1 2p^1")),
               Plasma.ChargeStage(Configuration("1s^1"),      Configuration("2p^1"))      ]

    scheme = Plasma.KineticChargeBalanceScheme(Plasma.KineticChargeBalanceScheme();
                 chargeStages=stages, electronTemperatures=[1.0e4],
                 eiiTreatment=Plasma.StructureBasedTreatment(ImpactIonization.BEBmodel()),
                 tbrTreatment=Plasma.StructureBasedTreatment(ImpactIonization.BEBmodel()))

    computation = Plasma.Computation(Plasma.Computation(), scheme=scheme, nuclearModel=ni, grid=grid,
                                     settings=Plasma.Settings(0., 1.0e10, true))
    wb = perform(computation, output=true)
    #
elseif false
    # Last visit:  28-Dec-2026
    #
    # Branch c: the MIDDLE rung of the ladder on the SAME two legs as branch b -- ImpactIonization and
    #   ThreeBodyRecombination are Plasma.SemiEmpiricalTreatment (the SAME Lotz/Saha formula as branch a, but fed a
    #   real mean-field (AL-Field) binding energy instead of a tabulated one, cf. Empirical.impactIonizationBindingEnergy),
    #   while PhotoEmission, ImpactExcitation and PhotoRecombination stay at their cheap Empirical defaults, exactly
    #   as in branch a and b.
    #
    # FINDING: the ground-level population of C^4+ at Te = 1e4 K is
    #     branch a (tabulated threshold)             4.93e-30
    #     branch c (AL-Field orbital energy)         5.63e-30
    #     branch b (BEB, DFS orbital energy)         7.93e-25
    #   The AL-Field orbital energy is close to the ionization potential of C^3+, and branches a and c agree within 14 %. At low
    #   temperatures, the threshold decides about the result, not the model of the cross section.
    ni   = Nuclear.Model(6.)
    grid = Radial.Grid(true)

    stages = [ Plasma.ChargeStage(Configuration("1s^2 2s^1"), Configuration("1s^2 2p^1")),
               Plasma.ChargeStage(Configuration("1s^2"),      Configuration("1s^1 2p^1")),
               Plasma.ChargeStage(Configuration("1s^1"),      Configuration("2p^1"))      ]

    scheme = Plasma.KineticChargeBalanceScheme(Plasma.KineticChargeBalanceScheme();
                 chargeStages=stages, electronTemperatures=[1.0e4],
                 eiiTreatment=Plasma.SemiEmpiricalTreatment(Empirical.Lotz1967()),
                 tbrTreatment=Plasma.SemiEmpiricalTreatment(Empirical.Lotz1967()))

    computation = Plasma.Computation(Plasma.Computation(), scheme=scheme, nuclearModel=ni, grid=grid,
                                     settings=Plasma.Settings(0., 1.0e10, true))
    wc = perform(computation, output=true)
    #
elseif false
    # Last visit:  28-Dec-2026
    #
    # Branch d: ALL FIVE legs at Plasma.SemiEmpiricalTreatment -- the full new rung this session's Empirical.jl/
    #   Plasma.jl hook makes possible for the first time, every leg fed a real mean-field input into its own fitted
    #   formula, with no SCF/CI beyond the cheap mean-field pass Plasma.generateChargeStageMultiplet always performs
    #   once any leg leaves Plasma.EmpiricalTreatment.
    #
    # FINDING: the ground-level population of C^4+ is 6.87e-30, compared with 5.63e-30 in branch c; the difference comes from the
    #   radiative recombination, which is 18 % weaker with the mean-field orbitals. PhotoEmission and ImpactExcitation do not
    #   affect the ground-level balance at this temperature, but they determine the population WITHIN a stage: the excited level of C^3+
    #   has 2.215e-13 in branch c and 5.346e-11 here, i.e. it is 240 times more populated with the mean-field Einstein A.
    ni   = Nuclear.Model(6.)
    grid = Radial.Grid(true)

    stages = [ Plasma.ChargeStage(Configuration("1s^2 2s^1"), Configuration("1s^2 2p^1")),
               Plasma.ChargeStage(Configuration("1s^2"),      Configuration("1s^1 2p^1")),
               Plasma.ChargeStage(Configuration("1s^1"),      Configuration("2p^1"))      ]

    scheme = Plasma.KineticChargeBalanceScheme(Plasma.KineticChargeBalanceScheme();
                 chargeStages=stages, electronTemperatures=[1.0e4],
                 peTreatment =Plasma.SemiEmpiricalTreatment(Empirical.UsingJAC()),
                 ieTreatment =Plasma.SemiEmpiricalTreatment(Empirical.VanRegemorter1962()),
                 eiiTreatment=Plasma.SemiEmpiricalTreatment(Empirical.Lotz1967()),
                 rrTreatment =Plasma.SemiEmpiricalTreatment(Empirical.UsingJAC()),
                 tbrTreatment=Plasma.SemiEmpiricalTreatment(Empirical.Lotz1967()))

    computation = Plasma.Computation(Plasma.Computation(), scheme=scheme, nuclearModel=ni, grid=grid,
                                     settings=Plasma.Settings(0., 1.0e10, true))
    wd = perform(computation, output=true)
    #
elseif true
    # Last visit:  28-Dec-2026
    # Last successful:  28-Dec-2026 ... C^3+ is replaced by C^4+ near 1e5 K, as for an ion of the solar transition region, and C^5+ dominates
    #                  at coronal temperatures of 1e6 K; branch a with tabulated thresholds gives the same balance within 7 % at 1e5 K.
    #
    # Branch e: the SAME all-SemiEmpirical scheme as branch d, now swept over Te = 1e4, 1e5, 3e5, 1e6 K, checked
    #   against ONE well-established, independently cited fact rather than a precise fractional-abundance table --
    #   because a precise table (e.g. CHIANTI, or Arnaud & Rothenflug 1985 itself) is computed WITH DielectronicRecombination,
    #   which this scheme deliberately excludes (cf. the scheme's own docstring), so matching such a table precisely
    #   would not be a fair test of what this scheme actually computes. The cited fact: C^3+/C IV is the standard
    #   solar TRANSITION-REGION diagnostic ion, characteristically modelled at Te ~ 1e5 K (Ne ~ 1e10 cm^-3) -- not at
    #   chromospheric Te ~ 1e4 K -- while C^4+/C V and C^5+/C VI are CORONAL ions, populated only as Te climbs well
    #   above that [J. T. Mariska, "The Solar Transition Region", Cambridge Univ. Press (1992), as cited in
    #   G. Del Zanna & H. E. Mason, Living Rev. Solar Phys. 15, 5 (2018), arXiv:1809.01618, Sect. 3].
    #
    # FINDING -- the ground-level populations agree with this picture (28-Dec-2026):
    #     Te [K]     C^3+ (Li-like)   C^4+ (He-like)   C^5+ (H-like)
    #     1.0e4         1.0000           6.87e-30         1.51e-226
    #     1.0e5         0.0967           0.9033           2.05e-18
    #     3.0e5         3.02e-04         0.9996           1.03e-04
    #     1.0e6         1.56e-06         0.0691           0.9309
    #   C^3+ is replaced by C^4+ near 1e5 K, and C^5+ dominates at 1e6 K. Two approximations limit a quantitative comparison:
    #   (1) without DielectronicRecombination, the recombination is too weak, and C^3+ disappears at too low a temperature;
    #   (2) the chain ends with C^5+, so that this stage also contains what would be C^6+ at 1e6 K, and all lower stages
    #   (C^2+, ...), which matter at 1e4 K, are counted as C^3+.
    ni   = Nuclear.Model(6.)
    grid = Radial.Grid(true)

    stages = [ Plasma.ChargeStage(Configuration("1s^2 2s^1"), Configuration("1s^2 2p^1")),
               Plasma.ChargeStage(Configuration("1s^2"),      Configuration("1s^1 2p^1")),
               Plasma.ChargeStage(Configuration("1s^1"),      Configuration("2p^1"))      ]

    scheme = Plasma.KineticChargeBalanceScheme(Plasma.KineticChargeBalanceScheme();
                 chargeStages=stages, electronTemperatures=[1.0e4, 1.0e5, 3.0e5, 1.0e6],
                 peTreatment =Plasma.SemiEmpiricalTreatment(Empirical.UsingJAC()),
                 ieTreatment =Plasma.SemiEmpiricalTreatment(Empirical.VanRegemorter1962()),
                 eiiTreatment=Plasma.SemiEmpiricalTreatment(Empirical.Lotz1967()),
                 rrTreatment =Plasma.SemiEmpiricalTreatment(Empirical.UsingJAC()),
                 tbrTreatment=Plasma.SemiEmpiricalTreatment(Empirical.Lotz1967()))

    computation = Plasma.Computation(Plasma.Computation(), scheme=scheme, nuclearModel=ni, grid=grid,
                                     settings=Plasma.Settings(0., 1.0e10, true))
    we = perform(computation, output=true)
    #
end
