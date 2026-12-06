# Two-photon emission of initially-unpolarized atoms.
"""
`struct  MultiPhotonTransition.ReducedChannel_2pEmission`  
    ... defines a type for a two-photon emission channel for the emission of photons with well-defined 
        multipolarities.

    + K              ::AngularJ64             ... Rank K of the channel.
    + omega1         ::Float64                ... omega1.
    + omega2         ::Float64                ... omega2.
    + multipole1     ::EmMultipole            ... Multipole M1.
    + multipole2     ::EmMultipole            ... Multipole M2.
    + gauge          ::EmGauge                ... Gauge for dealing with the (coupled) radiation field.
    + Jsym           ::LevelSymmetry          ... Symmetry of the Green function channel used in the summation.
    + amplitude      ::Complex{Float64}       ... reduced two-photon emission amplitude U^(K, 2gamma, emission) (..)
                                                    associated with the given channel.
"""
struct  ReducedChannel_2pEmission
    K                ::AngularJ64 
    omega1           ::Float64
    omega2           ::Float64 
    multipole1       ::EmMultipole
    multipole2       ::EmMultipole
    gauge            ::EmGauge
    Jsym             ::LevelSymmetry
    amplitude        ::Complex{Float64}
end


"""
`struct  MultiPhotonTransition.Sharing_2pEmission`  
    ... defines a type for a 2pEmission sharing to help characterize energy sharing between the two emitted photons.

    + omega1           ::Float64         ... Energy of the emitted photon 1.
    + omega2           ::Float64         ... Energy of the emitted photon 2.
    + weight           ::Float64         ... Gauss-Lengendre weight of this sharing for energy-integrated quantities.
    + differentialRate ::EmProperty      ... differential rate of this energy sharing.
    + channels         ::Array{MultiPhotonTransition.ReducedChannel_2pEmission,1}  
                                            ... List of 2pEmission channels of this sharing.
"""
struct  Sharing_2pEmission
    omega1             ::Float64
    omega2             ::Float64
    weight             ::Float64
    differentialRate   ::EmProperty
    channels           ::Array{MultiPhotonTransition.ReducedChannel_2pEmission,1}
end


"""
`struct  MultiPhotonTransition.Line_2pEmission`  
    ... defines a type for a two-photon absorption line by monochromatic light that may include the definition of channels.

    + initialLevel     ::Level                ... initial-(state) level
    + finalLevel       ::Level                ... final-(state) level
    + totalRate        ::EmProperty           ... Total rate for the two-photon transition. 
    + sharings         ::Array{MultiPhotonTransition.Sharing_2pEmission,1}  
                                                ... List of MultiPhotonTransition.Sharing_2pEmission's of this line.
"""
struct  Line_2pEmission
    initialLevel       ::Level
    finalLevel         ::Level
    totalRate          ::EmProperty
    sharings           ::Array{MultiPhotonTransition.Sharing_2pEmission,1} 
end


function Base.show(io::IO, line::MultiPhotonTransition.Line_2pEmission) 
    println(io, "initialLevel:      $(line.initialLevel)  ")
    println(io, "finalLevel:        $(line.finalLevel)  ")
    println(io, "totalRate:         $(line.totalRate)  ")
    println(io, "sharings:          $(line.sharings)  ")
end


"""
`MultiPhotonTransition.computeAmplitudes_2pEmission(line::MultiPhotonTransition.Line_2pEmission, 
                                                        grid::Radial.Grid, settings::MultiPhotonTransition.Settings)` 
    ... to compute all amplitudes of the given line; a line::MultiPhotonTransition.Line_2pEmission 
        is returned for which the amplitudes are now evaluated.
"""
function  computeAmplitudes_2pEmission(line::MultiPhotonTransition.Line_2pEmission, 
                                        grid::Radial.Grid, settings::MultiPhotonTransition.Settings)
    newSharings = MultiPhotonTransition.Sharing_2pEmission[]
    for sharing in line.sharings
        newChannels = MultiPhotonTransition.ReducedChannel_2pEmission[]
        for ch in sharing.channels
            amplitude = MultiPhotonTransition.computeReducedAmplitudeEmission(ch.K, line.finalLevel, ch.omega2, ch.multipole2, 
                                                            ch.Jsym, ch.omega1, ch.multipole1, line.initialLevel, ch.gauge, grid,
                                                            settings.intermediateStates, settings.selfTolerance)
            push!( newChannels, MultiPhotonTransition.ReducedChannel_2pEmission(ch.K, ch.omega1, ch.omega2, ch.multipole1, ch.multipole2, 
                                                                                    ch.gauge, ch.Jsym, amplitude) )
        end
        push!( newSharings, MultiPhotonTransition.Sharing_2pEmission( sharing.omega1, sharing.omega2, sharing.weight, EmProperty(0.), newChannels) )
    end
    newLine = MultiPhotonTransition.Line_2pEmission( line.initialLevel, line.finalLevel, EmProperty(0.), newSharings)
    return( newLine )
end


"""
`MultiPhotonTransition.computeCoupledAmplitudes_2pEmission(sharing::MultiPhotonTransition.Sharing_2pEmission,
                                                               line::MultiPhotonTransition.Line_2pEmission,
                                                               gauge::EmGauge, settings::MultiPhotonTransition.Settings)`
    ... assembles the STORED reduced amplitudes of one energy sharing into one coupled amplitude per (multipole pair,
        rank K), which is the quantity everything downstream is built from. For each pair (mp1, mp2) and each K it adds
        the two time orderings, each with its own intermediate-symmetry list and the second carrying the exchange phase
        (-1)^(L1+L2-K), and sums COHERENTLY over the intermediate symmetry Jsym inside the modulus. An
        `Array{PhotonPair.Channel,1}` is returned, in the loop order (mp1, mp2, K), each entry carrying its K, its two
        multipoles, the gauge and the coupled amplitude.

        THIS FUNCTION IS THE SINGLE SOURCE FOR BOTH CONSUMERS, and that is deliberate rather than tidy.
        `computeEnergyDiffCs` sums the squared moduli of these amplitudes into the published rate;
        `displayPhotonPairObservables` hands the SAME list to `PhotonPair.computeDensityMatrix`, which adds them
        COHERENTLY over K and over the multipole pairs instead. The two differ only by whether the trace over
        polarization and direction is taken, so they MUST rest on identical amplitudes -- and writing the assembly
        twice is precisely how they would stop doing so. The return type is `PhotonPair.Channel` for the same reason:
        it carries exactly these five things and nothing else, so no conversion step can drift.
"""
function computeCoupledAmplitudes_2pEmission(sharing::MultiPhotonTransition.Sharing_2pEmission,
                                             line::MultiPhotonTransition.Line_2pEmission,
                                             gauge::EmGauge, settings::MultiPhotonTransition.Settings)
    omega1 = sharing.omega1;    omega2 = sharing.omega2;    channels = PhotonPair.Channel[]
    for  mp1 in settings.multipoles
        for  mp2 in settings.multipoles
            symi        = LevelSymmetry(line.initialLevel.J, line.initialLevel.parity);    symf = LevelSymmetry(line.finalLevel.J, line.finalLevel.parity) 
            # THE TWO TIME ORDERINGS NEED DIFFERENT INTERMEDIATE-SYMMETRY LISTS, and ONE list was used for BOTH until 01-Nov-2026.
            # `allowedTotalSymmetries(symf, mpB, mpA, symi)` describes the single path  i -> (mpA) -> nu -> (mpB) -> f:  mpA couples to the
            # INITIAL symmetry and mpB to the FINAL one.  Ordering 1 emits mp1 first, so its intermediates are (symf, mp2, mp1, symi);
            # ordering 2 emits mp2 first, so they are (symf, mp1, mp2, symi).  FOR mp1 == mp2 THE TWO SETS COINCIDE -- which is why every
            # pure-E1E1 result is bit-identical (every MultiPhotonTransition branch in `examples/` is pure E1E1) and why this could not be
            # seen at all until mixed multipoles computed anything (30-Oct-2026).

            # MEASURED, H-like 3d_3/2 -> 1s_1/2 with [E1, M2]:  the pair (E1,M2) admits {3/2-, 5/2-} one way and {1/2-, 3/2-} the other, so
            # the single list summed 5/2- in both orderings, never summed 1/2- in either, and asked the stored channels for 80 combinations
            # that were never generated -- each answered with a warning and a zero, which reads exactly like a selection rule.  That is how
            # the three defects of 30-Oct read too, and it is the same mistake on a third index.

            # AND THE CHECK IS A PROVABLE IDENTITY, not a reference number.  The two emitted photons are identical bosons, so
            #     wk(mp2,mp1)[x]  ==  (-1)^(L1+L2-K) * wk(mp1,mp2)[1-x]
            # at every sharing x, and at x = 1/2 the ratio wk(M2,E1)/wk(E1,M2) must be exactly (-1)^(L1+L2-K).  With one list the identity
            # was violated by 32 % at K = 1 and 11 % at K = 2, and the midpoint ratios came out +3.106/-0.298 in Coulomb and +2.319/-0.560
            # in Babushkin where they must be +1/-1.  Per ordering the identity holds to 0.000e+00 and 6.4e-17, the midpoint ratios are
            # +1.000000000 and -1.000000000 in BOTH gauges independently, and not one channel is reported missing.  The measurement is
            # `tools/probeTwoPhotonMultipoleCoherence.jl`, run C.

            # WHY A SPLIT LOOP AND NOT THE UNION the sibling uses.  `-inc-2p-bichromatic.jl` takes the union of the two lists
            # (`allowedSymmetries_2pAbsorptionBichromatic`), which it must, because it STORES its channels under that union.  Here the
            # generator files each ordered pair under its own list, and ordering 2 looks the pair up with the multipole labels swapped -- so
            # it lands on the COMPLEMENTARY pair's channels, which already carry exactly the symmetries ordering 2 needs.  Splitting the
            # loop is therefore sufficient and adds no channel and no zero-amplitude work.
            #   `-inc-2p-absorption.jl` also uses ONE list, at five sites, and is CONSISTENT in doing so: it builds only ONE ordering --
            # there is no second term and no exchange phase anywhere in that file -- so its list is the right list for the path it forms.
            # What is absent there is the second ordering ITSELF, which for mixed multipoles is a separate question and is not touched here.
            symmetries1 = AngularMomentum.allowedTotalSymmetries(symf, mp2, mp1, symi)
            symmetries2 = AngularMomentum.allowedTotalSymmetries(symf, mp1, mp2, symi)
            Klist       = oplus(line.finalLevel.J, line.initialLevel.J)
            # THE SUM OVER THE INTERMEDIATE SYMMETRY Jsym IS COHERENT, and sits INSIDE the modulus (corrected
            # 03-Sep-2026). It used to be the outer loop, with abs()^2 taken per Jsym and the squares added --
            # the exact mistake the K-sum note below describes, made on the other index.

            # THE TWO INDICES ARE NOT ALIKE. K is the total angular-momentum transfer between the initial and
            # final LEVEL: different K are distinguishable channels for an unpolarized atom and an
            # angle-integrated rate, so their squares add, which is what the note below establishes. Jsym is the
            # symmetry of the VIRTUAL intermediate state -- nothing observes it, it is summed over inside one
            # second-order sum, and np_1/2 and np_3/2 therefore INTERFERE.

            # THE TEST THAT SETTLED IT, and it was not fitted. For H 2s -> 1s the 2E1 operator is spin-independent
            # and orbitally rank 0 (l = 0 -> 0), hence a total scalar, so K = 1 must vanish up to (Z alpha)^2 ~
            # 1e-5. That cancellation runs BETWEEN the J_nu = 1/2 and J_nu = 3/2 intermediates, so squaring them
            # separately makes it impossible. Measured at n_max = 12, central sharing:

            #     K = 1 share of the rate      incoherent Jsym   21.05 %      coherent Jsym   1.2e-11
            #     total, coherent/incoherent   1.4211 in Coulomb AND 1.4211 in Babushkin, identically

            # Eleven digits of cancellation in both gauges independently is not something a wrong grouping
            # produces. The residual 7 % that the 31-Aug-2026 note recorded for K = 1, and left unexplained, was
            # this. NOTE the rate RISES by 1.4211: it does not close the remaining factor ~15 against the exact
            # 8.2206 1/s, and the gauge ratio is untouched because both gauges scale by the same number.
            for  K in Klist
                # THE MODULUS IS TAKEN PER K (corrected 06-Aug-2026). The K-sum used to sit INSIDE abs(), i.e.
                # dcs += |sum_K M_K|^2 instead of sum_K |M_K|^2, and that is wrong twice over.

                # PHYSICALLY: different K are different total angular-momentum transfers between the initial and
                # final level. For an initially unpolarized atom and an angle-integrated rate they are
                # distinguishable channels and cannot interfere; their squares add.

                # AND IT BROKE THE omega1 <-> omega2 SYMMETRY, which is how it was found. Writing the two photon
                # orderings as A_K and B_K with phase p_K, the old expression was sum_K (A_K + p_K B_K); under
                # omega1 <-> omega2 the orderings exchange, giving sum_K (B_K + p_K A_K). Those two agree only if
                # p_K is the SAME for every K. For H 2s -> 1s, J_i = J_f = 1/2 gives Klist = {0,1} and
                # p_K = (-1)^(K+1) = -1, +1 -- so they differ, and the computed spectrum came out asymmetric by
                # 60-90 % even though the two emitted photons are indistinguishable. Per K, p_K = +-1 gives
                # |wk'| = |wk| identically, so taking the modulus first restores the symmetry exactly.

                # THE (mp1, mp2) PAIRS THEMSELVES ADD INCOHERENTLY, for the same reason the K do:  the multipolarity of each photon is a
                # label of the FINAL state, the multipole fields form an orthonormal basis of it, and a polarization-summed,
                # angle-integrated rate is a trace over that basis, in which two different basis states cannot interfere.  Jsym is the
                # opposite kind of index -- nothing observes the virtual intermediate -- which is exactly the distinction the note above
                # draws for K.  So this is NOT the Jsym mistake on another index, which is what challenge S22 suspected.
                # A SECOND ARGUMENT THAT DOES NOT REST ON THE FIRST:  wk already carries BOTH orderings with the exchange phase, i.e. it
                # IS the Bose-symmetric amplitude for ONE final state, so adding wk(mp2,mp1) would symmetrise a second time -- and the
                # measured signature of that is the midpoint identity above, the two pair groups being mirror images rather than
                # independent degrees of freedom.  The 1/2 at `computeProperties_2pEmission` is the matching statistical factor for
                # running ordered pairs over the full sharing interval.
                # MEASURED SIZE OF THE CHOICE on the case named above:  summing the four pairs coherently instead changes the integrated
                # rate by under 1e-6 in either gauge, so here it is academic.  It is NOT academic where a mixed pair is comparable to the
                # pure one, which is the part of S22 that remains open.
                wk = Complex(0.)
                for Jsym in symmetries1
                    wk = wk +
                          MultiPhotonTransition.getReducedAmplitudeEmission(K, line.finalLevel, omega2, mp2, Jsym, omega1, mp1,
                                                                                        line.initialLevel, gauge, line.sharings)
                end
                for Jsym in symmetries2
                    # EXCHANGE PHASE (-1)^(L1+L2-K), not (-1)^(K+J_f+J_i)  -- A1, 07-Aug-2026.
                    # The two emitted photons are identical bosons, so the amplitude must be symmetric
                    # under exchanging them. Exchanging two coupled multipoles carries
                    # (-1)^(L1+L2-K); for E1E1 that is (-1)^K. The previous factor was (-1)^(K+J_f+J_i),
                    # which for J_i = J_f = 1/2 equals -(-1)^K -- an overall sign that SWAPS which K
                    # adds its two orderings and which cancels.
                    # MEASURED CONSEQUENCE: for H 2s -> 1s the 2E1 operator is spin-independent and
                    # orbitally rank 0 (l = 0 -> 0), hence a total scalar, so K = 1 must vanish up to
                    # (Z alpha)^2 ~ 1e-5. With the old phase K = 1 carried 48 % of the rate; with this
                    # one it carries 7 %.
                    wk = wk +
                          (-1.0)^( mp1.L + mp2.L - Basics.twice(K)/2 ) *
                                MultiPhotonTransition.getReducedAmplitudeEmission(K, line.finalLevel, omega1, mp1, Jsym, omega2, mp2,
                                                                                        line.initialLevel, gauge, line.sharings)
                end
                push!( channels, PhotonPair.Channel(K, mp1, mp2, gauge, wk) )
            end
        end
    end

    return( channels )
end


"""
`MultiPhotonTransition.computeEnergyDiffCs(sharing::MultiPhotonTransition.Sharing_2pEmission, line::MultiPhotonTransition.Line_2pEmission, 
                                                gauge::EmGauge, settings::MultiPhotonTransition.Settings)`  
    ... to compute the energy differential cross section for the given line and the energy sharing omega1. A dcs::Float64 is returned.
        The coupled amplitudes come from `computeCoupledAmplitudes_2pEmission`, and the squares of their moduli are added
        in the order that function returns them -- the ranks K and the multipole pairs add INCOHERENTLY here, for the
        reasons set out in that function's own body, and the loop order is kept so that this sum is unchanged to the last
        bit by the amplitudes having been factored out of it.
"""
function computeEnergyDiffCs(sharing::MultiPhotonTransition.Sharing_2pEmission, line::MultiPhotonTransition.Line_2pEmission, 
                                gauge::EmGauge, settings::MultiPhotonTransition.Settings)
    omega1 = sharing.omega1;    omega2 = sharing.omega2;    dcs = 0.
    for  ch in MultiPhotonTransition.computeCoupledAmplitudes_2pEmission(sharing, line, gauge, settings)
        dcs = dcs + abs( ch.amplitude )^2
    end
    # THE PREFACTOR WAS WRONG BY A CONSTANT FACTOR OF 16, FOUND AND FIXED 13-Oct-2026 (challenge S5).

    # Months of measurement (Z-scans, n_max scans, box/mesh convergence, a gauge-ratio trend) had excluded a
    # grid artefact, an off-shell-omega effect and basis incompleteness one at a time, but never checked the
    # prefactor itself against an INDEPENDENT reference formula -- which is what finally settled it. Two
    # hand-algebra-free comparisons, neither resting on a hand-evaluated 6j phase (an earlier same-day attempt
    # that did rest on one was retracted after it turned out to be a sign error in that derivation, not a code
    # defect -- kept in the S5 record as a cautionary example, not repeated here):
    #   * Drake (Phys. Rev. A 34, 2871 (1986), Eqs 17/18/22) gives the H 2s->1s two-photon rate as an explicit
    #     sum over exact hydrogenic np states, with NO 6j symbols (nonrelativistic, single np per n). Summing
    #     Drake's own formula numerically (exact radial integrals via GSL's generalised Laguerre polynomials)
    #     over the SAME bound n=2..20 this module's own intermediate states use gives 10.0466 /s; this module's
    #     own already-measured, dated n_max=20 Babushkin total is 0.62789 /s -- ratio 16.00.
    #   * Independently, `DalgarnoLewis.twoPhotonAmplitude` (the complete, non-truncated chi solve, see
    #     `example-As.jl`) gives 0.514 /s against the exact 8.2206 /s -- ratio also 16.00. `example-As.jl`'s own
    #     header already named this shared prefactor as the leading suspect; this is that check, carried out.
    # This also matches a hypothesis from 31-Aug-2026 (below, kept for the record) that was tried and abandoned
    # as a coincidence because the THEN-current code (pre several fixes since) measured 12.98, not 16; with
    # those fixes in place the match is now exact.

    # THE 31-Aug-2026 HISTORY, KEPT BECAUSE IT IS WHAT LED HERE: a long Z-independence/n_max-dependence
    # argument ruled OUT several wrong explanations in turn (grid, off-shell omega, box size, two measurement
    # artefacts at n_max=12) without ever finding the right one. The one candidate it floated and set aside --
    # matching JAC's one-photon normalisation `A_1 = 8 pi alpha omega/(2J_i+1)|T|^2` to the golden rule and
    # naively squaring it for two photons gives `32 pi`, i.e. a factor 16 above the `2 pi` used below -- was
    # rejected then because the measured gap (12.98) didn't match and because the reduced amplitude's own 6-j
    # coupling was assumed to invalidate the naive squaring. The squaring argument's K=0 reduction turns out
    # not to change the overall scale after all; full reasoning in `[[project_challenges_list]]`, item S5.
    dcs = dcs * 32pi * Defaults.getDefaults("alpha")^2 / (Basics.twice(line.initialLevel.J) + 1) * omega1 * omega2

    return( dcs )
end



"""
`MultiPhotonTransition.computeLines(scheme::TwoPhotonEmissionScheme, finalMultiplet::Multiplet, initialMultiplet::Multiplet,
                                    grid::Radial.Grid, settings::MultiPhotonTransition.Settings; output=true)`
    ... to compute the multiphoton transition amplitudes and all properties as requested by the given settings. A list of 
        lines::Array{MultiPhotonTransition.Line_2pEmission,1} is returned.
"""
function  computeLines(scheme::TwoPhotonEmissionScheme, finalMultiplet::Multiplet, initialMultiplet::Multiplet, 
                        grid::Radial.Grid, settings::MultiPhotonTransition.Settings; output=true)
    println("")
    printstyled("MultiPhotonTransition.computeLines(::TwoPhotonEmissionScheme): The computation of amplitudes starts now ... \n", color=:light_green)
    printstyled("------------------------------------------------------------------------------------------------------- \n", color=:light_green)
    println("")
    # REFUSE a pair request this scheme cannot honour, before anything is computed;  see the function's docstring
    MultiPhotonTransition.checkPhotonPairIsHonoured(scheme, settings)
    lines = MultiPhotonTransition.determineLines_2pEmission(finalMultiplet, initialMultiplet, settings)
    # THE Z GUARD, AND IT IS NOT SUPPRESSIBLE -- measured 15-Oct-2026, priority item 66;  the table and the
    # full measurement are at `MultiPhotonTransition.computeReducedAmplitudeEmission` below.  This route is a
    # SUM OVER A CONFIGURATION-BASED INTERMEDIATE SPECTRUM, and that spectrum cannot be made adequate at high
    # Z:  for H-like Ar17+ 2s -> 1s, where the exact answer is known, the gauge ratio DIVERGES as states are
    # added (1.063 -> 4.009 over n_max 10 -> 100), Babushkin moves AWAY from exact, and two boxes disagree by
    # 2.5x at the same n_max -- while the identical route at Z = 1 reaches 8.22902 against 8.22906 in BOTH
    # gauges.  So this is not a truncation more states would cure, and a high-Z number from here must not be
    # quoted.  The transition ENERGY is the guard's variable rather than Z, because Z is not carried here and
    # the energy is what makes a transition "high Z":  the hydrogenic 2s -> 1s interval is 0.375 Z^2 Ha, so
    # 2 Ha is about Z = 2.3.  Intermediate Z has never been measured with a CONVERGED basis, which is why the
    # warning says "untested" there rather than pretending to a threshold.
    maxEnergy = isempty(lines) ? 0.0 : maximum(l.initialLevel.energy - l.finalLevel.energy  for l in lines)
    if  maxEnergy > 2.0
        @warn("MultiPhotonTransition.computeLines(::TwoPhotonEmissionScheme): the largest transition energy " *
              "is $(round(maxEnergy, digits=3)) Ha, i.e. a hydrogenic equivalent of about Z = " *
              "$(round(sqrt(maxEnergy/0.375), digits=1)).  THIS ROUTE IS MEASURED SOUND AT Z = 1 AND MEASURED " *
              "TO FAIL AT Z = 18, with the gauge ratio diverging as intermediate states are added;  " *
              "intermediate Z has never been tested with a converged basis.  Check the two gauges against " *
              "each other before quoting anything, and for a transition with ONE active electron use " *
              "DalgarnoLewis.twoPhotonAmplitude instead, which is gauge-invariant and box-independent at " *
              "Z = 18.  See the measured table at computeReducedAmplitudeEmission.", maxlog=1)
    end
    # Display all selected lines before the computations start
    if  settings.printBefore    MultiPhotonTransition.displayLines_2pEmission(lines)    end
    # OVERVIEW MODE: rank the intermediate levels and stop before any amplitude is formed
    if  settings.calcOverview
        MultiPhotonTransition.displayIntermediateRanking(stdout, lines, grid, settings)
        println("\n>>> Overview only (calcOverview = true); no amplitude was computed.")
        if  output    return( MultiPhotonTransition.Line_2pEmission[] )
        else          return( nothing )
        end
    end
    # Calculate all amplitudes
    newLines = MultiPhotonTransition.Line_2pEmission[]
    for  line in lines
        newLine = MultiPhotonTransition.computeAmplitudes_2pEmission(line, grid, settings) 
        newLine = MultiPhotonTransition.computeProperties_2pEmission(newLine, grid, settings)
        push!( newLines, newLine)
    end
    # Print all results to screen
    MultiPhotonTransition.displayTotalRates_2pEmission(stdout, newLines, settings)
    MultiPhotonTransition.displayDifferentialRates_2pEmission(stdout, newLines, settings)
    MultiPhotonTransition.displayPhotonPairObservables(stdout, newLines, settings)
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary   MultiPhotonTransition.displayTotalRates_2pEmission(iostream, newLines, settings)
                        MultiPhotonTransition.displayDifferentialRates_2pEmission(iostream, newLines, settings)
                        MultiPhotonTransition.displayPhotonPairObservables(iostream, newLines, settings)            end
    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`MultiPhotonTransition.computeProperties_2pEmission(line::MultiPhotonTransition.Line_2pEmission, 
                                                        grid::Radial.Grid, settings::MultiPhotonTransition.Settings)` 
    ... to compute all properties of the given line; a line::MultiPhotonTransition.Line_2pEmission 
        is returned for which the properties are now evaluated.
"""
function  computeProperties_2pEmission(line::MultiPhotonTransition.Line_2pEmission, 
                                        grid::Radial.Grid, settings::MultiPhotonTransition.Settings)
    newSharings = MultiPhotonTransition.Sharing_2pEmission[];     totalRate = EmProperty(0.)
    for sharing in line.sharings
        diffRate = EmProperty(0.)
        if  Basics.UseCoulomb  in  settings.gauges
                dr_Cou = MultiPhotonTransition.computeEnergyDiffCs(sharing, line, EmGauge("Coulomb"), settings)
        else    dr_Cou = 0.
        end
        if  Basics.UseBabushkin  in  settings.gauges
                dr_Bab = MultiPhotonTransition.computeEnergyDiffCs(sharing, line, EmGauge("Babushkin"), settings)
        else    dr_Bab = 0.
        end
        diffRate = diffRate + EmProperty(dr_Cou, dr_Bab)
        push!( newSharings, MultiPhotonTransition.Sharing_2pEmission( sharing.omega1, sharing.omega2, sharing.weight, diffRate, sharing.channels) )
        totalRate = totalRate + sharing.weight * diffRate
    end
    # THE FACTOR 1/2 IS THE INDISTINGUISHABLE-PHOTON FACTOR, applied here explicitly (08-Aug-2026) and written
    # down rather than left inside a quadrature weight.

    # `computeEnergyDiffCs` already contains BOTH time orderings in its amplitude, so the differential rate at a
    # sharing (omega1, omega2) is the rate density for "one photon at omega1 and its partner at omega2" -- and
    # the sharings run over the FULL interval [0, E], where (omega1, omega2) and (omega2, omega1) are the SAME
    # physical event. Integrating over the full range therefore counts every event twice:

    #     A  =  1/2 Int_0^E domega1 (dA/domega1)  =  Int_0^(E/2) domega1 (dA/domega1)

    # the two being equal because the spectrum is symmetric -- which this module verifies to all printed digits
    # (branch d of example-Dh.jl) and which is exactly the symmetry the exchange-phase bug A1 was found through.

    # TOGETHER WITH THE CORRECTED QUADRATURE WEIGHTS this changes every two-photon emission TOTAL by a factor 4
    # and no differential rate at all. `Basics.determineEnergySharings` used to return weights that were larger
    # by exactly 2 than the quadrature weights of Int_0^E (the 1/2 of the interval map was missing), so the old
    # totalRate was 2 * Int, where the physical answer is (1/2) * Int. The two factors are independent -- one is
    # arithmetic, the other is physics -- and are now separated: the arithmetic lives in Basics, the statistics
    # lives here.

    # CONSEQUENCE FOR THE OPEN CONSTANT, stated so that nobody compares against a stale number: the deficit
    # measured against the exact H 2s -> 1s rate was 6.679 with the old totals, hence 4 * 6.679 = 26.7 with
    # these. THE DISCREPANCY IS THEREFORE LARGER, NOT SMALLER, and no factor has been introduced anywhere to
    # make it look better. The constant remains underived and must be derived, not fitted; see the long note at
    # the prefactor in computeEnergyDiffCs.
    totalRate = 0.5 * totalRate
    # Calculate the totalRate
    newLine = MultiPhotonTransition.Line_2pEmission( line.initialLevel, line.finalLevel, totalRate, newSharings)
    return( newLine )
end


"""
`MultiPhotonTransition.computeReducedAmplitudeEmission(K::AngularJ64, finalLevel::Level, omega2::Float64, multipole2::EmMultipole,
                                            Jsym::LevelSymmetry,
                                            omega1::Float64, multipole1::EmMultipole, initialLevel::Level,
                                            gauge::EmGauge, grid::Radial.Grid,
                                            intermediateStates::Union{Multiplet,Array{AtomicState.GreenChannel,1}},
                                            selfTolerance::Float64=1.0e-8)`  
    ... to compute the reduced amplitude U^{K, 2gamma emission} (K, Jf, omega2, multipole2, Jsym, omega1, multipole1, Ji) by means of the
        given Green function channels. An amplitude::Complex{Float64} is returned.
"""
function computeReducedAmplitudeEmission(K::AngularJ64, finalLevel::Level, omega2::Float64, multipole2::EmMultipole, Jsym::LevelSymmetry, 
                                                                            omega1::Float64, multipole1::EmMultipole, initialLevel::Level,
                                        gauge::EmGauge, grid::Radial.Grid,
                                        intermediateStates::Union{Multiplet,Array{AtomicState.GreenChannel,1}},
                                        selfTolerance::Float64=1.0e-8)
    # **WHY THIS SUM CANNOT REACH AN EXACT RATE, AND WHAT TO USE WHEN YOU NEED ONE -- measured 14-Oct-2026,
    # priority item 66.**  The sum below is over the intermediate LEVELS the caller supplies, and the scale of
    # it is now right: after the prefactor fix of 13-Oct-2026 it agrees with Drake at MATCHED
    # truncation, 10.046 /s against his 10.0466 /s over the same n_max = 20 bound set.  What it cannot do is
    # converge, and the reason is the intermediate SPACE rather than anything here:

    #   * the BOUND series saturates at 10.104 /s against the exact 8.22906 /s for H 2s -> 1s, so adding bound
    #     states does not help -- it has already converged, to the wrong number;
    #   * admitting the box-confined pseudo-continuum moves it the right way and far too slowly:  58
    #     intermediate levels (np to n = 30) give 9.770 /s, still 19 % high, with the two gauges 5.8 : 1 apart,
    #     and the box cannot carry hundreds more (the 13p-30p orbitals already fill it);
    #   * **and RESUMMING this sum would gain nothing.**  Sum_nu |nu><nu| is the identity on the space the
    #     levels span, so solving (H - E_i + omega1) chi = O_1 |i> over the SAME CSF space returns exactly what
    #     the sum returns.  That would buy speed, not accuracy, and it is worth saying because it is the
    #     obvious-looking fix.

    # **AND THERE IS A HARD Z LIMIT ON THIS ROUTE, MEASURED 15-Oct-2026:  IT CONVERGES AT LOW Z AND FAILS AT
    # HIGH Z, FOR A SINGLE ELECTRON.**  H-like Ar17+ 2s -> 1s has the exact answer 8.22906 * 18^6 = 2.7989e8 /s,
    # and this route run with ONE active electron, no correlation and the box at the 12p recommendation gives

    #     n_max     10        30        60        100       | 100 on a 97.1 a.u. box
    #     Cou/Bab   1.063     1.332     2.286     4.009     | 1.476
    #     Bab/exact 0.1462    0.1412    0.1320    0.1266    | 0.1392
    #     Cou/exact 0.1554    0.1881    0.3016    0.5076    | 0.2054

    # The gauge ratio DIVERGES as states are added, Babushkin moves AWAY from the exact value, and the two
    # boxes disagree by 2.5x at the same n_max.  At Z = 1 the identical route reaches 8.22902 against 8.22906 in
    # BOTH gauges.  So this is not a truncation that more states would cure:  **do not quote a high-Z
    # two-photon rate from this route.**
    #   **WHAT TO USE INSTEAD, and it needs no code change:** `DalgarnoLewis.twoPhotonAmplitude`, driven as in
    # `examples/example-As.jl` branch (c) with the grid scaled as 1/Z, gives 2.767763e8 /s at Z = 18 -- 0.98888
    # of the non-relativistic Z^6 value, where (Z*alpha)^2 = 1.7 % accounts for the deficit -- with the two
    # gauges IDENTICAL to every printed digit and the result unchanged to 7 digits when the box is doubled.
    #   This also settles what the He-like 2^1S_0 -> 1^1S_0 failure of `example-Dh.jl` branch (e) was:  a Z
    # effect of THIS ROUTE, not two-electron physics.  The second electron, the `MabEmission` orientation, the
    # many-electron assembly and the box were each excluded by measurement that day.

    # The difference that matters is the SIZE AND KIND of the intermediate space.  `DalgarnoLewis` solves in the
    # B-spline basis of one kappa channel -- 211 states on the grid used above, the whole pseudo-continuum of
    # that channel included -- where a configuration list gave 58 levels, 27 % as many and of the wrong kind.
    # **So for a transition with ONE active electron, use `DalgarnoLewis.twoPhotonAmplitude`**, which reaches
    # 8.229061 /s in BOTH gauges against Amaro et al. 2011's 8.22906 -- see `examples/example-As.jl` branch (c).
    # This function remains the right route for a genuine MANY-electron intermediate spectrum, where no
    # one-electron chi can represent the intermediates;  there it is correct in scale and limited by whatever
    # space the caller provides, which the caller must converge and report.
    U = Complex(0.);    nuLevels = MultiPhotonTransition.intermediateLevels(intermediateStates, Jsym)
    found = length(nuLevels) > 0
    for  nuLevel in nuLevels
        # Skip a resonant intermediate level: the denominator vanishes and the perturbative expression is not
        # defined there. This is the boundary between non-resonant and resonant two-photon decay, and it is
        # guarded rather than hidden -- calcOverview reports the merely-small denominators.
        # MINUS omega1, not plus (corrected 07-Aug-2026). For EMISSION the intermediate state is reached AFTER
        # the first photon has left, so it lies at E_i - omega1; the "+" here was the ABSORPTION denominator,
        # which is correct in the absorption file and wrong in this one.

        # The sign produced SPURIOUS POLES. For H 2s -> 1s, E_2s + omega1 - E_3p = omega1 - 1.889 eV vanishes at
        # omega1 = 1.889 eV, and the np series gives poles accumulating at the limit omega1 = 3.40 eV. The
        # differential spectrum showed exactly that: a spike at 3.225 eV and a MINIMUM at the centre, where the
        # true spectrum is a smooth dome peaked in the middle. With the correct sign the denominator is strictly
        # negative for every bound np and no pole exists.

        # It also explains three things that had been puzzling for days: why ADDING intermediate states made the
        # result worse (more spurious poles, accumulating toward the series limit), why the gauge ratio was
        # Z-INDEPENDENT in the Z-scan (a structural error, not a relativistic one), and why the total sat ~6 %
        # above 8.2206 with a stubborn factor-1.7 gauge split.
        denom = initialLevel.energy - omega1 - nuLevel.energy
        if  abs(denom) < selfTolerance    continue    end
        U = U + PhotoEmission.amplitude(Emission(), multipole2, gauge, omega2, finalLevel, nuLevel, grid,
                                        display=false, printout=false) *
                PhotoEmission.amplitude(Emission(), multipole1, gauge, omega1, nuLevel, initialLevel, grid,
                                        display=false, printout=false) / denom
    end 
    
    if    found
        wx = AngularMomentum.Wigner_6j(initialLevel.J, finalLevel.J, K, AngularJ64(multipole2.L), AngularJ64(multipole1.L), Jsym.J)
        U  = U * wx
    else  @warn("No intermediate level of symmetry $Jsym for U^{K, 2gamma emission}; " *
                "the intermediate basis does not span this symmetry.")
    end 
    
    return( U )
end


"""
`MultiPhotonTransition.getReducedAmplitudeEmission(K::AngularJ64, finalLevel::Level, 
                                                        omega2::Float64, multipole2::EmMultipole, Jsym::LevelSymmetry, 
                                                        omega1::Float64, multipole1::EmMultipole, initialLevel::Level, 
                                        gauge::EmGauge, sharings::Array{MultiPhotonTransition.Sharing_2pEmission,1})`  
    ... to get/return the reduced amplitude U^{K, 2gamma emission} (K, Jf, omega2, multipole2, Jsym, omega1, multipole1, Ji) 
        from the calculated list of channels. An amplitude::Complex{Float64} is returned.
"""
function getReducedAmplitudeEmission(K::AngularJ64, finalLevel::Level, omega2::Float64, multipole2::EmMultipole, Jsym::LevelSymmetry, 
                                                                        omega1::Float64, multipole1::EmMultipole, initialLevel::Level, 
                                                        gauge::EmGauge, sharings::Array{MultiPhotonTransition.Sharing_2pEmission,1})
    U = Complex(0.);    found = false
    for sharing in sharings
        for channel in sharing.channels
            # omega1 == channel.omega1  &&  omega2 == channel.omega2  &&  
            if  K == channel.K         &&  abs(omega1 - channel.omega1) < 1.e-10  &&   abs(omega2 - channel.omega2) < 1.e-10 && 
                Jsym == channel.Jsym   &&  multipole1 == channel.multipole1  &&  multipole2 == channel.multipole2            && 
                gauge == channel.gauge
                U = channel.amplitude;    found = true;     break
            end
        end
    end 
    
    if  !found
        @warn("No stored U^{K, 2gamma emission} for ($gauge, K = $K, $omega2, $multipole2, Jsym = $Jsym, " *
              "$omega1, $multipole1); returning zero.")
    end 
    
    return( U )
end


"""
`MultiPhotonTransition.determineLines_2pEmission(finalMultiplet::Multiplet, initialMultiplet::Multiplet, 
                                                    settings::MultiPhotonTransition.Settings)`
    ... to determine a list of MultiPhotonTransition.Line_2pEmission's for transitions between the levels from the given 
        initial- and final-state multiplets and by taking into account the particular selections and settings for this computation; 
        an Array{MultiPhotonTransition.Line_2pEmission,1} is returned. Apart from the level specification, all physical 
        properties are set to zero during this initialization process.  
"""
function  determineLines_2pEmission(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::MultiPhotonTransition.Settings)
    lines = MultiPhotonTransition.Line_2pEmission[]
    for  iLevel  in  initialMultiplet.levels
        for  fLevel  in  finalMultiplet.levels
            if  Basics.selectLevelPair(iLevel, fLevel, settings.lineSelection)
                energy   = iLevel.energy - fLevel.energy
                sharings = MultiPhotonTransition.determineSharingsAndChannels(fLevel, iLevel, energy, settings) 
                push!( lines, MultiPhotonTransition.Line_2pEmission(iLevel, fLevel, EmProperty(0., 0.,), sharings) )
            end
        end
    end
    return( lines )
end


"""
`MultiPhotonTransition.determineSharingsAndChannels(finalLevel::Level, initialLevel::Level, energy::Float64,
                                            settings::MultiPhotonTransition.Settings)`
    ... to determine a list of MultiPhotonTransition 2pEmission Sharing's and Channel's for a transitions from the initial to 
        final level and by taking into account the particular settings of for this computation; 
        an Array{MultiPhotonTransition.Sharing_2pEmission,1} is returned.
"""
function determineSharingsAndChannels(finalLevel::Level, initialLevel::Level, energy::Float64, settings::MultiPhotonTransition.Settings)
    sharings = MultiPhotonTransition.Sharing_2pEmission[];    eSharings = Basics.determineEnergySharings(energy, settings.scheme.noSharings) 
    for  es in eSharings
        omega1    = es[1];    omega2 = es[2];    weight = es[3] 
        channels  = MultiPhotonTransition.ReducedChannel_2pEmission[];   
        symi      = LevelSymmetry(initialLevel.J, initialLevel.parity);    symf = LevelSymmetry(finalLevel.J, finalLevel.parity) 
        for  mp1 in settings.multipoles
            for  mp2 in settings.multipoles
                symmetries  = AngularMomentum.allowedTotalSymmetries(symf, mp2, mp1, symi)
                Klist       = oplus(symf.J, symi.J)
                for  symx in symmetries
                    for  gauge in settings.gauges
                        # THE GAUGE IS A PROPERTY OF AN ELECTRIC MULTIPOLE, NOT OF THE PAIR -- corrected 29-Oct-2026.  Until
                        # then a pair was filed under `Magnetic` when BOTH multipoles were magnetic and under the requested
                        # electric gauge otherwise, and in THIS file that cost three separate things.  A pure-magnetic pair
                        # was stored under a key that is never looked up:  `getReducedAmplitudeEmission` compares the gauge
                        # strictly, its one-line `Magnetic` fallback having been commented out rather than finished, so the
                        # channel was built, filled, and then reported missing with a warning and a zero.  The same pair was
                        # stored once per requested gauge, i.e. twice over.  And a MIXED pair was filed under an electric
                        # gauge and then evaluated with the ELECTRIC formula at BOTH ends, so its magnetic factor was
                        # silently the electric one of the same rank and vanished by the wrong parity rule.
                        # Each pair is now filed under the gauge that was actually asked for, and the one-photon factors take
                        # their form from their OWN multipole inside `InteractionStrength.MabEmission`, so a pure-magnetic pair
                        # carries the same number in both gauges exactly as it does in `module-PhotoEmission.jl`.  Pure-E1E1
                        # results are bit-identical, which is what the whole of `examples/example-Dh.jl` rests on.
                        gaugex = EmGauge(string(gauge))
                        for K in Klist  push!(channels, ReducedChannel_2pEmission(K, omega1, omega2, mp1, mp2, gaugex, symx, 0.) )    end
                    end
                end
            end
        end
        push!(sharings, MultiPhotonTransition.Sharing_2pEmission(omega1, omega2, weight, EmProperty(0., 0.), channels) )
    end
    return( sharings )  
end


"""
`MultiPhotonTransition.displayDifferentialRates_2pEmission(stream::IO, lines::Array{MultiPhotonTransition.Line_2pEmission,1}, 
                                                                settings::MultiPhotonTransition.Settings)`  
    ... to display all differential rates, etc. of the selected lines. A neat table is printed but nothing is returned otherwise.
"""
function  displayDifferentialRates_2pEmission(stream::IO, lines::Array{MultiPhotonTransition.Line_2pEmission,1}, 
                                                settings::MultiPhotonTransition.Settings)
    # First, print lines and sharings
    nx = 130
    println(stream, " ")
    println(stream, "  Energy-differential rates of selected two-photon emission lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.flushleft(38, "Energies (all in " * TableStrings.inUnits("energy") * ")"; na=4);              
    sb = sb * TableStrings.flushleft(38, "  i -- f          omega1        omega2"; na=4)
    sa = sa * TableStrings.center(14, "Weight"; na=0);                            sb = sb * TableStrings.hBlank(14)
    sa = sa * TableStrings.center(34, "Cou -- diff. rate -- Bab"; na=3)      
    sb = sb * TableStrings.center(34, TableStrings.inUnits("rate") * "        " * 
                                        TableStrings.inUnits("rate"); na=3)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 
    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        energy = line.finalLevel.energy - line.initialLevel.energy
        sa = sa * @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", energy)) * "    "
        for  (is, sharing)  in  enumerate(line.sharings)
            if  is == 1     sb = sa     else    sb = TableStrings.hBlank( length(sa) )    end
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.omega1))                   * "    "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.omega2))                   * "    "
            sb = sb * @sprintf("%.4e",                                              sharing.weight)                    * "       "
            sb = sb * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", sharing.differentialRate.Coulomb))   * "   "
            sb = sb * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", sharing.differentialRate.Babushkin)) * "   "
            println(stream,  sb )
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))
    return( nothing )
end


"""
`MultiPhotonTransition.displayLines_2pEmission(lines::Array{MultiPhotonTransition.Line_2pEmission,1})`  
    ... to display a list of lines, sharings & (reduced) channels that have been selected due to the prior settings. 
        A neat table of all selected transitions and energies is printed but nothing is returned otherwise.
"""
function  displayLines_2pEmission(lines::Array{MultiPhotonTransition.Line_2pEmission,1})
    nx = 157
    println(" ")
    println("  Selected two-photon emission lines with given photon splitting:")
    println(" ")
    println("  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.flushleft(34, "Energies (all in " * TableStrings.inUnits("energy") *")"; na=5);              
    sb = sb * TableStrings.flushleft(34, "  i -- f      omega1      omega2  "; na=5)
    sa = sa * TableStrings.flushleft(77, "List of multipoles, gauges & intermediate level symmetries"; na=4)  
    sb = sb * TableStrings.flushleft(77, "(K-rank, multipole_1, Jsym, multipole_2, gauge)           "; na=4)
    println(sa);    println(sb);    println("  ", TableStrings.hLine(nx)) 
    for  line in lines
        sa  = "";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", energy)) * "  "
        for  sharing  in  line.sharings
            sb =      @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.omega1))   * "  "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.omega2))   * "     "
            mpGaugeList = Tuple{AngularJ64, Basics.EmMultipole, LevelSymmetry, Basics.EmMultipole, Basics.EmGauge}[]
            for  channel in  sharing.channels
                push!( mpGaugeList, (channel.K, channel.multipole1, channel.Jsym, channel.multipole2, channel.gauge) )
            end
            wa = TableStrings.twoPhotonGaugeTupels(75, mpGaugeList)
            sc = sa * sb * wa[1];    println( sc )  
            for  i = 2:length(wa)
                sc = TableStrings.hBlank( length(sa*sb) ) * wa[i];    println( sc )
            end
        end
    end
    println("  ", TableStrings.hLine(nx))
    return( nothing )
end


"""
`MultiPhotonTransition.displayPhotonPairObservables(stream::IO, lines::Array{MultiPhotonTransition.Line_2pEmission,1},
                                                        settings::MultiPhotonTransition.Settings)`
    ... forms and displays the joint polarization state of the two emitted photons, for every selected line, every
        energy sharing and every detection geometry named in `settings.photonPair`. The amplitudes are taken from
        `computeCoupledAmplitudes_2pEmission`, i.e. from the very same list whose squared moduli make the published
        rate, and are handed to `PhotonPair.computeDensityMatrix`, which adds them COHERENTLY over the rank K and over
        the multipole pairs. Which columns appear is governed by the `calc...` flags, and `printMatrix` additionally
        prints each 4 x 4 matrix in full. A neat table is printed but nothing is returned otherwise.

        WHAT A READER SHOULD NOT CONCLUDE FROM IT. Purity and the helicity correlation come out of the density matrix
        directly and are as good as the amplitudes. The concurrence of a NEARLY PURE pair carries about 1e-08 of
        absolute noise whatever the amplitudes, because the Wootters formula subtracts square roots of eigenvalues
        that are themselves near zero -- so two gauges agreeing to 1e-17 can differ in the eighth decimal, and that is
        the formula's conditioning rather than a gauge effect. And the whole construction is a POLARIZATION statement
        only: it inherits every limitation of the amplitudes beneath it, the Z guard at `computeLines` included.
"""
function  displayPhotonPairObservables(stream::IO, lines::Array{MultiPhotonTransition.Line_2pEmission,1},
                                        settings::MultiPhotonTransition.Settings)
    pp = settings.photonPair
    if  isempty(pp.geometries)    return( nothing )    end
    nx = 86
    if  pp.calcConcurrence    nx = nx + 26    end
    if  pp.calcBellCHSH       nx = nx + 13    end
    println(stream, " ")
    println(stream, "  Joint polarization state of the two emitted photons -- the ranks K and the multipole pairs")
    println(stream, "  added COHERENTLY;  photon energies in " * TableStrings.inUnits("energy") * ", angles in degrees:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  " * TableStrings.center(18, "i-level-f"; na=0) * TableStrings.center(18, "i--J^P--f"; na=1)
    sa = sa * "  omega1      omega2     th1    th2   Gauge         Purity      <l1 l2>"
    if  pp.calcConcurrence    sa = sa * "   Concurrence    Fidelity"    end
    if  pp.calcBellCHSH       sa = sa * "      CHSH S"                  end
    println(stream, sa)
    println(stream, "  ", TableStrings.hLine(nx))
    for  line in lines
        isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa   = "  " * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=0) *
                      TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=1)
        nrow = 0
        for  sharing in line.sharings
            # ONE channel list per sharing, built exactly as the rate builds it and carrying every requested gauge
            channels = PhotonPair.Channel[]
            for  ug in settings.gauges
                append!( channels, MultiPhotonTransition.computeCoupledAmplitudes_2pEmission(sharing, line,
                                                                              EmGauge(string(ug)), settings) )
            end
            for  geometry in pp.geometries
                dm  = PhotonPair.computeDensityMatrix(channels, line.initialLevel.J, line.finalLevel.J, geometry)
                obs = PhotonPair.computeObservables(dm)
                for  ug in settings.gauges
                    isCoulomb = ( EmGauge(string(ug)) == Basics.Coulomb )
                    pick(wp::EmProperty) = isCoulomb ? wp.Coulomb : wp.Babushkin
                    sb   = nrow == 0 ? sa : TableStrings.hBlank( length(sa) );    nrow = nrow + 1
                    sb   = sb * @sprintf("%.3e", Defaults.convertUnits("energy: from atomic", sharing.omega1)) * "  "
                    sb   = sb * @sprintf("%.3e", Defaults.convertUnits("energy: from atomic", sharing.omega2)) * "  "
                    sb   = sb * @sprintf("%5.1f", geometry.theta1 * 180. / pi)                                 * "  "
                    sb   = sb * @sprintf("%5.1f", geometry.theta2 * 180. / pi)                                 * "   "
                    sb   = sb * TableStrings.flushleft(11, isCoulomb ? "Coulomb" : "Babushkin"; na=0)
                    sb   = sb * @sprintf("%11.6f", pick(obs.purity))                                           * "  "
                    sb   = sb * @sprintf("%11.6f", pick(obs.correlation))
                    if  pp.calcConcurrence
                        sb = sb * @sprintf("%13.6f", pick(obs.concurrence)) * @sprintf("%13.6f", pick(obs.fidelity))
                    end
                    if  pp.calcBellCHSH    sb = sb * @sprintf("%13.6f", pick(obs.bellCHSH))    end
                    println(stream, sb)
                    if  pp.calcStokes
                        # ONE gauge per row, the row's own:  EmStokes carries both, and printing both here would
                        # repeat the Babushkin numbers on the Coulomb row and read as a disagreement
                        for  (ip, st) in ((1, obs.stokes1), (2, obs.stokes2))
                            sc = @sprintf("  photon %d:  P1 = %10.6f   P2 = %10.6f   P3 = %10.6f",
                                          ip, pick(st.P1), pick(st.P2), pick(st.P3))
                            println(stream, TableStrings.hBlank(length(sa)) * sc)
                        end
                    end
                end
                if  pp.printMatrix    println(stream, " ");    println(stream, dm);    println(stream, " ")    end
            end
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`MultiPhotonTransition.displayTotalRates_2pEmission(stream::IO, lines::Array{MultiPhotonTransition.Line_2pEmission,1}, 
                                                        settings::MultiPhotonTransition.Settings)`  
    ... to display all total rates, etc. of the selected lines. A neat table is printed but nothing is returned otherwise.
"""
function  displayTotalRates_2pEmission(stream::IO, lines::Array{MultiPhotonTransition.Line_2pEmission,1}, settings::MultiPhotonTransition.Settings)
    # First, print lines and sharings
    nx = 88
    println(stream, " ")
    println(stream, "  Total rates of selected two-photon emission lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=2);                         sb = sb * TableStrings.hBlank(21)
    sa = sa * TableStrings.center(12, "i--Energy--f"; na=3)               
    sb = sb * TableStrings.center(12,TableStrings.inUnits("energy"); na=3)
    sa = sa * TableStrings.center(30, "Cou --   total rate   -- Bab"; na=4)      
    sb = sb * TableStrings.center(30, TableStrings.inUnits("rate") * "          " * 
                                        TableStrings.inUnits("rate"); na=3)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 
    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", energy))                 * "      "
        sb = sa * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", line.totalRate.Coulomb))   * "     "
        sb = sb * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", line.totalRate.Babushkin)) * "   "
        println(stream,  sb )
    end
    println(stream, "  ", TableStrings.hLine(nx))
    return( nothing )
end


"""
`MultiPhotonTransition.displayIntermediateRanking(stream::IO, lines::Array{MultiPhotonTransition.Line_2pEmission,1},
                            grid::Radial.Grid, settings::MultiPhotonTransition.Settings; nShow::Int64=15)`
    ... to rank, for every selected line, the intermediate levels |nu> by their contribution to the second-order
        sum, and to print them together with their energy denominators; nothing is returned.

        THIS IS WHAT calcOverview EXISTS FOR. The intermediate sum is both the expensive part of a two-photon
        calculation and the delicate one, and three questions about it cannot be answered from a configuration
        list -- only from the numbers:

          * WHICH intermediate levels actually carry the transition. Usually a handful dominate and the rest are
            noise, so `intermediateStates` can be chosen from evidence instead of guessed.
          * WHETHER any denominator is near-resonant. A small (E_i + omega1 - E_nu) makes one term dominate and
            puts the whole non-resonant perturbative treatment in doubt; that is the physical boundary between
            non-resonant and resonant two-photon decay. `selfTolerance` removes the exactly singular term, but a
            merely SMALL denominator is far more dangerous, because it produces a large finite number that looks
            like a result.
          * WHETHER the basis is big enough. If the largest contributions sit on the highest levels included,
            the sum is truncated too early and the answer is not converged, however smooth it looks.

        Only the first sharing of each line is scanned: the ranking is a diagnostic of the intermediate basis,
        which barely changes across sharings, and scanning all of them would defeat the purpose of a cheap pass.
"""
function  displayIntermediateRanking(stream::IO, lines::Array{MultiPhotonTransition.Line_2pEmission,1},
                                     grid::Radial.Grid, settings::MultiPhotonTransition.Settings; nShow::Int64=15)
    for  line in lines
        if  length(line.sharings) == 0    continue    end
        sharing = line.sharings[1];    omega1 = sharing.omega1;    omega2 = sharing.omega2
        nx = 124
        println(stream, " ")
        println(stream, "  Intermediate levels ranked by their contribution, for the line  " *
                "$(line.initialLevel.index) - $(line.finalLevel.index)  at the first sharing " *
                "(omega1 = $(round(Defaults.convertUnits("energy: from atomic", omega1), sigdigits=6)) " *
                TableStrings.inUnits("energy") * "):")
        println(stream, " ")
        println(stream, "  ", TableStrings.hLine(nx))
        println(stream, "     contribution     nu   J^P (nu)     E_i - omega1 - E_nu " *
                TableStrings.inUnits("energy") * "      multipoles      Jsym")
        println(stream, "  ", TableStrings.hLine(nx))
        entries = NamedTuple{(:c,:idx,:jsym,:dE,:mps,:sym),Tuple{Float64,Int64,String,Float64,String,String}}[]
        # DEDUPLICATE OVER K (07-Aug-2026): sharing.channels carries one entry per K value, but the quantity
        # ranked here -- <f|O|nu><nu|O|i>/denominator -- does not depend on K at all, so every intermediate
        # level was being listed once per K. For J_i = J_f = 1/2 that meant each line printed twice, which
        # reads as though two distinct channels contributed where there is only one.
        seen = Set{Tuple{Int64,String,String,EmGauge}}()
        for  ch in sharing.channels
            nuLevels = MultiPhotonTransition.intermediateLevels(settings.intermediateStates, ch.Jsym)
            for  nuLevel in nuLevels
                key = (nuLevel.index, "$(ch.multipole1),$(ch.multipole2)", string(ch.Jsym), ch.gauge)
                if  key in seen    continue    end
                push!(seen, key)
                denom = line.initialLevel.energy - omega1 - nuLevel.energy   # emission: see computeReducedAmplitudeEmission
                if  abs(denom) < settings.selfTolerance    continue    end
                wa = PhotoEmission.amplitude(Emission(), ch.multipole2, ch.gauge, omega2, line.finalLevel, nuLevel,
                                             grid, display=false, printout=false) *
                     PhotoEmission.amplitude(Emission(), ch.multipole1, ch.gauge, omega1, nuLevel,
                                             line.initialLevel, grid, display=false, printout=false) / denom
                push!(entries, (c = abs(wa), idx = nuLevel.index,
                                jsym = string(LevelSymmetry(nuLevel.J, nuLevel.parity)),
                                dE = Defaults.convertUnits("energy: from atomic", denom),
                                mps = "$(ch.multipole1),$(ch.multipole2)", sym = string(ch.Jsym)))
            end
        end
        sort!(entries, by = e -> -e.c)
        if  length(entries) == 0
            println(stream, "     -- none: the intermediate basis spans none of the required symmetries, so " *
                    "every amplitude would be zero.")
        end
        for  (n, e) in enumerate(entries)
            if  n > nShow
                println(stream, "     ... and $(length(entries)-nShow) further contributions, all smaller.")
                break
            end
            println(stream, "     " * @sprintf("%.6e", e.c) * "   " * TableStrings.center(6, string(e.idx); na=1) *
                    TableStrings.center(10, e.jsym; na=2) * @sprintf("%+14.6e", e.dE) * "        " *
                    TableStrings.center(10, e.mps; na=2) * TableStrings.center(10, e.sym; na=1))
        end
        println(stream, "  ", TableStrings.hLine(nx))
        println(stream, ">>> The rate scales as the SQUARE of the summed amplitude; a near-resonant denominator " *
                "makes one term dominate\n>>> and puts the non-resonant treatment itself in doubt.")
    end
    return( nothing )
end
