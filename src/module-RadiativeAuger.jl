
"""
`module  JAC.RadiativeAuger`  
... a submodel of JAC that contains all methods for computing radiative Auger and autoionization amplitudes and rates.

    In the radiative Auger effect an inner-shell vacancy is filled while ONE photon and ONE electron share the transition energy
    continuously, `omega + epsilon = E_i - E_f`. The final state carries the same two outer-shell holes as a normal Auger decay,
    so the photon band ends at the energy of the corresponding Auger ELECTRON and lies below the diagram X-ray line, with a
    typical intensity of 1e-3 .. 1e-2 of it. The amplitude is second order and is formed over a Green expansion.

    STATUS, 15-Dec-2026: THE PARKING IS LIFTED BY THE MAINTAINER, and the module computes for the first time. It may be used,
    with the one reservation in the closing paragraph. What was wrong until this date is worth stating, because it was not a
    missing feature: the channel and energy-sharing machinery was complete and `computeAmplitudesProperties` was a STUB that
    returned a hard-coded `phase = 1.3`, an `amplitude = 1.0im` and an `EmProperty(-1., -1.)`, while `computeLines` handed the
    UNEVALUATED line list to all four of its display calls -- so every rate this module printed was the `EmProperty(0., 0.)`
    written at initialization, whatever had been computed. Three further faults made it unreachable or wrong on its face:
    `Settings` was a bare struct rather than `<: AbstractProcessSettings`, so `Basics.perform` could not dispatch on it at all;
    `displayDifferentialRates` formed the transition energy as final minus initial where every sibling method forms it the
    other way, so the two printed tables carried opposite signs for one line; and the nuclear model never reached the module,
    so no continuum orbital could be generated.

    WHAT IS NOW KNOWN, measured on 1s-photoionized neon (`examples/example-Dk.jl`): the K-LL band's upper edge comes out at
    8.1069e+02 eV, which is the K-LL Auger electron energy and correctly below the Ne K-alpha line at 848.6 eV; the
    differential rate rises four orders of magnitude across the band and piles up at that edge, which is the shape the process
    must have; and `testModule_RadiativeAuger` holds four exact invariants of the computation -- energy conservation per
    sharing, the printed total against the Gauss-Legendre sum of the printed differential rates, finite positive rates in both
    gauges, and the band lying below the diagram line.

    AND WHAT IS NOT: THE ABSOLUTE SCALE, AND THE COULOMB COLUMN IS WORSE THAN UNCONVERGED. Branch (d) of the example file
    forms the yield relative to the parent diagram line, which is the quantity experiment reports, and it localises the fault:
    the Ne K-alpha rate comes out at 1.72880e-04 a.u., a radiative width of 4.7e-03 eV against the 4.5e-03 eV implied by the
    measured K fluorescence yield, with the two gauges 3.7 % apart -- so the one-photon operator and the gauge machinery are
    SOUND, and whatever is wrong is wrong in the SECOND-ORDER SUM. There the Babushkin yield of 2.6 % is the right order
    (measured light-element yields 1e-3 .. 1e-2; krypton K-MM 0.77 % of Kalpha_1,3; argon K-MM 4 % of Kbeta_1,3) while the
    COULOMB yield of 55 % IS UNPHYSICAL, since a satellite cannot carry half of its parent line. THAT IS NOW UNDERSTOOD --
    see the closing paragraphs, dated 16-Dec-2026 -- and the Coulomb column is no longer printed.

    THE SHARING QUADRATURE, WHICH THIS BLOCK CALLED UNCONVERGED ON THE MORNING OF 15-Dec-2026, IS CONVERGED SINCE THAT
    AFTERNOON, and the sentence calling the yield a LOWER BOUND is WITHDRAWN. What it rested on -- "6 to 10 sharings moved
    the band by 25 %" -- was true and had two causes rather than one, which is why fixing only the mesh would not have been
    enough: about 15 % of it was the plain quadrature missing the photon-rich edge where this process keeps almost all of
    its strength, and the rest was an asymptotic-sine normalization inflating the slowest-electron node as that node crept
    toward threshold. So `gradingPower` (above) and the Coulomb-function normalization had to arrive together. The evidence
    that it is now settled is two INDEPENDENT rules agreeing rather than one rule repeating itself: the plain rule at 24
    sharings gives 4.550138e-06 a.u. and the graded rule at 16 gives 4.550136e-06, from differently placed nodes and
    differently weighted sums, while ten graded sharings reach that to 7e-5. The full table is in branch (d) of the example.

    AND CONVERGED IS NOT CORRECT -- the distinction matters more here than anywhere else in this module. The sum is now
    being FORMED properly; the gauge ratio of about 20 is untouched by any of it, the absolute scale remains unvalidated,
    and the fault stays where it was localised, in the second-order sum. DO NOT READ THE ACTIVITY OF 15-Dec-2026 AS
    VALIDATION: the four invariants of the test all hold for an amplitude wrong by any constant factor, two quadrature
    rules agreeing says only that they integrate the same function, and no `Last successful` date in
    `examples/example-Dk.jl` was earned or written.

    THE GAUGE RATIO IS EXPLAINED, 16-Dec-2026, AND IT IS A DEFECT OF THIS MODULE AND NOT A LIMIT OF THE APPROXIMATION:
    THE SECOND TIME ORDERING IS IDENTICALLY ZERO AND ALWAYS HAS BEEN. `RadiativeAuger.amplitude` summed the electron-first
    term over the Green levels carrying the symmetry of the INITIAL level, and every one of its photon factors
    `<(f, epsilon kappa) || O^(gamma,L) || n>` came back exactly 0.0 -- measured over all 11 such levels, in both gauges and
    at every sharing. The reason holds for every line this module can ever compute and owes nothing to neon or to the size
    of the expansion: a level `n` of the initial ion still carries the inner-shell VACANCY, the final state has it FILLED
    and an electron in the CONTINUUM, so the two differ by TWO electron jumps where a one-particle operator moves one. The
    electron factor of that same term was wrong as well and the zero concealed it: `AutoIonization.amplitude` was handed a
    BOUND level in the slot that must hold an ion plus a free electron, and returned an ordinary bound-bound two-body matrix
    element of 1.2 to 3.0 a.u., orders above every amplitude in the live term. BOTH HALVES WERE WRONG AND THEIR PRODUCT WAS
    ZERO, which is why only one of the two errors was ever visible.

    AND THE MISSING TERM IS PRECISELY WHAT THE GAUGE RATIO MEASURES, which is what makes that ratio the right test of the
    repair rather than a nuisance. The two orderings sit off the energy shell by `(E_i - E_n)` and `(E_n - E_t)`, which SUM
    TO `omega`, so each is built to cancel the other's error. Measured off-shell on the Ne K-alpha pair,
    `|A_Coulomb / A_Babushkin| = 0.982 * (E_i - E_f) / omega` to four digits across a hundredfold range of `omega`: the
    length form is strictly proportional to the photon energy it is given, the velocity form changes by one part in a
    thousand while that energy changes a hundredfold, and at the physical energy the two agree to 1.8 % -- which squares to
    the 3.7 % already seen in the K-alpha rate. With one ordering dead nothing cancels, so the velocity form keeps the whole
    mismatch, about `((E_i - E_f) / omega)^2` at the top of the band, and that is the 20.

    SO THE COULOMB COLUMN IS NO LONGER DISPLAYED, while both components are still COMPUTED AND STORED in every
    `sharing.differentialRate` and `line.totalRate`. That is deliberate rather than a half measure: gauge agreement is the
    one test of this amplitude that needs no external reference, so `line.totalRate.Coulomb` is the diagnostic that will
    show whether a correct electron-first term has been built. THE DISABLED TERM IS NOT TO BE PATCHED AT ITS CALL SITE. It
    needs a Green expansion over the FINAL ion -- one electron fewer than the one `examples/example-Dk.jl` branch (a) builds
    -- with the emitted electron coupled in as a spectator and recoupled, which touches the `Settings` struct and the
    example, and is NOT to be started without asking.

    ONE CONSEQUENCE LEFT STANDING ON PURPOSE: the example file and `TestFrames.testModule_RadiativeAuger` both ask the Green
    expansion for BOTH J = 1/2 parities, because the dead ordering was believed to need the initial level's symmetry. Only
    the scattering state's symmetry is read, so the second parity is built and never used -- wasted time, no wrong number.
    It stays, because the correct second ordering will need it.
"""
module RadiativeAuger

using Printf, ..AngularMomentum, ..AtomicState, ..AutoIonization, ..Basics, ..Bsplines, ..Continuum, ..Defaults, 
                ..ManyElectron, ..Nuclear, ..Radial, ..PhotoEmission, ..TableStrings

"""
`struct  RadiativeAuger.Settings  <:  AbstractProcessSettings`  
    ... defines a type for the settings in estimating radiative-Auger and autoionization rates.

    + multipoles              ::Array{EmMultipole}      ... Specifies the multipoles of the radiation field that are to be included.
    + gauges                  ::Array{UseGauge}         ... Specifies the gauges to be included into the computations.
    + green                   ::Array{GreenChannel,1}   ... Precalculated and user-specified Green function of the ion.
    + NoEnergySharings        ::Int64                   ... Number of energy sharings that are used in the computations for each line.
    + gradingPower            ::Float64                 ... Grading of the energy-sharing quadrature toward the photon-rich end of the
                                                            band, where this process puts almost all of its strength; 1.0 is the plain
                                                            Gauss-Legendre rule and 2.0 the default. See the note below the struct.
    + maxKappa                ::Int64                   ... Maximum kappa value of partial waves to be included.
    + printBefore             ::Bool                    ... True, if all energies and lines are printed before their evaluation.
    + operator                ::AbstractEeInteraction   ... Auger operator that is to be used for evaluating the Auger amplitudes: 
                                                            allowed values are: CoulombInteraction(), BreitInteraction(), ...
    + lineSelection           ::LineSelection           ... Specifies the selected levels, if any.
"""
struct Settings  <:  AbstractProcessSettings
    multipoles                ::Array{EmMultipole}
    gauges                    ::Array{UseGauge}
    green                     ::Array{GreenChannel,1}
    NoEnergySharings          ::Int64 
    gradingPower              ::Float64
    maxKappa                  ::Int64  
    printBefore               ::Bool   
    operator                  ::AbstractEeInteraction 
    lineSelection             ::LineSelection 
end 


# WHY `gradingPower` DEFAULTS TO 2.0 HERE AND TO 1.0 IN `Basics.determineEnergySharings`, measured 15-Dec-2026 on the
# K-LL band of 1s-photoionized neon.  This process puts almost all of its strength where the ELECTRON is slow and the
# photon carries nearly the whole transition energy:  over 24 sharings the differential rate climbs eleven orders of
# magnitude, and the last five nodes alone carry 94 % of the integral.  A plain Gauss-Legendre rule never samples the
# top few per cent of the band -- its outermost node sits at a fixed fraction of the range -- so, MEASURED DIRECTLY on
# the band rather than estimated from its shape, it reads 14.89 % low at 6 sharings and 1.47 % low at 10 against a
# reference of 4.550138e-06 a.u. (the plain rule itself at 24).  At `gradingPower = 2.0` the same counts read 1.17 %
# and 0.007 % low, so SIX graded sharings already beat TEN plain ones and ten match twenty-four.  The Basics default
# stays 1.0 because three other processes call that routine and none of them was measured here;  the choice belongs to
# the process, which is why it is a field.
#
# TWO EARLIER STATEMENTS OF MINE ARE SUPERSEDED HERE and are named so that neither is quoted again.  Figures of 17.6 %
# and 3.1 % appear in the `Basics.determineEnergySharings` docstring: those came from integrating an INTERPOLATION of
# a 24-point scan, not from running the module, and the direct numbers above replace them for this band.  And the
# 25 % that moved between 6 and 10 sharings when this module was first built was NOT all quadrature -- about 15 % was,
# and the remainder was the asymptotic-sine normalization inflating the slowest-electron node.  Which is exactly why
# the paragraph below is not an aside.
#
# AND IT MUST NOT BE RAISED FREELY.  The nodes the grading moves inward are CONTINUUM energies, and a slow electron
# needs a box to oscillate in.  At 2.0 with 6 sharings the smallest electron energy on an 810.7 eV band is 0.92 eV,
# which is 0.41 of one oscillation inside a 10 a.u. box;  there the asymptotic-sine conventions are already wrong by
# tens of per cent, measured as a factor 2.3 against the Coulomb-function convention at 0.60 oscillations, while the
# two agree to 0.4 % above about four.  So run this module under
# `setDefaults("method: normalization, Coulomb functions")`, which is exempt from both box guards and was measured
# box-insensitive;  under a sine convention a higher power converges FASTER TO A WORSE NUMBER.  `Basics.
# determineEnergySharings` carries the formula for the smallest share a given power produces.


"""
`RadiativeAuger.Settings()`  ... constructor for the default values of RadiativeAuger line computations
        A `settings::RadiativeAuger.Settings` is returned.
"""
function Settings()
    Settings(EmMultipole[], UseGauge[], GreenChannel[], 0, 2.0, 3, false, CoulombInteraction(), LineSelection())
end


"""
`RadiativeAuger.Settings(set::RadiativeAuger.Settings;
                        multipoles::Union{Nothing,Array{EmMultipole,1}} = nothing,
                        gauges::Union{Nothing,Array{UseGauge,1}} = nothing,
                        green::Union{Nothing,Array{GreenChannel,1}} = nothing,
                        NoEnergySharings::Union{Nothing,Int64} = nothing,
                        gradingPower::Union{Nothing,Float64} = nothing,
                        maxKappa::Union{Nothing,Int64} = nothing,
                        printBefore::Union{Nothing,Bool} = nothing,
                        operator::Union{Nothing,AbstractEeInteraction} = nothing,
                        lineSelection::Union{Nothing,LineSelection} = nothing )`

    ... constructor for modifying the given RadiativeAuger.Settings by 'overwriting' the previously selected parameters.
        A settings::RadiativeAuger.Settings is returned.
"""
function Settings(set::RadiativeAuger.Settings;
                        multipoles::Union{Nothing,Array{EmMultipole,1}} = nothing,
                        gauges::Union{Nothing,Array{UseGauge,1}} = nothing,
                        green::Union{Nothing,Array{GreenChannel,1}} = nothing,
                        NoEnergySharings::Union{Nothing,Int64} = nothing,
                        gradingPower::Union{Nothing,Float64} = nothing,
                        maxKappa::Union{Nothing,Int64} = nothing,
                        printBefore::Union{Nothing,Bool} = nothing,
                        operator::Union{Nothing,AbstractEeInteraction} = nothing,
                        lineSelection::Union{Nothing,LineSelection} = nothing )

    if  isnothing(multipoles)         multipolesx       = set.multipoles         else   multipolesx       = multipoles         end
    if  isnothing(gauges)             gaugesx           = set.gauges             else   gaugesx           = gauges             end
    if  isnothing(green)              greenx            = set.green              else   greenx            = green              end
    if  isnothing(NoEnergySharings)   NoEnergySharingsx = set.NoEnergySharings   else   NoEnergySharingsx = NoEnergySharings   end
    if  isnothing(gradingPower)       gradingPowerx     = set.gradingPower       else   gradingPowerx     = gradingPower       end
    if  isnothing(maxKappa)           maxKappax         = set.maxKappa           else   maxKappax         = maxKappa           end
    if  isnothing(printBefore)        printBeforex      = set.printBefore        else   printBeforex      = printBefore        end
    if  isnothing(operator)           operatorx         = set.operator           else   operatorx         = operator           end
    if  isnothing(lineSelection)      lineSelectionx    = set.lineSelection      else   lineSelectionx    = lineSelection      end

    Settings( multipolesx, gaugesx, greenx, NoEnergySharingsx, gradingPowerx, maxKappax, printBeforex, operatorx,
              lineSelectionx )
end


function Base.show(io::IO, settings::RadiativeAuger.Settings) 
    println(io, "multipoles:                   $(settings.multipoles)  ")
    println(io, "gauges:                       $(settings.gauges)  ")
    println(io, "green:                         (settings.green)  ")
    println(io, "NoEnergySharings:             $(settings.NoEnergySharings)  ")
    println(io, "gradingPower:                 $(settings.gradingPower)  ")
    println(io, "maxKappa:                     $(settings.maxKappa)  ")
    println(io, "printBefore:                  $(settings.printBefore)  ")
    println(io, "operator :                    $(settings.operator )  ")
    println(io, "lineSelection:                $(settings.lineSelection)  ")
end


"""
`struct  RadiativeAuger.ReducedChannel`  
    ... defines a type for a RadiativeAuger (reduced) channel to help characterize a scattering (continuum) state of many 
        electron-states with a single free electron.

    + multipole      ::EmMultipole          ... Multipole of the photon absorption.
    + gauge          ::EmGauge              ... Gauge for dealing with the (coupled) radiation field.
    + omega          ::Float64              ... photon energy
    + epsilon        ::Float64              ... (free) electron energy
    + kappa          ::Int64                ... partial-wave of the free electron
    + phase          ::Float64              ... phase of the partial wave
    + tSymmetry      ::LevelSymmetry        ... total angular momentum and parity of the scattering state
    + amplitude      ::Complex{Float64}     ... Auger amplitude associated with the given channel.
"""
struct  ReducedChannel
    multipole        ::EmMultipole  
    gauge            ::EmGauge
    omega            ::Float64 
    epsilon          ::Float64   
    kappa            ::Int64 
    phase            ::Float64   
    tSymmetry        ::LevelSymmetry
    amplitude        ::Complex{Float64}
end


"""
`struct  Sharing`  
    ... defines a type for a RadiativeAuger sharing to help characterize energy sharing between the emitted photon and
        the scattering (continuum) state with a single free electron.

    + omega            ::Float64         ... Energy of the emitted photon.
    + epsilon          ::Float64         ... Energy of the (outgoing free) electron.
    + weight           ::Float64         ... Gauss-Lengendre weight of this sharing for energy-integrated quantities.
    + differentialRate ::EmProperty      ... differential rate of this energy sharing.
    + channels         ::Array{RadiativeAuger.ReducedChannel,1}  ... List of RadiativeAuger channels of this line.
"""
struct  Sharing
    omega              ::Float64
    epsilon            ::Float64
    weight             ::Float64
    differentialRate   ::EmProperty
    channels           ::Array{RadiativeAuger.ReducedChannel,1}
end




# RadiativeAuger line between an initial and final (bound-state) level
"""
`struct  Line`  
    ... defines a type for a radiative Auger line that may include the definition of sublines and their corresponding amplitudes.

    + initialLevel   ::Level          ... initial-(state) level
    + finalLevel     ::Level          ... final-(state) level
    + totalRate      ::EmProperty     ... Total rate of this line.
    + sharings       ::Array{RadiativeAuger.Sharing,1}  ... List of RadiativeAuger sharings of this line.
"""
struct  Line
    initialLevel     ::Level
    finalLevel       ::Level
    totalRate        ::EmProperty
    sharings         ::Array{RadiativeAuger.Sharing,1}
end 


function Base.show(io::IO, line::RadiativeAuger.Line) 
    println(io, "initialLevel:           $(line.initialLevel)  ")
    println(io, "finalLevel:             $(line.finalLevel)  ")
    println(io, "totalRate:              $(line.totalRate)  ")
    println(io, "sharings:               $(line.sharings)  ")
end


"""
`RadiativeAuger.amplitude(channel::RadiativeAuger.ReducedChannel, continuumLevel::Level, green::Array{GreenChannel,1},
                          initialLevel::Level, operator::AbstractEeInteraction, grid::Radial.Grid; printout::Bool=false)`  
    ... to compute the second-order radiative-Auger amplitude

            <(alpha_f J_f, epsilon kappa) J_t || A || alpha_i J_i>,
            A  =  Sum_n  [ V^(e-e) |n> <n| O^(gamma, L)  +  O^(gamma, L) |n> <n| V^(e-e) ] / (E_i - E_carried - E_n),

        in which ONE photon of multipolarity L and ONE electron share the transition energy. The two terms are the two TIME
        ORDERINGS -- in the first the photon is emitted and the remaining perturbation shakes the electron into the continuum,
        in the second the electron leaves first and the photon is emitted afterwards -- and both are REQUIRED by the physics.

        ONLY THE FIRST IS EVALUATED. The second is disabled in the body, with its code kept, because as it stood it returned
        EXACTLY ZERO for every channel, every sharing and both gauges, and would do so for every line this module can compute.
        The reason is structural rather than numerical: an intermediate level `n` drawn from a Green expansion of the INITIAL
        ion still carries the inner-shell VACANCY, while the final state `(f, epsilon kappa)` has that vacancy FILLED and an
        electron in the CONTINUUM. Two electrons must therefore move, and the one-particle operator `O^(gamma,L)` moves one.
        Its other factor was wrong as well, hidden behind that zero: `AutoIonization.amplitude` received the bound `nLevel`
        where an ion PLUS a free electron belongs, and returned an ordinary bound-bound two-body matrix element of 1.2 to
        3.0 a.u. -- orders of magnitude above every amplitude in the surviving term. A CORRECT electron-first term needs a
        Green expansion over the FINAL ion, one electron fewer, with the emitted electron carried along as a spectator and
        recoupled; that is new work and is NOT to be started without asking.

        SO THE SURVIVING SUM RUNS OVER THE LEVELS CARRYING `symmetry(n) == symmetry(J_t)` ALONE, its denominator is
        `E_i - omega - E_n`, and `value::ComplexF64` is returned. The second symmetry that `examples/example-Dk.jl` and
        `TestFrames.testModule_RadiativeAuger` still request of the Green expansion is built and never read; it is left in
        place because the correct second ordering will need it.

        AND THE MISSING TERM IS WHAT THE GAUGE RATIO MEASURES, which makes that ratio the natural test of the repair. The two
        orderings sit off the energy shell by `(E_i - E_n)` and `(E_n - E_t)`, which SUM TO `omega`, so each one's off-shell
        error is built to cancel against the other's. Measured on the Ne K-alpha pair,
        `|A_Coulomb / A_Babushkin| = 0.982 * (E_i - E_f) / omega` to four digits over a hundredfold range of `omega`: the
        length form is strictly proportional to the photon energy it is handed, the velocity form barely responds to it, and
        at the physical energy the two agree to 1.8 %. With one ordering dead nothing cancels, so the velocity form keeps the
        whole mismatch -- which is the factor of about 20 seen in the Ne K-LL yield.

        With `printout=true` the surviving ordering is reported with its term count, and the disabled one is named as
        disabled rather than shown as a zero that could be mistaken for a physical cancellation.

        NOT YET VALIDATED AGAINST ANY REFERENCE, 15-Dec-2026. The published target to aim at is Kostroun and Baptista's
        1976 second-order K-MM calculation for free argon, which gives a total radiative-Auger rate of 2.68e-04 (in units
        of hbar eV), or 4 % of the Kbeta_1,3 rate of 6.7e-03; the measured K-MM yield of krypton is 0.77 % of its
        Kalpha_1,3 line. Branch (d) of `examples/example-Dk.jl` forms the corresponding ratio for neon. Until a number of
        that kind is reproduced, treat every rate from this module as an order-of-magnitude statement.
"""
function amplitude(channel::RadiativeAuger.ReducedChannel, continuumLevel::Level, green::Array{GreenChannel,1},
                   initialLevel::Level, operator::AbstractEeInteraction, grid::Radial.Grid; printout::Bool=false)
    symi = LevelSymmetry(initialLevel.J, initialLevel.parity)
    symt = LevelSymmetry(continuumLevel.J, continuumLevel.parity)
    eni  = initialLevel.energy
    photonFirst   = ComplexF64(0.);    noPhotonFirst   = 0
    electronFirst = ComplexF64(0.);    noElectronFirst = 0
    noNearPole    = 0
    # The denominator may come arbitrarily close to zero where a Green level sits at the energy left after the photon or
    # the electron has been emitted. Such a term is NOT dropped silently -- it is counted and reported, since a near-pole
    # is a statement about the Green expansion rather than about the physics of this line.
    thr = 1.0e-6

    for  greenChannel  in  green
        for  nLevel  in  greenChannel.gMultiplet.levels
            # (a) the photon is emitted first:  i --O^(gamma,L)--> n --V^(e-e)--> (f, epsilon kappa)
            if  greenChannel.symmetry == symt
                den = eni - channel.omega - nLevel.energy
                if  abs(den) < thr    noNearPole = noNearPole + 1
                else
                    amPh = PhotoEmission.amplitude(Emission(), channel.multipole, channel.gauge, channel.omega,
                                                   nLevel, initialLevel, grid)
                    amEe = AutoIonization.amplitude(operator, channel.kappa, channel.phase, continuumLevel, nLevel, grid;
                                                    printout=false)
                    photonFirst   = photonFirst + amEe * amPh / den
                    noPhotonFirst = noPhotonFirst + 1
                end
            end
            #== (b) THE ELECTRON-FIRST ORDERING IS DISABLED, 16-Dec-2026: as written below it is IDENTICALLY ZERO for
                every line this module can compute, and it was measured to be so -- all 11 contributing Green levels, both
                gauges, every sharing.  The photon factor cannot be anything else:  an intermediate level `n` of the INITIAL
                ion still carries the inner-shell vacancy, while `(f, epsilon kappa)` has that vacancy FILLED and an electron
                in the continuum, so the two differ by TWO electron jumps and the one-particle operator O^(gamma,L) cannot
                connect them.  The electron factor is wrong as well and the zero concealed it:  `AutoIonization.amplitude`
                is handed the BOUND level `nLevel` in the slot that must hold an ion PLUS a free electron, and returns an
                ordinary bound-bound two-body matrix element of 1.2 to 3.0 a.u., orders above every amplitude in the live
                term.  The code is kept rather than deleted because the correct form has this shape;  what it needs is a
                Green expansion over the FINAL ion with the emitted electron coupled in as a spectator.  See the module
                docstring, and do not re-enable it as it stands.

            # (b) the electron is emitted first:  i --V^(e-e)--> n --O^(gamma,L)--> (f, epsilon kappa)
            if  greenChannel.symmetry == symi
                den = eni - channel.epsilon - nLevel.energy
                if  abs(den) < thr    noNearPole = noNearPole + 1
                else
                    amEe = AutoIonization.amplitude(operator, channel.kappa, channel.phase, nLevel, initialLevel, grid;
                                                    printout=false)
                    amPh = PhotoEmission.amplitude(Emission(), channel.multipole, channel.gauge, channel.omega,
                                                   continuumLevel, nLevel, grid)
                    electronFirst   = electronFirst + amPh * amEe / den
                    noElectronFirst = noElectronFirst + 1
                end
            end
            ==#
        end
    end

    if  printout
        println(">>> RadiativeAuger amplitude for $(channel.multipole) $(channel.gauge), kappa = $(channel.kappa):  " *
                "photon first = $photonFirst ($noPhotonFirst terms);  the electron-first ordering is DISABLED and " *
                "contributes nothing at all ($noElectronFirst terms), see the module docstring. ")
    end
    if  noPhotonFirst + noElectronFirst == 0
        println(">>> RadiativeAuger.amplitude(): the Green expansion contributes NO intermediate level to this channel; " *
                "it carries no level of the symmetry $symt that the photon-first ordering needs, so this amplitude is " *
                "zero for want of a Green channel rather than for a physical reason. The electron-first ordering, which " *
                "would have drawn on $symi, is disabled and is NOT what makes this count zero.")
    end
    if  noNearPole > 0
        println(">>> RadiativeAuger.amplitude(): $noNearPole intermediate level(s) lie within $thr a.u. of a pole of " *
                "this amplitude and were left out;  the Green expansion is not suited to this energy sharing.")
    end

    return( photonFirst + electronFirst )
end


"""
`RadiativeAuger.computeAmplitudesProperties(line::RadiativeAuger.Line, nm::Nuclear.Model, grid::Radial.Grid, 
                                            settings::RadiativeAuger.Settings)`  
    ... to compute all amplitudes and properties of the given line; a line::RadiativeAuger.Line is returned for which the amplitudes 
        and properties have now been evaluated. For each energy sharing and each channel, a continuum orbital of the requested
        kappa is generated in the field of the FINAL (two-hole) level, the scattering state is coupled to the channel's total
        symmetry, and the second-order amplitude is formed by `RadiativeAuger.amplitude`.

        The differential rate of a sharing is `2 pi Sum_channels |A|^2`, and the total rate is the Gauss-Legendre sum over the
        sharings, exactly as for the double-Auger case. BOTH GAUGE COMPONENTS ARE COMPUTED AND STORED in every
        `sharing.differentialRate` and in `line.totalRate`, but only the Babushkin (length) one is TABULATED by the display
        methods: with the electron-first ordering disabled the velocity form carries the entire off-shell gauge error of the
        surviving term and is not a rate. It is kept rather than discarded because gauge agreement is the one test of this
        amplitude that needs no external reference, so `line.totalRate.Coulomb` is what will show whether a correct
        electron-first term has been built. The rate carries NO factor 1/2: the photon and the electron are
        DISTINGUISHABLE, so the sharing integral counts each physical final state once, where the two electrons of
        `DoubleAutoIonization` make it count each twice. `Basics.determineEnergySharings` supplies no statistics factor of its
        own -- the 1/2 in its weights is the Jacobian of [-1,1] -> [0, energy] -- so nothing is to be compensated here.
"""
function  computeAmplitudesProperties(line::RadiativeAuger.Line, nm::Nuclear.Model, grid::Radial.Grid, 
                                      settings::RadiativeAuger.Settings)
    newSharings  = RadiativeAuger.Sharing[]
    contSettings = Continuum.Settings(false, grid.NoPoints-50)
    # The nuclear potential and the B-spline primitives depend only on (nm, grid); building them once keeps that work out of
    # the loop below, which generates one continuum orbital per channel and per sharing.
    nucPot       = Nuclear.nuclearPotential(nm, grid)
    primitives   = Bsplines.generatePrimitives(grid)
    trateC       = 0.;    trateB = 0.

    for sharing in line.sharings
        newChannels = RadiativeAuger.ReducedChannel[];    drateC = 0.;    drateB = 0.
        for ch in sharing.channels
            newiLevel = Basics.generateLevelWithSymmetryReducedBasis(line.initialLevel, line.initialLevel.basis.subshells)
            newfLevel = Basics.generateLevelWithSymmetryReducedBasis(line.finalLevel, newiLevel.basis.subshells)
            # The outgoing electron moves in the potential of the final, doubly-ionized level
            cOrbital, phase = Continuum.generateOrbitalForLevel(ch.epsilon, Subshell(101, ch.kappa), newfLevel, nm, grid, 
                                                                contSettings; nuclearPot=nucPot, primitives=primitives)
            cLevel    = Basics.generateLevelWithExtraElectron(cOrbital, ch.tSymmetry, newfLevel)
            amplitude = RadiativeAuger.amplitude(RadiativeAuger.ReducedChannel(ch.multipole, ch.gauge, ch.omega, ch.epsilon, 
                                                                              ch.kappa, phase, ch.tSymmetry, ComplexF64(0.)), 
                                                 cLevel, settings.green, newiLevel, settings.operator, grid)
            push!( newChannels, ReducedChannel(ch.multipole, ch.gauge, ch.omega, ch.epsilon, ch.kappa, phase, ch.tSymmetry, 
                                               amplitude) )
            # A magnetic multipole has no gauge freedom and contributes to both columns, as everywhere else in JAC
            if       ch.gauge == Basics.Coulomb     drateC = drateC + 2pi * abs(amplitude)^2
            elseif   ch.gauge == Basics.Babushkin   drateB = drateB + 2pi * abs(amplitude)^2
            elseif   ch.gauge == Basics.Magnetic    drateC = drateC + 2pi * abs(amplitude)^2
                                                    drateB = drateB + 2pi * abs(amplitude)^2
            end
        end
        push!( newSharings, RadiativeAuger.Sharing( sharing.omega, sharing.epsilon, sharing.weight, 
                                                    EmProperty(drateC, drateB), newChannels) )
        trateC = trateC + sharing.weight * drateC
        trateB = trateB + sharing.weight * drateB
    end

    newLine = RadiativeAuger.Line( line.initialLevel, line.finalLevel, EmProperty(trateC, trateB), newSharings)
    return( newLine )
end


"""
`RadiativeAuger.computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, 
                                grid::Radial.Grid, settings::RadiativeAuger.Settings; output=true)`  
    ... to compute the radiative Auger transition amplitudes and all properties as requested by the given settings. A list of 
        lines::Array{RadiativeAuger.Lines} is returned.
"""
function  computeLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, nm::Nuclear.Model, grid::Radial.Grid, 
                        settings::RadiativeAuger.Settings; output=true)
    println("")
    printstyled("RadiativeAuger.computeLines(): The computation of radiative Auger rates starts now ... \n", color=:light_green)
    printstyled("-------------------------------------------------------------------------------------- \n", color=:light_green)
    println("")

    lines = RadiativeAuger.determineLines(finalMultiplet, initialMultiplet, settings)
    # Display all selected lines before the computations start
    if  settings.printBefore    RadiativeAuger.displayLines(lines)    end
    # Calculate all amplitudes and requested properties
    newLines = RadiativeAuger.Line[]
    for  line in lines
        newLine = RadiativeAuger.computeAmplitudesProperties(line, nm, grid, settings) 
        push!( newLines, newLine)
    end
    # Print all results to screen
    # THE EVALUATED LIST, not `lines`:  until 15-Dec-2026 all four calls below were given the list as it came from
    # determineLines, whose rates are the EmProperty(0., 0.) placed there at initialization, so every rate this module
    # printed was a zero regardless of what had been computed.
    RadiativeAuger.displayTotalRates(stdout, newLines, settings)
    RadiativeAuger.displayDifferentialRates(stdout, newLines, settings)
    printSummary, iostream = Defaults.getDefaults("summary flag/stream")
    if  printSummary   RadiativeAuger.displayTotalRates(iostream, newLines, settings)
                        RadiativeAuger.displayDifferentialRates(iostream, newLines, settings)     end

    if    output    return( newLines )
    else            return( nothing )
    end
end


"""
`RadiativeAuger.determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::RadiativeAuger.Settings)` 
    ... to determine a list of RadiativeAuger.Line's for transitions between levels from the initial- and final-state multiplets, 
        and  by taking into account the particular selections and settings for this computation; an Array{RadiativeAuger.Line,1} is 
        returned. Apart from the level specification, all physical properties are set to zero during the initialization process.
"""
function  determineLines(finalMultiplet::Multiplet, initialMultiplet::Multiplet, settings::RadiativeAuger.Settings)
    lines = RadiativeAuger.Line[]
    for  iLevel  in  initialMultiplet.levels
        for  fLevel  in  finalMultiplet.levels
            if  Basics.selectLevelPair(iLevel, fLevel, settings.lineSelection)
                energy   = iLevel.energy - fLevel.energy
                channels = RadiativeAuger.determineSharingsAndChannels(fLevel, iLevel, energy, settings) 
                push!( lines, RadiativeAuger.Line(iLevel, fLevel, EmProperty(0., 0.,), channels) )
            end
        end
    end
    return( lines )
end


"""
`RadiativeAuger.determineSharingsAndChannels(finalLevel::Level, initialLevel::Level, energy::Float64, settings::RadiativeAuger.Settings)`  
    ... to determine a list of RadiativeAuger Sharing's and Channel's for a transitions from the initial to final level and by taking into 
        account the particular settings of for this computation; an Array{RadiativeAuger.Sharing,1} is returned.
"""
function determineSharingsAndChannels(finalLevel::Level, initialLevel::Level, energy::Float64, settings::RadiativeAuger.Settings)
    sharings  = RadiativeAuger.Sharing[]
    eSharings = Basics.determineEnergySharings(energy, settings.NoEnergySharings, gradingPower=settings.gradingPower) 
    for  es in eSharings
        omega     = es[1];    epsilon = es[2];    weight = es[3] 
        channels  = RadiativeAuger.ReducedChannel[];   
        symi      = LevelSymmetry(initialLevel.J, initialLevel.parity);    symf = LevelSymmetry(finalLevel.J, finalLevel.parity) 
        for  mp in settings.multipoles
            for  gauge in Basics.channelGauges(mp, settings.gauges)
                symList = AngularMomentum.allowedMultipoleSymmetries(symi, mp)
                for  symt in symList
                    kappaList = AngularMomentum.allowedKappaSymmetries(symt, symf)
                    for  kappa in kappaList
                        push!(channels, ReducedChannel(mp, gauge, omega, epsilon, kappa, 0., symt, Complex(0.)) )
                    end
                end
            end
        end
        push!(sharings, RadiativeAuger.Sharing(omega, epsilon, weight, EmProperty(0., 0.), channels) )
    end
    return( sharings )  
end


"""
`RadiativeAuger.displayDifferentialRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)`  
    ... to display all differential rates, etc. of the selected lines. A neat table is printed but nothing is returned otherwise.
"""
function  displayDifferentialRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)

    # First, print lines and sharings
    nx = 116
    println(stream, " ")
    println(stream, "  Energy-differential rates of selected radiative-Auger lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.flushleft(38, "Energies (all in " * TableStrings.inUnits("energy") * ")"; na=4);              
    sb = sb * TableStrings.flushleft(38, "  i -- f          omega        epsilon"; na=4)
    sa = sa * TableStrings.center(14, "Weight"; na=0);                            sb = sb * TableStrings.hBlank(14)
    # ONE RATE COLUMN, the length form. The velocity-form component is still computed and still stored in every
    # `sharing.differentialRate`, but it is not tabulated: with the electron-first ordering disabled it carries the whole
    # off-shell gauge error of the surviving term and is not a rate. See the module docstring.
    sa = sa * TableStrings.center(20, "diff. rate (length)"; na=3)
    sb = sb * TableStrings.center(20, TableStrings.inUnits("rate"); na=3)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        # THE SIGN WAS REVERSED HERE and nowhere else:  displayTotalRates and displayLines both form the transition
        # energy as initial minus final, so the differential table printed -810.695 eV beside the total table's
        # +810.695 eV for one and the same line.  Corrected 15-Dec-2026.
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", energy)) * "    "

        for  (is, sharing)  in  enumerate(line.sharings)
            if  is == 1     sb = sa     else    sb = TableStrings.hBlank( length(sa) )    end
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.omega))                    * "    "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon))                  * "    "
            sb = sb * @sprintf("%.4e",                                              sharing.weight)                    * "       "
            sb = sb * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", sharing.differentialRate.Babushkin)) * "   "
            println(stream,  sb )
        end
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end


"""
`RadiativeAuger.displayLines(lines::Array{RadiativeAuger.Line,1})`  
    ... to display a list of lines, sharings and channels that have been selected due to the prior settings. A neat table 
        of all selected transitions and energies is printed but nothing is returned otherwise.
"""
function  displayLines(lines::Array{RadiativeAuger.Line,1})
    nx = 170
    println(" ")
    println("  Selected radiative-Auger lines:")
    println(" ")
    println("  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=2);                         sb = sb * TableStrings.hBlank(20)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=4);                         sb = sb * TableStrings.hBlank(22)
    sa = sa * TableStrings.center(34, "Energy  " * TableStrings.inUnits("energy"); na=5);              
    sb = sb * TableStrings.center(34, "i -- f        omega      e_Auger "; na=5)
    sa = sa * TableStrings.flushleft(57, "List of multipoles, gauges, kappas and total symmetries"; na=4)  
    sb = sb * TableStrings.flushleft(57, "partial (multipole, gauge, total J^P)                  "; na=4)
    println(sa);    println(sb);    println("  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "  ";    isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4)
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.5e", Defaults.convertUnits("energy: from atomic", energy)) * "  "

        for  sharing  in  line.sharings
            sb =      @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.omega))   * "  "
            sb = sb * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", sharing.epsilon)) * "    "
            kappaMultipoleSymmetryList = Tuple{Int64,EmMultipole,EmGauge,LevelSymmetry}[]
            for  i in 1:length(sharing.channels)
                push!( kappaMultipoleSymmetryList, (sharing.channels[i].kappa, sharing.channels[i].multipole, sharing.channels[i].gauge, 
                                                    sharing.channels[i].tSymmetry) )
            end
            wa = TableStrings.kappaMultipoleSymmetryTupels(85, kappaMultipoleSymmetryList)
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
`RadiativeAuger.displayTotalRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)`  
    ... to display all total rates, etc. of the selected lines. A neat table is printed but nothing is returned otherwise.
"""
function  displayTotalRates(stream::IO, lines::Array{RadiativeAuger.Line,1}, settings::RadiativeAuger.Settings)

    # First, print lines and sharings
    nx = 74
    println(stream, " ")
    println(stream, "  Total rates of selected radiative-Auger lines:")
    println(stream, " ")
    println(stream, "  ", TableStrings.hLine(nx))
    sa = "  ";   sb = "  "
    sa = sa * TableStrings.center(18, "i-level-f"; na=0);                         sb = sb * TableStrings.hBlank(18)
    sa = sa * TableStrings.center(18, "i--J^P--f"; na=2);                         sb = sb * TableStrings.hBlank(21)
    sa = sa * TableStrings.center(12, "i--Energy--f"; na=3)               
    sb = sb * TableStrings.center(12,TableStrings.inUnits("energy"); na=3)
    # ONE RATE COLUMN, as in displayDifferentialRates above and for the same reason; `line.totalRate.Coulomb` is still
    # computed and stored.
    sa = sa * TableStrings.center(20, "total rate (length)"; na=4)
    sb = sb * TableStrings.center(20, TableStrings.inUnits("rate"); na=3)
    println(stream, sa);    println(stream, sb);    println(stream, "  ", TableStrings.hLine(nx)) 

    for  line in lines
        sa  = "";      isym = LevelSymmetry( line.initialLevel.J, line.initialLevel.parity)
                        fsym = LevelSymmetry( line.finalLevel.J,   line.finalLevel.parity)
        sa = sa * TableStrings.center(18, TableStrings.levels_if(line.initialLevel.index, line.finalLevel.index); na=2)
        sa = sa * TableStrings.center(18, TableStrings.symmetries_if(isym, fsym); na=4) 
        energy = line.initialLevel.energy - line.finalLevel.energy
        sa = sa * @sprintf("%.4e", Defaults.convertUnits("energy: from atomic", energy))                 * "      "

        sb = sa * @sprintf("%.5e", Defaults.convertUnits("rate: from atomic", line.totalRate.Babushkin)) * "   "
        println(stream,  sb )
    end
    println(stream, "  ", TableStrings.hLine(nx))

    return( nothing )
end

end # module
