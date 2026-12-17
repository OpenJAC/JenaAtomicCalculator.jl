#
#  DOES THE ONE-ORDERING OFF-SHELL LAW FAIL ONCE BOTH TIME ORDERINGS ARE PRESENT?
#  Written 17-Dec-2026 for priority item 3.  This is the item's own DONE WHEN and the only test in the series that
#  needs NO outside reference.  With the electron-first ordering missing, the gauge ratio was found to obey
#
#        |A_Coulomb / A_Babushkin|  =  0.982 * (E_i - E_f) / omega
#
#  to four digits over a hundredfold range of omega -- the length form vanishing linearly in omega (j_1 -> qr/3) while
#  the velocity form tends to a constant (j_0 -> 1).  That law is the SIGNATURE OF ONE ORDERING ACTING ALONE: the two
#  orderings sit off the energy shell by (E_i - E_n) and (E_n - E_t), which sum to exactly omega, so each is built to
#  cancel the other's error.  A CORRECT second term must therefore make the law FAIL.
#
#  WHY THIS TEST IS SHARPER THAN THE RATIO ITSELF.  A ratio falling from 19.71 to 2.18 is consistent with a correct
#  term and equally with a wrong term of roughly the right size.  The law is a FUNCTIONAL FORM over omega, not a
#  number, so a term of the right size but the wrong structure cannot satisfy it and cannot break it cleanly either.
#
#  AND THE SCAN IS ON-SHELL AND FREE.  Earlier work varied omega artificially, holding the states fixed.  Here omega
#  varies PHYSICALLY across the energy-sharing band -- omega + epsilon = E_i - E_f -- so one run with many sharings
#  gives the whole curve at no extra cost, with every point a real final state.  `gradingPower = 1.0` is used rather
#  than the module's default 2.0 BECAUSE this test wants RANGE in omega, not accuracy of the band integral; the
#  default clusters its nodes at the photon-rich end, which is the opposite of what is wanted here.
#
#  WHAT EACH OUTCOME MEANS, fixed here BEFORE the run:
#    * arm A tracks the law, arm B departs from it  -> what a correct second ordering must do.  The item can close on
#                                                      this together with a converged yield.
#    * BOTH track the law                           -> the second term is proportional to the first and adds nothing
#                                                      structurally;  the repair is cosmetic and the item stays open.
#    * arm A does NOT track the law                 -> the premise recorded in the register is wrong, or this
#                                                      on-shell scan is not the same quantity the off-shell one was.
#                                                      Either way nothing downstream is safe and this must be settled
#                                                      first.  THIS IS THE READING MOST LIKELY TO BE MISTAKEN FOR A
#                                                      NUISANCE, and it is the one that matters most.
#
#  TWO ESTIMATORS ARE FORMED, AND THE SECOND IS THE EXACT ONE.  `sqrt(rate_Coulomb / rate_Babushkin)` is a
#  channel-SUMMED proxy: it equals the true amplitude ratio only where every channel carries the same ratio, since a
#  rate is |amplitude|^2 summed over channels.  But each `ReducedChannel` stores its own `amplitude` beside its gauge,
#  multipole, kappa and total symmetry, so pairing the Coulomb and Babushkin channels that agree in the latter three
#  gives |A_Coulomb / A_Babushkin| PER CHANNEL with no summing at all -- which is the quantity the law is about.  Both
#  are printed, because their DISAGREEMENT is itself a measurement: the law's recorded coefficient was taken on
#  amplitudes, so a proxy that misses it while the per-channel ratios hit it convicts the estimator rather than the
#  physics.
#
#  WHAT IT STILL CANNOT SEE:  it cannot say the second term is RIGHT -- only that it is not the first one in disguise.
#  A per-channel ratio is also blind to the RELATIVE PHASES between channels, which is where a wrong recoupling would
#  show up;  that needs the converged yield against the diagram line, and is a separate test.
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf

setDefaults("print summary: open", "zzz-probe-radiativeAugerOffShellLaw.sum")
setDefaults("method: continuum, Galerkin")
setDefaults("method: normalization, Coulomb functions")
setDefaults("unit: rate", "a.u.")

const NSHARE = 12
grid = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = 10.0)
nm   = Nuclear.Model(10.)

#  J = 1/2 AND 3/2, BOTH PARITIES, and the widening is the whole reason this run exists.  The photon-first term is
#  gated on `greenChannel.symmetry == symt`, so a channel whose total symmetry is absent from this list contributes
#  EXACTLY ZERO -- and with the J = 1/2 list copied from `example-Dk.jl` branch (a), four of the six E1 channels of
#  this line (every `symt = 3/2 -` one) were identically zero in arm A.  Arm B was then not arm A plus a second
#  ordering but arm A plus whole channels it could never have had, so every ratio measured in this series before
#  17-Dec-2026 had an incomplete baseline.  `RadiativeAuger.amplitude` SAYS SO, unconditionally and once per channel
#  per gauge per sharing -- 96 times in the previous run of this very probe, and in every earlier log of the series.
#  The message begins `>>> RadiativeAuger.amplitude():`, which is why grepping for ERROR and WARNING never found it.
iSymmetries = [LevelSymmetry(1//2, Basics.minus), LevelSymmetry(1//2, Basics.plus),
               LevelSymmetry(3//2, Basics.minus), LevelSymmetry(3//2, Basics.plus)]
iRep  = Representation("radiative Auger decay of 1s photoionized neon", nm, Radial.Grid(true),
                       [Configuration("1s 2s^2 2p^6")],
                       GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(), iSymmetries, 3,
                                       GreenSettings(3, [0, 1], 0.01, true, LevelSelection()) ) )
green = generate(iRep, output=true)[ResultKeys.GreenChannels]

#  nMax = 3, l = [0,1] is used deliberately:  the reach scan measured the widest expansion to differ from it by
#  0.94 % in the rate and 0.3 % in the ratio, which is far below the effect this test looks for.
fSymmetries = [LevelSymmetry(0//1, Basics.plus),  LevelSymmetry(1//1, Basics.plus),  LevelSymmetry(2//1, Basics.plus),
               LevelSymmetry(0//1, Basics.minus), LevelSymmetry(1//1, Basics.minus), LevelSymmetry(2//1, Basics.minus)]
fRep  = Representation("final-ion Green expansion", nm, Radial.Grid(true), [Configuration("1s^2 2s^2 2p^4")],
                       GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(), fSymmetries, 3,
                                       GreenSettings(3, [0, 1], 0.01, true, LevelSelection()) ) )
greenFinal = generate(fRep, output=true)[ResultKeys.GreenChannels]

#  ARM C's final-ion expansion, the widest the reach scan measured:  nMax = 4 and l = [0, 1, 2] against arm B's
#  nMax = 3, l = [0, 1].  The reach scan found the band-integrated RATE converged to 0.94 % between these two, which is
#  why arm B uses the cheaper one -- but a NEAR-CANCELLATION between the two time orderings can be badly unconverged
#  per channel while the total looks settled, and that is exactly the shape of arm B's per-channel scatter.  So this
#  arm asks the convergence question of the quantity that actually scattered, channel by channel, rather than of the
#  total.  The level counts are PRINTED rather than quoted, because the 138 against 445 is the whole premise.
fRepWide   = Representation("final-ion Green expansion, wide", nm, Radial.Grid(true),
                            [Configuration("1s^2 2s^2 2p^4")],
                            GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(), fSymmetries,
                                            3, GreenSettings(4, [0, 1, 2], 0.01, true, LevelSelection()) ) )
greenWide  = generate(fRepWide, output=true)[ResultKeys.GreenChannels]

println(@sprintf(">>> FINAL-ION EXPANSIONS:  arm B has %d channels / %d levels;  arm C has %d channels / %d levels.",
                 length(greenFinal), sum(length(c.gMultiplet.levels)  for c in greenFinal),
                 length(greenWide),  sum(length(c.gMultiplet.levels)  for c in greenWide)))
flush(stdout)

function runLine(label::String, gFinal::Array{GreenChannel,1})
    sett = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], green, gFinal, NSHARE, 1.0, 1, false,
                                   CoulombInteraction(), LineSelection(true, indexPairs=[(1,1)]))
    comp = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger, " * label, grid=grid,
                              nuclearModel=nm, initialConfigs=[Configuration("1s 2s^2 2p^6")],
                              finalConfigs  =[Configuration("1s^2 2s^2 2p^4")], processSettings = sett )
    t0   = time()
    line = perform(comp, output=true)[RadiativeAuger.Settings][1]
    println(@sprintf(">>> LAW ARM %s: %d sharings, %.1f s", label, length(line.sharings), time()-t0))
    flush(stdout)
    return( line )
end

lineA = runLine("A (one ordering)",     GreenChannel[])
lineB = runLine("B (both, 138 levels)", greenFinal)
lineC = runLine("C (both, 445 levels)", greenWide)

#  `key` is what pairs a Coulomb channel with its Babushkin partner.  The gauge is deliberately NOT part of it;
#  everything else that distinguishes a channel is, so a pair is the SAME channel seen in the two gauges.
key(ch::RadiativeAuger.ReducedChannel) = (ch.multipole, ch.kappa, ch.tSymmetry)


function channelRatios(sharing::RadiativeAuger.Sharing)
    cou = Dict{Any,Complex{Float64}}();   bab = Dict{Any,Complex{Float64}}()
    for  ch  in  sharing.channels
        if       ch.gauge == Basics.Coulomb      cou[key(ch)] = ch.amplitude
        elseif   ch.gauge == Basics.Babushkin    bab[key(ch)] = ch.amplitude
        end
    end
    out = Tuple{Any,Float64,Float64,Float64}[]
    for  k  in  sort(collect(keys(cou)), by = x -> x[2])
        haskey(bab, k)  ||  continue
        aC = abs(cou[k]);   aB = abs(bab[k])
        push!(out, (k, aC, aB, aB > 0.0 ? aC/aB : NaN))
    end

    return( out )
end


function report(lineA, lineB, lineC)
    dE = lineA.initialLevel.energy - lineA.finalLevel.energy
    arms = [("A", lineA), ("B", lineB), ("C", lineC)]
    println("\n", "="^136)
    println("  THE OFF-SHELL LAW, ON SHELL -- item 3.  law(omega) = 0.982 * (E_i - E_f) / omega, the one-ordering form")
    println("="^136)
    println(@sprintf("  E_i - E_f = %.4f a.u. = %.2f eV", dE, dE*27.211386))

    #  (1) the two estimators side by side, per sharing and per arm.
    println("\n  (1) THE SUMMED PROXY AGAINST THE PER-CHANNEL RATIOS.  `spread` is max/min of the per-channel ratio;")
    println("      it is 1.00 exactly where the proxy is exact.  `#` counts the channels that carry a ratio at all:")
    println("      ALL THREE MUST AGREE, or the arms do not span the same channel space and nothing below compares.")
    println(@sprintf("  %11s %9s |%s", "omega [eV]", "law",
                     join([@sprintf(" %3s %9s %9s %7s |", "#"*a, a*": prox", a*": chan", "spread")  for (a,_) in arms])))
    for  i  in  1:length(lineA.sharings)
        row = @sprintf("  %11.2f %9.4f |", lineA.sharings[i].omega*27.211386, 0.982 * dE / lineA.sharings[i].omega)
        for  (_, line)  in  arms
            sh = line.sharings[i]
            px = sqrt(sh.differentialRate.Coulomb / sh.differentialRate.Babushkin)
            #  A channel whose Babushkin amplitude is exactly zero carries NO ratio, and it must be dropped rather than
            #  carried as a NaN:  `maximum` and `minimum` propagate one NaN through the whole column.
            tt = [t  for t in channelRatios(sh)  if  isfinite(t[4])]
            r  = [t[4]  for t in tt];   w = [t[3]^2  for t in tt]
            #  the per-channel figure is the |A_Babushkin|^2-weighted mean, which is what the summed proxy estimates;
            #  comparing the two therefore isolates the estimator and nothing else.
            row = row * @sprintf(" %3d %9.4f %9.4f %7.2f |", length(r), px,
                                 isempty(r) ? NaN : sum(w .* r)/sum(w), isempty(r) ? NaN : maximum(r)/minimum(r))
        end
        println(row)
    end

    #  (2) the exact per-channel ratio against the law, and -- the question this run was launched for -- whether arm C
    #      reproduces arm B channel by channel.  `C / B` is the convergence test:  1.00 everywhere means the
    #      electron-first sum is converged per channel and arm B's scatter is STRUCTURE;  anything else means it is not.
    println("\n  (2) THE EXACT PER-CHANNEL RATIO AGAINST THE LAW, AND THE CONVERGENCE TEST.  `C / B` is the one that")
    println("      decides it:  1.00 at every point means arm B's scatter is structure, not a truncated sum.")
    println(@sprintf("  %11s %6s %8s | %8s %8s %8s | %8s %8s | %8s", "omega [eV]", "kappa", "symt", "A / law",
                     "B / law", "C / law", "B / A", "C / A", "C / B"))
    nAgree = 0;   nTotal = 0;   worst = 0.0;   worstAt = ""
    for  i  in  1:length(lineA.sharings)
        law = 0.982 * dE / lineA.sharings[i].omega
        tA  = channelRatios(lineA.sharings[i])
        dB  = Dict(t[1] => t[4]  for t in channelRatios(lineB.sharings[i]))
        dC  = Dict(t[1] => t[4]  for t in channelRatios(lineC.sharings[i]))
        for  t  in  tA
            k = t[1]
            (haskey(dB, k) && haskey(dC, k))  ||  continue
            rA = t[4];   rB = dB[k];   rC = dC[k]
            cb = rB > 0.0 ? rC/rB : NaN
            if  isfinite(cb)
                nTotal = nTotal + 1
                abs(cb - 1.0) < 0.05  &&  (nAgree = nAgree + 1)
                if  abs(log(cb)) > worst
                    worst = abs(log(cb))
                    worstAt = @sprintf("omega = %.2f eV, kappa = %d, %s:  C/B = %.4f",
                                       lineA.sharings[i].omega*27.211386, k[2], string(k[3]), cb)
                end
            end
            println(@sprintf("  %11.2f %6d %8s | %8.4f %8.4f %8.4f | %8.4f %8.4f | %8.4f",
                             lineA.sharings[i].omega*27.211386, k[2], string(k[3]), rA/law, rB/law, rC/law,
                             rB/rA, rC/rA, cb))
        end
    end
    println("-"^136)
    println(@sprintf("  CONVERGENCE:  %d of %d channel/sharing pairs have C/B within 5 %% of unity.", nAgree, nTotal))
    println("  worst departure:  " * worstAt)
    println("="^136)

    return( nothing )
end


report(lineA, lineB, lineC)
