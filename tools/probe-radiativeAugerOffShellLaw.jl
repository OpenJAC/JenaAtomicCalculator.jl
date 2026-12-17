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

#  THE NUMBER OF SHARINGS IS AN ARGUMENT, because the question the scan answers changes with it.  Twelve points
#  resolve the 1/omega law across the band;  they CANNOT distinguish a jagged function of omega from a smooth one
#  that varies faster than the sampling, and the l = 1 channels scattered at sharings where the pole census found no
#  denominator below 1.0 a.u.  A denser grid settles that: a smooth but rapidly varying curve means the sampling was
#  too coarse, while jumps between ADJACENT fine points mean it is not the sampling.  Pass a bare integer to set it.
const _nshareArgs = [parse(Int, a)  for a in ARGS  if  occursin(r"^[0-9]+$", a)]
const NSHARE      = isempty(_nshareArgs) ? 12 : _nshareArgs[1]

#  THE WIDTH IS GIVEN IN eV ON THE COMMAND LINE, `width=0.05`, and converted here;  eV because that is the unit an
#  autoionization width is quoted in, and a. u. is what the denominator wants.  Zero leaves the sum undamped, which is
#  what every run of this probe before the width existed did.  The levels that produce the resonance of this band sit
#  about 93 eV above the final ground state, hence in the VALENCE block rather than the 1s-hole block at 869-941 eV;
#  they are 1s^2 2s^2 2p^3 3l states lying above the Ne^3+ threshold, so they autoionize and carry widths of order
#  0.01 to 0.1 eV -- which is 4e-4 to 4e-3 a.u., squarely comparable to the smallest denominator of 2.66e-4 a.u.  The
#  width is therefore not a numerical fudge at this scale but the quantity that decides the answer.
#  SEVERAL WIDTHS MAY BE GIVEN, `width=0.05,0.5,2.5`, and they are swept in ONE run over ONE pair of Green
#  expansions -- which is the whole economy of it, since generating those costs more than an arm does.  A sweep is what
#  the question needs rather than a single value: at 0.05 eV the resonance of this band was damped by only 13 %, because
#  the smallest denominator is 2.7e-4 a.u. while the CLUSTER around it reaches out to 8.5e-2, so a width that covers the
#  nearest level leaves the other eight almost untouched.  Whether the enhancement is then physical or not is decided by
#  how it SCALES with Gamma, and that takes more than one point.
const _widthArgs = [parse.(Float64, split(replace(a, "width=" => ""), ","))  for a in ARGS  if  startswith(a, "width=")]
const WIDTHSEV   = isempty(_widthArgs) ? [0.0] : _widthArgs[1]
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
#  ARM C IS OPTIONAL, run with `wide` on the command line.  It costs 355 s against arm B's 88 s and it has already
#  answered its question -- 60 of 72 channel/sharing pairs converged to 5 %, the failures being one truncation-limited
#  sharing and three near-cancellation points -- so it is not re-run for a question about magnitudes, which it cannot
#  answer any better than arm B can.
const RUNWIDE = "wide" in ARGS
greenWide  = GreenChannel[]
if  RUNWIDE
    fRepWide = Representation("final-ion Green expansion, wide", nm, Radial.Grid(true),
                              [Configuration("1s^2 2s^2 2p^4")],
                              GreenExpansion( AtomicState.DampedSpaceCI(), Basics.DeExciteSingleElectron(), fSymmetries,
                                              3, GreenSettings(4, [0, 1, 2], 0.01, true, LevelSelection()) ) )
    greenWide = generate(fRepWide, output=true)[ResultKeys.GreenChannels]
end

println(@sprintf(">>> FINAL-ION EXPANSIONS:  arm B has %d channels / %d levels;  arm C has %d channels / %d levels.",
                 length(greenFinal), sum(length(c.gMultiplet.levels)  for c in greenFinal),
                 length(greenWide),  isempty(greenWide) ? 0 : sum(length(c.gMultiplet.levels)  for c in greenWide)))
flush(stdout)

function runLine(label::String, gFinal::Array{GreenChannel,1}; widthEv::Float64 = 0.0)
    sett = RadiativeAuger.Settings([E1], [JAC.UseCoulomb, JAC.UseBabushkin], green, gFinal, widthEv/27.211386, NSHARE,
                                   1.0, 1, false, CoulombInteraction(), LineSelection(true, indexPairs=[(1,1)]))
    comp = Atomic.Computation(Atomic.Computation(), name="Ne K-LL radiative Auger, " * label, grid=grid,
                              nuclearModel=nm, initialConfigs=[Configuration("1s 2s^2 2p^6")],
                              finalConfigs  =[Configuration("1s^2 2s^2 2p^4")], processSettings = sett )
    t0   = time()
    line = perform(comp, output=true)[RadiativeAuger.Settings][1]
    println(@sprintf(">>> LAW ARM %s: %d sharings, %.1f s", label, length(line.sharings), time()-t0))
    flush(stdout)
    return( line )
end

println(@sprintf(">>> INTERMEDIATE WIDTHS TO SWEEP [eV]:  %s", join(WIDTHSEV, ", ")))
flush(stdout)

lineA  = runLine("A (one ordering)", GreenChannel[])
#  arm B is run once per width;  the FIRST width is the one the tables (1)-(3) report, the rest feed the sweep.
linesB = [runLine(@sprintf("B (both, 138 levels, Gamma = %.4f eV)", w), greenFinal; widthEv=w)  for w in WIDTHSEV]
lineB  = linesB[1]
lineC  = RUNWIDE ? runLine("C (both, 445 levels)", greenWide; widthEv=WIDTHSEV[1]) : nothing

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
    dE   = lineA.initialLevel.energy - lineA.finalLevel.energy
    arms = isnothing(lineC) ? [("A", lineA), ("B", lineB)] : [("A", lineA), ("B", lineB), ("C", lineC)]
    println("\n", "="^136)
    println("  THE OFF-SHELL LAW, ON SHELL -- item 3.  law(omega) = 0.982 * (E_i - E_f) / omega, the one-ordering form")
    println("="^136)
    println(@sprintf("  E_i - E_f = %.4f a.u. = %.2f eV", dE, dE*27.211386))

    #  (1) the two estimators side by side, per sharing and per arm.
    println("\n  (1) THE SUMMED PROXY AGAINST THE PER-CHANNEL RATIOS.  `spread` is max/min of the per-channel ratio;")
    println("      it is 1.00 exactly where the proxy is exact.  `#` counts the channels that carry a ratio at all:")
    println("      ALL ARMS MUST AGREE, or they do not span the same channel space and nothing below compares.")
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

    #  (2) the exact per-channel ratio against the law.  With arm C present, `C / B` is also the convergence test.
    println("\n  (2) THE EXACT PER-CHANNEL RATIO AGAINST THE LAW." *
            (isnothing(lineC) ? "" : "  `C / B` is the convergence test:  1.00 at"))
    isnothing(lineC)  ||  println("      every point means arm B's scatter is structure, not a truncated sum.")
    hdr = @sprintf("  %11s %6s %8s | %8s %8s", "omega [eV]", "kappa", "symt", "A / law", "B / law")
    hdr = hdr * (isnothing(lineC) ? @sprintf(" | %8s", "B / A") : @sprintf(" %8s | %8s %8s | %8s", "C / law", "B / A",
                                                                          "C / A", "C / B"))
    println(hdr)
    nAgree = 0;   nTotal = 0;   worst = 0.0;   worstAt = "none"
    for  i  in  1:length(lineA.sharings)
        law = 0.982 * dE / lineA.sharings[i].omega
        tA  = channelRatios(lineA.sharings[i])
        dB  = Dict(t[1] => t[4]  for t in channelRatios(lineB.sharings[i]))
        dC  = isnothing(lineC) ? Dict{Any,Float64}() : Dict(t[1] => t[4]  for t in channelRatios(lineC.sharings[i]))
        for  t  in  tA
            k = t[1];    haskey(dB, k)  ||  continue
            rA = t[4];   rB = dB[k]
            row = @sprintf("  %11.2f %6d %8s | %8.4f %8.4f", lineA.sharings[i].omega*27.211386, k[2], string(k[3]),
                           rA/law, rB/law)
            if  isnothing(lineC)
                row = row * @sprintf(" | %8.4f", rB/rA)
            else
                haskey(dC, k)  ||  continue
                rC = dC[k];   cb = rB > 0.0 ? rC/rB : NaN
                if  isfinite(cb)
                    nTotal = nTotal + 1
                    abs(cb - 1.0) < 0.05  &&  (nAgree = nAgree + 1)
                    if  abs(log(cb)) > worst
                        worst   = abs(log(cb))
                        worstAt = @sprintf("omega = %.2f eV, kappa = %d, %s:  C/B = %.4f",
                                           lineA.sharings[i].omega*27.211386, k[2], string(k[3]), cb)
                    end
                end
                row = row * @sprintf(" %8.4f | %8.4f %8.4f | %8.4f", rC/law, rB/rA, rC/rA, cb)
            end
            println(row)
        end
    end
    if  !isnothing(lineC)
        println("-"^136)
        println(@sprintf("  CONVERGENCE:  %d of %d channel/sharing pairs have C/B within 5 %% of unity.", nAgree, nTotal))
        println("  worst departure:  " * worstAt)
    end

    reportMagnitudes(lineA, lineB)
    reportWidthSweep(lineA, linesB)
    println("="^136)

    return( nothing )
end


#  (3) THE MAGNITUDES THEMSELVES, GROUPED BY CHANNEL -- and the grouping is the point.  Tables (1) and (2) are grouped
#  by SHARING, which is right for comparing arms at one omega and wrong for asking whether a quantity varies smoothly
#  ALONG omega;  here each channel's series reads straight down the column.
#
#  WHAT THIS DISCRIMINATES, and it is the whole reason for printing a magnitude rather than a ratio.  Three of the six
#  channels -- the l = 1 partial waves kappa = -2 and kappa = 1 -- give a two-ordering gauge ratio that swings by two
#  orders of magnitude between adjacent sharings while being CONVERGED to a few percent against a 3.2x wider final-ion
#  expansion.  A ratio cannot say which of its two parts moved, so:
#    * |A_Babushkin| dips smoothly through a minimum while |A_Coulomb| steps smoothly  -> a GENUINE CANCELLATION ZERO
#      of the total length amplitude, the two orderings cancelling;  the ratio spike is then an artifact of dividing by
#      a number that legitimately passes through zero, and the physics is sound.
#    * BOTH magnitudes jump together                                                   -> not a zero, and the term is
#      doing something structural that this series has not yet identified.
#  `step` is each magnitude divided by its value at the previous sharing, which is what makes a jump visible as a
#  number rather than as an impression.
function reportMagnitudes(lineA, lineB)
    println("\n  (3) THE AMPLITUDE MAGNITUDES, BY CHANNEL.  `step` = this sharing's value over the previous one;")
    println("      a cancellation zero shows as |A_Bab| stepping DOWN then UP while |A_Cou| steps smoothly.")
    keys6 = [t[1]  for t in channelRatios(lineA.sharings[1])]
    for  k  in  keys6
        l = k[2] > 0 ? k[2] : -k[2] - 1
        println(@sprintf("\n    --- kappa = %d  (l = %d, %s),  total symmetry %s", k[2], l,
                         l == 1 ? "the ratio SCATTERED here on 17-Dec" : "the ratio was smooth here",
                         string(k[3])))
        println(@sprintf("    %11s | %11s %7s %11s %7s | %11s %7s %11s %7s", "omega [eV]", "A: |A_Cou|", "step",
                         "A: |A_Bab|", "step", "B: |A_Cou|", "step", "B: |A_Bab|", "step"))
        prev = Dict{String,Float64}()
        for  i  in  1:length(lineA.sharings)
            row = @sprintf("    %11.2f |", lineA.sharings[i].omega*27.211386)
            for  (tag, line)  in  [("A", lineA), ("B", lineB)]
                d = Dict(t[1] => t  for t in channelRatios(line.sharings[i]))
                if  !haskey(d, k)    row = row * @sprintf(" %11s %7s %11s %7s |", "-", "-", "-", "-");    continue    end
                aC = d[k][2];   aB = d[k][3]
                for  (nm, v)  in  [(tag*"C", aC), (tag*"B", aB)]
                    st  = haskey(prev, nm) && prev[nm] > 0.0 ? v/prev[nm] : NaN
                    row = row * @sprintf(" %11.4e %7.3f", v, st)
                    prev[nm] = v
                end
                row = row * " |"
            end
            println(row)
        end
    end

    return( nothing )
end


#  (4) HOW THE RESONANCE SCALES WITH THE WIDTH, which is what decides whether it is physics or arithmetic.
#
#  A pole regularised by a width contributes |1/(den + i Gamma/2)|, so a sharing sitting EXACTLY on one has its
#  contribution fall as 1/Gamma while a sharing far from any pole does not move at all.  Between those two the
#  behaviour says which it is:
#    * the resonant sharing's RATE falls roughly as 1/Gamma^2 (a rate being an amplitude squared) and the others stand
#      still                   -> the enhancement was the POLE, and the width is doing exactly its job;
#    * the resonant sharing barely moves across a decade of Gamma
#                              -> the enhancement is NOT carried by the near-degenerate level but by the CLUSTER around
#                                 it, which no width of physical size reaches;  the resonance is then a real feature of
#                                 the process -- a cascade through those levels -- and is to be REPORTED as physics
#                                 rather than damped away;
#    * the BAND TOTAL moves strongly with Gamma
#                              -> no band-integrated number is meaningful at any width yet, because the quadrature is
#                                 sampling a Lorentzian it cannot resolve.
#  THE THIRD READING IS THE ONE TO WATCH, and it is the easiest to mistake for the first.  A 12-point Gauss rule over an
#  810 eV band cannot resolve a feature 0.05 eV wide, so a band total that depends on Gamma is telling us about the GRID
#  and not about the atom.
function reportWidthSweep(lineA, linesB)
    length(linesB) < 2  &&  return( nothing )
    println("\n  (4) THE WIDTH SWEEP.  Babushkin differential rate per sharing, one column per Gamma;  `vs A` is the")
    println("      two-ordering rate over the one-ordering rate at the same sharing, so 1.00 means the second ordering")
    println("      changed nothing there.")
    hdr = @sprintf("  %11s | %13s |", "omega [eV]", "A, undamped")
    for  w  in  WIDTHSEV    hdr = hdr * @sprintf(" %13s %7s |", @sprintf("G=%.3f eV", w), "vs A")    end
    println(hdr)
    tA = sum(sh.weight * sh.differentialRate.Babushkin  for sh in lineA.sharings)
    for  i  in  1:length(lineA.sharings)
        rA  = lineA.sharings[i].differentialRate.Babushkin
        row = @sprintf("  %11.2f | %13.6e |", lineA.sharings[i].omega*27.211386, rA)
        for  line  in  linesB
            rB  = line.sharings[i].differentialRate.Babushkin
            row = row * @sprintf(" %13.6e %7.3f |", rB, rA > 0.0 ? rB/rA : NaN)
        end
        println(row)
    end
    println("  " * "-"^(29 + 23*length(linesB)))
    row = @sprintf("  %11s | %13.6e |", "BAND TOTAL", tA)
    for  line  in  linesB
        tB  = sum(sh.weight * sh.differentialRate.Babushkin  for sh in line.sharings)
        row = row * @sprintf(" %13.6e %7.3f |", tB, tA > 0.0 ? tB/tA : NaN)
    end
    println(row)

    return( nothing )
end


report(lineA, lineB, lineC)
