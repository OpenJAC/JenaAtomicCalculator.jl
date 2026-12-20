#
# probe-pseudostateWidthAxes.jl
#
# PRIORITY ITEM 5: does the measured width of the He 2s2p resonance depend on an axis nobody is watching?
# TWO AXES, ONE INSTRUMENT, ONE VARIABLE AT A TIME:
#
#   mode `mesh`    ... fixed box and window, the radial mesh `hp` varied
#   mode `window`  ... fixed box and mesh, the WIDTH of `pseudostateWindow` varied about a fixed centre
#
# The two axes share both width estimators and both calibrations below, which is the whole reason they share
# a file: a width that moves on one axis has to be read against the SAME instrument on the other, and two
# probes with two separately-tuned estimators could not be compared at all.
#
# THE WINDOW AXIS WAS FOLDED INTO ITEM 5 ON 13-Dec-2026 and arrived from item 6(b), which proposed an odd
# `nSegments` so the window centre would not fall on a segment boundary, citing a width moving 12.9 -> 19.4 meV.
# THE BOUNDARY ATTRIBUTION WAS REFUTED -- segments are the half-open [eLo, eHi) with only the last closing at
# eHi, an exact partition, so the union is the window's spectrum for ANY partition, and applying the parity
# constraint returned BYTE-IDENTICAL output.  What moved the 12.9 -> 19.4 meV was the OTHER half of that same
# experiment: the window was narrowed from +-163 to +-87 meV at the same time.  **That was a one-variable
# claim tested by a two-variable experiment, and this probe is what tests it with one variable.**
#
# ITEM 5's OWN MEASUREMENT, 12-Dec-2026, BEFORE the item-4 fix: at a fixed pseudostate box (rbox 10000) and
# therefore a fixed local spacing of 13.08 meV, refining `hp` from 0.05 to 0.01 moved the measured width from
# 51.7 meV to 18.5 meV -- a factor 2.8 from the mesh alone.  Item 5's own DONE WHEN says the likelier outcome
# is that this is an artefact of item 4 and disappears once `sigma` is normalized per channel family.
#
# ------------------------------------------------------------------------------------------------------
# TWO WIDTH ESTIMATORS ARE REPORTED, AND REPORTING BOTH IS THE POINT RATHER THAN A HEDGE.
# ------------------------------------------------------------------------------------------------------
#   (A) THE WEIGHT WIDTH.  The bound, autoionizing 2s2p character is spread over several ladder states;
#       `weightOnReference` is how much of it each state carries.  The FWHM of that distribution over energy
#       IS the resonance width, in the Feshbach/Stieltjes sense.  IT NEVER TOUCHES `sigma`, SO THE ITEM-4 FIX
#       CANNOT MOVE IT.
#   (B) THE CROSS-SECTION WIDTH.  The FWHM of the resonance feature in sigma(E) from `crossSectionAt`.  This
#       one IS built from the density-of-states divisor, so the item-4 fix CAN move it.
#
#   So the two estimators separate the two candidate causes:
#       (B) moves with the mesh while (A) does not  ->  the dependence lived in the NORMALIZATION, and item 5
#                                                       closes as an artefact of item 4.
#       (A) moves with the mesh as well             ->  the mesh really does move the physics, item 5 SURVIVES
#                                                       and needs the two-axis recipe and the guard it asks for.
#
# WHAT THIS PROBE CANNOT SEE, stated because a detector owes this sentence: it measures ONE resonance in ONE
# system at ONE box.  A dependence that only appears for a deeper core hole, or for a resonance narrower
# than this one, is invisible here.  It also cannot distinguish "the width is right" from "the width is
# stable" -- stability along an axis is necessary for a quotable width and nowhere near sufficient.
# AND ONE FAILURE SPECIFIC TO THE WINDOW AXIS, which is the one that would read as good news: **a window so
# narrow that the resonance is no longer resolved reports `not resolved` rather than a wrong number, and a
# column of `not resolved` is NOT a demonstration of stability.**  Read N_eff and the stick count beside every
# width;  a spread of 1.00 computed over two rows that each resolved the feature is evidence, and the same
# 1.00 over rows carrying two samples above half maximum is not.
#
# RUN (from a scratch directory; it writes nothing):
#     julia --project=<JAC-root> <JAC-root>/tools/probe-pseudostateWidthAxes.jl mesh   [rbox] [hp ...] [--hw=X]
#     julia --project=<JAC-root> <JAC-root>/tools/probe-pseudostateWidthAxes.jl window [rbox] [hp] [halfWidth ...]
# e.g. a cheap harness check first, then the real measurement:
#     julia ... probe-pseudostateWidthAxes.jl mesh   200   0.05 0.01
#     julia ... probe-pseudostateWidthAxes.jl mesh   10000 0.05 0.02 0.01
#     julia ... probe-pseudostateWidthAxes.jl window 200   0.05 0.65 0.40 0.25
#     julia ... probe-pseudostateWidthAxes.jl window 10000 0.05 0.020 0.012 0.006
# The window half-widths are in Ha about a centre the probe DERIVES from the basis it has just built -- the
# measured resonance energy minus THIS basis's own ionization energy -- so every window contains the feature
# and only its WIDTH changes.  The centre is printed before any expensive work starts;  see the record below
# of what happened when it was hard-coded instead.
# At rbox 10000 use NARROW widths -- 0.020 0.012 0.006 -- and read the cost note above before widening them.
#
using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf, LinearAlgebra, Statistics

const PIP = JenaAtomicCalculator.PhotoIonizationPseudostates
const HA2EV = 27.211386245988

#  **THE WINDOW CENTRE IS DERIVED FROM THE CALCULATION, NEVER GIVEN, AND THAT IS THE WHOLE LESSON OF THE
#  FIRST ATTEMPT AT THIS MEASUREMENT.**  `pseudostateWindow` is the EJECTED ELECTRON's own energy, so the
#  centre is (resonance photon energy) - (ionization energy) -- and the ionization energy that matters is the
#  one THIS calculation produces, not the experimental one.  On 13-Dec-2026 the centre was hard-coded as
#  1.187 Ha from the measured He IP of 24.59 eV, while the probe's own basis gives an IP near 27.3 eV and so
#  puts the resonance near 1.087 Ha.  Every window then MISSED the feature by 0.1 Ha, the run reported the
#  resonance at 59.61 eV instead of 56.89 eV with estimator A unresolved at every setting, and a containment
#  guard written against the same hard-coded 1.187 PASSED -- because it compared the assumption with itself.
#  A guard that cannot fail is decoration.  The centre is now computed from `finalIonLevel - initialLevel`,
#  so the guard tests the window against the calculation and can genuinely refuse.
#
#  **AND READ THE COST BEFORE CHOOSING A WIDTH AT A LARGE BOX.**  The stick count is (window width)/(spacing)
#  and the spacing is pi*sqrt(2E)/rbox, so widening the window at a large box is expensive in a way that is
#  invisible in the arguments.  Measured (register C row 36): at rbox 10000 and hp 0.05 a 0.040 Ha window is
#  83 sticks and 48.7 s, while a 1.300 Ha window is ~2729 sticks per kappa, 2 h 24 m and **10.6 GB** -- which
#  on a 15 GB machine is an OOM kill that leaves NO error in the log, only a line that stops mid-sentence.
#  That is exactly how the first attempt at this measurement died, on 13-Dec-2026.  A width that is fine at
#  rbox 200 is not fine at rbox 10000: the harness check and the measurement need DIFFERENT widths, and the
#  widths are what must be re-chosen when the box changes, never carried over.

const RESONANCE_EV = 56.8856      # eV, the He 1s^2 -> 2s2p ^1P^o photon energy (Madden & Codling)
const GAMMA_MEV    = 38.0         # meV, its measured width -- the number item 38's feasibility law is fed

#  **`--hw=X` SETS THE MESH AXIS'S WINDOW HALF-WIDTH, AND WITHOUT IT THE MESH AXIS COULD NOT BE RUN AT A LARGE
#  BOX AT ALL** -- found 20-Dec-2026 while sizing item 2's re-measurement.  The mesh axis held its half-width at
#  the 0.65 Ha default with no argument reaching it, and this file's own cost note says a 1.3 Ha window at
#  rbox 10000 is 2 h 24 m and 10.6 GB, i.e. an OOM kill on a 15 GB machine.  So the one axis whose whole point is
#  a FIXED window could only be run at the one width that cannot be afforded where it matters.  The flag is named
#  rather than positional so that every command written before today still means what it said.
hwFlag = nothing
for  a in ARGS
    if  startswith(a, "--hw=")      hwFlag = parse(Float64, a[6:end])    end
end
posArgs = filter(a -> !startswith(a, "--"), ARGS)
mode   = length(posArgs) >= 1 ? lowercase(posArgs[1]) : "mesh"
mode in ("mesh", "window")  ||  error("probe-pseudostateWidthAxes.jl: first argument must be `mesh` or `window`, " *
                                      "not `$(mode)`;  the axis is named rather than inferred so that a run " *
                                      "cannot be read as the other one.")
psRbox = length(posArgs) >= 2 ? parse(Float64, posArgs[2]) : 10000.0

if  mode == "mesh"
    hpList  = length(posArgs) >= 3 ? parse.(Float64, posArgs[3:end]) : [0.05, 0.01]
    hpFixed = NaN;   hwList = [ isnothing(hwFlag) ? 0.65 : hwFlag ]
else
    hpFixed = length(posArgs) >= 3 ? parse(Float64, posArgs[3]) : 0.05
    hwList  = length(posArgs) >= 4 ? parse.(Float64, posArgs[4:end]) : [0.65, 0.40, 0.25]
    hpList  = [hpFixed]
    isnothing(hwFlag)  ||
        error("probe-pseudostateWidthAxes.jl: --hw= sets the MESH axis's fixed window half-width;  on the "  *
              "window axis the half-widths ARE the variable and are given positionally, so passing both "    *
              "would be two ways of saying one thing.")
end


"""
`halfMaximumWidth(xs::Array{Float64,1}, ys::Array{Float64,1})`
    ... measures the full width at half maximum of the single feature in `ys` sampled at `xs`, by walking
        outward from the maximum to the first point on each side that has fallen below half, and linearly
        interpolating the crossing between that point and its neighbour.  Returns a NamedTuple
        (width, centre, nAboveHalf, truncated); `width` is NaN and `truncated` true when the feature does not
        fall below half within the sampled range, which is the honest answer rather than a number read off an
        edge.  `nAboveHalf` counts the samples above half maximum, so that a width carried by one or two
        samples can be seen for what it is.
"""
function halfMaximumWidth(xs::Array{Float64,1}, ys::Array{Float64,1})
    length(xs) == length(ys)  ||  error("halfMaximumWidth(): xs and ys differ in length.")
    length(xs) >= 3           ||  return( (width=NaN, centre=NaN, nAboveHalf=0, truncated=true) )
    ipk  = argmax(ys);    half = ys[ipk] / 2
    half > 0                  ||  return( (width=NaN, centre=NaN, nAboveHalf=0, truncated=true) )

    #  walk left from the peak to the first sample below half, then interpolate the crossing
    iL = ipk
    while  iL > 1  &&  ys[iL] >= half      iL -= 1    end
    if  ys[iL] >= half      return( (width=NaN, centre=xs[ipk], nAboveHalf=count(>=(half), ys), truncated=true) )   end
    xL = xs[iL] + (half - ys[iL]) * (xs[iL+1] - xs[iL]) / (ys[iL+1] - ys[iL])

    iR = ipk
    while  iR < length(ys)  &&  ys[iR] >= half      iR += 1    end
    if  ys[iR] >= half      return( (width=NaN, centre=xs[ipk], nAboveHalf=count(>=(half), ys), truncated=true) )   end
    xR = xs[iR] + (half - ys[iR]) * (xs[iR-1] - xs[iR]) / (ys[iR-1] - ys[iR])

    return( (width = xR - xL, centre = xs[ipk], nAboveHalf = count(>=(half), ys), truncated = false) )
end


"""
`buildStructure(hp::Float64)`
    ... performs the SCF of neutral He and the frozen-orbital CI of the He+ final ion on a grid with the given
        `hp`, and returns the NamedTuple (grid, nModel, iMult, fMult, initialLevel, centre).  `centre` is the
        EJECTED-ELECTRON energy at which the 2s2p resonance sits FOR THIS CALCULATION, formed as the known
        resonance photon energy minus the ionization energy this basis actually produces -- which is the one
        quantity the first version of this probe got wrong by taking the experimental value instead.
        Separating this from `measureOne` is not only tidiness: the structure does not depend on the window at
        all, so the window axis would otherwise repeat an identical SCF for every setting.
"""
function buildStructure(hp::Float64)
    grid   = Radial.Grid( Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=hp, rbox=25.0 )
    nModel = Nuclear.Model(2.)

    iSettings = AsfSettings(AsfSettings(); scField=Basics.EOLField(), scfRoute=Basics.RotationRoute(60),
                            levelSelectionCI=LevelSelection(true,
                                symmetries=[LevelSymmetry(AngularJ64(0), Basics.plus),
                                            LevelSymmetry(AngularJ64(1), Basics.minus)]))
    iMult = SelfConsistent.performSCF([Configuration("1s^2"), Configuration("2p^2"), Configuration("2s 2p")],
                                      nModel, grid, iSettings; printout=false)
    initialLevel = iMult.levels[1]
    fMult = Hamiltonian.performCIwithFrozenOrbitals([Configuration("1s")], initialLevel.basis.orbitals, nModel,
                                                     grid, AsfSettings(); printout=false)
    ionizationEnergy = fMult.levels[1].energy - initialLevel.energy
    centre           = RESONANCE_EV/HA2EV - ionizationEnergy

    @printf("    structure at hp = %.3f:  ionization energy %.4f Ha = %.3f eV;  the %.4f eV resonance therefore\n",
            hp, ionizationEnergy, ionizationEnergy*HA2EV, RESONANCE_EV)
    @printf("    sits at an ejected-electron energy of %.4f Ha, and that is the window centre.\n", centre)
    centre > 0.  ||  error("buildStructure(): the derived window centre is $(centre) Ha, i.e. this basis puts " *
                           "the ionization energy ABOVE the resonance photon energy;  nothing can be measured.")

    return( (grid=grid, nModel=nModel, iMult=iMult, fMult=fMult, initialLevel=initialLevel, centre=centre) )
end


"""
`measureOne(st::NamedTuple, psRbox::Float64, halfWidth::Float64)`
    ... measures the He 2s2p resonance width by both estimators of this file's preamble, for ONE window
        half-width about the DERIVED centre `st.centre`, using the structure `st` built by `buildStructure`.
        A NamedTuple carrying both widths, the resonance position, the local spacing and the stick count is
        returned, so that the rows of one axis can be compared with one another.
"""
function measureOne(st::NamedTuple, psRbox::Float64, halfWidth::Float64)
    grid = st.grid;   nModel = st.nModel;   fMult = st.fMult;   initialLevel = st.initialLevel
    ppSet   = PIP.Settings(PIP.Settings(); multipoles=[E1], gauges=[UseCoulomb],
                           pseudostateWindow=(st.centre - halfWidth, st.centre + halfWidth),
                           pseudostateRbox=psRbox, printBefore=false)
    spectra = PIP.computeSpectra(fMult, initialLevel, nModel, grid, ppSet; output=true)
    spec    = spectra[ argmax([length(s.states) for s in spectra]) ]

    #  ---- estimator (A): the spread of the bound character over the ladder -----------------------------
    #  Energies are reported as PHOTON energies, i.e. above the initial level, so that the resonance position
    #  can be read against Madden & Codling's 56.8856 eV rather than as a total energy.
    e0   = initialLevel.energy
    eV   = [ (st.energy - e0) * HA2EV                for st in spec.states ]
    wRef = [ st.weightOnReference                    for st in spec.states ]
    wA   = halfMaximumWidth(eV, wRef)

    #  ---- estimator (B): the feature in the cross section ----------------------------------------------
    #  **THREE REPAIRS, 20-Dec-2026.  EACH ONE FIXES A COLUMN THAT WAS NOT THE QUANTITY IT WAS LABELLED WITH**,
    #  and all three were found by reading this probe's own output of 13/14-Dec-2026 rather than its code.
    #  Priority item 2 records that run and the numbers quoted below.
    ipk     = argmax(wRef)
    #  (i) THE FAMILY SPACING IS A MEDIAN OVER THE LADDER, NOT THE VALUE AT THE RESONANT STICK.  That stick is
    #      the embedded bound state, and its family assignment is an argmax over a sliver -- read there,
    #      `localSpacing` came out 2076/1883/1433 meV against a true 13.1 meV, a factor 110-160 high.  The
    #      value AT the peak is still returned separately, so the pathology stays visible instead of being
    #      quietly averaged away.
    allSp         = [ s.localSpacing * HA2EV  for s in spec.states ]
    spacingAtPeak = allSp[ipk]
    spacing       = median(allSp)
    #  (ii) THE POOLED SPACING IS A MEDIAN OF SUCCESSIVE GAPS, NOT A SPAN AVERAGE.  The returned set reaches
    #       1.8-3.1x past the window edges, so `(e[end]-e[1])/(n-1)` was set by a handful of outliers and
    #       implied a span three times the window's own.  A median of the gaps is immune to exactly that.
    eSorted = sort(eV)
    pooled  = length(eSorted) > 2 ? median(diff(eSorted)) : NaN
    #  The participation ratio (sum w)^2 / sum(w^2) is the effective NUMBER of ladder states carrying the bound
    #  character.  It is reported because an FWHM taken over two or three samples is not a measurement, and
    #  this quantity degrades gracefully where the FWHM simply becomes meaningless.
    sumW    = sum(wRef);   partic = sumW^2 / sum(abs2, wRef)
    #  (iii) THE SCAN IS CLAMPED TO THE LADDER ACTUALLY SAMPLED.  It used +-15 * (the spacing read at the peak),
    #        about +-31 eV at rbox 10000 -- 20-30x outside the window -- so `crossSectionAt` extrapolated out
    #        there and `halfMaximumWidth` found a half-crossing instead of refusing, returning 17114 meV: a
    #        width larger than the whole window it was measured in.  **That shape is what a reader should
    #        recognise**, and the clamp is what stops it being produced at all.
    lo, hi  = eV[ipk] - 15*spacing, eV[ipk] + 15*spacing
    lo, hi  = max(lo, minimum(eV)), min(hi, maximum(eV))
    scanE   = collect(range(lo, hi, length=601))
    sigma   = [ PIP.crossSectionAt(spec, e/HA2EV).Coulomb  for e in scanE ]
    #  the resonance sits on a slowly varying background; remove a straight line through the two ends so that
    #  the FEATURE rather than the background sets the half maximum
    bg      = [ sigma[1] + (sigma[end]-sigma[1]) * (e-scanE[1])/(scanE[end]-scanE[1])  for e in scanE ]
    feat    = abs.(sigma .- bg)
    wB      = halfMaximumWidth(scanE, feat)

    return( (hp = NaN, halfWidth = halfWidth, nSticks = length(spec.states), spacing = spacing, pooled = pooled,
             spacingAtPeak = spacingAtPeak,
             resPos = eV[ipk], wRefMax = wRef[ipk], sumW = sumW, partic = partic,
             widthA = wA.width, nA = wA.nAboveHalf, truncA = wA.truncated,
             widthB = wB.width, nB = wB.nAboveHalf, truncB = wB.truncated) )
end


println("\n", "="^118)
if  mode == "mesh"
    @printf("PROBE: priority item 5, the MESH axis -- does the resonance width depend on the radial mesh `hp`?\n")
    @printf("        box = %.1f a.u. (fixed);  window half-width = %.3f Ha (fixed);  meshes = %s\n",
            psRbox, hwList[1], string(hpList))
else
    @printf("PROBE: priority item 5, the WINDOW axis -- does the resonance width depend on the window WIDTH?\n")
    @printf("        box = %.1f a.u. (fixed);  mesh hp = %.3f (fixed);  half-widths = %s Ha,\n",
            psRbox, hpFixed, string(hwList))
    @printf("        about a centre DERIVED below from this calculation's own ionization energy\n")
end
println("="^118)

#  ONE VARIABLE MOVES PER RUN.  The settings list is built here rather than inside a loop over both axes, so
#  that a run cannot accidentally vary two things at once -- which is exactly the defect that put the window
#  axis on item 5 in the first place.
settings = mode == "mesh" ? [ (hp, hwList[1]) for hp in hpList ] :
                            [ (hpFixed, hw)   for hw in hwList ]

#  THE STRUCTURE IS BUILT ONCE PER MESH, NOT ONCE PER SETTING.  Along the window axis the mesh never changes,
#  so one structure serves every row -- and the derived window centre is then provably the same for all of
#  them, which is what makes the rows comparable at all.
structures = Dict{Float64,NamedTuple}()
rows = NamedTuple[]
for  (hp, hw) in settings
    st = get!(structures, hp) do
             @printf("\n>>> building the structure at hp = %.3f ...\n", hp);  flush(stdout)
             buildStructure(hp)
         end
    #  EVERY WINDOW MUST CONTAIN THE DERIVED CENTRE's FEATURE.  The centre comes from the calculation, so this
    #  test can actually fail -- unlike the version that compared a hard-coded centre with itself.
    hw > 0.  ||  error("probe-pseudostateWidthAxes.jl: a non-positive window half-width ($(hw) Ha) is not a window.")
    #  **THE FEASIBILITY VERDICT IS PRINTED BEFORE THE EXPENSIVE WORK, AND DELIBERATELY NOT DECLARED TO THE
    #  SETTINGS.**  `PhotoIonizationPseudostates.checkWidthFeasibility` (priority item 38) RAISES when the
    #  declared width cannot be resolved at the given box.  That is right for a production run and wrong here:
    #  this probe must still be able to REPRODUCE a measurement taken at an infeasible box, which is exactly
    #  what the 51.7 -> 18.5 meV mesh symptom of item 2 is.  So the same arithmetic is run and REPORTED.
    #  It is the one line of this output that decides whether estimator A can mean anything: on 13/14-Dec-2026
    #  three and a half hours of compute went on a basis that could not carry the answer, at rbox 10000 against
    #  the 10235 a.u. this law asks for.
    gammaHa  = GAMMA_MEV/1000 / HA2EV
    spHa     = pi * sqrt(2*max(st.centre, 1.0e-6)) / psRbox
    nInGamma = gammaHa / spHa
    rboxNeed = 3pi * sqrt(2*max(st.centre, 1.0e-6)) / gammaHa
    @printf("\n    FEASIBILITY at rbox %.0f: spacing %.3f meV, so Gamma = %.1f meV holds %.2f pseudostates where\n",
            psRbox, spHa*HA2EV*1000, GAMMA_MEV, nInGamma)
    @printf("    about three are needed -- this box %s (the law asks for rbox >= %.0f a.u.).\n",
            nInGamma >= 3 ? "SUFFICES" : "CANNOT RESOLVE THE WIDTH", rboxNeed)
    mode == "mesh" ? @printf("\n>>> hp = %.3f ... ", hp) :
                     @printf("\n>>> window = (%.4f, %.4f) Ha about the derived centre %.4f, width %.4f ... ",
                             st.centre-hw, st.centre+hw, st.centre, 2hw)
    flush(stdout)
    t0 = time();   r = measureOne(st, psRbox, hw);   push!(rows, (; r..., hp = hp))
    @printf("done in %.0f s\n", time()-t0);  flush(stdout)
end

axisName = mode == "mesh" ? "    hp  " : " window "
println("\n  ", "-"^130)
println("  $(axisName) sticks  family[meV] pooled[meV]  peak[meV]  resonance[eV]  maxW   sumW  N_eff   width A [meV]    width B [meV]")
println("                                                                                  (bound char.)   (cross sec.)")
println("  ", "-"^130)
for  r in rows
    sA = r.truncA ? "  not resolved" : @sprintf("%9.2f (%2d)", r.widthA*1000, r.nA)
    sB = r.truncB ? "  not resolved" : @sprintf("%9.2f (%2d)", r.widthB*1000, r.nB)
    lbl = mode == "mesh" ? @sprintf("%7.3f", r.hp) : @sprintf("%7.3f", 2*r.halfWidth)
    @printf("  %s %7d %11.3f %11.3f %10.1f %14.5f %6.3f %6.3f %6.2f  %s  %s\n",
            lbl, r.nSticks, r.spacing*1000, r.pooled*1000, r.spacingAtPeak*1000,
            r.resPos, r.wRefMax, r.sumW, r.partic, sA, sB)
end
println("  ", "-"^130)
println("  family/pooled is the item-4 check: with n kappas pooled the family spacing should be about n times")
println("  the pooled one.  N_eff = (sum w)^2/sum(w^2) is the effective number of ladder states carrying the")
println("  2s2p bound character -- the resonance is only resolved at all once N_eff is comfortably above 1.")
println("  The bracketed number is how many samples lie above half maximum; a width carried by one or two")
println("  samples is a sampling artefact rather than a measurement.")

if  length(rows) >= 2
    fA = [r.widthA for r in rows];   fB = [r.widthB for r in rows]
    okA = all(!isnan, fA);           okB = all(!isnan, fB)
    axis = mode == "mesh" ? "MESHES" : "WINDOW WIDTHS"
    @printf("\n  SPREAD ACROSS THE %s (max/min, so 1.00 means no dependence at all):\n", axis)
    okA ? @printf("    estimator A, the bound character  : %6.2f\n", maximum(fA)/minimum(fA)) :
          println("    estimator A, the bound character  :  not resolved at every setting")
    okB ? @printf("    estimator B, the cross section    : %6.2f\n", maximum(fB)/minimum(fB)) :
          println("    estimator B, the cross section    :  not resolved at every setting")
    #  A SPREAD COMPUTED OVER ROWS THAT DID NOT RESOLVE THE FEATURE IS NOT EVIDENCE, and the one failure that
    #  would read as good news here is a flat column of widths that each rest on too few samples.
    #  **THE CHECK COVERS BOTH ESTIMATORS AND THAT IS NOT SYMMETRY FOR ITS OWN SAKE.**  The first version
    #  tested only B, and the very first run it was pointed at returned an A-column resting on TWO samples
    #  with a spread of 1.01 -- which reads as "no window dependence" and is in fact "no measurement".  The
    #  two estimators are sampled quite differently -- A over the ladder's own sticks, B over a 601-point
    #  scan -- so A is the one that goes thin first, and testing only B is testing the wrong half.
    thinA = count(r -> !r.truncA && r.nA <= 2, rows)
    thinB = count(r -> !r.truncB && r.nB <= 2, rows)
    for  (n, which, what) in ((thinA, "A", "bound-character"), (thinB, "B", "cross-section"))
        if  n > 0
            @printf("\n  WARNING: %d row(s) carry an estimator-%s %s width resting on <= 2 samples above half\n",
                    n, which, what)
            println("  maximum.  Those are sampling artefacts, not measurements, and the spread printed above")
            println("  must NOT be read over them -- a flat column of artefacts is not a demonstration of")
            println("  stability.  For estimator A the remedy is a denser ladder, i.e. a larger box.")
        end
    end
    if  mode == "mesh"
        println("\n  ITEM 5 REPORTED A FACTOR OF 2.8 BEFORE THE ITEM-4 FIX, at rbox 10000 between hp 0.05 and 0.01.")
        println("  Read the two spreads against that, and against each other -- which estimator carries the")
        println("  dependence is what decides whether item 5's MESH half closes or survives.")
    else
        println("\n  ITEM 6(b) SAW 12.9 -> 19.4 meV, a factor 1.50, WHEN THE WINDOW NARROWED BY 1.87 -- but it moved")
        println("  the segmentation at the same time, so that factor is a two-variable result.  This run moves the")
        println("  window ALONE.  A spread near 1.00 over rows that each resolved the feature closes item 5's")
        println("  window half;  anything larger is the convergence axis the item suspects, and the range over")
        println("  which it holds is then what gets documented and recorded in the `Spectrum` output.")
    end
end
println("="^118)
