#
println("Aw) Apply & test whether DHF and growing correlation bind a negative ion (electron affinity): H^- as the correlation-dominated case.")
#
# Competition-list item C26 (negative ions and correlation-dominated neutrals): the capability other codes have
# and JAC does not yet demonstrate is a CORRECT electron affinity for a system where plain DHF is known to fail.
# This file starts with the baseline (branch a) and is meant to grow a correlation ladder in later branches once
# the baseline is judged -- nothing beyond branch a exists yet.

if  true
    # Last visit:  25-Dec-2026
    # Branch a (DHF baseline): can single-configuration DHF bind the second electron of H^-?  H^- ([He]-like
    #   1s^2, ^1S_0) is the textbook correlation-dominated anion -- two electrons, no fine structure, and the
    #   comparison threshold is just H(1s), the simplest one-electron DHF there is.  The literature electron
    #   affinity is 0.754195(19) eV = 0.0277175 Ha (Lykke, Murray & Lineberger, Phys. Rev. A 43, 6104 (1991)),
    #   i.e. E(H^-) = E(H) - 0.0277175 Ha.
    # EXPECTATION, stated before running: single-CSF DHF should come out UNBOUND, E(H^-) > E(H), reproducing the
    #   textbook restricted-HF failure (nonrelativistic HF gives E(H^-) ~ -0.4879 Ha against the -0.5 Ha
    #   threshold -- unbound by about 0.012 Ha). A bound result here would itself be the interesting finding and
    #   would need checking rather than taken at face value.
    # BOX NOTE (Rule 12), AND IT TURNED INTO THE REAL FINDING OF THIS BRANCH.  `Basics.recommendedGrid`
    #   floors Z_eff at 1.0 for ANY configuration (module-BasicsAZ-inc-QZ.jl, Basics.shellTurningPointMax),
    #   so it sizes H^-'s box exactly as it would size neutral H.  At the default box (tailFactor=16, rbox
    #   18.1 a.u.) the automatic box-adequacy check already fires: "BOX TOO SMALL ... 1s_1/2 reaches
    #   17.82 a.u. of a 18.1 a.u. box (extent/box = 0.985)" -- but that run DOES converge cleanly (self-
    #   cons'cy 1.7e-7 after 17 iterations), so it is kept as the reported baseline below.
    #   **ENLARGING THE BOX DOES NOT FIX IT, AND DOES NOT SETTLE ON A STABLE NUMBER:** tailFactor 16/20/24
    #   (rbox 18.1/22.3/26.1 a.u.) all converge cleanly and give E(H^-) = -0.478904/-0.475776/-0.472751 Ha --
    #   MONOTONICALLY DRIFTING AWAY from the -0.5 Ha threshold as the box grows -- and tailFactor >= 30
    #   (rbox >= 32 a.u.) FAILS TO CONVERGE AT ALL under the default settings.
    #   **A DAMPING/MIXING FIX WAS CHECKED FOR AND RULED OUT, 19-Dec-2026.** Anderson mixing is already the
    #   software default (`GBL_SCF_ANDERSON_DEPTH = 2`, module-SelfConsistent.jl), not a plain Picard
    #   iteration as first assumed. An explicit depth sweep at tailFactor=30 (depth 0, 2, 5) gives THREE
    #   mutually-disagreeing, non-converged outcomes rather than one stable answer: depth=0 locks into an
    #   EXACT period-2 limit cycle (self-cons'cy pinned at 1.3141, the orbital energy alternating
    #   -0.413369/+0.056104 a.u. every iteration, forever); depth=2 oscillates irregularly with no decay
    #   (self-cons'cy spiking to 2.11, ending at 0.413 after 60 iterations); depth=5 lands on a third,
    #   differently-chaotic trajectory whose cutoff state is nearly unbound (+0.039 a.u.), trips the box
    #   guard the other two depths did not (extent/box = 0.994, "NOT adequate"), and gives a total energy
    #   (-0.114864 Ha) three to four times further from either depth-0 or depth-2's number than those two are
    #   from each other. So raising the Anderson depth does not stabilize anything -- it only changes which
    #   point of the chaos gets frozen when the iteration cap is hit.
    #   READING: a single-CSF mean field that does not truly bind the second electron has no genuine discrete
    #   eigenstate for a box-grid representation to converge to, unlike a fixed localized (Gaussian/Slater)
    #   basis, which has no box edge for the state to leak toward -- consistent across both the box-size
    #   sweep and the damping sweep.  **POSTPONED ON THE MAINTAINER'S INSTRUCTION, 19-Dec-2026, as challenges-
    #   list item S53 -- do not chase a fix here without first reading that entry**, since any correlation
    #   ladder built on top of an unstable single-CSF baseline would inherit the same instability, and the
    #   numbers below are NOT a result (no electron affinity, no baseline energy) until S53's condition for
    #   return is met.
    nmH     = Nuclear.Model(1.0, Nuclear.PointNucleus())
    confH   = [Configuration("1s^1")]
    confHm  = [Configuration("1s^2")]
    gridH   = Basics.recommendedGrid(confH,  nmH)
    gridHm  = Basics.recommendedGrid(confHm, nmH)

    wH      = Atomic.Computation(Atomic.Computation(), name="Aw-a-H-1s1-DFS",      grid=gridH,  nuclearModel=nmH, configs=confH)
    wHm     = Atomic.Computation(Atomic.Computation(), name="Aw-a-Hminus-1s2-DFS", grid=gridHm, nuclearModel=nmH, configs=confHm)

    outH    = perform(wH;  output=true)
    outHm   = perform(wHm; output=true)

    mpH     = outH[ JenaAtomicCalculator.ResultKeys.Multiplet]
    mpHm    = outHm[JenaAtomicCalculator.ResultKeys.Multiplet]

    eH      = mpH.levels[1].energy
    eHm     = mpHm.levels[1].energy
    ea_Ha   = eH - eHm
    ea_eV   = ea_Ha * 27.211386245988

    println(">> [Branch a] E(H, 1s^1)       = $eH  Ha")
    println(">> [Branch a] E(H^-, 1s^2)     = $eHm  Ha")
    println(">> [Branch a] electron affinity = E(H) - E(H^-) = $ea_Ha Ha = $ea_eV eV" *
            "  (literature 0.0277175 Ha = 0.754195 eV; NEGATIVE here means single-CSF DHF does NOT bind H^-)")
    println(">> [Branch a] NOTE: this default-box number is part of a box-size-dependent drift that the")
    println(">>   code does not converge past tailFactor ~ 24 -- see challenges-list item S53, POSTPONED.")

end
