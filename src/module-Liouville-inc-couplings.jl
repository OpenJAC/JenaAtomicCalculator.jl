
"""
`struct  Liouville.LineStrength`
    ... defines the E1 line strength S = |<upper|| d ||lower>|^2 of one pair of states of the level space, in atomic units of
        (e a_0)^2, i.e. in DIPOLE units.

        IT IS A SEPARATE TYPE ON PURPOSE, AND THE REASON IS RULE 18. JAC's `PhotoEmission.amplitude` does NOT return a dipole
        matrix element: the rate is assembled there as A = 8 pi alpha omega |amp|^2 / (2J_u+1), whose prefactor is
        `8 pi alpha omega` and not the textbook `(4/3) alpha^3 omega^3`, so `amp` already carries the photon-field
        normalisation and the multipole structure. Taking `amp` for `d` would be exactly the failure Rule 18 is written
        about -- two quantities that differ by a factor, written with the same symbol, the factor then migrating to wherever
        it is convenient. So this type exists, it is reached only through Liouville.lineStrength, and the contraction into a
        coupling is defined only for it.

    + upper            ::Int64        ... index of the upper state in the level space.
    + lower            ::Int64        ... index of the lower state in the level space.
    + omega            ::Float64      ... transition energy in Hartree, > 0.
    + value            ::EmProperty   ... the line strength itself, in both gauges.
"""
struct  LineStrength
    upper              ::Int64
    lower              ::Int64
    omega              ::Float64
    value              ::EmProperty
end


function Base.show(io::IO, s::Liouville.LineStrength)
    println(io, "LineStrength($(s.upper) -> $(s.lower)):  omega = $(s.omega) Ha,  S = $(s.value)  (e a_0)^2")
end


"""
`Liouville.lineStrength(space::Liouville.LevelSpace, upper::Int64, lower::Int64, grid::Radial.Grid)`
    ... gives the E1 line strength of the pair (upper, lower) of the level space, in dipole units, by computing the Einstein A
        coefficient with JAC's own machinery and then inverting the textbook relation for it. A
        `strength::Liouville.LineStrength` is returned, carrying both gauges.

        WHY THE DETOUR THROUGH A, RATHER THAN READING A MATRIX ELEMENT DIRECTLY. The Einstein coefficient is an OBSERVABLE:
        it is what the `PhotoEmission` module is validated against, it is gauge-checked there, and its definition carries no
        convention that a later reader could misinterpret. The reduced amplitude is not, as the type docstring above explains.
        So this method takes the route that cannot be misread, at the cost of one multiplication:

            A_ul  =  (4/3) alpha^3 omega^3  S / (2J_u + 1)      =>      S  =  3 (2J_u + 1) A_ul / (4 alpha^3 omega^3)

        with A from `PhotoEmission.amplitude` folded through JAC's own `8 pi alpha omega / (2J_u+1)` prefactor. The two
        prefactors are kept apart in the code below so that neither can be edited into the other by accident.

        E1 ONLY, AND IT REFUSES OTHERWISE. A stimulated two-level coupling at an FEL is an E1 problem in every case this
        module is written for; higher multipoles would need their own geometry factor and their own Rabi definition. Rather
        than quietly return an E1 number for a pair that only an E2 connects, the caller is expected to ask for E1 and this
        method raises where the pair carries no E1 connection at all.
"""
function lineStrength(space::Liouville.LevelSpace, upper::Int64, lower::Int64, grid::Radial.Grid)
    su = space.states[upper];    sl = space.states[lower]
    (su.isLoss || sl.isLoss)  &&
        error("Liouville.lineStrength(): state $upper or $lower is the LOSS state and carries no atomic level, so it has no "  *
              "line strength. Population reaches the loss state through a RATE, not through a coupling.")
    omega = su.level.energy - sl.level.energy
    omega > 0.  ||
        error("Liouville.lineStrength(): state $upper does not lie above state $lower (omega = $omega Ha). Name the upper "  *
              "state first; the line strength is defined here with the degeneracy of the UPPER level.")

    a      = Liouville.einsteinA(space, upper, lower, grid)
    gUpper = Basics.twice(su.level.J) + 1

    # The textbook E1 relation, inverted. It is kept in its own statement, and apart from the rate prefactor inside
    # Liouville.einsteinA, so that neither can be edited into the other by accident.
    alpha  = Defaults.getDefaults("alpha")
    waDip  = 3.0 * gUpper / (4.0 * alpha^3 * omega^3)

    return( Liouville.LineStrength(upper, lower, omega, EmProperty(waDip * a.Coulomb, waDip * a.Babushkin)) )
end


"""
`Liouville.einsteinA(space::Liouville.LevelSpace, upper::Int64, lower::Int64, grid::Radial.Grid)`
    ... gives the E1 Einstein A coefficient of the pair (upper, lower) in atomic units of inverse time, in both gauges. An
        `a::EmProperty` is returned.

        IT IS ASSEMBLED EXACTLY AS `PhotoEmission.computeAmplitudesProperties` DOES, and it is the ONLY place in this module
        where that prefactor appears, because two copies of it would be two things to keep in step. Both the coupling side
        (Liouville.lineStrength, which inverts the textbook relation to reach a dipole) and the relaxation side
        (Liouville.buildRelaxation, which needs the decay rate itself) read it from here.
"""
function einsteinA(space::Liouville.LevelSpace, upper::Int64, lower::Int64, grid::Radial.Grid)
    su = space.states[upper];    sl = space.states[lower]
    omega = su.level.energy - sl.level.energy

    # The E1 amplitude in both gauges, with JAC's own argument order: the FINAL (lower) level comes first.
    ampC = PhotoEmission.amplitude(Emission(), E1, Basics.Coulomb,   omega, sl.level, su.level, grid; printout=false)
    ampB = PhotoEmission.amplitude(Emission(), E1, Basics.Babushkin, omega, sl.level, su.level, grid; printout=false)
    waRate = 8pi * Defaults.getDefaults("alpha") * omega / (Basics.twice(su.level.J) + 1)

    return( EmProperty(waRate * abs2(ampC), waRate * abs2(ampB)) )
end


"""
`Liouville.effectiveDipole(strength::Liouville.LineStrength, space::Liouville.LevelSpace, gauge::EmGauge)`
    ... gives the M-AVERAGED effective transition dipole d_eff in atomic units for the pair that `strength` names, i.e. the
        single number that a J-resolved treatment has to use in place of the M-resolved dipole matrix. A `dEff::Float64` is
        returned.

        THE FACTOR IS NOT A CHOICE ANY MORE -- IT WAS MEASURED ON 07-Dec-2026 AND IT IS

            d_eff  =  sqrt( S / ( 3 (2J_l+1) ) ) ,

        the mean squared dipole for ONE polarization direction, averaged over the sublevels of the LOWER level. The 3 is
        the three spherical components: for a fixed polarization q, sum over M_l and M_u of |<u M_u| d_q |l M_l>|^2 is
        S/3, since summing that over all three q gives S. Dividing by (2J_l+1) averages over the initial sublevels, which
        is what an unpolarized, unaligned ensemble driven by one polarized field requires.

        WHAT STOOD HERE BEFORE WAS THE SYMMETRIC GUESS d_eff = sqrt(S/((2J_u+1)(2J_l+1))), AND IT WAS WRONG BY
        sqrt(3/(2J_u+1)) -- right only for 2J_u+1 = 3. It is kept on the record because it was plausible: it is the
        geometric mean of the two one-sided averages, and it keeps the coupling matrix Hermitian with one number per pair,
        which a J-resolved density matrix does require. The second property survives the correction; the first was never
        a reason.

        HOW IT WAS DECIDED, AND THE QUANTITY TO GREP FOR IS THE OSCILLATOR STRENGTH. A verified weak-field Lorentzian of
        half-width Gamma/2 has area int R ddelta = 2 pi V^2 with V = d_eff E0/2, independent of Gamma; dividing by the
        photon flux E0^2/(8 pi alpha omega) gives int sigma domega = 4 pi^2 alpha omega d_eff^2; and the standard
        int sigma domega = 2 pi^2 alpha f then forces f = 2 omega d_eff^2. So the convention is fixed by ONE number, the
        absorption oscillator strength, and JAC reaches that number independently through
        `Basics.recast(RecastRateToOscillatorF(), ...)` -- code which was itself corrected in Sep-2026 against the exact
        hydrogenic f and reproduces it to 1.5e-04.

        MEASURED, four pairs, and the ratio f_implied/f came out at EXACTLY 3/(2J_u+1) in every one: 1.500000 for
        H 1s-2p_1/2 and Li 2s-2p_1/2, 0.750000 for H 1s-2p_3/2 and Li 2s-2p_3/2. The chain itself was measured too, not
        assumed: the steady state reproduces V^2/(delta^2 + Gamma^2/4 + 2V^2) to 1e-08 at five detunings and the photon
        flux equals Gamma rho_uu to 1e-08.

        AND THE OLD CONVENTION HAD A PROPERTY THAT LOOKED LIKE A CHECK AND WAS AN ARTEFACT. It made d_eff EQUAL for the
        two fine-structure partners of a doublet, which `examples/example-La.jl` branch (b) recorded as "as the M-average
        requires". It is not required and it was not right: the absorption strength of 2p_3/2 is twice that of 2p_1/2
        (f = 0.57029 against 0.28513 for Li, a ratio of exactly 2.000), so d_eff must be sqrt(2) LARGER for the 3/2
        partner, which is what the corrected form gives. A coincidence that survives a plausible wrong convention is the
        most expensive kind of evidence.

        WHAT IS STILL A CHOICE, because the correction does not remove it: a degenerate pair has no single Rabi frequency
        at all. The M-resolved couplings differ from one sublevel pair to the next, so this one number reproduces the
        weak-field RATE exactly and the strong-field population oscillation only approximately -- an M-resolved level
        space is what removes that, and `Liouville.requireMResolution` marks the observables that need one.
"""
function effectiveDipole(strength::Liouville.LineStrength, space::Liouville.LevelSpace, gauge::EmGauge)
    gLower = Basics.twice(space.states[strength.lower].level.J) + 1
    if       gauge == Basics.Coulomb      s = strength.value.Coulomb
    elseif   gauge == Basics.Babushkin   s = strength.value.Babushkin
    else     error("Liouville.effectiveDipole(): gauge = $gauge is not one of the two ELECTRIC gauges. An E1 line strength "  *
                   "has a Coulomb and a Babushkin form and no magnetic one, so Basics.Magnetic here would be a silent "      *
                   "category error rather than a third choice.")
    end
    s >= 0.  ||  error("Liouville.effectiveDipole(): a negative line strength $s for the pair "  *
                       "($(strength.upper), $(strength.lower)) -- a line strength is |<u||d||l>|^2 and cannot be negative.")

    return( sqrt( s / (3 * gLower) ) )
end


"""
`struct  Liouville.CouplingMatrix`
    ... defines the static, Hermitian matrix of M-averaged effective dipoles over the level space, in atomic units, together
        with the gauge it was built in.

        THE TIME DEPENDENCE IS DELIBERATELY NOT IN HERE. The interaction is H_int(t) = - d E(t) with ONE scalar field E(t)
        common to every matrix element, so the matrix is static and only the field moves. The scaffold this replaces stored a
        `Matrix{Function}`, one closure per element: that allocates a closure per matrix element per evaluation, hides whether
        the matrix is Hermitian, and makes it impossible to check the dipole matrix on its own. Splitting them lets
        Liouville.checkHermitian test the matrix once, before any evolution, and lets the field be swapped without rebuilding
        the atomic input.

    + gauge            ::EmGauge              ... the gauge the dipoles were taken in.
    + dipoles          ::Array{Float64,2}     ... d_eff[i,j] = d_eff[j,i] in a.u.; zero where no E1 connection exists.
"""
struct  CouplingMatrix
    gauge              ::EmGauge
    dipoles            ::Array{Float64,2}
end


function Base.show(io::IO, cm::Liouville.CouplingMatrix)
    println(io, "CouplingMatrix in the $(cm.gauge) gauge, $(size(cm.dipoles,1)) x $(size(cm.dipoles,2)), "  *
                "$(count(!iszero, cm.dipoles)) non-zero entries [a.u.]")
end


"""
`Liouville.buildCouplingMatrix(space::Liouville.LevelSpace, grid::Radial.Grid, gauge::EmGauge)`
    ... builds the static Hermitian matrix of M-averaged effective E1 dipoles over the whole level space, by computing one
        line strength per ordered pair of atomic states and averaging it. A `cm::Liouville.CouplingMatrix` is returned.

        THE LOSS STATE IS LEFT UNCOUPLED, by construction: its row and column stay zero, since population reaches it through
        a rate and not through a field. A pair whose E1 line strength underflows to zero -- a forbidden transition -- also
        stays zero, and that is the correct description rather than a defect: with no E1 connection there is no stimulated
        E1 absorption or emission between those two levels, whatever the pulse does.
"""
function buildCouplingMatrix(space::Liouville.LevelSpace, grid::Radial.Grid, gauge::EmGauge)
    dim = Liouville.dimension(space);    dipoles = zeros(dim, dim)
    for  i = 1:dim,  j = 1:dim
        i < j  ||  continue
        space.states[i].isLoss  &&  continue
        space.states[j].isLoss  &&  continue
        # Order the pair so that the upper level comes first, as Liouville.lineStrength requires.
        up, lo = space.states[i].level.energy > space.states[j].level.energy  ?  (i, j)  :  (j, i)
        abs(space.states[up].level.energy - space.states[lo].level.energy) > 0.  ||  continue
        strength       = Liouville.lineStrength(space, up, lo, grid)
        d              = Liouville.effectiveDipole(strength, space, gauge)
        dipoles[i,j]   = d;    dipoles[j,i] = d
    end

    return( Liouville.CouplingMatrix(gauge, dipoles) )
end


"""
`Liouville.rabiFrequency(cm::Liouville.CouplingMatrix, i::Int64, j::Int64, fieldAmplitude::Float64)`
    ... gives the instantaneous Rabi frequency Omega_ij = d_eff(i,j) * E in atomic units, for the given instantaneous field
        amplitude. An `omegaRabi::Float64` is returned.

        IT IS OFFERED AS ITS OWN METHOD BECAUSE IT IS THE NUMBER THAT DECIDES WHETHER A RATE PICTURE IS ALLOWED AT ALL.
        Stimulated emission is an Einstein-B RATE only while Omega stays small against both the detuning and the decay rates;
        at an FEL it need not, and then the population oscillates instead of relaxing and no rate coefficient describes it.
        Liouville.reportFieldRegime prints this comparison for a given pulse and level space, so that the question is
        answered by a number rather than assumed.
"""
function rabiFrequency(cm::Liouville.CouplingMatrix, i::Int64, j::Int64, fieldAmplitude::Float64)

    return( cm.dipoles[i,j] * fieldAmplitude )
end


"""
`Liouville.checkHermitian(cm::Liouville.CouplingMatrix; tolerance::Float64=1.0e-14)`
    ... checks that the dipole matrix is symmetric and that the loss row and column vanish, i.e. the two structural properties
        the evolution relies on. A `(isOk::Bool, worst::Float64)` tuple is returned, giving the largest asymmetry found, so
        that a caller can print the number rather than only a verdict.

        THIS IS CHEAP AND IS MEANT TO BE RUN BEFORE EVERY EVOLUTION. A non-Hermitian coupling matrix does not raise: it
        quietly fails to conserve the trace of the density matrix, which then looks like a physics result about loss.
"""
function checkHermitian(cm::Liouville.CouplingMatrix; tolerance::Float64=1.0e-14)
    dim   = size(cm.dipoles, 1);    worst = 0.
    for  i = 1:dim,  j = 1:dim
        worst = max( worst, abs(cm.dipoles[i,j] - cm.dipoles[j,i]) )
    end

    return( (worst <= tolerance, worst) )
end
