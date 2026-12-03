
"""
`module  JAC.QedTwoLoop`
    ... a submodel of JAC that contains all methods for computing the two-loop QED corrections to level
        energies, delivered as occupation-weighted post-hoc shifts of CI levels. The per-orbital two-loop
        amplitude comprises the four one-electron contributions: two-loop self-energy SESE (all orders in
        Z alpha, hydrogen-like reference values of arXiv:2502.13623), the vacuum-polarization insertion
        into the self-energy SVPE (arXiv:2611.05978; 1s from its F-table, other orbitals by the paper's
        ratio method), the mixed self-energy and vacuum-polarization diagrams SEVP, and the two-loop vacuum polarization VPVP (uranium 1s
        anchors of arXiv:2611.05978 table II, Z-scaled; resolved per orbital only for 1s, for 2s/2p they
        enter as band envelopes covering the lithium-like bismuth transition values of table III). The
        tabulated pieces are rescaled from the hydrogenic orbital onto the many-electron orbital by the
        damped-overlap ratio, the same documented approximation as InteractionStrengthQED.selfEnergyVolotka.
        The two-electron two-loop remainder is not computed; it enters the uncertainty band only
        (<= 0.01 eV, from the lithium-like bismuth value of arXiv:2611.05978 table III).
    STATUS, 02-Dec-2026:  PENDING HUMAN VERIFICATION. The SESE and SVPE(1s) pieces are tabulated
        all-order values; SEVP and VPVP are 1s-only anchors with a 50 % band (2s/2p: envelopes), and SVPE
        for n > 1 is a ratio estimate with a 50 % band. Do not report the banded numbers as verified
        results before the project benchmark ladder (H-like U 1s two-loop total, Li-like Bi 2p_3/2 - 2s
        two-loop transition, He-like = 2 x H-like occupation identity) has been run and judged. The
        module is local development work, not yet a published capability.
"""
module QedTwoLoop

using Printf, ..Basics, ..Bsplines, ..Defaults, ..HydrogenicIon, ..ManyElectron, ..Nuclear, ..Radial, ..RadialIntegrals


#####  Settings  #####

"""
`struct  QedTwoLoop.Settings`
    ... defines the settings for the computation of two-loop QED level shifts.

    + printBefore          ::Bool   ... If true, print the settings before the computation.
    + levelSelection       ::LevelSelection   ... Specifies the selected levels, if any.
"""
struct  Settings  <:  AbstractPropertySettings
    printBefore          ::Bool
    levelSelection       ::LevelSelection
end


"""
`QedTwoLoop.Settings()`
    ... constructor for an `empty` instance of QedTwoLoop.Settings for the computation of two-loop QED
        level shifts.  A `settings::QedTwoLoop.Settings` is returned.
"""
function Settings()
    Settings(false, LevelSelection() )
end


"""
`QedTwoLoop.Settings(set::QedTwoLoop.Settings;
        printBefore::Union{Nothing,Bool}=nothing,          levelSelection::Union{Nothing,LevelSelection}=nothing)`

    ... keyword copy-constructor for re-defining selected values of a settings::QedTwoLoop.Settings.
        A `settings::QedTwoLoop.Settings` is returned.
"""
function Settings(set::QedTwoLoop.Settings;
        printBefore::Union{Nothing,Bool}=nothing,          levelSelection::Union{Nothing,LevelSelection}=nothing)
    if  isnothing(printBefore)    printBeforex    = set.printBefore    else   printBeforex    = printBefore    end
    if  isnothing(levelSelection) levelSelectionx = set.levelSelection else   levelSelectionx = levelSelection end
    Settings( printBeforex, levelSelectionx )
end


"""
`Base.show(io::IO, settings::QedTwoLoop.Settings)`
    ... printout of a settings::QedTwoLoop.Settings.
"""
function Base.show(io::IO, settings::QedTwoLoop.Settings)
    print(io, "QedTwoLoop.Settings:  \n")
    println(io, "printBefore:              $(settings.printBefore)  ")
    println(io, "levelSelection:           $(settings.levelSelection)  ")
end


#####  Outcome  #####

"""
`struct  QedTwoLoop.Outcome`
    ... defines one result: the two-loop QED shift of a level and its uncertainty band.

    + level                ::ManyElectron.Level   ... The level the shift belongs to.
    + delta2loop           ::Float64              ... The occupation-weighted two-loop shift in atomic units.
    + band                 ::Float64              ... The uncertainty band in atomic units (ratio-estimated pieces
                                                      at 50 % each, plus the two-electron two-loop envelope).
    + contrib              ::Dict{Subshell,Float64}   ... The per-subshell contributions to delta2loop in atomic units.
"""
struct  Outcome
    level                ::ManyElectron.Level
    delta2loop           ::Float64
    band                 ::Float64
    contrib              ::Dict{Subshell,Float64}
end


#####  Reference data  #####

# Hydrogen-like two-loop self-energy F-factors (SESE), all orders in Z alpha, arXiv:2502.13623
# (Yerokhin, Harman, Keitel 2025), table II:  E_SESE = (alpha/pi)^2 (alpha Z)^4 / n^3 * F_SESE(Z alpha) * mc^2
const  F_SESE_1s    = [(5.,  0.6665), (6.,  0.5474), (7.,  0.4374), (8.,  0.3342), (9.,  0.2385), (10.,  0.1487),
                       (12., -0.0146), (14., -0.1592), (16., -0.2880), (18., -0.4043), (20., -0.5092), (22., -0.6046),
                       (26., -0.7709), (30., -0.9140), (34., -1.0384), (40., -1.2014), (50., -1.4382), (60., -1.6667),
                       (70., -1.9220), (83., -2.3613), (92., -2.8083), (100., -3.3956)]
const  F_SESE_2s    = [(20., -0.4779), (30., -0.9221), (40., -1.2784), (50., -1.6160), (60., -1.9863), (70., -2.4434),
                       (83., -3.2959), (92., -4.2108), (100., -5.4551)]
const  F_SESE_2p1   = [(20.,  0.1547), (30.,  0.1718), (40.,  0.1865), (50.,  0.1983), (60.,  0.2022), (70.,  0.1922),
                       (83.,  0.1336), (92.,  0.0181), (100., -0.2120)]
const  F_SESE_2p3   = [(30., -0.052), (40., -0.0810), (50., -0.1119), (60., -0.1498), (70., -0.1947),
                       (83., -0.2551), (92., -0.2964), (100., -0.3282)]
const  F_SESE_1s_Z92 = -2.8083
# Hydrogen-like 1s SVPE F-factors (free-loop + higher orders, total), arXiv:2611.05978
# (Sommerfeldt, Yerokhin, Harman, Keitel 2026), table I; same prefactor as SESE
const  F_SVPE_1s    = [(3.,  0.1311), (5.,  0.1253), (10., 0.1138), (15., 0.1054), (20., 0.0990), (30., 0.0900),
                       (40., 0.0846), (50., 0.0819), (60., 0.0816), (70., 0.0844), (83., 0.0946), (92., 0.1097)]
# U 1s anchors in eV, arXiv:2611.05978 table II (mixed self-energy/vacuum-polarization diagrams SEVP, two-loop vacuum polarization VPVP).
# Resolved per orbital only for 1s; for 2s/2p the orbital split is not published, so these two pieces
# enter the 2s/2p bands as envelopes that cover the published Bi transition values
# (SEVP -0.095 eV, VPVP +0.080 eV, arXiv:2611.05978 table III).
const  SEVP_U1S_EV  =  1.13
const  VPVP_U1S_EV  = -0.89
const  ENVELOPE_2S_EV = 0.20
const  ENVELOPE_2P_EV = 0.05
# Two-electron two-loop envelope in eV (lithium-like bismuth, -0.007(5) eV, arXiv:2611.05978 table III)
const  TWO_EL_BAND_EV = 0.01

# Module-local per-Z cache of the hydrogenic damped overlaps, one entry per tabled subshell. Kept
# module-local because Defaults.GBL_QED_HYDROGENIC_LAMBDAC is a fixed 5-vector owned by InteractionStrengthQED.
GBL_2L_Z     = 0.1
GBL_2L_OVL_1s  = 1.0
GBL_2L_OVL_2s  = 1.0
GBL_2L_OVL_2p1 = 1.0
GBL_2L_OVL_2p3 = 1.0


#####  Helpers  #####

"""
`QedTwoLoop.interpolateF(table::Array{Tuple{Float64,Float64},1}, Z::Float64)`
    ... linear interpolation in Z over a (Z, F) reference table; raises an explanatory error outside the
        tabulated range rather than extrapolating.  A Float64 is returned.
"""
function interpolateF(table::Array{Tuple{Float64,Float64},1}, Z::Float64)
    if  Z < table[1][1]  ||  Z > table[end][1]
        error("QedTwoLoop.interpolateF: Z = $Z is outside the tabulated range $(table[1][1]) to $(table[end][1]); no extrapolation is performed.")
    end
    for  i = 1:length(table)-1
        if  Z <= table[i+1][1]
            x = (Z - table[i][1]) / (table[i+1][1] - table[i][1])
            return( table[i][2] + x * (table[i+1][2] - table[i][2]) )
        end
    end
    return( table[end][2] )
end


"""
`QedTwoLoop.hydrogenicOverlaps(nm::Nuclear.Model, grid::Radial.Grid)`
    ... compute the lambda_C-damped hydrogenic overlap integrals for the four tabled subshells (cached per Z)
        and return them as a Dict{Subshell,Float64}. These are the normalisation overlaps the screening
        rescaling of the two-loop amplitudes is referenced to.
"""
function hydrogenicOverlaps(nm::Nuclear.Model, grid::Radial.Grid)
    global  GBL_2L_Z, GBL_2L_OVL_1s, GBL_2L_OVL_2s, GBL_2L_OVL_2p1, GBL_2L_OVL_2p3
    if  nm.Z != GBL_2L_Z
        alpha    = Defaults.getDefaults("alpha")
        wp       = Bsplines.generatePrimitives(grid)
        sh       = [Subshell("1s_1/2"), Subshell("2s_1/2"), Subshell("2p_1/2"), Subshell("2p_3/2")]
        orbitals = Bsplines.generateOrbitalsHydrogenic(sh, nm, wp; printout=false)
        GBL_2L_OVL_1s  = RadialIntegrals.qedDampedOverlap(alpha, orbitals[Subshell("1s_1/2")],  orbitals[Subshell("1s_1/2")],  grid)
        GBL_2L_OVL_2s  = RadialIntegrals.qedDampedOverlap(alpha, orbitals[Subshell("2s_1/2")],  orbitals[Subshell("2s_1/2")],  grid)
        GBL_2L_OVL_2p1 = RadialIntegrals.qedDampedOverlap(alpha, orbitals[Subshell("2p_1/2")],  orbitals[Subshell("2p_1/2")],  grid)
        GBL_2L_OVL_2p3 = RadialIntegrals.qedDampedOverlap(alpha, orbitals[Subshell("2p_3/2")],  orbitals[Subshell("2p_3/2")],  grid)
        GBL_2L_Z       = nm.Z
    end
    ovl = Dict{Subshell,Float64}( Subshell("1s_1/2")  => GBL_2L_OVL_1s,
                                  Subshell("2s_1/2")  => GBL_2L_OVL_2s,
                                  Subshell("2p_1/2")  => GBL_2L_OVL_2p1,
                                  Subshell("2p_3/2")  => GBL_2L_OVL_2p3 )
    return( ovl )
end


"""
`QedTwoLoop.twoLoopAmplitude(a::Radial.Orbital, nm::Nuclear.Model, grid::Radial.Grid, ovl::Dict{Subshell,Float64})`
    ... compute the total two-loop QED amplitude and its uncertainty band for one orbital in atomic units.
        SESE and SVPE(1s) use their tabulated all-order F-functions; SEVP and VPVP are added for 1s only
        (U anchors, Z-scaled, 50 % band) and enter 2s/2p as band envelopes; SVPE for n > 1 uses the SESE
        F-ratio (the ratio method of arXiv:2611.05978, 5.9 +/- 50 %).  The tabulated pieces are rescaled
        from the hydrogenic orbital by the damped-overlap ratio.  Orbitals outside 1s, 2s, 2p_1/2,
        2p_3/2 carry 0 by design (their two-loop amplitude lies below the two-electron band).
        A tuple (amplitude, band)::Tuple{Float64,Float64} is returned.
"""
function twoLoopAmplitude(a::Radial.Orbital, nm::Nuclear.Model, grid::Radial.Grid, ovl::Dict{Subshell,Float64})
    alpha = Defaults.getDefaults("alpha")
    Z     = nm.Z
    sh    = a.subshell
    if  sh == Subshell("1s_1/2")
        F = interpolateF(F_SESE_1s, Z);  n = 1
    elseif  sh == Subshell("2s_1/2")
        F = interpolateF(F_SESE_2s, Z);  n = 2
    elseif  sh == Subshell("2p_1/2")
        F = interpolateF(F_SESE_2p1, Z);  n = 2
    elseif  sh == Subshell("2p_3/2")
        F = interpolateF(F_SESE_2p3, Z);  n = 2
    else
        return( 0., 0. )
    end
    F1s = interpolateF(F_SESE_1s, Z)
    # SESE and SVPE(1s): the prefactor (alpha/pi)^2 (alpha Z)^4 / n^3 with mc^2 = 1/alpha^2 in atomic units
    pref  = (alpha/pi)^2 * (alpha*Z)^4 / n^3 / alpha^2
    eSESE = pref * F
    eSVPE = pref * interpolateF(F_SVPE_1s, Z)
    # SEVP and VPVP are anchored on the U 1s value and Z-scaled with (Z/92)^4 x the 1s F-ratio; they are
    # added to the amplitude only for 1s. For 2s/2p their orbital split is not published (scaling them
    # with the SESE shape function overshoots the published Bi transition by a factor of ~9), so they
    # enter those amplitudes as band envelopes only.
    if  n == 1
        shape = (Z/92.)^4 * F / F_SESE_1s_Z92
        eSEVP = SEVP_U1S_EV / Defaults.CONVERT_ENERGY_AU_TO_EV * shape
        eVPVP = VPVP_U1S_EV / Defaults.CONVERT_ENERGY_AU_TO_EV * shape
    else
        eSEVP = 0.
        eVPVP = 0.
    end
    if  n > 1
        eSVPE = eSVPE * F / F1s
    end
    total = eSESE + eSVPE + eSEVP + eVPVP
    band  = 0.5*abs(eSEVP) + 0.5*abs(eVPVP) + (n > 1 ? 0.5*abs(eSVPE) + 0.01/Defaults.CONVERT_ENERGY_AU_TO_EV : 0.)
    if  n > 1
        band = band + (sh == Subshell("2s_1/2") ? ENVELOPE_2S_EV : ENVELOPE_2P_EV) / Defaults.CONVERT_ENERGY_AU_TO_EV
    end
    band  = band + TWO_EL_BAND_EV / Defaults.CONVERT_ENERGY_AU_TO_EV
    # Screening: rescale from the hydrogenic orbital onto the given orbital by the damped-overlap ratio
    ratio = RadialIntegrals.qedDampedOverlap(alpha, a, a, grid) / ovl[sh]
    return( total*ratio, band*ratio )
end


#####  Compute methods  #####

"""
`QedTwoLoop.computeOutcomes(multiplet::ManyElectron.Multiplet, nm::Nuclear.Model, grid::Radial.Grid,
                            settings::QedTwoLoop.Settings;  output::Bool=true)`
    ... compute the occupation-weighted two-loop QED shifts for the selected levels of a multiplet:
        delta2loop = sum over CSF c of mc^2_c times the sum over subshells of occupation_c times the
        per-orbital two-loop amplitude. This is the post-hoc (first-order-in-the-shift) companion to the
        in-CI radiative potentials of InteractionStrengthQED; it shifts level energies, not eigenvectors.
        A list of outcomes::Array{QedTwoLoop.Outcome,1} is returned.
"""
function computeOutcomes(multiplet::ManyElectron.Multiplet, nm::Nuclear.Model, grid::Radial.Grid,
                         settings::QedTwoLoop.Settings;  output::Bool=true)
    if  settings.printBefore
        println("QedTwoLoop settings:  ")
        show(stdout, settings)
    end
    basis    = multiplet.levels[1].basis
    ovl      = hydrogenicOverlaps(nm, grid)
    amp      = Dict{Subshell,Tuple{Float64,Float64}}()
    outcomes = Outcome[]
    for  level in multiplet.levels
        if  Basics.selectLevel(level, settings.levelSelection)
            contrib = Dict{Subshell,Float64}()
            band    = 0.
            for  c = 1:length(basis.csfs)
                w = level.mc[c]^2
                if  w == 0.   continue   end
                occ = basis.csfs[c].occupation
                for  (i, sh) in enumerate(basis.subshells)
                    if  occ[i] == 0   continue   end
                    if  haskey(amp, sh)
                        a2, b2 = amp[sh]
                    else
                        a2, b2 = twoLoopAmplitude(basis.orbitals[sh], nm, grid, ovl)
                        amp[sh] = (a2, b2)
                    end
                    contrib[sh] = get(contrib, sh, 0.) + w*occ[i]*a2
                    band        = band + w*occ[i]*b2
                end
            end
            d2 = sum(values(contrib))
            push!(outcomes, Outcome(level, d2, band, contrib))
        end
    end
    if  output
        ev = Defaults.CONVERT_ENERGY_AU_TO_EV
        println(">> QedTwoLoop: two-loop QED level shifts for Z = $(nm.Z), occupation-weighted, per-orbital contributions in eV:")
        for  oc in outcomes
            println(">>   E = $(oc.level.energy) Ha,  J = $(oc.level.J):  delta2loop = $(oc.delta2loop) Ha ($(oc.delta2loop*ev) eV)  +/- $(oc.band*ev) eV")
            for  (sh, v) in sort(collect(oc.contrib), by = x -> -abs(x[2]))
                println(">>      $(sh):  $(v*ev) eV")
            end
        end
    end
    return( outcomes )
end

end # module
