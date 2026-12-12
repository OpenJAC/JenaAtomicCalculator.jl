# probe-pseudostateStickTable.jl
#
# ONE diagonalization, BOTH normalizations, printed per stick -- the control for priority item 4.
#
# WHY THIS RATHER THAN TWO RUNS. Comparing the family normalization against the pooled one by running the
# example twice, once with `src/` reverted, makes the rebuild a second variable and needs a `git` operation
# on a tree the other session is working in. Here the spectrum is computed ONCE and the two divisors are
# formed from the same sticks, so the only difference between the two columns is the divisor itself.
#
# IT ANSWERS THREE QUESTIONS, in this order:
#   (1) WHERE is the resonant state?  The stick with the largest `weightOnReference` carries the bound,
#       autoionizing 2s2p character.  Is it inside the scan window of `example-Dz.jl` branch c at all?
#   (2) WHICH FAMILY was it assigned to, and is that assignment meaningful?  A state dominated by BOUND
#       character has SMALL ladder weights in every kappa, so `argmax(weightByKappa)` is an argmax over small
#       numbers.  If the two entries are close, the assignment is arbitrary -- and then the OTHER family
#       interpolates straight across the resonance.  This is the weakness of the item-4 fix as written, and
#       the table is what shows whether it bites.
#   (3) WAS THE 06-Nov FEATURE A DIVISOR OR A STRENGTH?  `example-Dz.jl` branch c's dated note records
#       sigma = 0.133 at 56.7656 eV and 2.5e-7 at 56.9056 eV at THIS box.  The pooled column must reproduce
#       both;  if it does, the comparison with the family column says which part was normalization.
#
# SETUP IS LIFTED VERBATIM from `examples/example-Dz.jl` branch c, so that nothing but the reporting differs.
#
# WHAT IT CANNOT SEE: it says nothing about whether rbox = 200 is adequate -- the branch's own note puts the
# local spacing ~17x above Gamma there, so NEITHER column can carry a lineshape at this box.  The question
# here is only which of the two is the artefact.

using JenaAtomicCalculator
const JAC = JenaAtomicCalculator
using Printf, LinearAlgebra

const PIP = JenaAtomicCalculator.PhotoIonizationPseudostates

grid   = Radial.Grid( Radial.Grid(false), rnt=4.0e-6, h=5.0e-2, hp=1.0e-2, rbox=25.0 )
nModel = Nuclear.Model(2.)

iSettings = AsfSettings(AsfSettings(); scField=Basics.EOLField(), scfRoute=Basics.RotationRoute(60),
                        levelSelectionCI=LevelSelection(true, symmetries=[LevelSymmetry(AngularJ64(0), Basics.plus),
                                                                            LevelSymmetry(AngularJ64(1), Basics.minus)]))
iMult = SelfConsistent.performSCF([Configuration("1s^2"), Configuration("2p^2"), Configuration("2s 2p")],
                                  nModel, grid, iSettings; printout=false)
initialLevel = iMult.levels[1]
fMult = Hamiltonian.performCIwithFrozenOrbitals([Configuration("1s")], initialLevel.basis.orbitals, nModel,
                                                 grid, AsfSettings(); printout=false)
finalIonLevel = fMult.levels[1]
dIdx  = findfirst( lev -> LevelSymmetry(lev.J, lev.parity) == LevelSymmetry(AngularJ64(1), Basics.minus), iMult.levels )
resEv = Defaults.convertUnits("energy: from atomic to eV", iMult.levels[dIdx].energy - initialLevel.energy)
thrEv = Defaults.convertUnits("energy: from atomic to eV", finalIonLevel.energy - initialLevel.energy)
@printf("\n>>> resonance (2s2p ^1P) at %.4f eV above ground;  ionization threshold = %.4f eV\n", resEv, thrEv)

ppSet   = PIP.Settings(PIP.Settings(); multipoles=[E1], gauges=[UseCoulomb],
                       pseudostateWindow=(0.5, 1.8), pseudostateRbox=200.0, printBefore=false)
spectra = PIP.computeSpectra(fMult, initialLevel, nModel, grid, ppSet; output=true)


"""
`pooledSpacings(spectrum)`
    ... re-forms the spacing the way the module did BEFORE priority item 4, i.e. (E_{k+1}-E_{k-1})/2 over the
        POOLED, energy-sorted list, ignoring which channel family each state belongs to. An
        Array{Float64,1} parallel to spectrum.states is returned, so the two normalizations can be printed
        side by side from one diagonalization.
"""
function pooledSpacings(spectrum::PIP.Spectrum)
    es = [ st.energy  for st in spectrum.states ];   n = length(es)
    sp = zeros(Float64, n)
    for  k = 1:n
        if      k == 1    sp[k] = es[2] - es[1]
        elseif  k == n    sp[k] = es[end] - es[end-1]
        else              sp[k] = (es[k+1] - es[k-1]) / 2
        end
    end

    return( sp )
end


"""
`crossSectionPooled(spectrum::PhotoIonizationPseudostates.Spectrum, omega::Float64)`
    ... evaluates the cross section exactly as `crossSectionAt` did BEFORE priority item 4: sigma_k formed
        with the POOLED spacing and interpolated between the two bracketing sticks of the pooled list,
        whatever families they belong to. A value::Float64 (Coulomb gauge) is returned, so that the dated
        06-Nov numbers of `example-Dz.jl` branch c can be reproduced from this same spectrum.
"""
function crossSectionPooled(spectrum::PIP.Spectrum, omega::Float64)
    sp = pooledSpacings(spectrum)
    es = [ st.energy  for st in spectrum.states ]
    sg = [ spectrum.states[k].dipoleStrength.Coulomb / sp[k]  for k = 1:length(es) ]
    tE = spectrum.initialLevel.energy + omega
    tE <= es[1]     &&   return( sg[1] )
    tE >= es[end]   &&   return( sg[end] )
    hi = findfirst(e -> e >= tE, es);   lo = hi - 1
    frac = (tE - es[lo]) / (es[hi] - es[lo])

    return( sg[lo] + frac*(sg[hi] - sg[lo]) )
end


for  spectrum  in  spectra
    println("\n", "="^120)
    @printf("  SPECTRUM: symmetry %s, kappas %s, %d stick states\n", string(spectrum.symmetry),
            string(spectrum.kappas), length(spectrum.states))
    println("="^120)
    sp   = pooledSpacings(spectrum)
    eRef = spectrum.initialLevel.energy
    # (1) where is the resonant state?
    wRef = [ st.weightOnReference  for st in spectrum.states ]
    kRes = argmax(wRef)
    @printf("\n  LARGEST weightOnReference: stick %d of %d, weight %.4f, at omega = %.4f eV\n",
            kRes, length(spectrum.states), wRef[kRes],
            Defaults.convertUnits("energy: from atomic to eV", spectrum.states[kRes].energy - eRef))
    @printf("  the branch-c scan window is %.4f ... %.4f eV  ->  the resonant state is %s it\n",
            resEv-0.3, resEv+0.3,
            (resEv-0.3 <= Defaults.convertUnits("energy: from atomic to eV", spectrum.states[kRes].energy - eRef) <= resEv+0.3) ?
            "INSIDE" : "OUTSIDE")
    # (2) is the family assignment of that state meaningful?
    w = spectrum.states[kRes].weightByKappa
    @printf("  its weightByKappa = %s, assigned family kappa = %d\n", string(w), spectrum.states[kRes].channelKappa)
    if  length(w) > 1
        vals = sort(collect(values(w)), rev=true);   tot = sum(values(w))
        # THE RATIO IS THE WRONG TEST, and this line printed the wrong verdict on its first run (12-Dec-2026):
        # it called a 1.94 ratio "well separated, so the assignment is meaningful" for a state whose ladder
        # character is 4.2 % IN TOTAL. What decides whether `argmax(weightByKappa)` means anything is the TOTAL
        # ladder weight: a state that is 96 % BOUND is being assigned on a split of the remaining sliver, and it
        # then lands in whichever family that sliver happens to favour -- for the He 2s2p resonance, the DARK one.
        @printf("  top two ladder weights %.3e and %.3e (ratio %.3f);  TOTAL ladder weight %.4f\n",
                vals[1], vals[2], vals[1]/max(vals[2],1e-300), tot)
        @printf("  VERDICT: %s\n", tot < 0.2 ?
                "the assignment is ARGMAX OVER A SLIVER -- this state is bound-dominated, and which family it " *
                "lands in is not physically meaningful" :
                "the state has real ladder character, so the family assignment is meaningful")
    end
    # the per-stick table, around the resonance
    println("\n  k   omega [eV]    weightOnRef   family   spacing(family)  spacing(pooled)   sigma(family)   sigma(pooled)")
    println("  ", "-"^116)
    lo = max(1, kRes-8);   hi = min(length(spectrum.states), kRes+8)
    for  k = lo:hi
        st = spectrum.states[k]
        @printf("  %3d  %10.4f   %10.3e   %+4d    %12.5e    %12.5e   %12.5e   %12.5e %s\n", k,
                Defaults.convertUnits("energy: from atomic to eV", st.energy - eRef), st.weightOnReference,
                st.channelKappa, st.localSpacing, sp[k],
                st.dipoleStrength.Coulomb/st.localSpacing, st.dipoleStrength.Coulomb/sp[k],
                k == kRes ? "  <== resonant" : "")
    end
    # (3) the two normalizations against the branch's own dated numbers
    println("\n  THE SCAN, both normalizations, against branch c's dated 06-Nov note (0.133 at 56.7656 eV,")
    println("  2.5e-7 at 56.9056 eV -- the pooled column must reproduce those if they were a divisor artefact):")
    println("\n    omega [eV]     sigma(family)    sigma(pooled)      ratio")
    println("  ", "-"^62)
    for  omega  in  (resEv-0.3):0.02:(resEv+0.3)
        omegaHa = Defaults.convertUnits("energy: to atomic", omega)
        f = PIP.crossSectionAt(spectrum, omegaHa).Coulomb
        p = crossSectionPooled(spectrum, omegaHa)
        @printf("    %10.4f   %14.6e   %14.6e   %10.3f\n", omega, f, p, p/max(f,1e-300))
    end
end
println()
