#
#  IS THE PhotoDoubleIonization GAUGE SPLIT AN OFF-SHELL ARTIFACT, OR A CONSTANT FACTOR?
#
#  WHY THIS IS ASKED NOW.  `examples/example-Dj.jl` explains the three-fold Coulomb/Babushkin split of this
#  module by CLOSURE:  "they are equivalent only through closure over a COMPLETE intermediate set -- four ionic
#  cores are not that".  That attribution was TESTED on 04-Nov-2026 and the test went against it:  opening the
#  Green space from four levels to nine, on an orbital span held common to both runs, moved Babushkin/Coulomb
#  from 2.377 to 2.374.  Incompleteness of the intermediate set is the one thing that change had to move, and it
#  did not.  So the written cause and the measurement disagree, and they have disagreed since November.
#
#  THE CANDIDATE THIS SCAN TESTS came from `module-RadiativeAuger.jl` on 16-Dec-2026, a different second-order
#  process at the same junction.  There ONE OF THE TWO TIME ORDERINGS WAS MISSING -- measured identically zero --
#  and the consequence was exactly a gauge split that no widening of the intermediate set could touch:  the two
#  orderings sit off the energy shell by (E_i - E_n) and (E_n - E_t), which SUM TO EXACTLY omega, so each one's
#  off-shell gauge error is built to cancel the other's.  With one gone, nothing cancels, and the surviving term
#  carries the whole error.
#
#  AND THAT CLASS OF DEFECT LEAVES A SIGNATURE IN omega, which is what makes it falsifiable here.  The length
#  form of the photon operator vanishes linearly in omega (j_1 -> qr/3) while the velocity form tends to a
#  constant (j_0 -> 1), so an off-shell amplitude's gauge ratio is the OFF-SHELL DISTANCE and nothing else.  In
#  `RadiativeAuger` it measured |A_Coulomb/A_Babushkin| = 0.982 * DeltaE/omega, constant to five digits over a
#  hundredfold change of omega.
#
#      PREDICTION  if the PDI split is of that class, Babushkin/Coulomb must MOVE SYSTEMATICALLY with omega,
#                  by roughly a factor 8 over the factor 8 scanned here (slope near +-1 in log-log).
#      REFUTATION  if it is FLAT across a factor 8 in omega, the split is an omega-independent constant and this
#                  class is refuted.  That is the expected outcome, and it is worth having:  it would leave
#                  `example-Dj.jl` asserting a cause its own Green-space test refutes, with no replacement.
#
#  WHAT THIS SCAN CANNOT SEE, stated because a detector owes the sentence.  A defect that multiplies BOTH gauges
#  by the same omega-independent factor is invisible to a gauge ratio at any omega -- and the 05-Nov orbital
#  scan already measured such a factor (sigma(2+) runs 2268 -> 4582 barn over five orbital sets while the gauge
#  gap wanders in a 10 % band).  A flat result here therefore says the split is not off-shell;  it does NOT say
#  the amplitude is right, and must not be read as validation.
#
#  ONE VARIABLE, AND ONE ONLY:  omega.  Box, grid, maxKappa, both quadratures, the shared orbital set, the Green
#  space, the continuum method and the normalization are all held FIXED, so a trend can only be omega.
#
#  TWO CONFOUNDS, NAMED RATHER THAN HIDDEN.
#    * maxKappa = 2 truncates harder at high omega than at low, so some omega-dependence is truncation.  It acts
#      on both gauges alike and the ratio moved only 2.346 -> 2.395 over maxKappa 3 -> 4 at 200 eV, so it cannot
#      manufacture a factor of several -- but if a strong trend appears, the two END POINTS must be repeated at
#      maxKappa = 3 before the trend is believed.
#    * sigma(+) IS COMPUTED AT EVERY omega FROM THE SAME ORBITALS as the control.  The one-photon amplitude uses
#      the same photon operator and the same continuum, so if its gauges stay in agreement while the
#      second-order ratio moves, the move belongs to the SECOND-ORDER construction and not to the basis.
#
#  Run as:  julia --project=. tools/scanPdiHeliumGaugeVsOmega.jl  [rbox]
#
using JenaAtomicCalculator, Printf
const JAC = JenaAtomicCalculator

setDefaults("method: continuum, Galerkin")
setDefaults("method: normalization, Coulomb functions")
setDefaults("unit: rate", "a.u.")

const RBOX    = length(ARGS) > 0 ? parse(Float64, ARGS[1]) : 40.0
const grid    = Radial.Grid(Radial.Grid(false), rnt = 4.0e-6, h = 5.0e-2, hp = 1.0e-2, rbox = RBOX)
const nm      = Nuclear.Model(2.0)
#  ARGS:  rbox [a.u.]  maxKappa  omega-list [eV, comma-separated].  The defaults reproduce the run of
#  16-Dec-2026 exactly, so a bare invocation is still the original measurement.
const MAXKAP  = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 2
const OMEGAS  = length(ARGS) > 2 ? parse.(Float64, split(ARGS[3], ",")) : [150.0, 300.0, 600.0, 1200.0]
const NINT    = 9                                  # the smallest value the 04-Nov mesh scan covered
const NSHARE  = 5                                  # total converged to 0.58 % over 5 -> 21 on 03-Nov-2026
const HARTREE = 27.211386

println("="^140)
println("PhotoDoubleIonization:  does the Coulomb/Babushkin split track omega (off-shell) or stand still (a constant factor)?")
@printf("box %.1f a.u., %d grid points;  maxKappa = %d;  NoEnergySharings = %d;  NoIntermediateEnergies = %d;  omega = %s eV\n",
        RBOX, grid.NoPoints, MAXKAP, NSHARE, NINT, string(OMEGAS))
println("="^140)
flush(stdout)

# ----------------------------------------------------------------------------------------------------------
#  The shared orbital set and the (N-1)-electron Green space, exactly as tools/scanPdiHeliumThreshold.jl builds
#  them.  One orbital set for all multiplets is the precondition of any explicit second-order amplitude here.
# ----------------------------------------------------------------------------------------------------------
spanConfigs = [Configuration("1s^2"), Configuration("1s 2s"), Configuration("1s 2p")]
wa          = Representation("He span", nm, grid, spanConfigs, MeanFieldMultiplet(MeanFieldSettings()) )
wb          = redirect_stdout(devnull) do
    generate(wa, output=true)
end
orbitals    = wb[ResultKeys.MeanFieldMultiplet].levels[1].basis.orbitals
println("\n>> shared orbital set: ", join(sort(string.(collect(keys(orbitals)))), ", "))

gMultiplet = redirect_stdout(devnull) do
    Hamiltonian.performCIwithFrozenOrbitals([Configuration("1s"), Configuration("2s"), Configuration("2p")],
                                             orbitals, nm, grid, AsfSettings(); printout=false)
end
@printf(">> Green space: %d levels, %d electron(s)\n\n", length(gMultiplet.levels),
        gMultiplet.levels[1].basis.NoElectrons)
flush(stdout)

# ----------------------------------------------------------------------------------------------------------
#  One sigma(+) run and one sigma(2+) run per photon energy, from the SAME orbitals
# ----------------------------------------------------------------------------------------------------------
tob(x)  = Defaults.convertUnits("cross section: from atomic to barn", x)

s1C = Float64[];  s1B = Float64[];  s2C = Float64[];  s2B = Float64[]
rEdge = Float64[];  rMid = Float64[];  eEdge = Float64[];  secs = Float64[]

for (i, omega) in enumerate(OMEGAS)
    println("-"^140)
    @printf("RUN %d of %d:  omega = %.1f eV\n", i, length(OMEGAS), omega)
    println("-"^140);  flush(stdout)
    t = time()

    #  the first-order control, same orbitals, same photon operator
    pSettings = PhotoIonization.Settings(PhotoIonization.Settings();
                     multipoles=[E1], gauges=[UseCoulomb, UseBabushkin], photonEnergies=[omega],
                     printBefore=false, lineSelection=LineSelection(true, indexPairs=[(1,1)]) )
    pComp = Atomic.Computation(Atomic.Computation(), name="He sigma+ omega=$omega", grid=grid, nuclearModel=nm,
                     initialConfigs  = [Configuration("1s^2")],
                     finalConfigs    = [Configuration("1s")],
                     orbitalSource   = Basics.GivenOrbitals(orbitals),
                     processSettings = pSettings )
    pLines = perform(pComp; output=true)[PhotoIonization.Settings]
    push!(s1C, sum(tob(l.crossSection.Coulomb)   for l in pLines))
    push!(s1B, sum(tob(l.crossSection.Babushkin) for l in pLines))

    #  the second-order quantity
    dSettings = PhotoDoubleIonization.Settings(PhotoDoubleIonization.Settings();
                     multipoles=[E1], gauges=[UseCoulomb, UseBabushkin], photonEnergies=[omega],
                     NoEnergySharings=NSHARE, printBefore=false,
                     lineSelection=LineSelection(true, indexPairs=[(1,0)]),
                     approach=PhotoDoubleIonization.SecondOrderSum(PhotoDoubleIonization.SecondOrderSum();
                                  gMultiplet=gMultiplet, maxKappa=MAXKAP, NoIntermediateEnergies=NINT) )
    dComp = Atomic.Computation(Atomic.Computation(), name="He sigma2+ omega=$omega", grid=grid, nuclearModel=nm,
                     initialConfigs  = [Configuration("1s^2")],
                     finalConfigs    = [Configuration("1s^0")],
                     orbitalSource   = Basics.GivenOrbitals(orbitals),
                     processSettings = dSettings )
    dLine = perform(dComp; output=true)[PhotoDoubleIonization.Settings][1]
    push!(s2C, tob(dLine.crossSection.Coulomb))
    push!(s2B, tob(dLine.crossSection.Babushkin))

    #  the split resolved over the sharing band:  the outermost node and the midpoint one
    sh = dLine.sharings;   mid = div(length(sh), 2) + 1
    push!(rEdge, sh[1].differentialCs.Babushkin   / sh[1].differentialCs.Coulomb)
    push!(rMid,  sh[mid].differentialCs.Babushkin / sh[mid].differentialCs.Coulomb)
    push!(eEdge, sh[1].epsilon1 * HARTREE)
    push!(secs,  time() - t)

    @printf("\n>> omega = %7.1f eV:  sigma(+) %11.4e / %11.4e barn,  sigma(2+) %11.4e / %11.4e barn,  Bab/Cou = %8.4f   [%.1f s]\n\n",
            omega, s1C[end], s1B[end], s2C[end], s2B[end], s2B[end]/s2C[end], secs[end])
    flush(stdout)
end

# ----------------------------------------------------------------------------------------------------------
#  THE TABLE, and then the one number that decides between the two hypotheses
# ----------------------------------------------------------------------------------------------------------
println("="^140)
println("THE SPLIT AGAINST omega.  A slope near zero refutes the off-shell class;  a slope near +-1 confirms it.")
println("="^140)
@printf("%9s %10s   %12s %12s %8s   %12s %12s %9s   %8s %8s\n",
        "omega[eV]", "excess[eV]", "sig+ Cou", "sig+ Bab", "1st dev", "sig2+ Cou", "sig2+ Bab", "2nd ratio",
        "r(edge)", "r(mid)")
@printf("%9s %10s   %12s %12s %8s   %12s %12s %9s   %8s %8s\n",
        "", "", "[barn]", "[barn]", "", "[barn]", "[barn]", "Bab/Cou", "Bab/Cou", "Bab/Cou")
println("-"^140)
for k in eachindex(OMEGAS)
    @printf("%9.1f %10.2f   %12.4e %12.4e %7.2f %%   %12.4e %12.4e %9.4f   %8.4f %8.4f\n",
            OMEGAS[k], OMEGAS[k] - 79.0, s1C[k], s1B[k], 100*abs(s1B[k]-s1C[k])/s1C[k],
            s2C[k], s2B[k], s2B[k]/s2C[k], rEdge[k], rMid[k])
end
println("-"^140)

#  the log-log slope of the second-order ratio against omega, by least squares
if  length(OMEGAS) < 3
    #  two points fix an exponent exactly and say nothing about the fit, so no r^2 is printed
    ex = log((s2B[end]/s2C[end]) / (s2B[1]/s2C[1])) / log(OMEGAS[end]/OMEGAS[1])
    @printf("two-point exponent of Bab/Cou against omega:  %+.4f   (no fit quality can be formed from %d points)\n",
            ex, length(OMEGAS))
    exE = log(rEdge[end]/rEdge[1]) / log(OMEGAS[end]/OMEGAS[1])
    exM = log(rMid[end] /rMid[1] ) / log(OMEGAS[end]/OMEGAS[1])
    @printf("   the same exponent at the extreme sharing node %+.4f,  at the equal-sharing node %+.4f\n", exE, exM)
    @printf("first-order gauge deviation over the same range:  %.2f %% to %.2f %%  -- the control\n",
            minimum(100*abs.(s1B.-s1C)./s1C), maximum(100*abs.(s1B.-s1C)./s1C))
    println("-"^140)
    println(">> REPEAT RULE, fixed before this run, against the maxKappa = 2 values +0.6829 integrated,")
    println(">>   +1.1425 at the equal-sharing node and -0.1444 at the extreme one:")
    println(">>   integrated exponent above 0.7   -> the off-shell class is confirmed by the original rule;")
    println(">>   integrated exponent below 0.2   -> refuted;")
    println(">>   equal-sharing exponent still above 1.0 while the extreme node stays at or below ~1.2")
    println(">>                                   -> the LOCALISATION stands whatever the integrated number does;")
    println(">>   integrated exponent moved by more than 0.3 either way -> the PARTIAL-WAVE TRUNCATION and not")
    println(">>                                   the physics drives the trend, and maxKappa = 4 is owed before")
    println(">>                                   anything at all is concluded.")
    println(">> A flat result does NOT validate the amplitude:  an omega-independent common factor is invisible here.")
    @printf(">> total wall time %.1f s;  outermost sharing node carried eps1 = %s eV\n",
            sum(secs), join([@sprintf("%.2f", e) for e in eEdge], ", "))
    println("="^140)
    exit(0)
end

x  = log.(OMEGAS);                 y = log.(s2B ./ s2C)
xm = sum(x)/length(x);             ym = sum(y)/length(y)
sl = sum((x .- xm) .* (y .- ym)) / sum((x .- xm).^2)
ic = ym - sl*xm
ss = sum((y .- ym).^2);            rs = sum((y .- (ic .+ sl.*x)).^2)
r2 = ss > 0.0 ? 1.0 - rs/ss : 0.0
@printf("log-log slope of Bab/Cou against omega:  %+.4f   (r^2 = %.4f);  the ratio spans %.3f over a factor %.1f in omega\n",
        sl, r2, maximum(s2B./s2C)/minimum(s2B./s2C), maximum(OMEGAS)/minimum(OMEGAS))
@printf("first-order gauge deviation over the same range:  %.2f %% to %.2f %%  -- the control\n",
        minimum(100*abs.(s1B.-s1C)./s1C), maximum(100*abs.(s1B.-s1C)./s1C))
println("-"^140)
println(">> VERDICT RULE, fixed before the run:  |slope| < 0.2 refutes the off-shell class;  |slope| > 0.7 with")
println(">>                r^2 > 0.9 confirms it;  anything between is undecided and needs the maxKappa = 3 repeat.")
println(">> A flat result does NOT validate the amplitude:  an omega-independent common factor is invisible here.")
@printf(">> total wall time %.1f s;  outermost sharing node carried eps1 = %s eV\n",
        sum(secs), join([@sprintf("%.2f", e) for e in eEdge], ", "))
println("="^140)
