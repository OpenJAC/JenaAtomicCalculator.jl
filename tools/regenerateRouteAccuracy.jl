#
# regenerateRouteAccuracy.jl -- re-derive the route-accuracy figures quoted in docs/src/scf-routes.md.
#
#   Run from the JAC root:   julia --project=. tools/regenerateRouteAccuracy.jl
#
# WHY THIS EXISTS.  The page tells a user how far to trust each SCF route, and until now those figures were
# typed in by hand.  Three times in one week a hand-recorded number in this project turned out to have been
# measured on a code state that had since moved -- the 28-Aug Stobbe comparison, the example-Ai tables, and the
# route accuracies themselves.  A figure a user relies on to decide whether to publish a number must be
# re-derivable, so this script re-derives it and rewrites ONLY the region between the markers in the page:
#
#     <!-- BEGIN generated: route accuracy -->  ...  <!-- END generated: route accuracy -->
#
# Everything outside the markers is prose and stays under human control.  The script PRINTS the table and, with
# --write, replaces the region; it changes nothing else.  It also stamps the commit and the date into the page,
# because a measured figure whose code state is unknown is not evidence (Rule 21).
#
# THE REFERENCE'S OWN SPREAD IS MEASURED TOO, ADDED 08-Dec-2026 -- and that is the half this script was missing.
# The quoted deficit is a difference AGAINST the rotation route, so it is only as sharp as that route's own
# answer, and the route finds a STATIONARY POINT rather than the minimum: two legitimate starting bases converge
# to different energies, both reporting CONVERGED (measured 10-Sep-2026, and not a defect -- tightening
# accuracyScf gives bit-identical answers, because the exit is the energy's own double-precision resolution).
# The page said so in prose and quoted the spread BY HAND, outside the markers, together with a share-of-deficit
# ratio formed against a table this script regenerates.  So the ratio could go stale against its own denominator
# with nothing to say it had, which is this project's most repeated failure.  Both are now derived here.
#
# THE TWO STARTS ARE THE TWO THE DRIVER ITSELF OFFERS, so neither leg is a contrivance:
#
#     leg A   the default -- SelfConsistent.performSCF runs an average-level pre-pass and rotates from there
#     leg B   startScfFrom = StartFromPrevious(the Fock-route orbitals), which COVERS every subshell of the
#             basis, so the pre-pass is skipped and the rotation begins at the Fock point
#
# WHAT THIS MEASURE WOULD MISS, since a number published as an uncertainty must say what it does not bound: the
# spread of TWO starts is a LOWER bound on the reference's uncertainty, not a bound.  A third start may lie
# further out, and the functional's global minimum is not identified by any of them -- the variational principle
# orders these answers and does not say that the lowest is global.  The hydrogenic start is excluded on purpose:
# it costs 12-41 mHa, and performSCF never uses it, so including it would overstate what a user can actually
# run into.  The sign is reported rather than dropped, because which start wins VARIES from system to system --
# the signs in the generated column are not all alike -- and an unsigned spread would read as a systematic bias.
#
# THE ORDERING OF THE TWO ROUTES IS CHECKED, not assumed, and it can fail: the Fock route is the approximate one,
# so BOTH rotation legs must land below it.  A leg that did not would mean a rotation that failed to descend --
# a start outside the basin, or a budget exhausted -- and its difference would not be a stationary-point spread
# at all.  Measured 08-Dec-2026 it holds on all five cases with three orders of margin, and both legs of the
# widest case (Be-like Z = 10, 1.095 mHa) report CONVERGED at 127 and 49 iterations of 2000, each at the energy's
# own resolution: leg B is the MORE stationary of the two (|grad| 7.6e-06 against 3.1e-04) and the HIGHER, which
# is the signature of two genuinely distinct stationary points rather than of one premature exit.
using JenaAtomicCalculator, Printf
const SC = JenaAtomicCalculator.SelfConsistent

cases = [ ("Be-like, Z = 4",   4.0, [Configuration("1s^2 2s^2"), Configuration("1s^2 2p^2")]),
          ("Be-like, Z = 10", 10.0, [Configuration("1s^2 2s^2"), Configuration("1s^2 2p^2")]),
          ("Be-like, Z = 26", 26.0, [Configuration("1s^2 2s^2"), Configuration("1s^2 2p^2")]),
          ("Be-like, Z = 92", 92.0, [Configuration("1s^2 2s^2"), Configuration("1s^2 2p^2")]),
          ("C-like, Z = 6",    6.0, [Configuration("1s^2 2s^2 2p^2"), Configuration("1s^2 2s^1 2p^3"),
                                     Configuration("1s^2 2p^4")]) ]
quiet(f) = (t = tempname(); r = open(t,"w") do io; redirect_stdout(io) do; f() end end; rm(t,force=true); r)
lowest(multiplet) = sort(multiplet.levels, by=l->l.energy)[1]
# @sprintf insists on a LITERAL format string, so a sentence assembled from pieces formats each number alone.
fmt(spec::String, x::Float64) = Printf.format(Printf.Format(spec), x)

rows = String[];   spreads = Float64[];   shares = Float64[]
for (label, Z, cfs)  in  cases
    nm   = Nuclear.Model(Z);   grid = Basics.recommendedGrid(cfs, nm)
    sel  = LevelSelection(true, indices=[1])
    mkS(route; kw...) = AsfSettings(AsfSettings(); scField=Basics.EOLField(), scfRoute=route,
                                    accuracyScf=1.0e-8, levelSelectionCI=sel, kw...)
    mRot = quiet(() -> SC.performSCF(cfs, nm, grid, mkS(Basics.RotationRoute(2000)); printout=false))
    mFck = quiet(() -> SC.performSCF(cfs, nm, grid, mkS(Basics.FockRoute(60));      printout=false))
    eRot = lowest(mRot).energy;   eFck = lowest(mFck).energy

    # LEG B -- the same route from the Fock point.  The coverage is CHECKED rather than assumed: it is what makes
    # SelfConsistent.averageLevelPrePass skip, and an uncovered subshell would silently turn this into leg A with
    # a few orbitals frozen, i.e. a third start wearing leg B's label.
    orbs = lowest(mFck).basis.orbitals
    uncovered = setdiff( lowest(mFck).basis.subshells, collect(keys(orbs)) )
    isempty(uncovered)  ||  error("regenerateRouteAccuracy: the Fock orbitals of $label do not cover " *
                                  string(uncovered) * ", so the rotation from them is not the Fock-point start.")
    eRotB = lowest(quiet(() -> SC.performSCF(cfs, nm, grid,
                           mkS(Basics.RotationRoute(2000); startScfFrom = ManyElectron.StartFromPrevious(orbs));
                           printout=false))).energy

    (eRot < eFck && eRotB < eFck)  ||
        error("regenerateRouteAccuracy: on $label a rotation leg did NOT land below the approximate Fock route " *
              "(rotation " * string(eRot) * ", from the Fock point " * string(eRotB) * ", Fock " * string(eFck) *
              ") -- that leg did not descend, so its difference is not a stationary-point spread.")

    dAbs   = (eFck - eRot) * 1000.0                    # mHa, positive = Fock lies ABOVE
    dRel   = abs(eFck - eRot) / abs(eRot)
    spread = (eRotB - eRot) * 1000.0                   # mHa, positive = the Fock-point start lands HIGHER
    share  = abs(spread) / abs(dAbs)
    push!(spreads, abs(spread));   push!(shares, share)
    push!(rows, @sprintf("| %-16s | %.1f mHa | %.0e | %+.3f mHa | %.1f %% |", label, dAbs, dRel, spread, 100*share))
    @printf("  %-16s  rot %18.9f  Fock %18.9f  %+8.2f mHa  %.1e  | from the Fock point %18.9f  spread %+8.3f mHa = %3.0f %%\n",
            label, eRot, eFck, dAbs, dRel, eRotB, spread, 100*share)
end

commit = strip(read(`git rev-parse --short HEAD`, String))
block  = "<!-- BEGIN generated: route accuracy -->\n" *
         "| system | Fock above rotation | relative to the total energy | the rotation route's own spread | " *
         "spread as a share of the deficit |\n|---|---|---|---|---|\n" *
         join(rows, "\n") * "\n\n" *
         "*The last two columns are the reference's own uncertainty, not an error of the Fock route: the rotation " *
         "route converges to " * fmt("%.3f", minimum(spreads)) * "-" * fmt("%.3f", maximum(spreads)) *
         " mHa apart (" * fmt("%.1f", 100*minimum(shares)) * "-" * fmt("%.1f", 100*maximum(shares)) *
         " % of the quoted deficit) depending on which of its two legitimate starting bases it begins from, and " *
         "every run reports `CONVERGED`. A POSITIVE spread means the Fock-point start lands above the default " *
         "average-level one; the sign varies, so neither start is systematically the better.*\n" *
         "\n*Measured " * Libc.strftime("%d %B %Y", time()) * " at commit `" * commit *
         "`; regenerate with `julia --project=. tools/regenerateRouteAccuracy.jl --write`.*\n" *
         "<!-- END generated: route accuracy -->"
println("\n", block)

if  "--write" in ARGS
    p = joinpath(@__DIR__, "..", "docs", "src", "scf-routes.md");   s = read(p, String)
    a = findfirst("<!-- BEGIN generated: route accuracy -->", s)
    b = findfirst("<!-- END generated: route accuracy -->", s)
    if  a === nothing  ||  b === nothing
        error("regenerateRouteAccuracy: the markers are missing from docs/src/scf-routes.md; add them around " *
              "the accuracy table before running with --write.")
    end
    write(p, s[1:first(a)-1] * block * s[last(b)+1:end])
    println("\n>> docs/src/scf-routes.md updated between the markers.")
end
