#
# measureAiCodeLandscape.jl -- re-derive, from the GitHub API, where JAC stands among the relativistic and
# quasi-relativistic atomic-structure codes that are runnable comparators today.
#
#   Run from the JAC root:   julia --project=. tools/measureAiCodeLandscape.jl
#
# WHY THIS EXISTS. The b26.01/b26.02 internal survey (internal/maintainance/, 09/15-Nov-2026) measured this
# landscape by hand, once, with curl. A number taken once and then quoted again at every later date is exactly
# the failure this project's own rules exist to catch (Rule 7; see tools/measureDevelopmentRecord.jl for the
# sibling case), and the AI-development-experience manuscript that cites this table is, of all the things JAC
# writes, the one place such a number could least afford to be stale. So this script re-derives it instead of
# quoting it: no stored count, no manual tally, five comparator repositories plus JAC itself, queried fresh
# every time it is run.
#
# A repository counts as a runnable comparator if it is public, under active development, and solves a
# materially similar problem (relativistic or quasi-relativistic atomic structure). GRASP, FAC and AMBiT are
# included for the same reason pCI and ampsci are -- not because they are equally active today, but because
# "how active is each of these, right now" is exactly the question this table exists to answer honestly rather
# than assert.
#
# Commits in the trailing 12 months are read from the GitHub statistics endpoint (52 weekly totals), not by
# paging through every commit, because that endpoint is one call per repository instead of several and GitHub
# computes it from the same data. The statistics endpoint is cached asynchronously: a repository GitHub has not
# recently been asked about returns 202 with an empty body on the first call, and the real numbers only on a
# second call a few seconds later. This script retries, with a pause, for exactly that reason.
#
# All field extraction is done by `gh`'s own bundled jq (`--jq`), so this script needs no JSON package of its
# own for a handful of integer fields.
#
using Printf, Dates

const REPOS = [
    (slug = "OpenJAC/JenaAtomicCalculator.jl", label = "JAC"),
    (slug = "ud-pci/pCI",                       label = "pCI"),
    (slug = "benroberts999/ampsci",             label = "ampsci"),
    (slug = "compas/grasp",                     label = "GRASP"),
    (slug = "flexible-atomic-code/fac",         label = "FAC"),
    (slug = "drjuls/AMBiT",                     label = "AMBiT"),
                ]


# ===== 1. One repository's live numbers, via `gh api --jq` ==================================================

function  repoCounts(slug::String)

    stars  = parse(Int, strip(read(`gh api repos/$slug --jq .stargazers_count`, String)))
    forks  = parse(Int, strip(read(`gh api repos/$slug --jq .forks_count`,      String)))
    openIP = parse(Int, strip(read(`gh api repos/$slug --jq .open_issues_count`, String)))   # issues AND PRs

    commits12mo = commitActivity12mo(slug)

    return( (stars = stars, forks = forks, openIP = openIP, commits12mo = commits12mo) )

end


# ===== 2. Trailing-12-month commits from the weekly commit-activity statistics ==============================

function  commitActivity12mo(slug::String; retries::Int=2, pauseSeconds::Float64=5.0)

    for  attempt = 1:(retries+1)
        out = strip(read(`gh api repos/$slug/stats/commit_activity --jq '[.[].total] | add'`, String))
        isempty(out)  ||  return( parse(Int, out) )
        attempt <= retries  &&  sleep(pauseSeconds)     # GitHub is still computing the statistics; ask again
    end

    return( -1 )                                         # not available even after retrying; caller prints "n/a"

end


# ===== 3. Render the table =====================================================================================

function  renderTable(rows)

    lines = ["| code | stars | forks | commits (trailing 12 months) | open issues + PRs |",
             "|---|---|---|---|---|"]
    for  r  in  rows
        c12 = r.counts.commits12mo < 0  ?  "n/a"  :  string(r.counts.commits12mo)
        push!(lines, "| $(r.label) | $(r.counts.stars) | $(r.counts.forks) | $c12 | $(r.counts.openIP) |")
    end

    return( join(lines, "\n") )

end

if  abspath(PROGRAM_FILE) == @__FILE__

    const ROOT = normpath(joinpath(@__DIR__, ".."))

    rows = NamedTuple[]
    for  repo  in  REPOS
        print("  measuring $(repo.label) ($(repo.slug)) ... ")
        counts = try
            repoCounts(repo.slug)
        catch  e
            println("FAILED: $e")
            continue
        end
        println("done")
        push!(rows, (label = repo.label, counts = counts))
    end

    table   = renderTable(rows)
    stamp   = "*Measured " * Dates.format(Dates.now(), "d U yyyy") *
              "; regenerate with `julia --project=. tools/measureAiCodeLandscape.jl --write`.*"
    println("\n", table, "\n\n", stamp)

    if  "--write" in ARGS
        block = "<!-- BEGIN generated: ai-code landscape -->\n" * table * "\n\n" * stamp *
                "\n<!-- END generated: ai-code landscape -->"
        p = joinpath(ROOT, "docs", "src", "development.md");   s = read(p, String)
        a = findfirst("<!-- BEGIN generated: ai-code landscape -->", s)
        b = findfirst("<!-- END generated: ai-code landscape -->", s)
        if  a === nothing  ||  b === nothing
            error("measureAiCodeLandscape: the markers are missing from docs/src/development.md; add them " *
                  "around the comparator table before running with --write.")
        end
        write(p, s[1:first(a)-1] * block * s[last(b)+1:end])
        println("\n>> docs/src/development.md updated between the markers.")
    end

end
