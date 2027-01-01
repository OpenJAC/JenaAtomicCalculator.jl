#
# measureAiCodeLandscape.jl -- re-derive, from the GitHub API, where JAC stands among the relativistic and
# quasi-relativistic atomic-structure codes that are runnable comparators today.
#
#   Run from the JAC root:   julia --project=. tools/measureAiCodeLandscape.jl                (the last 52 weeks)
#                            julia --project=. tools/measureAiCodeLandscape.jl --year=2026    (one calendar year)
#
# With --year=YYYY, the commits of this calendar year (UTC) in the default branch are counted one by one, including merge
# commits, so that the count agrees with `git rev-list --count` and can be repeated on any later day. Stars, forks and open items
# are always those of today. The option --csv=FILE also writes the numbers to FILE.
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

function  repoCounts(slug::String; year::Union{Nothing,Int}=nothing)

    stars  = parse(Int, strip(read(`gh api repos/$slug --jq .stargazers_count`, String)))
    forks  = parse(Int, strip(read(`gh api repos/$slug --jq .forks_count`,      String)))
    openIP = parse(Int, strip(read(`gh api repos/$slug --jq .open_issues_count`, String)))   # issues AND PRs

    commits = isnothing(year)  ?  commitActivity12mo(slug)  :  commitsOfYear(slug, year)

    return( (stars = stars, forks = forks, openIP = openIP, commits = commits) )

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


# ===== 2b. All commits of one calendar year in the default branch ===========================================

function  commitsOfYear(slug::String, year::Int)

    query = "repos/$slug/commits?since=$(year)-01-01T00:00:00Z&until=$(year)-12-31T23:59:59Z&per_page=100"
    pages = split(read(`gh api --paginate $query --jq length`, String))       # one number per page of 100 commits

    return( sum(parse.(Int, pages); init=0) )

end


# ===== 3. Render the table =====================================================================================

function  renderTable(rows; year::Union{Nothing,Int}=nothing)

    period = isnothing(year)  ?  "trailing 12 months"  :  string(year)
    lines = ["| code | stars | forks | commits ($period) | open issues + PRs |",
             "|---|---|---|---|---|"]
    for  r  in  rows
        nc = r.counts.commits < 0  ?  "n/a"  :  string(r.counts.commits)
        push!(lines, "| $(r.label) | $(r.counts.stars) | $(r.counts.forks) | $nc | $(r.counts.openIP) |")
    end

    return( join(lines, "\n") )

end

if  abspath(PROGRAM_FILE) == @__FILE__

    const ROOT = normpath(joinpath(@__DIR__, ".."))

    option(name) = (k = findfirst(startswith("--$name="), ARGS);   isnothing(k)  ?  nothing  :  String(split(ARGS[k], "=", limit=2)[2]))
    year = isnothing(option("year"))  ?  nothing  :  parse(Int, option("year"))
    if  "--write" in ARGS  &&  !isnothing(year)
        error("measureAiCodeLandscape: --write refreshes the table of the last 12 months in docs/; do not combine it with --year.")
    end

    rows = NamedTuple[]
    for  repo  in  REPOS
        print("  measuring $(repo.label) ($(repo.slug)) ... ")
        counts = try
            repoCounts(repo.slug; year=year)
        catch  e
            println("FAILED: $e")
            continue
        end
        println("done")
        push!(rows, (label = repo.label, counts = counts))
    end

    table   = renderTable(rows; year=year)
    stamp   = "*Measured " * Dates.format(Dates.now(), "d U yyyy") *
              "; regenerate with `julia --project=. tools/measureAiCodeLandscape.jl " * (isnothing(year) ? "--write" : "--year=$year") * "`.*"
    println("\n", table, "\n\n", stamp)

    if  !isnothing(option("csv"))
        open(option("csv"), "w") do io
            println(io, "code,repository,stars,forks,commits ", isnothing(year) ? "trailing 12 months" : year, ",open issues and pull requests,read on")
            for  row  in  rows
                slug = only(r.slug for r in REPOS if r.label == row.label);   c = row.counts
                println(io, join((row.label, slug, c.stars, c.forks, c.commits, c.openIP, Dates.today()), ","))
            end
        end
        println("\n>> ", option("csv"), " written.")
    end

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
