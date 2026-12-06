#
# checkCoverage.jl -- does the published documentation still cover what Rule 16 of CLAUDE.md says it should?
#
# Run from the JAC root:   julia --project=. docs/checkCoverage.jl
#
# This exists because the failure it detects is SILENT. The `@autodocs` blocks in docs/src/api-*.md select
# content either by module (the whole module) or by a `Pages` allowlist, and Documenter says nothing about a
# source file that no block asked for. Until 18-Aug-2026 whole modules were missing from the published API and
# nothing reported it. The script re-derives the sets rather than trusting a list, so it cannot go stale.
#
# It PRINTS and returns a status; it changes nothing.

using Printf

const ROOT     = normpath(joinpath(@__DIR__, ".."))
const SRC      = joinpath(ROOT, "src")
const DOCSRC   = joinpath(ROOT, "docs", "src")
const EXAMPLES = joinpath(ROOT, "examples")

"""
`stripComments(text::String)`
    ... removes everything after a `#` on each line, so that a module named only in a comment does not count as
        used. A code::String is returned.
"""
function stripComments(text::String)
    return( join([split(l, "#")[1] for l in split(text, "\n")], "\n") )
end


"""
`datedBranchCount(path::String)`
    ... counts the `# Last successful:` markers of one example file that carry a real date, i.e. excluding the
        `unknown ...` placeholder. A count::Int64 is returned.
"""
function datedBranchCount(path::String)
    n = 0
    for m in eachmatch(r"#\s*Last successful:\s*([^\n]*)", read(path, String))
        d = strip(m.captures[1])
        if  !isempty(d) && !startswith(lowercase(d), "unknown")    n += 1    end
    end

    return( n )
end


"""
`qualifyingModules()`
    ... determines which physics modules Rule 16 would publish: those USED IN THE CODE of an example file that
        carries at least two dated branches. A set::Set{String} of module names is returned.
"""
function qualifyingModules()
    mods = Set{String}()
    for f in readdir(SRC)
        if startswith(f, "module-") && endswith(f, ".jl") && !occursin("-inc-", f)
            push!(mods, f[8:end-3])
        end
    end
    good = Set{String}()
    for f in readdir(EXAMPLES)
        (startswith(f, "example-") && endswith(f, ".jl"))  ||  continue
        path = joinpath(EXAMPLES, f)
        datedBranchCount(path) >= 2  ||  continue
        code = stripComments(read(path, String))
        for m in mods
            occursin(Regex("\\b" * m * "\\."), code)  &&  push!(good, m)
        end
    end

    return( good )
end


"""
`documentedModules()`
    ... collects every module named in an `@autodocs` block of `docs/src/*.md`, together with the union of the
        source files those blocks select. A tuple (modules::Set{String}, pages::Set{String}) is returned.
"""
function documentedModules()
    mods = Set{String}();    pages = Set{String}()
    for f in readdir(DOCSRC)
        endswith(f, ".md")  ||  continue
        text = read(joinpath(DOCSRC, f), String)
        for blk in eachmatch(r"```@autodocs(.*?)```"s, text)
            b = blk.captures[1]
            for m in eachmatch(r"Modules\s*=\s*\[(.*?)\]"s, b),  name in split(m.captures[1], ",")
                nm = strip(String(name))
                isempty(nm)  ||  push!(mods, String(last(split(nm, "."))))
            end
            for m in eachmatch(r"Pages\s*=\s*\[(.*?)\]"s, b),  q in eachmatch(r"\"([^\"]+)\"", m.captures[1])
                push!(pages, q.captures[1])
            end
        end
    end

    return( (mods, pages) )
end


"""
`exampleIndexConsistency()`
    ... cross-checks the branch index printed by `examples/examples.jl` against the `example-*.jl` files that
        actually exist. Three faults are reported separately because they mean different things: a code listed
        TWICE, a code listed with NO file behind it, and a file that NOTHING lists. A fourth, of the same family,
        are the two directions in which the file's printed index and its dispatch can disagree: a branch letter
        that dispatches but is not offered in the index, and an index line for a letter that dispatches nowhere.
        A tuple (duplicated::Array{String,1}, listedNoFile::Array{String,1}, fileNotListed::Array{String,1},
        notIndexed::Array{String,1}, notLive::Array{String,1}) is returned, each sorted, and all five empty is
        the healthy state. Q is exempt from the index test: it is the quit key, not a branch.
"""
function exampleIndexConsistency()
    index  = read(joinpath(EXAMPLES, "examples.jl"), String)
    ## a branch code is one capital and one or two lower-case letters:  the two-character form, and the
    ## three-character overflow (example-Daa.jl) that is taken once a theme letter's 26 slots are full.
    listed = [String(m.captures[1])  for m in eachmatch(r"println\(\"([A-Z][a-z]{1,2})\)", index)]
    files  = [f[9:end-3]  for f in readdir(EXAMPLES) if startswith(f, "example-") && endswith(f, ".jl")]
    seen   = Dict{String,Int64}()
    for c in listed    seen[c] = get(seen, c, 0) + 1    end
    duplicated    = sort( [c  for (c, n) in seen  if n > 1] )
    listedNoFile  = sort( collect(setdiff(Set(listed), Set(files))) )
    fileNotListed = sort( collect(setdiff(Set(files), Set(listed))) )
    ## The PRINTED INDEX at the top of the file against the dispatch below it.  These drifted apart for months:
    ## the index listed A ... N while the dispatch had grown to A ... W, so eight branches were never offered --
    ## and the register, which takes a group's title from an index line, published "(untitled in examples.jl)"
    ## for the letters it could not find.  The index lines are the UNINDENTED ones;  a letter's own section
    ## header inside its branch block is indented and is NOT what the register reads, which is why this is
    ## anchored to the start of a line.  Q is exempt: it is the quit key, not a branch.
    dispatched = unique( String(m.captures[1])  for m in eachmatch(r"char\s*==\s*'([A-Z])'", index) )
    indexed    = Set( String(m.captures[1])  for m in eachmatch(r"(?m)^println\(\"([A-Z])\)", index) )
    notIndexed = sort( [c  for c in dispatched  if !(c in indexed)  &&  c != "Q"] )
    notLive    = sort( collect(setdiff(indexed, Set(dispatched))) )

    return( (duplicated, listedNoFile, fileNotListed, notIndexed, notLive) )
end


## Modules the MAINTAINER has decided not to publish yet, each with its reason and the condition that releases it.
## This is NOT a way of silencing the check: a withheld module is PRINTED on every run, and the reason is carried here
## rather than in anyone's memory, so the decision stays visible and can be revisited. Adding an entry to make a message
## go away, rather than because the maintainer decided it, is the misuse this comment exists to name.
const WITHHELD = Dict(
    "SpinAngular" => "maintainer, 26-Aug-2026: not published before the sqrt(2j+1) convention migration (Rule 19) " *
                        "is done, and then only the functions other modules actually call -- today nothing in src/ " *
                        "calls it, so the published set would be empty in any case.",
    "SpinAngularGaigalas" => "maintainer, 09-Sep-2026: the superseded spin-angular implementation, PARKED under " *
                        "Rule 13 and kept only as the reference the new module was validated against. Publishing a " *
                        "parked implementation beside its replacement would invite a user to call it. Released " *
                        "when the module is either retired or un-parked.",
    "AtomicFeatures" => "maintainer, 09-Sep-2026: part of the neural-network line whose stage 2 returned an honest " *
                        "NEGATIVE result and which is not being carried further for now. Released when that line " *
                        "resumes.",
    "SphericalTensor" => "maintainer, 09-Sep-2026: the module is still at its infancy. Balashov's book has first " *
                        "to be worked through to recognize which functionality this module should and could offer; " *
                        "publishing it now would fix an interface before that is known. Released once that scope " *
                        "has been settled." )

qual              = qualifyingModules()
(documented, pgs) = documentedModules()
withheld          = sort(collect(intersect(qual, keys(WITHHELD))))
missing           = sort(collect(setdiff(qual, documented, keys(WITHHELD))))

println("\n", "="^96)
println("  Documentation coverage against Rule 16 of CLAUDE.md")
println("="^96)
@printf("  physics modules qualifying (>=2 dated example branches) : %3d\n", length(qual))
@printf("  modules referenced by docs/src/api-*.md                 : %3d\n", length(documented))
@printf("  QUALIFYING BUT NOT DOCUMENTED                           : %3d\n", length(missing))
for m in missing    println("       * ", m)    end
@printf("  deliberately WITHHELD by the maintainer                  : %3d\n", length(withheld))
for m in withheld   println("       * ", m, "\n           ", WITHHELD[m])   end

## A module documented through a Pages allowlist must have ALL of its files listed, or the rest vanish silently.
holes = String[]
for m in sort(collect(intersect(documented, qual)))
    files = filter(f -> startswith(f, "module-" * m * ".jl") || startswith(f, "module-" * m * "-inc-"), readdir(SRC))
    isempty(files)  &&  continue
    ## only a Pages-limited module can lose files; one selected whole is complete by construction
    if  any(f -> f in pgs, files)
        lost = filter(f -> !(f in pgs), files)
        isempty(lost)  ||  append!(holes, lost)
    end
end
@printf("\n  files of a Pages-limited module NOT listed anywhere      : %3d\n", length(holes))
for f in sort(holes)    println("       * ", f)    end

## The example index against the example files.  This is not Rule 16 itself -- it guards CAPABILITIES.md, which
## tools/buildCapabilityRegister.jl generates from the very println lines of examples/examples.jl -- but the failure
## is the same SILENT kind this script exists for, and this is the script the release procedure already runs.
## Measured 06-Dec-2026: the index read 149 entries / 148 unique / 149 files, and the shortfall was THREE faults
## cancelling into a plausible total -- `Em` listed twice, `Em` with no file (a listing line left behind when
## e958ff30 retired PhotoIonizationAutoIon), and `example-Dv.jl` listed nowhere.  A count alone never caught it,
## which is why the classes are reported separately rather than as one number.
##
## CALIBRATED, not merely written: each class was checked against an injected fault of its own kind, and the whole
## check was run against the REAL pre-fix index (ac83e022~1), where it reports every defect that was actually
## found by hand that day -- Em listed with no file, Dv and Ra-Rd listed nowhere, and O, P, S, T, U, V, W
## dispatching while absent from the printed index.  A first version of the index test was BLIND and passed a
## stripped header, because its regex also matched the indented copy inside a branch block;  that is why the
## test is anchored to the start of a line, and why it was calibrated rather than trusted.
##
## WHAT IT CANNOT SEE, so that a quiet run is not read as more than it is.  It compares CODES, never DESCRIPTIONS.
## A listing line whose text names the wrong module, or which sits inside the WRONG branch block, passes every
## test here: the code exists and so does its file.  That is exactly the muonic-atoms case -- "Qa)" sat in the P
## block for months, offering a structure example under photon scattering, and only a human reading the menu
## noticed.  Nor does it judge whether a description is still current, and it says nothing whatever about the
## `Last successful` dates or their truth, which Rule 7 keeps in a person's hands.
(dupes, listedNoFile, fileNotListed, notIndexed, notLive) = exampleIndexConsistency()
@printf("\n  example index (examples.jl) vs the example-*.jl files\n")
@printf("    codes listed TWICE                                    : %3d\n", length(dupes))
for c in dupes           println("       * ", c, "  -- two index lines claim this code")           end
@printf("    listed but NO FILE behind it                          : %3d\n", length(listedNoFile))
for c in listedNoFile    println("       * ", c, "  -- publishes a register row for nothing")      end
@printf("    a FILE that nothing lists                             : %3d\n", length(fileNotListed))
for c in fileNotListed   println("       * ", c, "  -- absent from CAPABILITIES.md entirely")      end
@printf("    dispatches but NOT in the printed index                : %3d\n", length(notIndexed))
for c in notIndexed      println("       * ", c, ")  -- never offered;  register group goes untitled")  end
@printf("    in the printed index but dispatches NOWHERE            : %3d\n", length(notLive))
for c in notLive         println("       * ", c, ")  -- selecting it answers \"Unknown Letter\"")        end

ok = isempty(missing) && isempty(holes) && isempty(dupes) && isempty(listedNoFile) && isempty(fileNotListed) &&
     isempty(notIndexed) && isempty(notLive)
println("\n  ", ok ? "OK -- the published set matches Rule 16, and the example index matches the example files." :
                     "MISMATCH -- see above; re-derive the sets, do not hand-edit an allowlist.")
println("="^96, "\n")
