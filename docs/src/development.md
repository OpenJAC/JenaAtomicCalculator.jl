# How JAC is developed

*Linked from the documentation's front page and from the README.*

## AI assistance, stated plainly

Most changes to JAC are now made with the assistance of an AI coding assistant, working under a written set of
rules kept in [`CLAUDE.md`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/CLAUDE.md) in this
repository. Every change was proposed to, and approved by, the maintainer before it was committed, and commits
made this way carry a co-author trailer, so the record is machine-readable and complete; the table below gives
the date of the earliest such commit rather than a hand-remembered one:

<!-- BEGIN generated: development record -->
| | |
|---|---|
| commits in the whole history | 1886 |
| of those, carrying an AI co-author trailer | **1567** |

| year | commits | carrying the trailer |
|---|---|---|
| 2019 | 102 | 0 |
| 2020 | 56 | 0 |
| 2021 | 22 | 0 |
| 2022 | 22 | 0 |
| 2023 | 17 | 0 |
| 2024 | 14 | 0 |
| 2025 | 40 | 0 |
| 2026 | 1612 | 1566 |
| 2027 | 1 | 1 |

Of the commits carrying the trailer, the earliest carries author date **9 June 2026**.

*Measured 1 January 2027 at commit `58df4ba6`; regenerate with `julia --project=. tools/measureDevelopmentRecord.jl --write`.*
<!-- END generated: development record -->

The physics judgements, the priorities, and the decisions not to proceed are the maintainer's.

## Why the record is kept this way

The documented risk in AI-assisted scientific computing is not code that crashes but **code that runs while
encoding the wrong physics** — a fitted coefficient that passes every test it was shown, a tolerance quietly
loosened until a wrong answer passes, a verification claimed but not performed. The common remedy in the
literature is the same in every study: a reference the acting party cannot edit.

JAC's rules were arrived at independently and say, in part:

- **One source module per change**, and no mechanical bulk edit without an approved sample diff.
- **A pass that claims to change no behaviour must reproduce a real case's printed output byte for byte**, and
  no approved test reference may be re-approved in order to make the suite pass.
- **Three date markers on an example branch, of which only two may be written by a tool.** That a branch ran
  (`Last visit`) and that its own quoted numbers came back (`Last reproduced`) are mechanical facts. That the
  *physics* was judged correct (`Last successful`) is recorded only by a person. The reason is a case in this
  repository: a branch whose every number reproduced exactly had its date withdrawn, because the comparison
  being made was between two different physical quantities. **Reproduction proves stability, not correctness.**

## What this means for a user of JAC's numbers

It means the same thing it would mean for any atomic-structure code: a computed number is worth what its
verification is worth. Where an example branch carries a `Last successful` date, a person has judged the
physics on that date, and the branch quotes the numbers that were judged. Where it does not, the branch may
still run perfectly well and has not been through that judgement. The distinction is deliberately visible, and
it is the most useful thing in this documentation.

Independent comparison against other codes and against measurement is the check that neither a test suite nor
a development rule can provide, and it is what the published applications of JAC exist to do.

## Where JAC stands among its comparators

The pace above means little without something to set it against. The table below covers the public,
runnable relativistic and quasi-relativistic atomic-structure codes against which JAC can meaningfully be
compared: not a ranking, since each code answers to a different group and a different history, but a fresh
reading of the same four public signals for each of them, taken on the same day.

<!-- BEGIN generated: ai-code landscape -->
| code | stars | forks | commits (trailing 12 months) | open issues + PRs |
|---|---|---|---|---|
| JAC | 131 | 42 | 1607 | 2 |
| pCI | 20 | 3 | 156 | 0 |
| ampsci | 32 | 13 | 336 | 1 |
| GRASP | 99 | 36 | 0 | 76 |
| FAC | 111 | 67 | 67 | 65 |
| AMBiT | 47 | 18 | 50 | 7 |

*Measured 1 January 2027; regenerate with `julia --project=. tools/measureAiCodeLandscape.jl --write`.*
<!-- END generated: ai-code landscape -->

GRASP's zero commits in the trailing year do not mean the formalism is inactive — GRASP code underlies several
of the other entries in this table — only that this particular repository is not where further development is
happening. FAC and GRASP each carry a visibly larger backlog of open issues and pull requests than the three
more actively committed codes; whether that reflects fewer maintainers, a quieter community, or a different
policy on closing old items is not something this table can distinguish, and it does not try to.

## Keeping this page honest

Neither table above is hand-typed. The development record is re-derived from `git log` on the repository
itself by
[`tools/measureDevelopmentRecord.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/tools/measureDevelopmentRecord.jl),
and the comparator landscape from the GitHub API by
[`tools/measureAiCodeLandscape.jl`](https://github.com/OpenJAC/JenaAtomicCalculator.jl/blob/master/tools/measureAiCodeLandscape.jl) --
the same way `docs/src/scf-routes.md`'s accuracy table and `CAPABILITIES.md` are re-derived rather than
maintained by hand — run once per release (`CLAUDE.md`, Rule 17) and never hand-edited in between:

```
julia --project=. tools/measureDevelopmentRecord.jl --write
julia --project=. tools/measureAiCodeLandscape.jl --write
```

A commit counts as AI-assisted if its body carries a `Co-Authored-By:` trailer naming Claude or Anthropic. This
undercounts a commit whose assistant forgot the trailer, which has happened; the number above is therefore a
lower bound, not an exact count, and is presented as one.
