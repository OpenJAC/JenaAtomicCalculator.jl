# JAC Coding Conventions for Claude

This file is read by Claude Code at the start of every session. It records the coding conventions
and collaboration rules for the JenaAtomicCalculator (JAC) codebase. Follow these strictly.

## Collaboration rules

- **Never change more than one module (`.jl` file) per task.** Always confirm with the user before
  moving to the next module.
- **All changes must be confirmed by the user before committing.**
- **Never push to the remote without explicit user approval**, even if the user approved a commit.
- **Never make mechanical bulk changes** (regex replacements, automated refactors) without first
  showing a representative sample of the before/after diff and getting approval.
- Commits should group one logical change only. Prefer infrequent, well-described commits.
- **Two sessions often run in parallel in this one directory.** The discipline that keeps them from
  blocking or overwriting each other is under `/preparetravel`, "Starting a SECOND session"; read it
  before committing, testing or editing the shared working lists.
- **Code changes are made on ONE machine.** `src/`, `test/` and `examples/` are changed only on the
  machine that can run the suite; see Rule 23 for the boundary and for what the travelling session
  does with a fix it finds instead.

## Code style — preserve as-is unless told otherwise

### Column alignment in copy-constructors
The keyword copy-constructor pattern in JAC aligns columns deliberately. Do NOT destroy this
alignment when making replacements. Example of the correct style:

```julia
if  Z         == nothing   Zx          = nm.Z           else   Zx          = Z          end
if  Q         == nothing   Qx          = nm.Q           else   Qx          = Q          end
if  Omega     == nothing   Omegax      = nm.Omega       else   Omegax      = Omega      end
```

The `== nothing` test, the assignment targets, the `else`, and the `end` all occupy fixed columns.
A mechanical replacement that shortens or lengthens the test expression will break this layout.

### Naming conventions
- **Type names**: CamelCase (e.g. `Nuclear.Model`, `AbstractPlasmaScheme`, `LineShiftScheme`)
- **Function names**: camelCase or lowercase (e.g. `computeAmplitudes`, `setDefaults`)
- **Variable names**: camelCase, short but descriptive
- **Global constants**: ALL_CAPS_WITH_UNDERSCORES (e.g. `GBL_FRAMEWORK`, `FINE_STRUCTURE_CONSTANT`)
- **Keyword copy-constructor variables**: append `x` to the parameter name (e.g. `Z` → `Zx`)

### Comment style

**ONLY `#` IS A COMMENT MARKER -- the maintainer's ruling, 08-Nov-2026, and it replaces what this section said
before.** A comment uses a single `#` whether it stands on its own line or is appended to a statement. The older
scheme gave `##` and `###` separate meanings, and the result was a contradiction between this section and Rule 15.6
that stood open for two days and blocked 702 lines; one marker cannot be misread.

- `#` — a comment, standalone or appended to a code line
- `#== ... ==#` — large disabled code block (with a reason written on the opening line)
- `#####...` — an optical separator between blocks of a file; see Rule 15.7, and leave these alone
- Never use `##x` — those were dead-code markers and have been removed

**THE RULING COST NO CODE CHANGE, WHICH IS WHY IT COULD BE TAKEN FREELY.** Measured when it was made: standalone
`##` lines stood at **ZERO** -- the comment pass of 07-Nov-2026 had already converted all 702 of them -- and
appended `##` on a real code line at **ONE**. A figure carried in a note from before that pass said 702 were still
waiting, and it was stale; **re-measure before quoting any count in this file.**

**THE ONE REASONED EXCEPTION: a `##` ROW INDEX IN A TRANSCRIBED DATA TABLE STAYS.** `module-LSjj-inc.jl` and three
siblings carry **21275** lines of the form

    LS_jj_me( LS_jj_qn(1, 4, 4, 3, 1, 1, 2, 5, 2, 4), -1,  2,  7), ## 1

where the `## n` numbers the row of a published transformation table. That is part of the table's layout rather
than a remark about a statement, nothing reads it as prose, and converting 21275 lines would change not one
character of meaning. The exception is narrow on purpose: it is a NUMBER ONLY, in a `const` data array.

### Indentation and spacing
- 4-space indentation throughout
- `if  condition` uses **two spaces** between `if` and the condition (JAC convention)
- Single-line `if ... else ... end` is the standard form for copy-constructor guards
- **Always two blank lines** between the closing `end` of one function/method and the opening
  `"""` docstring of the next. Never collapse to one blank line when editing.
- **Top-level functions and docstrings start at column 1** (no indentation). This applies to all
  `function Module.name(...)` definitions and their preceding `"""..."""` docstrings in `.jl`
  source files. Exception: code inside `include`-d files that is itself inside a module block
  follows the 4-space indent rule like all other nested code (loops, `if-else-end`, etc.).

### Docstring style
Every exported function and struct has a docstring in triple-quoted `"""..."""` form with:
- A header line: `` `functionName(args)` ``  followed by a description — the BARE name, without the
  `Module.` prefix the `function` line itself carries. This is the actual, uniform convention: a
  from-scratch audit of `src/` found ~1700 docstring headers, essentially every one in the codebase,
  written this way, and `tools/auditHygiene.py`'s own calibration already treats the bare form as
  correct rather than a defect.
- Argument documentation as `+ fieldName ::Type ... description` bullet points
- Examples or cross-references where helpful
- **The argument names and types in the docstring header must be character-for-character identical to
  those in the `function` line below it.** Never write a supertype or abstract type in the header where
  the function itself uses a concrete type (e.g. write `::Emission`, not `::AbstractEmissionKind`, if
  the method is dispatched on `Emission`).

### Settings structs
Every process/property module has a `Settings` struct with:
- `struct Settings <: AbstractPropertySettings` (properties) or `<: AbstractProcessSettings` (processes)
- A `Settings()` zero-argument default constructor
- A `Settings(set::Module.Settings; kw...)` keyword copy-constructor with aligned columns
- A `Base.show(io::IO, settings::Module.Settings)` method

The keyword copy-constructor guards use `isnothing(field)`, **not** `field == nothing`:
```julia
if  isnothing(calcK)            calcKx          = set.calcK          else   calcKx          = calcK          end
if  isnothing(levelSelection)   levelSelectionx = set.levelSelection else   levelSelectionx = levelSelection end
```
Keyword parameters in the signature use `Union{Nothing,T}=nothing` (e.g. `calcK::Union{Nothing,Bool}=nothing`).

## Directory contract (Rule 6)

| Directory | Purpose | Write? |
|---|---|---|
| `src/` | JAC source modules only — no data, no examples | Yes, one module per task |
| `examples/` | Example scripts `example-Xx.jl` | Yes |
| `demos/` | Pluto notebooks | Yes |
| `work/` | Running JAC; `.sum` output files | Yes |
| `tools/` | Assistant-maintained diagnostics and cross-code comparison harnesses | Yes |
| `internal/maintainance/` | The maintainer's standing discussion with the assistant, compiled over months | Yes, on request |
| `manuscripts/` | Papers in preparation that belong to JAC itself rather than to one `apps/` collaborator | Yes, on request |
| Any other project directory | Reference only | **Never** |

`work/` is **gitignored**: it is scratch, and anything left there is lost on the next clean. `tools/` is
**tracked** and is the assistant's own -- diagnostics, harnesses, and the small Fortran drivers that let JAC's
results be compared against another code. The maintainer is not expected to read or maintain it; its point is
that such a harness survives a move between machines, which a `work/` file does not.

`internal/maintainance/` is where a discussion that outlives a session is kept: the maintainer's questions, the
assistant's analyses, and the decisions that came out of them, numbered `b26.NN-topic-who.ext`. It is
**gitignored on purpose** and that is not an oversight -- the discussion names collaborators, unpublished work
and correspondence, which Rule 14 keeps out of anything git carries. So material moves *out* of this folder into
the repository only after being rewritten to Rule 14's standard, and a draft intended for git is kept in
`internal/maintainance/drafts-for-git/` until it is approved. The rest of `internal/` remains reference-only.

`manuscripts/` holds a paper in preparation, one subdirectory per manuscript, for the case -- `apps/`'s own rule
does not cover it -- where the paper is not owed to a named collaborator but belongs to JAC's own development
(the code paper, item 3 on the priority list; a process/experience report). It is **gitignored**, for the same
reason as `internal/`: a manuscript in progress is unpublished work, which Rule 14 keeps out of anything git
carries, and a journal's own LaTeX class or style file carries a licence of its own that has no business in an
MIT-licensed public repository. A subdirectory follows the same `b26.NN-topic` numbering as `internal/maintainance/`
when it grew out of that discussion, and carries its own `drafts-for-git/` for anything that should eventually
land in the tracked repository (a measurement script graduating to `tools/`, a link once the paper is published).

Files outside the JAC project root are **read-only**.
Information exchange between projects is always read-only.

## One application at a time (Rule 6a)

`apps/` holds the work done FOR PEOPLE -- one subdirectory per collaboration, and inside them job scripts, results,
correspondence, contact details and drafts. It is gitignored and it is not the assistant's to browse. The
subdirectories are separate because the people are.

**A session works in the ONE subdirectory it has been told to work in.** It reads, runs and writes there. It does not
open another `apps/` subdirectory -- not to look for a similar calculation, not for a script that would save time, not
to check how something was done before -- and it carries nothing between them: no numbers, no text, no file, and above
all no name. If material from another application would genuinely help, the assistant ASKS FIRST and says exactly
which directory and what it wants from it.

The point is not tidiness. Each directory belongs to a different collaborator, and information that moves between
them without being asked for is a small breach of their confidence rather than a filing error.

The maintainer names the directory in ordinary words -- "today we work in apps/<name>" -- and nothing else is needed.
The session should still be started on the JAC root rather than on the subdirectory, since application work usually
touches `src/` as well.


## The three dates on an example branch (Rule 7)

Rewritten 17-Oct-2026. The two-marker scheme it replaces left a sweep able to write nothing honest, so
sweeps recorded nothing and nothing accumulated: measured over 150 branches run that week, **40 of the 41
undated branches should have had a date touched and did not**. There are now three markers, and **who may
write each is the whole point**:

| marker | what it asserts | written by |
|---|---|---|
| `# Last visit:  DD-Mon-YYYY` | the branch was RUN on that date. No claim at all about the result. | a sweep, mechanically |
| `# Last reproduced:  DD-Mon-YYYY` | it ran AND the numbers quoted on its own dated claim line came back to better than 1e-5 | a sweep, mechanically |
| `# Last successful:  DD-Mon-YYYY` | a HUMAN judged the PHYSICS — magnitudes, quantum numbers, partial sums against totals, gauge agreement | a person, never a tool |

A useful visit updates whichever of these it has actually earned, and no more than that.

**`Last successful` IS NOT MACHINE-WRITABLE, AND THE PROOF IS IN THIS REPOSITORY.** On 16-Oct-2026
`examples/example-At.jl` branch (c) was dated and the date then WITHDRAWN. Not one number had moved — every
number reproduced exactly. What was wrong was the COMPARISON: a three-subshell finite-`omega` screening factor
was being read against a whole-atom static anchor, which is a different quantity. `tools/checkExampleDrift.py`
reports REPRODUCED throughout. So **reproduction proves STABILITY, not CORRECTNESS**, and a tool permitted to
write `Last successful` would have certified a branch whose claim was wrong. Zero rates, wrong units or clearly
wrong magnitudes still mean the date stays blank, and a blank date is a regression signal.

**`Last reproduced` EXISTS SO THAT A SWEEP CAN RECORD SOMETHING TRUE.** It is a separate, greppable line rather
than a parenthetical note on `Last visit`, for a measured reason: a sweep must READ the previous sweep's verdict
for the record to be cumulative, and free prose in these comment blocks is not machine-readable — parsing
numbers out of them ran at a **77 % false-match rate** until the search was restricted to a structured field.

**AN ATTEMPT THAT PRODUCED NO RESULT IS STILL RECORDED, AND IT CARRIES ITS CLASS.** A timeout or a raise does
not erase what was there: the existing dates REMAIN, and the attempt is added in parentheses with its class
named — because the classes mean opposite things, and a bare "an attempt happened" invites exactly the
misreading this exists to stop.

    # Last visit:  17-Oct-2026 (TIMED OUT at 500 s)
    # Last visit:  17-Oct-2026 (RAISED AS DESIGNED -- this branch is a guard test)
    # Last visit:  17-Oct-2026 (NEEDS AN EARLIER BRANCH OF THIS FILE)
    # Last reproduced:  17-Oct-2026 (4 of 4 numbers on the claim line)
    # Last successful:  15-Oct-2026

`RAISED AS DESIGNED` is the class a does-it-run sweep gets backwards: for a guard test, raising is the PASS and
completing would be the defect. On 28-Aug-2026 a sweep marked `example-Pc.jl` branch b a failure when that
branch's own comment says it sets `width = 0` deliberately.

**AND PUT THE NUMBERS ON THE CLAIM LINE.** Measured over 150 branches, 17-Oct-2026: a branch whose
`Last successful` line QUOTES ITS OWN NUMBERS leaves **1.0** open question for a later reader, while one whose
numbers are buried in the prose history leaves **4.1** — because there the whole comment block has to be read,
and its superseded values, literature targets and inputs all come with it. `examples/example-Dh.jl` branch (b)
is the model, and it costs one line of writing:

    # Last successful:  15-Oct-2026   ## Coulomb 8.22865, Babushkin 8.22902 against the exact 8.22906 /s,

A branch written that way is machine-checkable; one that is not, is not — whatever else is true of it.


## New ForPedestrians function template (Rule 8)

Every new function added to `module-ForPedestrians.jl` must include, in order:
1. A docstring with a `Simplified call:` block
2. A `Basics.displayConfigurations(stdout, configs, details = "...")` call
3. A hint block (`sa = "\n* Compute ..." * ...`) listing assumptions and optional arguments
4. A `printout=false` suppression path via `redirect_stdout(devnull)`
5. A corresponding entry in `examples/examples.jl` under the M branch
6. A corresponding `example-Mx.jl` file with at least two `if/elseif` scenarios

## Test suite = "Last successful" dates (Rule 9)

The M-branch example files (`example-Ma.jl` through `example-Mf.jl` and beyond) are the active
test suite for `module-ForPedestrians.jl`. Before any structural refactor of a ForPedestrians
function, re-run the corresponding example and confirm the date. A date going blank after a change
is a regression.

## Naming conventions for files and outputs (Rule 10)

- Example files: `example-Xx.jl` where X is the branch letter (A–Z) and x is a–z
- Summary output files: `zzz-<ModuleName>.sum` written to `work/`
- New source modules: `module-<Name>.jl` in `src/`, following existing naming exactly
- Diagnostic/scratch scripts in `work/`: `diag-<topic>.jl`

## Test suite working directory (Rule 11)

`test/runtests.jl` **must always be started from the `test/` subdirectory**, not from
the JAC root.  Every `TestFrames` include file opens summary files with a relative path
(e.g. `"test-Einstein-new.sum"`), so the working directory determines where those files
land.  Running from the root scatters `test-*.sum` and `zzz-*.sum` files across the
JAC root directory.  Running from `test/` places them correctly next to `test/approved/`.

Correct invocation:
```
cd <JAC-root>/test
julia --project=.. runtests.jl
```

Never run `julia --project=. test/runtests.jl` from the JAC root.

## The radial box must be matched to the orbitals (Rule 12)

A box that is far **too large** starves the B-spline basis exactly as badly as one that is too small: the
number of splines is fixed, so a box much wider than the orbitals spends them on empty space and the
high-`n` members of each symmetry are misrepresented -- often by returning a *different state* rather than
an inaccurate one. Symptoms look like angular-momentum or `kappa`-sign bugs and are not.

A hydrogenic orbital `(n,l)` has its outer turning point at `r_+ = (n^2/Z_eff)(1 + sqrt(1 - l(l+1)/n^2))`,
and a box of roughly `2.5 r_+` is a good choice. Use the **effective** charge: an outer electron of a
near-neutral system sees `Z_eff ~ Z - N + 1`, not `Z`.

Between 9 and 10-Aug-2026 this single fact explained four separate "bugs": the E3 1s-5f_7/2 rate that came
out 1000x too small, the Zeeman N1 `kappa <= -3` failure open since July, the `MultipolePolarizibility`
perturbers that were blamed on a B-spline defect, and three successive wrong diagnoses of my own. Before
attributing anything to the angular machinery, **re-run on a box matched to the orbitals**.

**A box that is merely TOO SMALL fails in the opposite and more dangerous way: it corrupts progressively, so the
artifact impersonates a physics conclusion.** On 25-Aug-2026 a second-order convergence study of two-photon ionization
gave gauge ratios marching monotonically AWAY from unity as bound intermediates were added -- 0.775, 0.553, 0.396,
0.198 in a 60 a.u. box -- which reads as "the bound intermediate sum does not converge", and was half written up as
exactly that. The same study in a 90 a.u. box converges instead: 0.793, 0.803, 0.873, 0.908. The corrupted continuum
orbital grew worse as the sum grew, so the artifact and the physics carried the SAME signature, and the DIRECTION of
the march is what made it convincing -- a single bad ratio invites suspicion, four in a monotone sequence look like a
trend with a cause.

**Note which failure is loud.** Near threshold `Continuum` REFUSES outright with "enlarge box-size", so the unusable
case announces itself, while the merely-too-small case runs clean and returns numbers. A too-large box produces a
wrong NUMBER; a too-small one produces a wrong CONCLUSION.

Two guards now exist, and neither is sufficient alone:
- `Bsplines.checkGridRepresentation` -- solves the point-nucleus Dirac problem on the given grid and
  compares with `Basics.computeDiracEnergy`. It tests orbitals at the FULL nuclear charge, so it is
  conservative for inner orbitals and **too lenient for diffuse outer ones**.
- `Bsplines.checkOrbitalConsistency` -- run on the FINAL orbitals; the two spin-orbit partners of a subshell
  must agree in mean radius. This is what catches a wrong state. Both honour `AsfSettings.gridStopper`.

## Parking a module (Rule 13)

A module that is deliberately set aside carries a `STATUS, <date>:` block at the end of its module
docstring -- in the repository, not only in memory -- containing four things:
1. the decision and whose it was ("POSTPONED BY THE MAINTAINER"), so a later reader does not treat it as an
   oversight to be helpfully fixed;
2. an explicit instruction not to pick it up without asking;
3. what is concretely known, in enough detail to resume from;
4. a warning against misreading the state -- in particular, which recent edits are *not* progress.

Nothing enforces this; it is documentation. Where a parked module can still be called and would produce
untrustworthy numbers, raise instead, following the `corePolarization.doApply` pattern in
`module-PhotoEmission.jl`: an error that explains, rather than a wrong result or a crash at a random
undefined name.

**AND THE SET OF PARKED MODULES IS DERIVED FROM `src/`, NEVER COPIED INTO A LIST** -- added 09-Dec-2026, after the
copy went stale. Somebody asking "what is being held open?" deserves an answer, and for three months that answer was
a four-row table kept outside the code. It was wrong in both directions: it still called `InternalConversion` PAUSED
seven weeks after that module had been repaired and put back into service, and it never named several other modules
that had been set aside meanwhile. The table is retired, and the answer is one command:

    grep -n '^[[:space:]#]*STATUS, ' src/module-*.jl

**READ THE STATUS LINES IT PRINTS; DO NOT COUNT THE HITS.** Measured 09-Dec-2026: **21 files carry a Rule 13 `STATUS`
block and only 8 of them are set aside.** The other thirteen are under construction, newly built, or back in service
-- one of them records a parking that was LIFTED -- so the hit count overstates the parked set by a factor of 2.6 and
is not the quantity anybody wants. Clause 1 above is what makes the reading quick: the block's own opening words are
the classifier, `PARKED`, `POSTPONED BY THE MAINTAINER`, `MEASURED AND SET ASIDE`, `TO BE RETIRED LATER` or
`SUPERSEDED ... AND KEPT DELIBERATELY` against `UNDER CONSTRUCTION`, `UNDER DEVELOPMENT` and `THE PARKING IS LIFTED`.

**THE ANCHOR IN THAT PATTERN IS NOT DECORATION:** a bare `grep "STATUS, "` also matches the `VERIFICATION STATUS,`
blocks that some modules carry to record what has and has not been checked. Those are a different thing entirely,
three of them exist, and not one is a parking.

**AND WHAT THE COMMAND CANNOT SEE, stated because a detector owes this sentence: a module set aside WITHOUT a
`STATUS` block.** Nothing enforces this rule, so the grep measures compliance with it rather than the true set of
parked modules. A module quietly set aside by a session that never wrote the block is invisible here -- which is an
argument for clause 1 and not against the command.

## This file is public: nothing private leaks out (Rule 14)

`CLAUDE.md` is tracked and published with the repository. Anything written here reaches everyone who
clones JAC, so it must contain **only** what belongs to JAC itself:

- **No absolute paths and no usernames.** Write `<JAC-root>/test`, not a real home directory.
- **No other projects.** Commands, file names or conventions belonging to a different repository, a
  manuscript in preparation, or a collaborator's work do not go here even as a passing mention -- a
  dangling reference to a private paper source is itself a leak.
- **No third-party names**, no unpublished results, no collaborator correspondence.
- **No credentials or machine specifics.**

**AND THE SAME APPLIES TO EVERY COMMIT MESSAGE, WHICH IS THE HARDER HALF.** This file is edited deliberately
and re-read often; a commit message is written once, in the middle of the work, and is then permanent, public and
effectively unfixable -- removing one means rewriting pushed history that other clones already hold. On
31-Aug-2026 a scan of the last 100 commits found exactly one leak, and it had the shape this rule must catch:
the physics was described correctly and a collaborator's FULL NAME was put in brackets beside it, as ordinary
context, by a session that had been working in that person's `apps/` folder all morning.

**So an application is named by its NUMBER and its PHYSICS, never by a person.** Write

    found while starting application A17 (Cf^15+/Cf^17+ q-factors)

and never

    found while starting application A17 (Cf^15+/Cf^17+ q-factors for <a person's name>)

The number is the link to the working record, which is where the name is allowed to live. This holds for the
commit subject and the body alike, for a `.jl` comment or docstring in `src/`, and for a file name -- anything
that git carries. A first name alone is no better than a full one; if a reader could identify the person, it does
not go in.

**The check is one command and takes seconds**, so it is worth running before a release and after any stretch of
work driven from an `apps/` folder: build the token list from the `apps/` directory NAMES, then

    git log -100 --format='%an%n%s%n%b' | grep -inwF -f <that token list>

Read the hits rather than counting them -- `alpha`, `breit`, `plus`, `high` and `thomas` all matched innocently
on 31-Aug (Thomas-Reiche-Kuhn is a sum rule), and the one real hit sat among them. Scan the DIFFS too, not only
the messages: a name committed into `src/` is the worse leak of the two.

The working record that *does* hold such things -- findings in progress, wrong turns, colleagues' names,
unpublished plans -- lives outside the repository in the assistant's own memory directory, and stays there.
Keep the two separate: this file is the curated, normative document; that one is the notebook.

## Code hygiene for a source module (Rule 15)

The layout rules a `src/module-*.jl` file should satisfy. They are applied by the `/hygiene` command below;
`/audit` reports on them without changing anything. None of this is about being perfect -- it is about a
reader finding what they expect where they expect it.

**Order within the file**

0. **THE WHOLE `module-RacahAlgebra-inc-*` FAMILY IS OUT OF SCOPE FOR HYGIENE ENTIRELY** -- the maintainer's
   decision of 28-Aug-2026, **widened on 09-Dec-2026 from the two files it used to name to every file of the
   family**. Do not run `/hygiene` on any of them, and do not re-propose them. In each, the `#` lines and the
   layout are structural to how a rule is set out rather than clutter around it, and that is as true of a
   differentiation or integral rule as of a sum rule.

   **THE RULE NAMES THE FAMILY BY ITS PREFIX, NOT BY A LIST, AND THAT IS THE POINT OF THE WIDENING.** The
   heading had said `RacahAlgebra-inc-*` since 28-Aug while the body named only `-inc-sumrules` and
   `-inc-special`, so `-inc-differentiationrules` and `-inc-integralrules` were in scope by the letter of it
   and out by its spirit -- and a trial run of the Rule 15.2 pass on 09-Dec-2026 duly reordered a section of
   `-inc-integralrules`, which is how the discrepancy came to light. That change was never applied to `src/`:
   the file stands as it always did. `tools/auditHygiene.py` now derives its own exclusion set from the
   prefix, so a fifth file is exempt the day it appears and no list can go stale behind it.

1. **Structs and their associated methods come first** -- each struct together with its constructors and its
   `Base.show` -- and only then the compute-, determine- and display-methods.
2. **Alphabetical order applies WITHIN a `#####` banner section, not across the whole file** -- the maintainer's
   instruction, 28-Aug-2026. A banner such as `### RAS: Restricted-Active-Space expansions ####...` marks a block
   whose structs and methods belong to ONE topic, and that grouping carries real information: sorting the file
   end-to-end would scatter a topic's methods among unrelated ones and destroy it. So the banners fix the order of
   the SECTIONS, and alphabetical order arranges the methods INSIDE each section. In a file with no banners,
   alphabetical order applies to the file as a whole, as before.
   Each method is separated from the next by **two blank lines**.

**Docstrings**

3. **Every function and method has its OWN docstring**, even where two of them look nearly alike. A shared
   docstring covering several methods is not acceptable: a reader arriving at one method must find its
   description attached to it.
4. Each docstring opens with the signature -- `` `functionName(argument::Type, ...)` `` -- the BARE name,
   without the `Module.` prefix the `function` line itself carries, then the argument names and types
   character for character as that line, then a line starting with `...` that says what the function is
   **good for**.

   **THE RETURN VALUE IS STATED AS OFTEN AS IT HELPS A READER UNDERSTAND THE METHOD, AND NOT AS A QUOTA** -- the
   maintainer's ruling, 08-Nov-2026, which relaxes the earlier flat requirement. It may be left unsaid where it
   already follows from the method's own NAME: `displayResults`, `isViolated`, `computeDiracEnergy` and every
   `Base.show` need no sentence telling a reader what comes back. State it where the name does not settle it, and
   that is most of the interesting cases: where the type is not obvious (`a shellList::Array{Shell,1}`), where
   several types are possible, where a method returns `nothing` by design, where a `display=true` keyword means
   the value is a side effect of a printout, or where two methods of one name return DIFFERENT things.

   **SO THERE IS NO COUNT TO DRIVE TO ZERO HERE, and a detector must not report one as a defect.** Before the
   ruling, 519 docstrings were given a return sentence on the flat reading and 132 remained; those 132 are a
   JUDGEMENT each, and a sweep that mechanically appends "a value is returned" to a method called
   `displayResults` has made the file longer and no clearer. What a tool may usefully report is the narrower
   question: a docstring that names a return TYPE which disagrees with the code -- that is a defect, and
   `Basics.extractNonrelativisticShellList` carried it in two of four docstrings until 08-Nov-2026.
5. **140 characters is the line width to USE, not merely a ceiling not to exceed.** It applies to docstrings,
   comments and code alike. Prose that wraps at 100 or 110 wastes a third of the line and reads worse for it, so
   a paragraph is re-flowed to fill the width; a sentence that fits on one line is never split; and a wrapped
   signature is put back on one line whenever the whole of it fits.

   This applies to the `+ field ::Type   ... description` argument tables too, and they are the main reason for
   the rule: the `+ name ::Type` part is an aligned table and stays exactly as it is, but the description after
   the `...` is ordinary prose that must run to 140 before wrapping, with any continuation indented to the same
   column as the `...`. A one-line description broken over two lines is precisely what this rule exists to stop.

   **WHAT MAY NOT BE RE-FLOWED, measured over the 167 over-long prose lines of 08-Nov-2026.** The line breaks
   carry meaning in five places, and a mechanical wrap damages every one of them:

   - the keyword list in a copy-constructor docstring, whose columns are the point;
   - indented example or code blocks;
   - **a commented-out line of CODE** -- `#  newLine = AutoIonization.Line(line.initialLevel, ...)` is disabled
     code, not prose, and wrapping it makes it unusable as the thing it is kept for;
   - **a formula or an ASCII-art expression**, where the alignment IS the notation -- the 3j recursion relation
     at `module-RacahAlgebra.jl:1247` spans well past 140 and must;
   - a line long only because it carries a URL, which cannot be broken.

   **AND THE OVER-LONG LINES SPLIT THREE WAYS, which is what makes the pass tractable.** Of those 167: **68** are
   a backticked header carrying its own description on the SAME line, and the fix is to move the description to
   its own `...` line rather than to wrap the signature; **66** are plain docstring prose, which simply wraps;
   **17** are argument-table rows, where only the text after the `...` moves. The remaining **16** are the
   exclusions above. A re-flow is verified by comparing the **word sequence** before and after -- it must be
   identical, since a re-flow may change only where the line breaks fall -- and that check is the whole
   difference between re-flowing and rewriting.

   **WORKED EXAMPLE, so the check is applied and not merely understood.** Before (wrapped at 100):

       ... computes the reduced matrix element of the electric multipole operator between the given pair
       of orbitals.

   After (re-flowed to use 140):

       ... computes the reduced matrix element of the electric multipole operator between the given pair of
       orbitals.

   Reading the two as a single word stream -- `computes the reduced matrix element of the electric multipole
   operator between the given pair of orbitals` -- they are identical; only the position of the line break moved,
   from after `pair` to after `pair of`. A rewrite that also tightened the wording (dropping "reduced", say, or
   reordering the clause) would fail this check even if the result looked better, because the check tests for
   RE-FLOWING specifically, not for improved prose.

**Comments**

6. **EVERY COMMENT USES A SINGLE `#`, standalone or appended** -- the maintainer's ruling of 08-Nov-2026, which
   REPLACES the 28-Aug amendment that let an appended comment keep its `##`. See the *Comment style* section
   above for the ruling, its one reasoned exception (a `## n` row index in a transcribed data table), and the
   measurement that made it free: zero standalone `##` lines remained, and one appended one.
   **What to do with an appended comment is still to READ IT FIRST.** Ask whether it is instructive -- whether it
   tells a reader something the code does not already say. If it does not, DELETE IT rather than reformat it.
   `n = n + 1    # increment n` is noise whichever hash it uses, and re-marking noise is not hygiene.
7. **EVERY `#####...` OPTICAL SEPARATOR IS KEPT, UNTOUCHED, WHATEVER IT CARRIES** -- the maintainer's ruling of
   08-Nov-2026: "In the code, we have many places with 2x or 3x `#########...` lines, which I find good ... but
   which are hard to formalize in a strict sense. I would simply keep these optical separators of different
   code-blocks within a single src file untouched."

   So there is nothing to decide and nothing to count. One line of hashes or three, pure hashes or a label
   between them, a label of two words or of ten -- `##### King-plot helpers #####` and
   `#####  Second-order treatment of a SHAPE-CROSSING Q space (AtomicState.RasStep.shapedTo)  #####` alike --
   all stay. They are what lets a reader scan a 5000-line file, which is the only thing these rules are for.

   **THE HISTORY IS KEPT BECAUSE THIS CLAUSE HAS BEEN WRONG TWICE IN BOTH DIRECTIONS.** The first version said a
   separator carrying TEXT must go, and a pass acting on it removed 22 pure separators and zero text-carrying
   banners on 15-Aug-2026 -- it had the test backwards. The 28-Aug amendment then allowed "a one- or two-word
   section name" and no more, which still left a detector flagging three perfectly good labels on 08-Nov-2026,
   because a useful section name is often six words. The lesson is that the length of a label was never the
   right variable, and the ruling above removes the variable altogether.

   **WHAT A DETECTOR MAY STILL REPORT is one narrow shape: a separator block whose delimiters ENCLOSE A
   PARAGRAPH OF PROSE** -- several comment lines of explanation fenced between two hash rules. That is a
   docstring written in the wrong place, and it is worth moving. A separator with a LABEL between its rules is
   not that, and must not be reported as that; the old `textBanner` counter conflated the two and is retired.

8. **No empty `#` lines BETWEEN BLOCKS OF CODE.** There a blank line separates better than a bare comment
   marker. **But a bare `#` INSIDE a multi-line comment block is a paragraph separator and STAYS** -- amended
   08-Nov-2026, when the five remaining ones turned out to be exactly that: replacing them with blank lines
   would split one comment block into three, which is the opposite of what the rule is for. The test is whether
   the line has comment lines above AND below it.

9. **A MODULE PARKED UNDER RULE 13 IS NOT TOUCHED BY A HYGIENE PASS AT ALL** -- added 08-Nov-2026. Four
   blank-line gaps in `module-SpinAngularGaigalas.jl` were left deliberately: the module is set aside, a
   cosmetic edit there asserts attention it has not had, and Rule 13's whole point is that a later reader must
   not read activity as progress. This matches the maintainer's standing line on modules that are not yet real
   physics -- they return with an application, not with a tidy-up.
10. Comments are for a reader who knows Julia and atomic physics but not this file's history. **Remove
   historical remarks that can no longer be checked** -- references to code that has since been deleted, to
   an older variant, or to a commit. A docstring says what the code does, not what it once differed from.
   (The `#== ... ==#` form for a large deliberately-disabled block stays; it is a different thing.)

**Bodies**

11. Every compute-method **ends with a clear `return( ... )` line, separated from the body by a blank line**,
    so the result and its type are visible without reading upwards. Very short functions may omit the blank
    line.
12. Top-level `function` lines and their docstrings start at column 1; 4-space indent inside.
13. Existing column alignment in copy-constructors is preserved exactly (see the style section above).

**READ THESE RULES WITH TOLERANCE** -- the maintainer's instruction, 28-Aug-2026. The goal is to make the code
**more easily accessible to a potential user**, not to reach a state a detector calls clean. Where a rule and that
goal disagree, the goal wins, and the judgement is worth stating in the report rather than resolved silently. A
mechanical sweep that satisfies every clause while making a file harder to read has failed at the only thing it
was for.

**A hygiene pass changes no behaviour.** That is what makes it verifiable, and the verification is not
optional: the printed output of a real case must be **byte-identical** before and after, and the test suite
must be unchanged with no approved reference re-approved. If a number moves, the pass did something it should
not have.

## What gets published in the documentation (Rule 16)

Agreed 18-Aug-2026, after measuring several candidate rules against the actual code. The problem it solves: the
`@autodocs` blocks in `docs/src/api-*.md` selected content with hand-maintained `Pages` allowlists, so a source
file nobody added was simply absent — and `warnonly = Documenter.except()` in `docs/make.jl` downgraded every
Documenter check to a warning, so the build could not complain. Whole modules were missing from the published
API and nothing said so.

**1. `TestFrames` is never published.** It is the test suite.

**2. Infrastructure modules are published IN FULL**, minus a small name-pattern exclusion for internals:
`*Kernel`, `*Reference`, `*_coefficients`, `*_densities`, `*RouteOf`, plus the primitives `bracket`, `oneJ`,
`oneM`, `j_values`, `m_values`. Measured: this removes **12 functions of 653, 1.8 %**.

   Two rules were tried and REJECTED, and are recorded so they are not retried. *Exported names only* fails
   because JAC's convention is the qualified call: `AngularMomentum` exports 1 name of 70, `InteractionStrength`
   1 of 88, so almost everything would vanish. *Used in an example* fails at function level for the same reason
   — users call `perform(...)`, not internals, so `AngularMomentum` scores 0 of 32.

   The asymmetry decides it: a stray helper in the docs costs a reader one line, a missing main function costs
   them the feature.

**3. A physics module is published if it is USED IN THE CODE of an example file carrying at least TWO
`Last successful` dates.** "Used in the code" means a real `Module.` call with comments stripped — a mention in
a comment does not count, and neither does an `examples.jl` description, which under-counted by more than half
when tested (`DielectronicRecombination` scored 0 by description and 16 by usage). A module with no dated
example is not published.

**4. The `-inc-` split is an authoring convention, not a user-facing boundary**, so it is NOT used for
inclusion: once a module qualifies, ALL of its files are documented and the `Pages` allowlists disappear —
which is what removes the silent-loss bug. The one exception is a file whose own types appear ONLY in UNDATED
example branches: that file has never been used for successful work and is excluded. Measured at branch
granularity (244 dated branches against 168 undated), this excludes **two** files today.

   Applying rule 3 at `-inc-` granularity was tried and REJECTED: only 6 of 67 files would have qualified,
   because examples name the scheme (`Cascade.PhotoAbsorptionScheme`) while the work sits in files whose own
   types are never mentioned.

**The filter is self-correcting, and that is the point.** Nothing is excluded by a hand-maintained list. The day
someone verifies a branch and writes the date, the file publishes itself with no change to `docs/`. Equally, a
module that loses its dated examples drops out. **Re-derive the sets rather than editing them by hand**; a
stale allowlist is the defect this rule exists to remove.

## Releasing a new version (Rule 17)

Written 18-Aug-2026 while doing 0.5.0. It lives here rather than in `docs/NewDocumentationRelease.txt`, which is
gitignored and therefore reaches nobody.

1. **A release is a SNAPSHOT.** Run `git status` and see who else is mid-edit. Work left uncommitted is not in
   the release, and that must be a decision rather than an accident — if a topic is in flight and cannot wait,
   say so in `docs/src/news.md`. A caveat in the release notes is honest; silence is not.
2. **`julia --project=. docs/checkCoverage.jl`** must print OK. It re-derives what Rule 16 says to publish and
   what the API pages actually reference, reading no stored list. If a module qualifies but is undocumented, ADD
   it; do not edit the rule to silence the message.
3. **`julia --project=. tools/regenerateRouteAccuracy.jl --write`** re-derives the accuracy figures that
   `docs/src/scf-routes.md` quotes for each SCF route, and rewrites only the region between its markers. A user
   reads those figures to decide whether a number is safe to publish, and they were hand-typed until 10-Sep-2026.
   **If the regenerated table differs from what the page said, that is the point of running it** — the code has
   moved and the page was stale; commit the new numbers rather than reverting them. **Fifteen SCF runs, 110 s on a
   quiet machine** -- ten until 08-Dec-2026, when the table gained the reference's OWN spread, which costs one
   further rotation per case.
   The hand-recorded number that goes quietly stale is this project's most repeated failure: the 28-Aug Stobbe
   comparison hid a factor of two for a fortnight because its own scatter was measured on a code state that had
   since improved. **AND THAT IS WHAT THE SPREAD COLUMN CAUGHT, 08-Dec-2026.** The page quoted the rotation
   route's starting-basis spread as "0.05 to 0.6 mHa" in PROSE, outside the markers, with a share-of-deficit
   ratio formed against the generated table -- so a number carried its own denominator's staleness. Re-derived,
   the range is **0.007 to 1.095 mHa, up to 25 % of the quoted deficit**: the prose had been measured on three
   systems and quoted as if it covered the five the page tabulates, and the worst of them was never in it.
3a. **`julia --project=. tools/crossCheckBenchmark.jl --write`** re-derives the cross-code validation table of
   `docs/src/validation.md` and the machine-readable `docs/src/validation-rows.csv` beside it, rewriting only
   the region between the markers. Added 20-Nov-2026; the E1 and transition-energy rows came 21/22-Nov and it now
   forms **57 comparisons**. Measured on a QUIET machine, 22-Nov-2026: **82 s**, of which Julia's own start-up is
   under 3 s -- the rest is the ten SCF runs and the partner's chain, so compute is never the reason to skip it.
   (An earlier note here said roughly half was start-up; that was wrong, and a 1m40s figure measured the same
   week was taken while the other session was running the test suite -- contended wall time is not evidence.)

   **BOTH OUTPUTS ARE GATED BEHIND `--write`.** A bare run forms every row, prints the table and writes NOTHING,
   so it is the safe way to look;  without the gate every diagnostic run left a tracked file under `docs/` dirty
   with numbers nobody had decided to publish.

   **IT IS THE ONLY CHECK IN THIS PROCEDURE WHOSE REFERENCE DOES NOT COME FROM JAC.** The suite compares against
   approved files JAC itself produced; the cancellation factor and the gauge ratio are formed from the very
   amplitudes they judge. This step compares against a closed-form Dirac energy (tier 0) and against GRASP2018
   (tier 1), the partner being pinned at one commit which every row records.

   **READ THE ROWS THAT DID NOT AGREE, AND READ THEM BY TIER, because the tiers mean opposite things.** A
   `DIFFERS` at **tier 1** is a defect in one of the two codes and nothing else -- the nucleus, the Hamiltonian
   and the CSF list are identical by construction -- so a BARE `DIFFERS` BLOCKS the release until it is
   understood. A tier-0 row marked `REFERENCE-LIMITED` is the opposite and must not be read as a defect: it means
   the Float64 reference formula carries as much error as the deviation, which is true below about Z = 18, where
   `Basics.computeDiracEnergy` loses five digits to the `1/wa - 1` cancellation.

   **AND SINCE 22-Nov-2026 THERE ARE TWO WAYS A ROW CAN SAY "UNDERSTOOD", which is what that block was asking
   for.** `PARTNER-LIMITED` means the deviation has been traced to the PARTNER code -- it is the tier-1 analogue
   of `REFERENCE-LIMITED` and does NOT block. A `DIFFERS` whose note names a cause traced to OUR side does not
   block either, but it owes an open item: the verdict stays `DIFFERS` deliberately, because the DEFAULT really
   does differ and this page describes the default rather than the best setting reachable.

   **NEITHER "-LIMITED" VERDICT MAY BE DERIVED BY THE HARNESS**, and that is the discipline that keeps them
   honest. Both come from hand-maintained lists in `tools/crossCheckBenchmark.jl` (`PARTNER_LIMITED` and
   `KNOWN_CAUSE`), each entry carrying the measurements that earned it, for the same reason Rule 7 keeps
   `Last successful` out of a tool's hands: attributing a deviation to one code or the other is a physics
   judgement. The mechanical pattern "the length form agrees and the velocity form does not" LOCALISES a
   difference to the velocity amplitude; it does not say whose it is.

   **DO NOT "FIX" A DIFFERENCE BY TUNING JAC UNTIL IT MATCHES.** That destroys the independence the step exists
   for, and it is the most likely way this becomes decoration. **And do not add a third partner** -- the ceiling
   is two, one for structure and one eventually for the process side, because each one is a standing obligation
   to keep building somebody else's code.
4. **`julia --project=docs docs/make.jl`** must exit 0. Two failures are worth expecting: a `@example` block
   breaking through ordinary API drift — the blocks are CHAINED, so one break cascades and Documenter stops at
   the first — and `HTMLSizeThresholdError`, where a page passed 1 MB and should be split rather than have the
   threshold raised. Deployment cannot happen locally; Documenter detects it is not in CI and skips.
5. **`docs/src/news.md`**, newest first, selecting what a USER would notice over what the repository noticed —
   0.5.0 drew eight entries from about 220 commits.
6. **If this release changes the MAJOR or MINOR version number (not a patch alone), re-derive
   `CAPABILITIES.md`**: `julia --project=. tools/buildCapabilityRegister.jl --write`, then commit it alongside
   the version bump. It is mechanically generated from `examples/examples.jl` and the `Last successful` dates
   already in `examples/*.jl` (see the file's own preamble and `tools/capabilityNotes.jl`), so this is a
   re-derivation, not an edit — never hand-edit `CAPABILITIES.md` between releases. Skip this step for a
   patch-only release; a patch does not add or retire a capability.
7. **Re-derive the development record**: `julia --project=. tools/measureDevelopmentRecord.jl --write`, which
   rewrites the measured block quoted by `docs/src/development.md`. A published number that nothing re-derives
   goes stale silently; that is this project's most repeated failure (see step 3's SCF-accuracy case).
8. **Read every condition on the challenges list once.** The list holds its items on stated conditions and
   nothing obliges anybody to read them; a release is the natural moment. Close the ones whose condition has
   become impossible and retire their numbers.
9. **Refresh `CITATION.cff`** — its `version` and `date-released`. Measured stale on 15-Nov-2026: it said 0.6.0
   against a registered 0.7.1.
10. **Bump `version` in `Project.toml`**, then run the suite from `test/` (Rule 11). No approved reference may be
   re-approved to make it pass.
11. **Commit as `Release X.Y.Z: <one line>`** and push. `documentation.yml` then rebuilds and deploys the site
   automatically, so the docs go live at push, before the registry step.
12. **Register — posted by the maintainer, or by the assistant after an explicit "yes, publish" (`/release`).**
   Comment on the release commit:

       @JuliaRegistrator register

   **WITH RELEASE NOTES IN THE SAME COMMENT.** While the version is 0.x, every MINOR bump is BREAKING by Julia's
   rules, and AutoMerge refuses a breaking release whose notes do not explain the break. This caught 0.4.0 and
   then 0.5.0 again. Derive the list mechanically —

       git log v<PREVIOUS>..HEAD --oneline | grep -iE "retire|un-export|remove|rename|no longer"

   — then keep what a CALLER would notice and drop the internal churn.

   **Re-posting the trigger on an already-registered commit does NOTHING**: on 18-Aug the bot answered the first
   request in 14 seconds and ignored the second for 44 minutes, because version and commit were unchanged. To add
   notes afterwards, register a NEW commit. Do not create the tag by hand — `TagBot.yml` does it once the General
   registry merges, and doing both yields two tags for one release.
13. **Afterwards**, read WHICH CI job failed before reacting: JAC's CI has historically failed on the coverage
   step rather than on the tests.
   Then check tag, installation, stable documentation and Zenodo archive, as in step 6 of `/release`.

## Where the sqrt(2j+1) sits: one Wigner-Eckart convention for the whole code (Rule 18)

Agreed 25-Aug-2026, after an inventory found **eighteen** places compensating for this factor across **nine** modules,
in two opposite directions, plus one more where the compensation hides inside an integral.

**First, what is NOT a convention and cannot be normalized away.** A rank-0 coefficient multiplies an ORDINARY matrix
element `<a| o |b>`; a rank-k coefficient multiplies a REDUCED one `<a|| o^(k) ||b>`. Those are different objects. No
choice of factors makes them the same, and any code that treats them alike is wrong rather than unconventional.

**Second, what IS a convention.** `sqrt(2j_a+1)` is exactly the Wigner-Eckart factor between those two objects, so it
may be carried either by the coefficient or by the matrix element. **JAC's choice is GRASP's: the factor sits INSIDE
the coefficient, at EVERY rank.** Three reasons, in order: the rank-0 diagonal coefficient is then literally the
occupation number, so a wrong convention is visible by eye instead of invisible; it matches the published tables and
twenty years of GRASP results; and it is the smaller migration from where the code stands.

**Third, and this is the part that makes it hold. A NEW OPERATOR DECLARES ITS KIND IN THE TYPE, NOT IN A COMMENT.**
The coefficient carries the distinction -- `Coefficient1p{OrdinaryKind}` against `Coefficient1p{ReducedKind}` -- and the
contraction is defined only for a matching pair, so pairing the wrong things raises a `MethodError` naming both types
instead of returning a wrong number. Do not add a coefficient type that omits the kind, and do not "fix" a mismatch by
inserting a compensating factor at the call site: that is the drift this rule exists to stop.

**Why documentation alone was tried and failed.** A careful note ALREADY existed at `module-Hfs.jl:370` describing this
very factor -- and the defect shipped in that same module, putting an uncorrected `sqrt(2j_a+1)` into every M1, E2 and
M3 hyperfine amplitude. Four further modules were bitten independently. The reason is worth stating plainly, because it
is the real lesson: **two quantities that differ by a factor obvious to whoever derived them get written with the same
symbol, and the factor then migrates to wherever it is convenient.** The similarity of the notation, not the difficulty
of the physics, is what has made every re-implementation of this machinery hard. A type cannot be talked into
forgetting; a convention in prose can.

**Fourth, if a compensation must live inside an integral, say so AT the integral.** `module-LandeZeeman.jl:227` uses
`coeff.T` bare with a rank-1 operator and is CORRECT, because `InteractionStrength.zeeman_n1` carries the
`1/sqrt(2j_a+1)` within itself. Nothing at the call site shows this. Any such integral must carry the factor in its own
docstring, or the next migration will edit the visible sites and silently break the invisible one.

**The worked example, kept current rather than described here:** the migration inventory in the module docstring of
`src/module-SpinAngular.jl` lists all eighteen sites by file and line, and separates those whose factor is visible
from those whose is not. Re-derive it rather than trusting the list -- `grep -n "coeff.T" src/*.jl` is the whole method,
and a coefficient used with no visible factor is a question, not an answer.

## Migrating the spin-angular convention: one commit, or none (Rule 19)

Written 25-Aug-2026, with the migration itself deliberately POSTPONED. The plan is recorded here rather than in a
message because the danger is not that it is hard but that it is done PARTIALLY, and a half-done convention change
produces wrong numbers with nothing failing.

**STATUS, 02-Sep-2026 -- MUCH OF THIS HAS SINCE LANDED, so read the plan below as history plus a remainder, not as
work still to start.** Measured against `src/` today: the new module took the name `SpinAngular` on 28-Aug (`1d57acd`)
and the old implementation is parked as `SpinAngularGaigalas`; **26 source files now use `SpinAngular.` against 6 that
still name `SpinAngularGaigalas.`**; the GRASP convention is in, with the rank carried in the TYPE
(`Coefficient1p{OrdinaryKind}` / `{ReducedKind}`) exactly as Rule 18 asks; and **six compensating factors remain at
call sites, not eighteen** -- and those six are the level factor `sqrt(2J_f+1)`, which is a different quantity from
the subshell factor this rule is about.

**AND `SpinAngular` IS INDEPENDENT OF THE PARKED MODULE, which was the agreement.** Checked by stripping docstrings
and comments and then looking for a call: **zero** references to `SpinAngularGaigalas` in the executable code of
`module-SpinAngular.jl` and its two include files, and zero in `WeakInteractionMoment`. Every remaining mention of the
old name is a COMMENT recording what the new code was verified against. What does remain is only that
`JenaAtomicCalculator.jl` still `include`s and exports the parked module; whether it should is a separate question
and the maintainer's.

**The final wording of this rule is the maintainer's -- the POSTPONED was his decision and only he can say what
replaces it.** This note exists so that no session reads "deliberately POSTPONED" and plans work that is largely done.

**Why it cannot be staged.** Eighteen sites across nine modules compensate for the present convention, in two OPPOSITE
directions (see the inventory in the module docstring of `src/module-SpinAngular.jl`). Any intermediate state has
some callers on the old convention and some on the new, and every result computed in between is wrong. This is the one
place where the one-module-per-task rule is suspended DELIBERATELY, and it must be said out loud in the commit rather
than worked around.

**The order, and none of it is optional:**

1. **Capture a physical baseline FIRST** -- the full suite plus one real case per affected module: a hyperfine
   constant, an isotope shift, a Lande factor, a crystal-field splitting, with the numbers written down. Without this,
   "nothing changed" cannot be checked, and the suite alone will not do it: the 54 tests do not cover every affected
   module.
2. **Show the complete diff before applying it.** Eighteen near-identical deletions of a `sqrt(...)` factor is exactly
   the shape an eye slides over. The bulk-change rule applies with full force.
3. **Handle the INVISIBLE compensations explicitly, and expect them to be the failure.** `module-LandeZeeman.jl:227`
   uses `coeff.T` bare with a rank-1 operator and is CORRECT, because `InteractionStrength.zeeman_n1` carries the
   `1/sqrt(2j_a+1)` inside the integral. It needs NO call-site edit and DOES need the integral changed -- the exact
   inverse of every other site. A further twenty-one bare uses of `coeff.T` each need the same reading of what the
   integral beside them returns.
4. **Flip the module last**, only once the callers are consistent.
5. **Verify against the BASELINE, not against a green suite.** A suite pass here is necessary and nowhere near
   sufficient.

**Two decisions to take before starting, because they change the work:** whether the memoisation caches
(`SHELL_A_CACHE`, `SHELL_W_CACHE`, `PARTNER_CACHE`) are scoped or made task-local at the same time -- they are
unbounded, session-lived and not thread-safe -- and whether `SpinAngular` is retired immediately or kept beside the new
module for a release. Keeping both is safest and doubles the surface.

## The four working lists (Rule 20)

Four lists carry everything that is outstanding. **None of them lives in this file, and none ever will**: they
name collaborators, unpublished work and correspondence, which Rule 14 keeps out of a published document. They
live in the assistant's own memory directory. What belongs here is the MECHANISM — what each list is for, how it
is numbered, and how something leaves it — so that the rules survive even when the contents cannot be shown.

| list | holds | ordered by | numbers |
|---|---|---|---|
| **priority** | defects and open work in `src/` | urgency, within sections | plain integers |
| **application** | physics driven from OUTSIDE — someone is waiting, a paper is in preparation, a reply is owed | the strength of the outside obligation | `A1, A2, …` |
| **competition** | capability other codes have and JAC does not | promise against effort | `C1, C2, …` |
| **challenges** | held open: we do not want to discard it, but WHEN, WHETHER and HOW it returns is unknown | nothing — it is a holding place | its ORIGINAL priority number |

**The prefixes exist so that a number always means one thing.** "Item 8" is the priority list, "A3" the
application list, "C11" the competition list. A challenge keeps the number it had as a priority item, so that
something which comes back comes back as itself and nobody has to work out whether it is the same thing twice.

**A NUMBER IS STABLE BETWEEN RENUMBERINGS, AND A RENUMBERING IS A DELIBERATE, ANNOUNCED ACT.** Closing an item
deletes its text and leaves a gap. The gap stays until the next renumbering and is not tidied away in passing: what
makes "item 8" unusable is not renumbering as such but renumbering that one side does not know about, so that the
same words mean different things to two people on the same day.

**So the list is renumbered 1...N only on the maintainer's instruction**, and when it is, three things happen
together: every open item is renumbered in its stored order, cross-references INSIDE the items are remapped, and a
reference to an item that was closed rather than renumbered is marked `(old numbering)`. **Numbers do not pass
100.** When the highest approaches it, renumber rather than continue upward.

Between renumberings the rule is the one that was always meant: **a new item takes the next free number, i.e. one
above the highest currently OPEN** — never a number seen somewhere in the file, and never one already used. That
mistake was made three times in two days, and always the same way: the number was read off the highest one VISIBLE
in the open section while the closed section, where the used-up numbers live, went unread.

**The cost of a renumbering, so that nobody rediscovers it by surprise:** everything written before it — commit
messages, the closed record, the other three lists, the assistant's memory — keeps the numbers of its own day. When
reading anything dated earlier than the last renumbering, assume the old scheme unless it says otherwise. This is
the price of short numbers, and it is worth paying only occasionally, which is exactly why a renumbering is the
maintainer's call and not a piece of routine tidying.

The first renumbering was on 31-Aug-2026: the old scheme had reached 125 with 96 of those numbers dead, so a
three-digit number carried no more information than a one-digit one while being harder to say.

### What an item says

A revisited item states four things, because a line naming a defect without the other three cannot be ranked
against anything:

    PROBLEM   what is wrong, concretely enough to recognise it in the code
    EFFORT    XS = an hour or two;  S = days;  M = one to three weeks;  L = one to three months;  XL = longer
    GAIN      what changes if it is fixed — and "no number changes" is a legitimate and important answer
    VERIFIED  when its central claim was last checked against `src/`, and what was checked

An item with no EFFORT line has never been sized; one with no VERIFIED line has never been checked. Both are
worth seeing at a glance, so neither is filled in speculatively.

### The five ways an item can leave

1. **CLOSED** — the work was done. The commit is the record.
2. **CLOSED BY A FACT** — a premise proved false, or the work turned out to be already done. These cannot return,
   and the fact that ended them is written down so the question is not reopened.
3. **NOT WORTH DOING** — a real problem whose gain does not justify its effort. This is a legitimate end state,
   equal to the others, and the reasoning is recorded so that the next reader does not re-derive it.
4. **MOVED TO CHALLENGES** — kept, with the condition for its return written down.
5. **RETIRED AT THE MAINTAINER'S REQUEST** — his decision, and it is not revisited.

### The rule that all of this exists for: NOTHING IS PUT BACK "FOR TRIAGE"

*Triage* — from French *trier*, to sort — is the sorting of cases by urgency so that limited effort goes where it
helps most. It is deliberately a judgement about **which** cases deserve attention, made without treating any of
them. Applied to a list it means a pass that only asks: is this real, is it urgent, can it go?

The failure it names is this: **something already decided against is put back on the list so that it can be judged
again**. That quietly reverses the decision, because anything on the priority list is by default something to be
done. It costs nothing to write and costs the next reader real time.

It has happened here. A module was deleted from the priority list on 18-Aug-2026 with the reason "a decision NOT
to work on something is not an open item", and was carried again a short while later "so the decision is visible";
another item recorded in its own text that it had been "restored for triage". **The challenges list is the remedy**:
a decision that is worth remembering is visible THERE, with its condition, and something returns to the priority
list when that condition is MET — not when a reader wonders about it again.

### And the failure that is not this one

Between 27 and 28-Aug-2026, five items sent work at things already done or explicitly forbidden. **None was a
re-proposal; all five were entries that had gone stale while the code moved underneath them.** That is what the
VERIFIED line is for. An item whose text cannot be trusted is worse than no item, because it is acted upon.


## Naming a calculation, so that a number can be read a year later (Rule 21)

Agreed 03-Sep-2026, after two days in which results were described as "before the first repair", "after the
second repair" and by commit hash -- none of which means anything to a reader a few hours later, and all of
which force a trip through `git log` to recover what was actually computed.

**FIRST, THE DISTINCTION THAT THE WHOLE RULE RESTS ON: a bug fix is NOT a path.** Nobody would ever choose the
version that compared two different quantities, so old versions need no names -- they are superseded, and the
only question worth asking of an old number is whether re-running reproduces it. What DOES need naming is the
set of genuine CHOICES, because those cost differently, give different physics, and remain available.

**THE FIVE AXES OF A CHOICE.** A calculation is named by picking one from each:

| axis | options | what it decides |
|---|---|---|
| mean field | `DFS` / `AL` / `EOL` | what the orbitals are optimized FOR |
| EOL method | `Fock route` / `rotation route` with `plain`, `conjugate` or `curvature` stepping | HOW the level-optimized orbitals are found |
| correlation model | `ref(...) + ...` (below) | which CSFs exist |
| freezing policy | `previous layers frozen` / `core frozen` / `all free` | what may still move |
| interaction | `Coulomb` / `Coulomb+Breit` | the Hamiltonian |

**THE STEPPING NAMES ARE PLAIN WORDS ON PURPOSE.** All three go downhill and differ only in how the direction is
chosen: `plain` steps straight downhill and zig-zags, undoing part of each previous step; `conjugate` corrects the
new direction against the previous one so it stops zig-zagging; `curvature` keeps a short memory of how the slope
changed over recent steps and guesses the curvature from it -- Newton's method without second derivatives. Write
`rotation route with curvature stepping`, not `L-BFGS`; the abbreviation names an algorithm's authors, the phrase
names what it does.

**THE CORRELATION MODEL NAMES THE REFERENCE AND THEN THE LAYERS**, because a layer count alone is ambiguous and a
shell list alone is unreadable:

    ref(n=2) + n3 + n4 + n5           ... the n=2 complex, then all n=3 shells, then n=4, then n=5
    ref(n=2) + n3 + n4(spd)           ... a partial layer says so explicitly

Do NOT write `RAS-4(n=2)`: it reads as a four-layer calculation restricted to n=2 orbitals, which is a
contradiction. The reference is `ref(...)`; everything after a `+` is added on top of it.

**A RECORDED NUMBER CARRIES THE PATH AND THE DATE**, and that is enough:

    EOL, rotation route with curvature stepping · ref(n=2) + n3 + n4 + n5 · previous layers frozen · Coulomb
    measured 3-Sep-2026

**THE DATE IS THE HUMAN POINTER INTO `git`; the hash belongs in the commit message, not in the table.** And the
test of whether a recorded number is still current needs no `git` at all: RE-RUN THE SAME PATH. If it reproduces,
the number stands; if it does not, the code has moved and the date says where to look.

**A REPAIR IS DESCRIBED IN PHYSICS, IN ONE SENTENCE, so that a reader knows what was wrong with older numbers.**
The two of 02/03-Sep-2026 are the pattern to follow:

- *the frozen-orbital comparison* -- the optimizer judged a trial change without first putting the frozen
  orbitals back, but stored the version with them back, so it compared two different things;
- *the virtual orbitals were not orbitals* -- an occupied orbital is improved by mixing in virtual ones, each
  weighted by its excitation energy, and a re-orthogonalization step had mixed the virtuals together, so their
  "energies" were meaningless averages and some lay BELOW the orbital being improved.

**FINALLY, COMPARE PATHS BY THE LAYER INCREMENTS AND NOT BY THE TOTAL.** Two paths can agree on the total
correlation energy and disagree completely about where it comes from, and it is the SEQUENCE that says whether
another layer would still be worth adding. Measured 03-Sep-2026 on C-like uranium, the same four layers before
and after the second repair:

    total correlation, layer 1 -> 4     -0.349986 Ha   against   -0.348350 Ha      (0.5 % apart)
    layer increments                    -0.253706  -0.055285  -0.040995
                                        -0.278774  -0.041060  -0.028516           (+10 %, -26 %, -30 %)

Nearly the same total; a substantially different convergence pattern, and the second one falls away faster. As
in GRASP, running the levels of interest in layers with the earlier layers held fixed guarantees NEITHER easy
convergence NOR convergence to the measured value -- so it is the increments that are worth recording and
comparing, and the endpoint alone that is worth least.


## Sending a long job to the compute machine (Rule 22)

Agreed 03-Sep-2026. A separate, much faster machine is available for long computations. It is reached over ssh and
is NOT one of the two working sessions: **it runs compute, never reasoning.** The job is composed here, it executes
there, and the numbers come back here to be judged. Its name, address and resources are machine specifics and so
live in the assistant's own notes rather than in this published file (Rule 14).

**PERMISSION IS REQUIRED, EVERY TIME, AND IT IS NOT A FORMALITY.** The machine is shared and the agreement is to use
it RARELY. So a request is not "may I run something" but a proposal with a size on it, and the maintainer agrees to
the size:

  * WHAT the job computes, in one sentence, and why it cannot sensibly run here;
  * HOW MUCH -- cores and memory it will take;
  * HOW LONG -- a wall-clock estimate, and what happens if it overruns;
  * WHAT COMES BACK -- the output files, and nothing else.

**Send ONE batched job rather than a series**, and poll seldom; a chatty loop of small jobs is exactly the use the
agreement is meant to prevent. A job that needs a judgement while it runs is not a candidate at all -- it must be
fully specified before it starts, or it belongs here.

**THE ASSISTANT IS RESPONSIBLE FOR THE STATE OF THE CODE THERE, and this is the part that makes the output usable.**
A number computed against a different version of JAC cannot be compared with anything, and the failure is silent.
So, before every job: bring the remote clone to a NAMED commit, instantiate its environment there rather than
copying a `Manifest.toml` (which is machine- and Julia-specific and must never be copied), and record the commit
hash and the Julia version ALONGSIDE the output. If the output cannot say which version produced it, it is not
evidence.

**Three practical points, each learned by checking rather than by assuming.** Julia may be on the LOGIN shell's path
only, so a remote command has to go through a login shell or name the binary absolutely -- otherwise it fails in a
way that looks like the job never started. A job must be launched DETACHED, under `tmux` or `nohup`, or it dies
with the ssh connection. And only the output files come back, never the working directory.

**AND THE OUTPUT DOES NOT LIVE IN `/tmp`.** Learned on 03-Sep-2026 by losing five hours: a job's logs were written
to `/tmp`, the shared machine REBOOTED mid-run, and `/tmp` was wiped along with the running job. Two results
survived only because they had already been streamed back into the session; the third was gone with no trace that
it had ever run. So write remote output under `$HOME`, and **fetch each result as it completes rather than
collecting them at the end** -- a batched job is still a series of results, and a result that has not been fetched
does not yet exist. The same reboot is the reason a long remote job needs a cheap way to say how far it got: a run
that prints only on completion is indistinguishable from a run that died.

## Where a change may be made: one machine for the code (Rule 23)

Agreed 16-Nov-2026. Two machines are in use -- one that computes and one that travels -- and `/preparetravel`
already says how work MOVES between them. This rule says where a change may be MADE in the first place, which is a
different question and had until now been decided case by case.

**`src/`, `test/` and `examples/` ARE CHANGED ON THE COMPUTING MACHINE ONLY**, and not as a matter of taste. A
change to JAC is held to a byte-identical behaviour baseline and to a suite run started from `test/` on a still
tree; the travelling machine cannot meet that standard -- it has less of everything and is often behind a slow
link, both of which are machine specifics that belong in the assistant's own notes rather than in this published
file (Rule 14). So the rule is only Rule 11 and the baseline rule followed to their conclusion: **a change that
cannot be VERIFIED where it is made is not COMMITTED there.**

Two further reasons, either of which would carry the rule on its own:

* **Review happens where the maintainer reads code.** A change that lands on the machine he works on can be
  approved in his own editor at once; one that lands elsewhere has to travel through `origin` before he can see
  it, and in between, his picture of the code and the repository differ. That gap is the real content of "it
  confuses me" -- a mechanism, not a preference.
* **One writer is the only protection that actually works.** Git makes a collision visible; a file copy does not.
  On 15-Nov-2026 seven edits made by a live session were destroyed by a push from the other machine, and were
  recovered only because transcripts happened to still hold both sides of every edit. Confining the code to one
  machine REMOVES that failure mode instead of mitigating it.

| what | where it may be changed |
|---|---|
| `src/`, `test/`, `test/approved/`, `examples/` | **the computing machine only** -- the package, its oracle, and the dated claims |
| `tools/`, `internal/` | either machine: they ship no physics and cannot move a published number |
| `CLAUDE.md`, `docs/` | either machine, but a commit from the travelling one says in its message that nothing was run |

**AND THE MECHANISM FOR WHAT THE TRAVELLING SESSION FINDS, because the rule is useless without one:** write the
fix down -- as a patch under `internal/`, or simply in the reply -- and let the other machine apply it, test it and
commit it. Nothing new is needed; it is how the drafts already waiting under `internal/` came to be.

**The honest cost.** A one-line fix found while travelling now waits for a round trip, and the first few times
that will feel wasteful. It is paid back the first time it stops an untested `src/` change from being committed.

**THE BOUNDARY IS WRITTEN DOWN RATHER THAN LEFT TO JUDGEMENT BECAUSE IT WAS CROSSED ON THE DAY IT WAS AGREED.**
`tools/probeAngularSkeletonReuse.jl` was committed from the travelling machine on 16-Nov-2026. Under the table
above that is allowed; under "all code work happens on the computing machine" read strictly, it was not. The table
is the ruling, and a rule of this kind is only as good as its least interesting row.

## Commands

A **command** is a named sequence of steps I execute and then summarize. The leading `/` is optional —
`test Mc` and `/test Mc` are identical. Type `recall commands` at any time to get this list again.

### /test Mx
**Run one example scenario and verify it.**
1. Read `examples/example-Mx.jl`; identify the branch with `if true` (the active scenario).
2. Either the user runs `include("../examples/example-Mx.jl")` in their Julia session and pastes the output,
   or I run it via bash (slower — full JAC compilation).
3. Check the output for physical consistency: correct quantum numbers, right-order magnitudes,
   partial sums matching totals, gauge agreement in expected range.
4. If correct: update `# Last successful:  DD-Mon-YYYY` in the file. If wrong: diagnose before touching code.
5. Report a one-paragraph verdict.

### /test JAC
**Run the general JAC test suite to verify the codebase is not broken.**
Executes `test/runtests.jl` via:
```
cd <JAC-root>/test && julia --project=.. runtests.jl
```
**Must be run from the `test/` subdirectory** (see Rule 11).
This runs all active `@testset` blocks (methods, structs, evaluations, representations,
amplitudes, properties, processes, cascades). Produces a Pass/Fail summary per testset.
A Fail is reported with the failing test name and error before anything else is done.
Note: some tests are deliberately disabled in `runtests.jl` (marked `##`); those are not failures.
The M-branch `example-Mx.jl` files are **separate** from this test suite.

### /testExamples

**Sample 150 example branches AT RANDOM, run each one alone, and JUDGE the result — then put what fails on the
priority list.** Meant to be run at night, and RUN SELDOM: it needs no supervision, but at 150 branches and up
to 500 s each it can occupy a machine for several hours.

It exists because the test suite and the examples fail differently. The suite tests what somebody thought to
test; the examples are where the physics is actually used, and a branch nobody has run in six months drifts
against the code silently. A first sweep of 200 branches on 28/29-Aug-2026 found two live regressions, nine
wrong grids and two one-character typos, none of which any test could see.

**THE FIRST TOUR IS COMPLETE.** Six sweeps between 28 and 31-Aug-2026 ran all ~494 branch guards *then existing*
alone at least once, and that is why the sampling rule below changed: the point is no longer to REACH every branch
but to NOTICE what has broken in the ones that already work.

**BUT THE TREE HAS GROWN BY A QUARTER SINCE, AND THE COMPLETED TOUR DOES NOT COVER THE NEW PART** -- re-counted
22-Dec-2026: **626 branch guards in 160 `example-*.jl` files**, against the ~494 of August. So roughly 130 branches
have never been drawn at all, and for them the first job -- reach it once -- is still open. That is not an argument
for restoring the unvisited-first preference, whose reason the paragraph below retires on its own grounds; it is a
reason to READ THE VISITED RECORD when judging a failed branch, since a branch that has never run is not a
regression and must not be filed as one.

**1. Choose the branches.** A branch is one `if true` / `if false` / `elseif true` / `elseif false` guard in
`examples/*.jl`; there are **626**, counted 22-Dec-2026. **Draw 150 UNIFORMLY AT RANDOM from ALL of them** — no least-recently-visited
preference, no exclusion of what earlier runs drew. **Record the seed**, so a surprising result can be reproduced
exactly.

The earlier rule drew from the unvisited pool, because the first job was to reach every branch once. That job is
done, and with it the reason for the preference: a branch that passed a month ago is now exactly as interesting as
one never drawn, since what this command looks for is what has BROKEN since. Uniform sampling also keeps the
statistics honest — 150 of 626 is 24 % of the tree in one run, so three runs see most things and a real regression
is unlikely to hide for long. Keep appending to the visited record all the same; it is now a history of WHEN each
branch last ran, which is worth having when judging a failure.

**2. Run each one ALONE.** Copy the whole example file, set that one guard to `true` and EVERY other guard in
the file to `false`, so exactly one branch executes. Four harness details, each learned by getting it wrong:

- **Prepend the packages.** Only about a quarter of the example files carry a `using` line; the rest assume a
  live session. Prepend `using JenaAtomicCalculator`, `const JAC = JenaAtomicCalculator`, and
  `using Printf, LinearAlgebra, Distributed`, with `JLD2` and `SymEngine` inside a `try`. Without `Printf`
  a batch of examples fails on `@printf` and it looks like a defect.
- **Julia resolves `include` relative to the SCRIPT's directory, not the working directory.** One example
  includes a sibling file; copy that file next to the generated scripts, and run with the working directory
  set there so relative reads and `zzz-*.sum` output land in scratch rather than in the repository.
- **Allow 500 s per branch, and use `timeout -k`.** Most branches finish inside a minute; the cap exists for the
  minority that legitimately need longer — a heavy-element SCF, a cascade, a continuum sum — and 500 s keeps those
  as RESULTS rather than as timeouts to be discounted. Plain `timeout` sends only SIGTERM, which a branch inside a
  long numerical call can ignore; one escaped for eight hours, so the `-k` is not optional.
- **Two at a time**, no more — each Julia process holds a couple of gigabytes.

**3. VERIFY THE HARNESS BEFORE BELIEVING IT.** Run five branches first and read every failure. If a failure is
the harness rather than the code, fix it and start again. The first attempt at the 28-Aug sweep reported 21
failures of which more than half were its own; a list half made of noise is worse than no list.

**4. Judge each result — this is the part that makes the command worth running.** Completing is NOT passing.
For every branch, read what the branch itself claims and compare:

- **Its own recorded numbers.** Most branches carry a REPORT block or a `Last successful` note quoting values.
  Do they still come out? A branch that completes while its own quoted number has moved by 30 % is a FINDING,
  and it is invisible to any "does it run" check. **Two traps here, both of which produced a false finding on the
  first run: (a) MOST BRANCHES SEND THEIR RESULTS TO A SUMMARY FILE, not to stdout — a number absent from the log
  is usually in the `.sum` the branch opened, so search both; (b) A LAST-DIGIT DIFFERENCE IS NOT DRIFT —
  5.28415 against 5.28416 is the same number rebuilt, and only a change in the leading figures is a finding.**
  Expect this check to reach only a minority of branches: on the first run just 4 of 38 completed branches quoted
  numbers in a mechanically comparable form. **Say how many were actually checked; a branch that merely ran is
  NOT verified.**
- **Physical sense.** Right order of magnitude, correct quantum numbers, partial sums matching totals, gauge
  agreement in the expected range, rates that are not zero and not 1e30, no negative populations.
- **Its own warnings.** A run that completes while printing NOT CONVERGED, or a grid warning, has not passed.
- **What the date claims.** A branch marked `Last successful: <date>` that now fails or has drifted is a
  REGRESSION and ranks far above a branch marked `unknown`, which has simply never worked. Say which.

**5. Report in six classes, and do not blur them.**
`VERIFIED` (ran and its numbers stand) · `DRIFTED` (ran, numbers moved — quote both) · `FAILED` (raised) ·
`TIMED OUT` (not a defect, say so) · `NOT A DEFECT` (a branch needing an earlier branch of the same file, or a
guard correctly refusing a wrong grid — the code was right and the EXAMPLE is wrong; still worth an item, but
say plainly that `src/` behaved) · **`RAISED AS DESIGNED`**.

**That last class is the one a does-it-run sweep gets backwards, so read the branch's own text before judging it.**
Some branches are GUARD TESTS: they ask for something impossible on purpose, to check that the code refuses
instead of returning a plausible number. For those, raising is the PASS and completing would be the defect. The
28-Aug sweep marked `example-Pc.jl` branch b a failure when its own comment says "a guard test, not a physics
branch" and sets `width = 0` deliberately. Judge such a branch by whether the error it raises is the error it
says it expects — and if it dies on a DIFFERENT error first, that is a real finding, because the earlier fault
is masking the guard the branch exists to demonstrate. That is exactly what had happened there.

**6. Add FAILED, example-is-wrong, and FAILED-TO-REPRODUCE results to the priority list**, one item each, with
the file and line, the error or the two numbers, and **one sentence saying what made you doubt it** — that
sentence is the point of the exercise and is what a later reader will act on. Do NOT add timeouts, and do NOT
add branches that merely need an earlier branch to have run.

**AND THE REPRODUCTION TRIGGER IS NARROW ON PURPOSE, because the wide version drowns the list.** File an item
only when a branch that **HAS a `Last successful` date** fails to reproduce the numbers written **ON that dated
line**. That is the regression signal and nothing else is. Measured on the 150-branch run of 17-Oct-2026: the
wide rule — any unreproduced number anywhere in any checkable branch — would have filed **51 items in one
night** against a list holding 8; the narrow rule files **9**. And most of the 51 are not drift at all:
`example-Cb.jl` alone contributes 12, every one of them a published Dirac-Fock target that the run never
prints. `tools/checkExampleDrift.py` cannot tell a moved number from one that was never a result, and says so
rather than guessing.

A branch that fails this way has two equally legitimate ends, and the second is often the right one: restore
its `Last successful` status, **or change the branch deliberately** because the dated claim is no longer the
claim worth making. The second closes the item with no `src/` work at all.

**RUN THE REGISTER CHECK ON EVERY ONE BEFORE FILING IT** -- step 5 of `/priority`, and this command is where it
matters most. A sweep re-derives symptoms from scratch and has no memory of what was decided; it will happily
re-file something settled six weeks ago, in whatever words this run happens to produce. So for each candidate:
write the symptom as the sweep reported it, grep the register's section files, and then **read the section in full**,
because the same thing returning under a different description is precisely what a grep cannot catch and is the
failure this check exists for.

**7. UPDATE THE DATES THE SWEEP HAS EARNED, AND ONLY THOSE** — per Rule 7, which this command is the main
consumer of. Every branch run gets `# Last visit:` with its class in parentheses where it produced no result.
A branch whose dated claim line reproduces gets `# Last reproduced:`. **`# Last successful:` is never written
by this command**, because a sampled overnight run is not the physical judgement Rule 7 asks for and
reproduction proves stability rather than correctness — that date stays with `/test Mx` and with a human
deciding. An existing date is never erased by a failed attempt; the attempt is recorded beside it.

### /push JAC
**Test, then commit to git.**
1. Run `/test JAC` first. Any failure blocks the push.
2. Collect all modified files (`git status`), draft a commit message, show it to the user.
3. **Wait for explicit user confirmation** before `git add` / `git commit`.
4. After commit: **wait again** for explicit push approval before `git push`.
   (CLAUDE.md rules "never commit / never push without explicit approval" are never bypassed.)

### /pulls
**Triage open pull requests on GitHub.** Needs `gh` authenticated (`gh auth status`); a PR that touches
`.github/workflows/*.yml` additionally needs the `workflow` OAuth scope (`gh auth refresh -s workflow`) beyond
the default `repo`/`gist`/`read:org`.

1. `gh pr list --state open` and read each one's diff (`gh pr diff <n>`). Classify every PR as either
   **mechanical** (a dependabot/CompatHelper bound widening touching only `Project.toml` or a workflow file,
   no logic change) or **substantive** (any real change under `src/`, `test/`, or `examples/`).
2. **Mechanical PRs**: show the one-line diff, wait for explicit approval, then
   `gh pr merge <n> --squash --delete-branch`.
3. **A mechanical PR that is CONFLICTING against master** cannot be rebased from here — a bot's branch is not
   ours to rewrite. Close it with a comment explaining why, then apply the identical change directly as a
   fresh one-line commit (same commit/push approval steps as `/push JAC`).
4. **Substantive PRs are never merged on diff-reading alone** — the physics or the logic is the maintainer's
   judgement, exactly as for any other `src/` change (see the Reference file update protocol). Summarize what
   the PR changes and wait; do not classify it as mechanical to avoid that wait.
5. Re-run `gh pr list --state open` at the end and report exactly what remains, so the count is never assumed.

### /audit ModuleName
**Check one source module for convention violations.**
Read `src/module-<Name>.jl` and report anomalies as a bullet list (no changes made):
missing or malformed docstrings, functions not at column 1, misaligned copy-constructor columns,
`##x` dead-code markers, naming violations, missing `Settings()` zero-arg constructor,
`field == nothing` guards instead of `isnothing(field)`.

### /hygiene ModuleName
**Apply the Rule 15 code-hygiene rules to ONE source module.**
The acting counterpart of `/audit`, which only reports. One module per invocation, as always.

1. Capture a **behaviour baseline** first: run one real case through the module and save its printed output.
   Without this the pass cannot be verified, so it is not optional.
2. Reorder: structs and their methods first, then the remaining methods alphabetically, two blank lines apart.
3. Fix comments, per Rule 15.6-15.8 AS RULED 08-Nov-2026: **every comment takes a single `#`**, standalone or
   appended, the sole exception being a `## n` row index in a transcribed data table; **every `#####` separator
   is left untouched whatever it carries**; empty `#` lines go. An appended comment is READ before it is
   touched, and deleted outright if it is not instructive. Then **re-flow docstring prose and comment blocks to
   USE the 140-column width** (Rule 15.5) -- filling the line, not just staying under it -- including the
   descriptions in the `+ field ::Type ... text` tables. **Five things are NOT re-flowed**: copy-constructor
   keyword lists, indented examples, commented-out CODE, a formula or ASCII-art expression, and a line long only
   because of a URL. A re-flow is verified by comparing the **word sequence** before and after: it must be
   identical, since a re-flow may change only where the line breaks fall. That check is what separates
   re-flowing from rewriting.
4. Give every method its own docstring with signature and purpose, stating the return value where the method's
   NAME does not already settle it (Rule 15.4 as ruled 08-Nov-2026); **remove historical
   remarks that can no longer be checked**. Two shapes are worth grepping for, because both are left behind by
   a retirement and both survive as text that no longer says anything: a docstring that describes itself --
   `... as Module.thisSameFunction, but ...`, which was a real contrast only while the other version existed --
   and a paragraph explaining what an earlier form *used to* do.
5. Add the trailing blank line before each `return( ... )` where the function is long enough to warrant it.
6. Verify: the saved output must be reproduced **byte for byte**, and `/test JAC` must be unchanged with no
   approved reference re-approved. Report both.
7. Report what was changed as counts (comments, banners, docstrings added, methods reordered) plus any
   historical remark removed, since that last one is a judgement and the maintainer may disagree.

Steps 2-5 are mechanical and are shown as a representative diff before being applied broadly, per the
collaboration rule on bulk changes.

**Before starting, switch the session to auto-accept** (shift+tab in the CLI and in the VSCode extension).
A hygiene pass is dozens of small scripted steps -- reorder, re-flow, re-measure, re-run the baseline -- and
confirming each one individually costs more attention than reading the final diff does. This is safe here for
a specific reason, not as a general habit: the pass is verified by a byte-identical baseline and an unchanged
test suite, so a wrong step is caught by the verification rather than by the confirmation prompt. The two
prompts still worth keeping are the ones the collaboration rules protect -- the commit and the push.

### /diff
**Summarize recent changes.**
Run `git log` and `git diff` since a reference point (last commit, named date, or "since we started X").
Report: which files changed, what kind (bug fix / new feature / display fix),
and whether any `# Last successful:` dates went blank.

### /diff src
**List changed source files with line counts.**
Runs `git diff --stat HEAD -- src/` and reports only the files under `src/` that differ from the
last commit, together with the number of lines added (+) and removed (−) in each.
Output is a compact table — no diff content shown.
A different baseline can be specified: `diff src <commit-sha>` or `diff src <branch>`.

### /diff src details
**List changed source files and show the actual diffs.**
Runs `git diff HEAD -- src/` and reports the full unified diff for every changed file under `src/`.
Each file section shows the exact lines added (+) and removed (−).
Same baseline rules as `/diff src`.

### /scan src
**Check all source modules for structural anomalies.**
Walk every `src/module-*.jl` file and report: non-source content (data, examples),
modules missing a `Settings` struct, functions not starting at column 1, missing `##` section separators.
Produces a short checklist only — no changes made.

### /audit appearance
**Audit JAC's public presentation, documentation reach, and field visibility — not code hygiene.**
`/hygiene` and `/audit ModuleName` ask whether `src/` reads well to someone who already has the code open;
this command asks whether a stranger who has never heard of JAC would find it, understand it, and start
using it. Nine dimensions, read-only, no changes made on its own:

1. **GitHub repo surface** — topics, description, homepage URL, badges, issue/PR templates, social
   preview, and a first-contact read of `README.md` (is the value proposition before the jargon, is there
   a runnable quickstart, does it match the latest release).
2. **Comparison against named comparable codes** — at minimum GRASP2018, FAC and AMBiT (the real peers),
   plus one well-presented Julia-ecosystem package as a style benchmark. Judge JAC against what these
   codes actually do, not against an invented ideal.
3. **Documentation content and navigation completeness** — walk `docs/make.jl`'s page list against what
   each page actually contains; flag stubs, shipped placeholders, and material that exists in the repo but
   is not wired into the built site's navigation.
4. **Accessibility for a first-time visitor** — install to first result, in as few steps as the docs
   actually require today.
5. **Tutorial coverage across three named levels** — a newcomer who has never run an atomic-structure code,
   an experienced user arriving from another code (GRASP/FAC/Cowan) wanting a translation, and a Julia
   developer who wants to extend JAC itself. Say which of the three is served, partially served, or missing.
6. **Advertisement/visibility channels beyond the repository** — conference and workshop presence,
   citations by name in review articles, forum/community threads, registries (ASCL, JOSS, Zenodo) —
   benchmarked against what the comparable codes in (2) actually use, not against channels invented for
   this check.
7. **The AI-assisted development story as a disclosed, citable asset** — is it stated plainly (it already
   is, in the README's "How JAC is developed" section), and is there anything written up (a manuscript, a
   docs page) that turns the disclosure into something citable rather than a single sentence.
8. **At-a-glance recognizability of JAC's capabilities** — can a non-expert glancing at the repo or docs
   site grasp what JAC can compute without reading prose end to end (`CAPABILITIES.md`'s own existence and
   visibility is the central fact here).
9. **Concrete, low-effort investments toward field recognition** — the cheap, reversible, high-leverage
   moves first (repo metadata, a citable DOI, a "Supporting and Citing" section if one is not already
   adequate), stopping short of chasing a channel the field's own comparable codes do not use either.

**Run as parallel research, same shape every time**: one pass over the GitHub/repo surface (dimension 1,
and the git-adjacent slices of 3/4/8), one pass reading `docs/` content and the example/demo tree end to
end (dimensions 3 and 5), one pass of web research for comparable codes and external visibility (dimensions
2, 6, and the visibility half of 9) — then direct reasoning, from standing project context rather than new
research, on dimension 7 and the rest of 9. Synthesize into one report, dimension by dimension, each
finding tagged **quick win** (free or near-free, reversible, no judgement call) or **needs real work**
(drafting, a real decision, or an ongoing cost like moderating Discussions). **Never proposes or makes a
change on its own** — report only, the same discipline as `/audit ModuleName` — and quick wins are acted on
only once the maintainer says to start them.

### /release
**Guide the maintainer through a public release, one step and one question at a time.**
Rule 17 says WHAT has to be done; this command says HOW the two of us do it. The maintainer decides about the
physics, the texts, the version number and the moment of publication; everything technical is the assistant's work.

**How to talk during this command.**
- One step per message, in plain words: what was done, what it means, and ONE question. Logs and internal names of
  GitHub or Julia services stay out unless asked for.
- Start each message with the position, e.g. "Step 3 of 6: reading the texts".
- If a web page must be used by hand: give the full address in a block to copy (links are not always clickable),
  say what should be seen there, which button to click, and which button NOT to click. Then wait for the answer.
- Announce expected e-mails and "failed" marks BEFORE they arrive, and say whether anything has to be done.
- Record the state after each step in `work/release-X.Y.Z/README.md`. `/release` typed again reads this file and
  continues there, also on another day.

**The six steps.**
1. **Ready?** Compare with the last version in the General registry, NOT with the last tag on GitHub. List what is new,
   what breaks for a user, and what is still open or uncommitted. Suggest the version number and check that it does not
   skip one. *Question: do you agree with this number and this content?*
2. **Prepare.** Steps 1-10 of Rule 17, without commit: tests, documentation, examples, news, registration comment.
   Report only the result and anything that failed. *No question, unless a decision is needed.*
3. **Read.** Show the release text and each changed page as a readable file. *Question: is the text right?*
4. **Publish.** Name the files, the version and the commit message. *Question: shall I publish X.Y.Z?* Only an explicit
   "yes, publish" starts this step; an earlier approval or a "yes" to another question does not count. It covers:
   commit, push, waiting until the GitHub tests have PASSED, and then the registration comment on the release commit,
   posted once from the maintainer's GitHub account. If a test fails, stop and report; nothing is registered.
5. **Register.** Watch the request in the registry until it is accepted. An objection is explained in plain words and
   answered only after a further "yes" -- e.g. `[merge approved]` for a version number skipped on purpose. A tag or
   release is never made by hand; both appear by themselves after the acceptance.
6. **Check.** The tag is the release commit; a fresh `Pkg.add` gives the new version (the download server may lag);
   the stable documentation shows it; Zenodo has archived it. Report version, commit and DOI, ready to be cited.

**A registered version cannot be taken back**, which is why step 4 has its own question. Anything found afterwards goes
into the next patch release.

**Every version published on GitHub is also registered.** 0.8.1 and 0.9.0 were released by hand and never registered, so
that `Pkg.add` gave 0.8.0 until 02-Jan-2027, and 0.10.0 needed an extra approval for skipping a number.

**Small releases, about every 4-8 weeks.** At the start of a session, mention in one line if the last registered version
is older than eight weeks; do not start a release unasked.

### /priority
**Display the working priority list, and drop from it whatever has been closed.**
One of the four lists described in Rule 20; the others are reached by `/application`, `/challenges` and by asking
for the competition list by name.
The list itself is not kept here — it names collaborators and unpublished work, which Rule 14 keeps out of
this file — but lives in the assistant's memory directory as the single file that the command reads and
rewrites.

1. Read the priority list and print it **in full**, in its stored order, with each item's stored number.
2. For each item, judge whether it is still open. An item is **closed** when the defect is fixed in `src/`,
   the validation has been done, or the maintainer has said it is done — not when it merely looks stale.
3. **Remove every closed item from the stored list, and NEVER RENUMBER.** The numbers are permanent
   identifiers: a closed item's number is retired and the list is left with a gap, which is correct and must
   not be tidied away. Renumbering makes "item 8" mean something different from one day to the next, so that
   neither side can refer to an item reliably. Record each closure in the list's CLOSED section, by number,
   and say which items were removed and why, in one line each.
4. Items carrying a `verify` or `memory only` marker have not been re-checked against `src/`. Do not remove
   one on the strength of the marker alone; either check it or leave it, and say which.
5. **THE REGISTER CHECK -- NO ITEM IS ADDED TO THE PRIORITY LIST WITHOUT IT, AND IT FIRES EARLIER THAN THAT
   AS WELL.** `THE SETTLED REGISTER` holds one line per thing already decided, in lettered topic sections so that
   the one section a question belongs to can be read in seconds. **SPLIT INTO ONE FILE PER SECTION 22-Nov-2026 on
   the maintainer's instruction**, the register having reached 295 lines and outgrown its own promise that reading
   all of it costs a minute; the priority list keeps the index and the discipline, the sections sit beside it.

   **AND THE SPLIT CARRIES AN OBLIGATION, because it works against step (c) below.** A full read is what catches the
   same thing returning in DIFFERENT WORDS, and eleven files make that harder rather than easier. So every section
   file states its own SYMPTOM KEYS in its description -- the one field a memory list pass reads -- and the mitigation
   is that one pass still shows every symptom in the register without opening a file. A section is opened only once a
   key looks close. If a description ever goes stale against its own rows the split has broken, and the descriptions
   are what to repair.

   **THE EARLIER TRIGGER, added 04-Nov-2026 because filing is too late: BEFORE BUILDING A DETECTOR, A
   DIAGNOSTIC, A GUARD OR A SCAN -- AND AGAIN BEFORE ACTING ON WHAT ONE REPORTS -- GREP THE REGISTER FOR THE
   QUANTITY IT MEASURES.** Not for the conclusion expected from it. The register is keyed by "symptom a
   detector would report", and that IS the quantity: a column name, a ratio, a unit, a threshold. The check as
   written below fires at the moment of REPORTING, while the machine time and the wrong turn are spent at the
   moment of MEASURING -- so the duty at filing is necessary and arrives after the cost.

   **AND A DETECTOR STATES WHAT IT WOULD MISS, not only what it reports.** More than twenty detectors have been
   built here and every one but a single case erred toward noise -- over-reporting, which trains a reader to
   discount them. The exception is the one that matters: on 09-Nov-2026 a quality indicator was found to have
   been reporting the wrong quantity for an entire class of rows while reading "ok" on 28 rows whose own
   multipole disagreed between gauges by factors up to 3.8e4. A quiet detector had been read as good news. So a
   new detector is accompanied by the one sentence that says what a defect of this kind would look like **if the
   detector could not see it** -- and if that sentence cannot be written, the detector is not calibrated yet.

   **AND THE REFRAMING THAT MAKES IT WORTH DOING RATHER THAN MERELY OWED: the register is not only a guard
   against re-filing settled work, it is a LIBRARY OF CALIBRATED INSTRUMENTS.** Measured 04-Nov-2026: a
   radial-extent orbital diagnostic was written, believed and acted upon across two job launches and about two
   hours of machine, while section D already carried the calibrated form of that same instrument -- `extent/box`
   OVER-WARNS because it measures where a tail EXISTS and not its WEIGHT, and the discriminator is `Z_eff`
   together with `n >= 3` -- settled 17-Oct-2026 and amended 21-Oct-2026, with its two false-positive classes
   enumerated. Grepping `extent/box` or `fraction of box` lands on that row at once; grepping the conclusion in
   view all afternoon returned nothing, which is why the key must be the quantity and not the conclusion.

   Before an item is added:

   a. **Write the SYMPTOM first** -- what a detector, a grep or a sweep actually reported, in its words
      ("100 `error("stop aa")` markers remain", "`measureRydbergExponent` gives p = 1.3"). Not the conclusion
      drawn from it.
   b. `grep` that symptom against the register. An exact hit means: do not add the item.
   c. **THEN READ THE WHOLE REGISTER ANYWAY, and this step is the one that matters.** A grep catches only the
      same WORDS. The failure this check exists for is the same THING coming back in DIFFERENT words -- an item
      deleted as settled, re-derived months later by another route, and filed under a new description that
      matches nothing. The register is kept short for exactly this reason: reading all of it costs a minute,
      and only reading it can catch a re-wording.
   d. If the thing is already there, do NOT add the item. If the register's own line has gone stale, say so to
      the maintainer rather than quietly overriding it.

   **And when an item is CLOSED, the reverse duty applies:** add one line to the register, keyed by the symptom
   a future detector would report, never by the item's number. **If the thing can be re-found by looking at
   `src/`, put the closing note AT THAT PLACE IN `src/` as well** -- a comment at the function cannot go stale
   against the code and cannot be missed by whoever reads the code. That is the only part of this check that
   does not depend on somebody remembering a list exists.

   **WORKED EXAMPLE of step (c), reading the register rather than trusting a grep of it.** On 15-Nov-2026 an idea
   was declared "absent from all four lists" after grepping the priority, application, competition and
   challenges lists for its wording, and the grep was right -- none of those words appeared. Reading the settled
   register in full, the same idea turned up under a different name, `CsfG`, already proposed and already
   declined, with its reasoning recorded. The grep was correct and the conclusion drawn from it was wrong, which
   is precisely the failure step (c) exists to catch: the same THING had come back in DIFFERENT words, and only
   reading the register -- not searching it -- found that.

The command only reads, prints and prunes. It never starts work on an item.

### /application
**Display the application list, and drop from it whatever has been delivered.**
The third of the three working lists, beside `/priority` (defects and open work in `src/`) and the competition
list (capability other codes have). Like the priority list it is not kept here — it names collaborators,
unpublished work and correspondence, which Rule 14 keeps out of this file — but lives in the assistant's memory
directory as the single file the command reads and rewrites.

**What belongs on it.** Physics that is driven from OUTSIDE the code: a colleague is waiting, a paper is in
preparation, a reply is owed, a measurement has appeared that we said we would compare against. The
distinguishing test is that neither of the other two lists' questions decides anything — such an item can be
scientifically minor and still be the most urgent thing here because someone is blocked on it, and it can be
fine physics and wait a year because nobody is. It is therefore ordered by **the strength of the outside
obligation**, not by severity, and the field that matters is *who is waiting, and since when*.

1. Read the application list and print it **in full**, in its stored order, with each item's stored number.
2. For each item, judge whether the obligation is discharged — the run made, the reply sent, the collaborator
   answered — not merely whether the physics still interests us.
3. **Remove every discharged item, and NEVER RENUMBER.** Its number is retired and the list keeps the gap.
4. Its numbers carry an **`A` prefix (A1, A2, …), deliberately not integers**, so that "item 8" always means the
   priority list and "A3" always means this one. The five items it started with arrived from the priority list
   as 36–40, and those integers stay retired there rather than being reused.

The command only reads, prints and prunes. It never starts work on an item.

### /challenges
**Display the challenges list — what is held open, and on what condition it comes back.**

The fourth list, beside `/priority` (defects in `src/`), the application list (physics driven from outside) and
the competition list (capability other codes have). Like them it lives in the assistant's memory directory, not
here, and this command describes only the mechanism.

**What it is good for.** Some work is neither to be done nor to be forgotten: a measured speed-up that falls below
the standing bar, a model whose formula could not be confirmed, an import nobody yet has files for, a module
postponed so long that nobody remembers what it would cost. Left on the priority list these read as tasks, and
someone eventually starts them. Deleted outright, the reasoning is lost and the same idea is proposed again in six
months. The challenges list is where such a thing is kept ON PURPOSE, with three questions answered — **WHEN** it
would come back, **WHETHER** it should, and **HOW** much it would be — so that the next reader inherits the
judgement instead of repeating it.

1. Read the challenges list and print it **in full**, with each item's ORIGINAL priority number.
2. For each, say whether its stated CONDITION has been met. That is the only question this command asks.
3. **Move an item back to the priority list only when its condition is met**, and say which condition and what
   changed. It returns under its own old number.
4. **Never move an item back "for triage"** — see Rule 20. Re-examining something already settled, with no new
   evidence, is the failure this list exists to prevent.
5. If a condition has become impossible, the item is closed and its number retired, with the reason recorded.

The command only reads, prints and checks conditions. It never starts work on an item.


### /summarize
**End-of-session structured summary.**
Lists: modules changed (and what kind of change), example branches tested (with dates),
open items (blank dates, known bugs, planned next steps).
Important findings are saved to the memory system.

### /preparetravel
**Prepare both machines before leaving. Steps are labelled with the machine they run on.**

The aim is that the laptop carries everything needed and the desktop is left in a state that can be returned to
without archaeology. The whole reason this command exists: work left uncommitted on a machine you are flying away
from cost an evening once, and the fix is thirty seconds.

**ON THE DESKTOP** — leave nothing behind:
1. `git status`. If it is not clean, decide file by file. Anything worth keeping is committed and pushed; anything
   unfinished goes to a branch rather than staying loose:
   `git checkout -b wip/desktop-<date> && git add -A && git commit -m "WIP" && git push -u origin HEAD`
2. `git push` whatever is on the current branch, so the laptop can reach it.
3. Note what is still RUNNING. Long jobs continue while you travel only if they were started under `tmux` or
   `screen`; a job started in a plain ssh window dies when the link drops.

**ON THE LAPTOP** — take copies:
4. `git pull` on every branch you may want to touch while away.
5. **`apps/` IS SYNCHRONIZED IN BOTH DIRECTIONS, NOT MERELY FETCHED.** `jac-send` first, then `jac-fetch`, so the
   two machines START the trip level. A pull alone is the mistake this step exists to prevent: on 01-Oct-2026 a
   sweep found **72 files across 12 `apps/` folders** sitting only on the laptop, the oldest a fortnight old,
   because every sync had been a pull and the matching `/returntravel` push was never run. Nothing was lost, but
   none of it had reached the machine that does the computing. `jac-results` then brings `work/` output if you
   want to read it en route.
6. `jac-memory-pull` — brings the assistant's memory across, so nothing has to be re-explained.

   **AND VERIFY, rather than trusting the transfer:** a dry run in BOTH directions must come back empty
   (`rsync -avzn --itemize-changes` each way), and the two `ls -1 apps` must agree -- equal FILE COUNTS are not
   enough, since a rename shows as one file on each side. Where a dry run reports a file present on both with
   differing content, `md5sum` it before letting either side win: rsync's quick check compares SIZE AND MTIME
   only, so two files of equal size and different content are reported as needing a mere timestamp fix.
7. **Test the VPN before leaving.** The desktop sits at a private address: it is reachable from the institute
   network, and NOT from a hotel without the VPN. That is much better discovered at home than in a departure lounge.

**What NOT to copy:** `Manifest.toml` is machine- and Julia-specific. If an environment misbehaves on either
machine, the fix is `rm Manifest.toml` and `Pkg.instantiate()`, never a copy from the other side.


### /returntravel
**Come home: fold the trip's work back and start again on the desktop.**

**ON THE LAPTOP** — hand everything over:
1. `git status`, then commit and push everything, including any branch made while away.
2. `jac-send` — returns `apps/` with whatever changed while travelling.
3. `jac-memory-push` — returns the memory, so the desktop sessions know what happened on the trip.

**ON THE DESKTOP** — take it up again:
4. `git pull`, and merge any travel branch into the line it belongs to.
5. `rm Manifest.toml && julia --project=. -e 'using Pkg; Pkg.instantiate()'` if Julia has moved on either side.
6. Run the suite from `test/` (Rule 11). It is the proof the desktop is ready, not a formality.

**Which machine wins.** For `apps/` and for the memory the rule is simply: **the machine you were working on wins**,
and these two commands push in that direction. `jac-fetch`/`jac-send` and the memory pair copy only what is newer or
missing and delete nothing, so a mistaken direction is recoverable -- but running them the wrong way round can carry
a stale file over a fresh one, so follow the labels.

**Starting a SECOND session.** Both sessions work in the **same directory, on the same branch**. No worktrees, no
second branch, no merging between sessions, and nothing for the maintainer to remember or run.

What makes that safe is a discipline that belongs to the SESSIONS, not to him. Each session:

- **never uses `git add -A`, and never commits without an explicit pathspec** -- `git commit -F <msg> -- <only the
  files this session changed>`. A commit without a pathspec on a shared tree sweeps up the other session's staged
  work; this has happened, twice in one week, and the pathspec is what stopped it;
- **never runs `git checkout`, `git stash`, `git pull` or `git merge` without saying so first**, since all four
  change files under the other session;
- **states at the start which modules are its own**, and stays off the others'. A module assigned to neither session
  belongs to neither;
- **does not run the test suite while the other session is running it** -- they write the same files under `test/`.

If a session cannot say which files are its own, it must not commit.

**PARTITION BY DEPENDENCY, NOT BY TODAY'S FILE LIST.** Naming the modules each session owns is necessary and not
sufficient: a session working a THEME will reach every module that theme touches, days before it opens them. On
27-Aug-2026 one session migrated the spin-angular convention through 25 modules in an afternoon, while the other
went looking for "independent" work and picked `ImpactExcitation` -- untouched at that moment, and three
`SpinAngular` references away from being next. The usable test is one grep: a module with ZERO references to the
other session's theme is safe, one with any is not, however quiet it looks. State the theme, not just the files.

**BEFORE `git commit`, THREE CHECKS, because the tree moves under you.**

- `git status --porcelain` and stage by explicit pathspec, never `-A`, `.` or `-u`;
- `git diff --cached <each file>` must contain ONLY your own hunks. This is what proves you are not reverting the
  other session's work in a file you both edited. On 27-Aug `module-Hamiltonian.jl` changed hands four times,
  including a revert and a re-land, while an edit of the other session's sat in the working copy the whole time;
  the staged diff showing two hunks and nothing else is what made that safe to commit;
- **re-read the code your commit MESSAGE describes.** A message drafted ten minutes ago can be false by the time
  it is written. On 27-Aug a commit explaining a `sqrt(2j+1)` at a call site was drafted, and the other session
  removed that very factor before it was committed; the message had to be amended before pushing. A message is a
  claim about the code as it stands at HEAD, not as it stood when the work was done.

**A TEST RUN MEANS NOTHING UNLESS THE TREE STOOD STILL FOR ALL OF IT.** Not running the suite at the same time is
only half the rule: an EDIT by the other session during the run is just as corrupting, and silent. Julia compiles
the package once at startup, so a run that began before an edit may or may not have seen it, and afterwards there
is no way to tell. Note the modification times of every file the other session has dirty before starting, check
them again at the end, and report the window: "suite 54/54, their files unchanged at HH:MM:SS across a run from
HH:MM to HH:MM". If the times moved, the run is not evidence and must be repeated. Three suite runs were wasted
this way on 27-Aug before the rule was written down.

**PREFER A TARGETED CHECK TO THE FULL SUITE while the other session is active.** The suite needs a still tree for
three minutes; calling the changed functions directly and comparing numbers needs seconds and cannot be
contaminated. Where a change is claimed to move no number, that claim is better proved by a direct before/after
on the affected functions -- and where a rebuild alone perturbs the result (Rule 12's neighbour, the build
sensitivity), the ONLY sound proof is a CONTROL: put the original file back, rebuild, run, and show it reproduces
the new numbers. That control was needed twice on 27-Aug and settled both cases in minutes.

**THE MEMORY DIRECTORY AND THE WORKING LISTS ARE SHARED TOO, and they have no merge.** Two sessions editing the
priority list or `MEMORY.md` will silently overwrite each other: on 27-Aug an index line was clobbered and had to
be restored, and an item appeared in the list between one session reading it and writing it back. So: re-read the
file immediately before editing it, edit by ANCHORED replacement of a known string rather than by line number,
never rewrite a whole shared file from a copy held in memory, and check afterwards that the other session's
entries are still there. If two sessions must both record something, each adds its own item rather than
renumbering or reflowing the other's.

**AND TAKE A SNAPSHOT BEFORE EDITING ONE OF THEM -- added 12-Dec-2026, after a single bad edit destroyed about
1030 lines of the priority list.** `jac-memory-snap` makes a dated, point-in-time copy of the memory directory,
hardlinked against the previous one, so a snapshot costs only the files that actually changed and keeping a month
of them is free. Run it before any STRUCTURAL edit to a shared list -- an insertion, a reorder, a merge, anything
that is not one anchored replacement -- and recovery is then a `cp` from the right dated folder instead of an
archaeology exercise.

**THE DIRECTORY IS DELIBERATELY NOT UNDER GIT, AND THAT IS THE MAINTAINER'S RULING, 12-Dec-2026.** A repository
there would have made that recovery trivial and was proposed on exactly that ground. It was declined, and the
reason is worth keeping: Rule 14's test -- nothing private in anything git carries -- is crisp only while the
memory directory is not a git thing at all. A repository that "must never gain a remote" replaces a property with
a habit, and this directory holds collaborator names, correspondence and unpublished work. Snapshots buy the
recovery without moving that boundary. **Do not re-propose a repository there.**

**AND THE DEEPER LESSON, since a snapshot is only the second line of defence:** the edit that destroyed those
lines was made by a script through the shell, and such an edit leaves NO trace in the editor's own file history.
The 1030 lines came back only because the OTHER session happened to have opened the same file with the editing
tool the day before. So for a long shared file, prefer the editing tool over a script, and copy the file to
scratch before the first change.

**WHEN THE THEMES COLLIDE, SAY SO AND STOP RATHER THAN WORK AROUND IT.** A session that cannot find work outside
the other's theme should say that plainly and wait, or ask for a different assignment. Half a day of hunting for
something "independent" in a codebase one migration is sweeping produces proposals for work already done, and
that is worse than idleness: on 27-Aug four such proposals in a row turned out to be already fixed or explicitly
forbidden. Waiting is a legitimate answer; inventing scope is not.


### recall commands
Print the command list above (this section). No steps performed.

## Reference file update protocol

When a code change legitimately alters numerical output (a physics fix or new feature):
1. The new `.sum` output must be verified against an independent source before updating.
2. Updating a `test/approved/*.sum` reference file is a deliberate editorial act — never do it
   automatically or silently.
3. A purely structural change (rename, refactor) must pass all tests unchanged. If a test fails
   after such a change, something went wrong.
4. **Worked example.** An external contribution once arrived in which three approved references came out
   different from the ones in the repository. The contributor did the right thing on both counts: they left
   `test/approved/*.sum` unchanged rather than overwriting it to make their own run agree, and they said plainly
   which three files differed and by how much. What remained — for each of the three, whether the contribution
   had repaired a wrong number or introduced a regression — is a physics judgement, and it is the maintainer's,
   never the contributor's and never a tool's, however confident a diff looks.
