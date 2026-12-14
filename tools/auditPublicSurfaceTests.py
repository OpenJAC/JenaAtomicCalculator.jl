#!/usr/bin/env python3
"""
[SURFACE-TESTS]  Item 3 clause (d): "the suite must cover what is PROMISED -- the question is not the
count but whether every part of the public surface has at least one test that would fail if it broke."

WHY THIS IS A SEPARATE FILE FROM `auditTestCensus.py`, which must not be duplicated.  That one asks
the question per MODULE and answers it well, with five calibrations; its measured gap is SIX modules.
Clause (d) asks it per EXPORTED NAME -- 607 of them against 108 modules -- which is a different and
much finer surface, and a module being "reached" says nothing about whether one of its exported names
is.  `InteractionStrengthQED` is that tool's own example: five call sites in `src/` and never once
executed, because every one sits behind `settings.qedModel != NoneQed()`.

THE SURFACE IS NOT RE-PARSED HERE.  It is imported from `tools/checkApiStability.py`, deliberately:
two parsers of one thing drift apart, and that file's parser has already been calibrated three times
(a one-line marker struct truncating a file, a mis-blamed docstring, and a bare-name struct key that
hid 16 of 20 field changes).  A second copy would inherit none of that.

**THE TWO INSTRUMENTS BRACKET THE ANSWER FROM OPPOSITE SIDES, AND NEITHER IS THE ANSWER.**  This is
the whole design, and it is the lesson of register H's row on hygiene counts -- fourteen such
detectors were measured on 07-Nov-2026 and THIRTEEN over-counted:

    MENTION   is the name written anywhere under `test/` or in `module-TestFrames*.jl`?
              A name that is NOT mentioned may still be exercised THROUGH A CALLER (`perform` reaches
              most of the code) or under ANOTHER NAMESPACE (`ManyElectronAZ` defines
              `ManyElectron.matrixElement_*`).  So absence of a mention OVER-ESTIMATES the gap, and
              badly;  it is useless alone and is reported only beside the next one.
    EXECUTION did any line of the name's own definition run, per `.cov` counters from a full
              `--code-coverage=user` suite?  A line can execute while NOTHING ASSERTS its result -- a
              testset that constructs a type and prints it is register H's own settled case -- so
              presence of execution OVER-ESTIMATES the coverage.

    So: NEITHER EXECUTED NOR MENTIONED  =  a CERTAIN gap, decidable, and the actionable output.
        EXECUTED but never MENTIONED    =  reached through a caller;  not a gap, but nothing targets it.
        MENTIONED but never EXECUTED    =  the suspicious class -- named in a test that does not run it.

**WHAT NO VERSION OF THIS CAN DECIDE** is clause (d) as literally written: "a test that would FAIL if
it broke" is a property of the ASSERTIONS, not of execution, and nothing short of mutating `src/` and
re-running measures it.  That is the injection method register H records for `Liouville`, and it is
per-test work, not a sweep.  This file narrows 607 names to the handful worth injecting into.

TWO `.cov` TRAPS, taken from `auditTestCensus.py` rather than rediscovered: a `-` means NO COUNTER on
that line, not a non-executable line; and a source file in which nothing ran has NO `.cov` FILE AT
ALL, which is the strongest signal there is rather than missing data.  Julia compiles lazily, so an
uncalled method's whole body reads exactly like a block of comments.

RUN:  python3 tools/auditPublicSurfaceTests.py --cov <dir-of-the-coverage-worktree> [--verbose]
      Without --cov only the MENTION half runs, and the file says so rather than implying a gap.
"""
import argparse
import os
import re
import subprocess
import sys

#  IMPORTING A SIBLING TOOL WRITES `tools/__pycache__/`, WHICH DIRTIES A TRACKED, SHARED WORKING TREE --
#  measured 08-Dec-2026, it appeared in `git status` beside the other session's files.  `__pycache__` is not
#  in `.gitignore` and adding it there is the maintainer's file to change, so the fix stays inside this tool.
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from checkApiStability import parseSurface, packageExports, git   # noqa: E402  -- deliberate reuse

FUNCDEF = re.compile(r"^\s*function\s+(?:[A-Za-z_][A-Za-z0-9_!.]*\.)?([A-Za-z_][A-Za-z0-9_!]*)\s*\(")
SHORTDEF = re.compile(r"^\s*(?:[A-Za-z_][A-Za-z0-9_!.]*\.)?([A-Za-z_][A-Za-z0-9_!]*)\s*\([^)]*\)\s*=\s*\S")
TYPEDEF = re.compile(r"^\s*(?:mutable\s+)?(?:struct|abstract\s+type|primitive\s+type)\s+([A-Za-z_][A-Za-z0-9_!]*)")
#  `@enum EmGauge NoGauge Coulomb Babushkin Magnetic Velocity Length` declares the TYPE and every member on
#  one line, and neither a function nor a struct regex sees any of them.  Measured 08-Dec-2026: all 21 names
#  this tool first could not place were `@enum` members, so without this the report ends in a list of 21
#  names reading as "promised with nothing behind it" -- which is exactly the alarming false positive clause
#  (a) would act on.  There are in fact ZERO dangling exports.
ENUMDEF = re.compile(r"^\s*@enum\s+([A-Za-z_][A-Za-z0-9_!]*(?:\s+[A-Za-z_][A-Za-z0-9_!]*)*)")


def definitionsIn(root):
    """
    Map every name defined in `root/src` to the (file, firstLine, lastLine, kind) of each definition.

    `kind` is "function" where a body exists whose execution can be read off a `.cov` counter, and
    "type" where it cannot -- a struct declaration does not execute, so a type's coverage has to be
    inferred from whether it is CONSTRUCTED, which this tool does not claim to measure.
    """
    out = {}
    for name in sorted(os.listdir(os.path.join(root, "src"))):
        if not name.endswith(".jl"):
            continue
        path = os.path.join(root, "src", name)
        lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
        inDoc = False
        for i, line in enumerate(lines):
            q = line.count('"""')
            if inDoc:
                inDoc = (q % 2) == 0
                continue
            if q % 2 == 1:
                inDoc = True
                continue
            bare = line.split("#")[0]
            m = ENUMDEF.match(bare)
            if m:
                for nm in m.group(1).split():
                    out.setdefault(nm, []).append((path, i + 1, i + 1, "type"))
                continue
            m = TYPEDEF.match(bare)
            if m:
                out.setdefault(m.group(1), []).append((path, i + 1, i + 1, "type"))
                continue
            #  `function integrate                 end` declares a GENERIC function with no method and no
            #  argument list;  methods are added elsewhere as `Basics.integrate(...)`.  A regex demanding a
            #  parenthesis misses it and reports the name as undefined, which reads as a dangling promise.
            m = re.match(r"^\s*function\s+([A-Za-z_][A-Za-z0-9_!]*)\s*$", bare) or \
                re.match(r"^\s*function\s+([A-Za-z_][A-Za-z0-9_!]*)\s+end\s*$", bare)
            if m:
                out.setdefault(m.group(1), []).append((path, i + 1, i + 1, "generic"))
                continue
            m = FUNCDEF.match(bare) or SHORTDEF.match(bare)
            if m:
                #  the body is taken as the next 40 lines, which is enough for ANY line of it to show a
                #  counter;  the question is whether the method ran at all, not how much of it ran
                out.setdefault(m.group(1), []).append((path, i + 1, min(i + 40, len(lines)), "function"))
    return out


def coverageOf(covRoot):
    """
    Read every `.cov` file under `covRoot/src` and return {sourcePath: {line: maxCount}}.

    Several processes write several `.cov` files for one source, so counts are merged by MAXIMUM. A
    source with no `.cov` file is absent from the result, which the caller must read as "nothing ran"
    rather than as missing data -- that is the strongest signal available, not a hole.
    """
    cov = {}
    srcDir = os.path.join(covRoot, "src")
    if not os.path.isdir(srcDir):
        return cov
    for name in os.listdir(srcDir):
        if not name.endswith(".cov"):
            continue
        #  KEYED BY BASENAME, NEVER BY ABSOLUTE PATH.  The coverage run happens in an isolated WORKTREE
        #  (the shared tree must not be flooded with `.cov` files), so its paths are `/tmp/.../cov-wt/src/x.jl`
        #  while the definitions are read from `/home/.../JAC.jl/src/x.jl`.  Keying on the absolute path
        #  therefore matched NOTHING and every function read as never executed -- which printed
        #  "executed by the suite: 0" after a 124/124 run, and 42 names as CERTAIN GAPS that are nothing of
        #  the kind.  A false gap list is the most expensive kind of wrong answer a detector can give.
        base = re.sub(r"\.\d+\.cov$", "", name)
        counts = cov.setdefault(base, {})
        for i, line in enumerate(open(os.path.join(srcDir, name), encoding="utf-8",
                                     errors="replace").read().splitlines(), start=1):
            head = line[:9].strip()
            if head and head != "-":
                try:
                    counts[i] = max(counts.get(i, 0), int(head))
                except ValueError:
                    pass
    return cov


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cov", help="root of a tree whose src/ holds .cov files from a coverage suite run")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()

    root = git("rev-parse", "--show-toplevel").strip()
    #  THE PROMISED SURFACE IS THE PACKAGE'S OWN EXPORT LIST, not every `export` line in `src/`.  Using the
    #  latter measured 607 names where 1.0.0 would promise 347 -- a module-level `export` inside
    #  `module Basics ... end` only makes a name reachable as `Basics.x`.  Both are reported, the promise
    #  first, because a gap in the promised surface matters and a gap in the superset may not.
    promised = packageExports("HEAD")
    allExports, _, _ = parseSurface("HEAD")
    exports = promised
    defs = definitionsIn(root)
    #  MODULE NAMES AND CONSTANTS ARE EXPORTED TOO, and neither is a function or a struct, so a
    #  definition search for them finds nothing.  Lumping them in reads as "131 names promised and not
    #  implemented", which would be alarming and FALSE -- clause (a) already deleted the 20 names that
    #  really resolved to nothing (07-Oct-2026).  So they are named and counted apart.
    modules = set()
    for f in sorted(os.listdir(os.path.join(root, "src"))):
        if f.endswith(".jl"):
            for line in open(os.path.join(root, "src", f), encoding="utf-8", errors="replace"):
                m = re.match(r"^\s*module\s+([A-Za-z_][A-Za-z0-9_!]*)", line)
                if m:
                    modules.add(m.group(1))
    consts = set()
    for f in sorted(os.listdir(os.path.join(root, "src"))):
        if f.endswith(".jl"):
            for line in open(os.path.join(root, "src", f), encoding="utf-8", errors="replace"):
                #  SEVERAL CONSTS MAY SHARE ONE LINE -- `const E1 = ...;   const M1 = ...` is how the
                #  multipoles are written -- and a regex anchored at the start of the line sees only the
                #  first, leaving M1..M4 reported as promised-but-undefined.
                for m in re.finditer(r"\bconst\s+([A-Za-z_][A-Za-z0-9_!]*)\s*=", line.split("#")[0]):
                    consts.add(m.group(1))

    #  THE MENTION HALF -- useless alone, and labelled as such
    hay = ""
    for d in ("test",):
        for dirpath, _, files in os.walk(os.path.join(root, d)):
            for f in files:
                if f.endswith(".jl"):
                    hay += open(os.path.join(dirpath, f), encoding="utf-8", errors="replace").read()
    for f in sorted(os.listdir(os.path.join(root, "src"))):
        if f.startswith("module-TestFrames") and f.endswith(".jl"):
            hay += open(os.path.join(root, "src", f), encoding="utf-8", errors="replace").read()
    mentioned = {n for n in exports if re.search(r"\b" + re.escape(n) + r"\b", hay)}

    cov = coverageOf(a.cov) if a.cov else {}
    print(f"  [SURFACE-TESTS]  item 3 clause (d) -- the public surface against the suite")
    print(f"  {len(promised)} PROMISED names (the package's own export list);  {len(allExports)} module-level")
    print(f"  exports in all (a superset, reachable only as `Module.x`);  {len(defs)} defined names in src/")
    if a.cov:
        print(f"  coverage from {a.cov}:  {len(cov)} source files carry .cov counters")
        #  A SANITY GATE, because the failure above was silent: if almost nothing reads as executed after a
        #  passing suite, the mapping is broken rather than the suite empty.  Refuse to print a gap list then.
        pass  # the gate is applied below, once the sets exist
    else:
        print("  NO --cov GIVEN: only the MENTION half runs, which OVER-ESTIMATES the gap and decides nothing")
    print()

    executed, notExecuted, noDef, typesOnly = set(), set(), set(), set()
    for n in sorted(exports):
        places = defs.get(n)
        if not places:
            noDef.add(n)
            continue
        kinds = {k for (_, _, _, k) in places}
        if kinds == {"type"}:
            typesOnly.add(n)
            continue
        if not a.cov:
            continue
        ran = False
        for (path, lo, hi, kind) in places:
            if kind != "function":
                continue
            counts = cov.get(os.path.basename(path))
            if counts and any(counts.get(ln, 0) > 0 for ln in range(lo, hi + 1)):
                ran = True
                break
        (executed if ran else notExecuted).add(n)

    if a.cov:
        if executed and len(executed) < 0.2 * (len(executed) + len(notExecuted)):
            print(f"  REFUSING TO REPORT: only {len(executed)} of {len(executed) + len(notExecuted)} exported")
            print(f"  functions read as executed after a suite that PASSES.  That is a broken path mapping,")
            print(f"  not an untested package -- check that the `.cov` basenames match the `src/` filenames.")
            return 2
        #  RULE 9: `module-ForPedestrians.jl` IS NOT TESTED BY THE SUITE BY DESIGN -- "the M-branch example
        #  files (example-Ma.jl through example-Mf.jl and beyond) are the ACTIVE TEST SUITE" for it, carrying
        #  `Last successful` dates.  Measured 08-Dec-2026: NINE of the 21 names this reported as certain gaps
        #  are ForPedestrians, so listing them as untested is wrong by design and would send work at something
        #  already covered by another mechanism.  They are separated, not dropped: the question "is the M-branch
        #  date current?" is a real one, it is just not THIS tool's question.
        pedestrian = set()
        for nm in sorted(exports):
            for (path, _, _, _) in defs.get(nm, []):
                if os.path.basename(path) == "module-ForPedestrians.jl":
                    pedestrian.add(nm)
        certain = sorted(notExecuted - mentioned - pedestrian)
        byExamples = sorted((notExecuted - mentioned) & pedestrian)
        suspicious = sorted(notExecuted & mentioned)
        #  `- pedestrian` ADDED 14-Dec-2026:  the Rule 9 exclusion was applied to `certain` on the line above and
        #  NOT here, so `computeCrossSections` -- a ForPedestrians name, whose test suite is the M-branch examples
        #  and not `runtests.jl` -- was reported as a via-caller gap while its eleven siblings were correctly
        #  excluded.  One set subtraction missing from one of two sibling lines;  the tier was 18 and is 17.
        viaCaller = sorted(executed - mentioned - pedestrian)
        #  and the names that subtraction removes are PRINTED rather than dropped:  a ForPedestrians name that the
        #  suite DOES execute belongs in neither `certain` nor `byExamples` (both of which partition the
        #  not-executed half), so without this set it would leave the ledger silently -- the same shape of loss the
        #  subtraction above was added to fix.
        pedestrianRun = sorted((executed - mentioned) & pedestrian)
        print(f"  EXPORTED FUNCTIONS, {len(executed) + len(notExecuted)} with a readable body")
        print(f"      executed by the suite                      {len(executed)}")
        print(f"      NOT executed and NOT mentioned  -- A GAP   {len(certain)}")
        print(f"      ... plus ForPedestrians, tested by the        {len(byExamples)}   (Rule 9 -- the M-branch")
        print(f"          M-branch EXAMPLES and not by the suite          examples are its test suite)")
        print(f"      NOT executed but MENTIONED      -- suspect {len(suspicious)}")
        print(f"      executed but never mentioned (via caller)  {len(viaCaller)}")
        if byExamples:
            print(f"\n  COVERED ELSEWHERE, NOT A GAP -- ForPedestrians, whose test suite is the M-branch examples:")
            print("      " + ", ".join(byExamples))
        if pedestrianRun:
            print(f"\n  ALSO ForPedestrians (Rule 9), and the suite happens to RUN these through a caller:")
            print("      " + ", ".join(pedestrianRun))
        if viaCaller:
            #  PRINTED SINCE 14-Dec-2026, when the certain gaps first read ZERO and this became the only category
            #  left to act on.  These names RUN, so a defect in one of them moves numbers -- which is the opposite
            #  of a certain gap, where nothing runs and a defect costs nothing.  But nothing NAMES them, so no test
            #  asserts their result directly, and clause (d) is about the assertions.  Read it as the next tier to
            #  inject into, not as a defect list.
            #
            #  AND WHAT THIS CATEGORY CANNOT SEE, measured 14-Dec-2026:  a name that IS asserted without appearing.
            #  `TotalAM` runs at module-BasicsAZ-inc-configurations.jl:69,70,158, inside the very displayConfiguration
            #  themes whose J multisets testMethod_DisplayConfigurationThemes hand-pins, so a defect in it fails that
            #  test -- yet the name is written nowhere in the suite and it is listed here all the same.  The MENTION
            #  half is a proxy for "asserted" and is wrong in BOTH directions:  a name can be written in a test that
            #  asserts nothing, and a name can be asserted by a test that never writes it.  So every entry below is
            #  read before it is acted on.
            print(f"\n  EXECUTED ONLY THROUGH A CALLER -- these RUN, but no test names them, so nothing asserts")
            print(f"  their result directly.  The next tier worth injecting into:")
            for n in (viaCaller if a.verbose else viaCaller[:25]):
                print(f"        {n}")
            if not a.verbose and len(viaCaller) > 25:
                print(f"        ... and {len(viaCaller) - 25} more (--verbose)")
        print(f"\n  THE CERTAIN GAPS -- nothing in the suite runs these, and nothing names them:")
        for n in (certain if a.verbose else certain[:40]):
            print(f"      {n}")
        if not a.verbose and len(certain) > 40:
            print(f"      ... and {len(certain) - 40} more (--verbose)")
        if suspicious:
            print(f"\n  NAMED IN A TEST BUT NEVER RUN -- read these first, a test may be asserting nothing:")
            for n in (suspicious if a.verbose else suspicious[:25]):
                print(f"      {n}")
    print(f"\n  NOT DECIDED HERE, by kind:")
    print(f"      exported names that are TYPES only         {len(typesOnly)}   (a struct does not execute;")
    print(f"                                                      its coverage is whether it is CONSTRUCTED)")
    asModule = sorted(noDef & modules)
    asConst  = sorted((noDef - modules) & consts)
    rest     = sorted(noDef - modules - consts)
    print(f"      exported names that are MODULES            {len(asModule)}   (no function or struct to find;")
    print(f"                                                      covered per MODULE by auditTestCensus.py)")
    print(f"      exported names that are CONSTANTS          {len(asConst)}   (gauge/multipole singletons etc.)")
    print(f"      exported, and NONE of the above            {len(rest)}   <-- READ THESE: a re-export, a")
    print(f"                                                      macro-defined name, or a promise with")
    print(f"                                                      nothing behind it")
    for n in (rest if a.verbose else rest[:25]):
        print(f"        ? {n}")
    if not a.verbose and len(rest) > 25:
        print(f"        ... and {len(rest) - 25} more (--verbose)")
    print("\n  " + "=" * 96)
    print("  READ THIS AS A BRACKET, NOT A SCORE.  A name NOT mentioned may still be exercised through a")
    print("  caller, so the mention half over-estimates the gap;  a line that EXECUTES may have nothing")
    print("  asserting its result, so the execution half over-estimates the coverage.  Clause (d) as written")
    print("  -- 'a test that would FAIL if it broke' -- is a property of the ASSERTIONS and is settled only by")
    print("  INJECTING a defect and re-running, which is per-test work.  What this file does is narrow the")
    print("  surface to the names worth injecting into.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
