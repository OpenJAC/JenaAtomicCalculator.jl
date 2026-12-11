#!/usr/bin/env python3
"""
[API-STABILITY]  Item 3 (1.0.0) made the release gate a CONDITION rather than a date, and the
condition was RE-WORDED on 11-Dec-2026 (option C) after being measured against the code:

    "1.0.0 when, for SIX CONSECUTIVE WEEKS,
       (1) no promised type has lost a CONSTRUCTION ROUTE that previously worked;
       (2) no promised VALUE TYPE has changed its field list;
       (3) no promised type has lost or renamed a FIELD;  and
       (4) no exported name has changed meaning."

It used to read "no public struct has gained or lost a field", and that clause was REFUTED BY THIS
TOOL'S OWN OUTPUT: over 30-Oct -> 11-Dec it flags ELEVEN struct changes of which ZERO broke a
caller, and it cannot tell `Basics.Subshell` gaining a field -- which KEPT its two-argument route
deliberately, docstring and all -- from a genuine break.  In Julia a field list is not callable;
what a user's code touches is the CONSTRUCTORS and the PROPERTY NAMES.

SO THERE ARE NOW TWO HALVES, AND THE GATE IS NO LONGER "CHECKABLE FROM GIT IN ONE COMMAND".  The
text half below needs no package and is the cheap way to look.  Clauses 1-3 need the package
LOADED at both ends of the window, because routes and field names are properties of the running
code, and a text parser cannot see a constructor -- so they live behind `--routes`, which builds two
throw-away worktrees and runs `tools/emitConstructionRoutes.jl` in each.  About a minute for the
pair;  a release-time and gate-judging check rather than a per-commit one.

WHAT THE TEXT HALF MEASURES, mechanically and from git alone (no checkout, no package load):

  * the EXPORTED NAME SET, parsed from every `export` line in `src/*.jl`, at the start of the
    window and at HEAD;
  * the FIELD LIST OF EVERY STRUCT, likewise, so that "gained or lost a field" is a set
    difference and not a reading of the diff;
  * the commits inside the window that TOUCH either -- an `export` line, or a line inside a
    struct body -- so that the half this cannot decide is handed to a human with its evidence
    already gathered.

WHAT IT CANNOT DECIDE, AND THIS IS THE HALF THAT MATTERS MOST.  "An exported name has CHANGED
MEANING" is not a mechanical property.  A function that keeps its name and its argument list
while its return units change, or a keyword whose default flips, is a breaking change this tool
reports as PERFECTLY STABLE.  So a clean verdict here is a NECESSARY and not a sufficient
condition, and the commit list is printed for exactly that reason: the mechanical half narrows
the reading to a handful of commits, and the judgement stays with the maintainer.  A tool that
claimed to decide it would be the kind of quiet detector this project has been bitten by.

TWO FURTHER LIMITS, stated so a clean run is not over-read:
  * a struct whose body this parser cannot follow is REPORTED as unparsed rather than silently
    skipped -- a skipped struct would read as a stable one;
  * renaming a field shows as one removal plus one addition, which is correct for the condition
    (the field list changed) but reads oddly, so renames are flagged where a removal and an
    addition occur in the same struct.

A NOTE ON THE WORKTREES, since the tree is shared with a second session: a worktree writes only
inside .git and its own temporary directory, so no file the other session holds is touched.  That is
why this does not use `git checkout`, which would.

EXIT CODES, because "not measured" must never read as "clean":  0 a clean verdict;  2 a violation
(a promised name removed, or a clause 1-3 row);  1 NO VERDICT COULD BE FORMED -- `--routes` was not
passed, or the package could not be loaded at one end of the window.

RUN:  python3 tools/checkApiStability.py [--weeks N] [--verbose] [--routes]
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict


def git(*args):
    """Run a git command in the repository and return its stdout as text."""
    return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout


def sourceFilesAt(rev):
    """The src/*.jl files present at the given revision."""
    out = git("ls-tree", "-r", "--name-only", rev, "--", "src/")
    return [f for f in out.splitlines() if f.endswith(".jl")]


def fileAt(rev, path):
    """One file's text at the given revision, or '' where it did not exist."""
    try:
        return git("show", f"{rev}:{path}")
    except subprocess.CalledProcessError:
        return ""


EXPORT = re.compile(r"^\s*export\s+(.*)$")
STRUCT = re.compile(r"^\s*(?:mutable\s+)?struct\s+([A-Za-z_][A-Za-z0-9_!]*)")
FIELD = re.compile(r"^\s*([A-Za-z_][A-Za-z0-9_!]*)\s*::")
OPENER = re.compile(r"^\s*(?:function|if|for|while|begin|let|do|quote|try|module|macro)\b")


PKGFILE = "src/JenaAtomicCalculator.jl"


def packageExports(rev):
    """
    The PACKAGE's own export list at one revision -- the surface item 3 calls "promised".

    THIS IS NOT THE SAME SET AS EVERY `export` LINE IN `src/`, and conflating the two was a real error
    in this file: a module-level `export` inside `module Basics ... end` makes a name reachable as
    `Basics.x`, while what `using JenaAtomicCalculator` brings into scope -- and therefore what 1.0.0
    would promise -- is only this one list. Measured 08-Dec-2026: 348 package-level against 607
    module-level, and clause (a)'s own October figure was 318, which is the package scale. Three names
    (`Xronecker`, `dummyQZ`, `recastAG`) are exported by a module and defined NOWHERE, and none of them
    reaches this list -- a defect, but not a defect of the promised surface, and the difference only
    becomes visible once the two sets are kept apart.
    """
    names, collecting = set(), False
    for line in fileAt(rev, PKGFILE).splitlines():
        bare = line.split("#")[0]
        if re.match(r"^\s*export\s", bare):
            collecting, bare = True, re.sub(r"^\s*export\s", "", bare)
        elif not collecting:
            continue
        for n in bare.replace(" ", "").split(","):
            if re.fullmatch(r"[A-Za-z_][A-Za-z0-9_!]*", n or ""):
                names.add(n)
        if not bare.rstrip().endswith(","):
            collecting = False
    return names


def parseSurface(rev):
    """
    Parse the exported names and every struct's field list at one revision.

    Returns (exports, fields, unparsed) where `exports` is a set of names, `fields` maps a
    struct name to its ordered field list, and `unparsed` names the structs whose body could not
    be followed -- reported rather than dropped, since a dropped struct would read as a stable one.
    """
    exports, fields, unparsed = set(), {}, []
    for path in sourceFilesAt(rev):
        lines = fileAt(rev, path).splitlines()
        i = 0
        #  DOCSTRINGS AND DISABLED BLOCKS ARE NOT CODE.  Measured 08-Dec-2026, this changes NOTHING in `src/`
        #  today -- all 911 `struct` lines sit at column 1 and not one is indented, so none is inside a
        #  docstring -- and it is kept only so that a future indented example cannot be counted as an API
        #  element.  An earlier comment here blamed a 722-versus-235 struct discrepancy on docstrings; that
        #  was wrong, the real cause was keying structs by their BARE NAME (see below).
        inDoc, inDisabled = False, False
        while i < len(lines):
            line = lines[i]
            if inDisabled:
                inDisabled = "==#" not in line
                i += 1
                continue
            if line.lstrip().startswith("#=="):
                inDisabled = "==#" not in line
                i += 1
                continue
            #  a docstring opens and closes on `"""`;  an odd number of them on one line toggles the state
            q = line.count('"""')
            if inDoc:
                inDoc = (q % 2) == 0
                i += 1
                continue
            if q % 2 == 1:
                inDoc = True
                i += 1
                continue
            bare = line.split("#")[0]
            m = EXPORT.match(bare)
            if m:
                #  an export list may continue over several lines while it ends in a comma
                chunk = m.group(1).strip()
                while chunk.endswith(",") and i + 1 < len(lines):
                    i += 1
                    chunk += lines[i].split("#")[0].strip()
                for name in chunk.replace(" ", "").split(","):
                    name and exports.add(name)
                i += 1
                continue
            m = STRUCT.match(bare)
            if m:
                #  AN EMPTY MARKER STRUCT CLOSES ON ITS OWN LINE -- `struct BoundStatePair <: AbstractTransformKind end`
                #  -- and 35 of 231 structs are of that shape.  Without this they ran to end-of-file and were
                #  reported UNPARSED, which is noise of exactly the kind that teaches a reader to discount a
                #  detector: they carry no fields, so they are stable by construction and must read as such.
                if re.search(r"\bend\s*$", bare.rstrip()):
                    fields[f"{path}:{m.group(1)}"] = []
                    i += 1
                    continue
                name, body, depth, ok = m.group(1), [], 1, True
                j = i + 1
                while j < len(lines):
                    b = lines[j].split("#")[0]
                    if STRUCT.match(b) or OPENER.match(b):
                        depth += 1
                    elif re.match(r"^\s*end\b", b):
                        depth -= 1
                        if depth == 0:
                            break
                    else:
                        f = FIELD.match(b)
                        if f and depth == 1:
                            body.append(f.group(1))
                    j += 1
                else:
                    ok = False
                if ok:
                    #  KEYED BY PATH AND NAME, NEVER BY NAME ALONE.  About a hundred modules each define a
                    #  `Settings`, and a bare-name key collapses them into one entry -- so a field added to
                    #  one module's `Settings` was INVISIBLE whenever another module's was parsed after it.
                    #  That is the quiet-miss class this tool exists to avoid, and it was in the tool itself.
                    #  A file RENAME now shows as one struct removed and one added, which is honest.
                    fields[f"{path}:{name}"] = body
                else:
                    unparsed.append(f"{name} ({path})")
                i = j + 1
                continue
            i += 1
    return exports, fields, unparsed


# ---------------------------------------------------------------------------------------------------------------
#  THE ROUTE-AWARE HALF (the gate's clauses 1-3, added 11-Dec-2026 with option C)
#
#  The text parser above cannot see a constructor, and clauses 1-3 are about constructors and field NAMES, which
#  are properties of the RUNNING code.  So this half loads the package at both ends of the window.  It does that
#  in two throw-away git WORKTREES rather than by checking out: the working tree is shared with a second session,
#  and `git checkout` there would change files under it (the discipline in /preparetravel).  A worktree writes
#  only inside .git and its own directory, so nothing the other session holds is touched.
#
#  The emitter is taken from the CURRENT tree and pointed at the worktree's project, so it does not need to have
#  existed at the older commit -- which it did not.
# ---------------------------------------------------------------------------------------------------------------

def emitterPath():
    """The absolute path of the Julia emitter in the CURRENT tree, not in a worktree."""
    root = git("rev-parse", "--show-toplevel").strip()
    return os.path.join(root, "tools", "emitConstructionRoutes.jl")


def routeRowsAt(rev, label, tmpRoot):
    """Load the package at one revision in a throw-away worktree and parse the emitter's rows.

    Returns a dict name -> (nFields, bucket, aritySet, fieldNameList), or None where the run failed --
    a failure is REPORTED rather than silently read as "nothing changed", since an empty set would
    diff as "every route lost"."""
    wt = os.path.join(tmpRoot, label)
    subprocess.run(["git", "worktree", "add", "--detach", "--quiet", wt, rev], check=True,
                   capture_output=True, text=True)
    try:
        inst = subprocess.run(["julia", f"--project={wt}", "-e", "using Pkg; Pkg.instantiate()"],
                              capture_output=True, text=True)
        if inst.returncode != 0:
            print(f"      {label}: Pkg.instantiate() failed -- {inst.stderr.strip().splitlines()[-1:]}")
            return None
        run = subprocess.run(["julia", f"--project={wt}", emitterPath()],
                             capture_output=True, text=True)
        if run.returncode != 0 or "ROUTEEND" not in run.stdout:
            tail = run.stderr.strip().splitlines()[-3:] or run.stdout.strip().splitlines()[-3:]
            print(f"      {label}: the emitter did not complete -- {tail}")
            return None
        rows = {}
        for line in run.stdout.splitlines():
            if not line.startswith("ROUTE\t"):
                continue
            _, name, nFields, bucket, arities, fieldNames = line.split("\t")
            rows[name] = (int(nFields), bucket,
                          set(int(x) for x in arities.split(",") if x != ""),
                          [f for f in fieldNames.split(",") if f != ""])
        return rows
    finally:
        subprocess.run(["git", "worktree", "remove", "--force", wt], capture_output=True, text=True)


def reportRoutes(start, head):
    """Diff the promised surface's construction routes and field names across the window.

    Returns True where clauses 1-3 are clean, False where any is violated, and None where the
    measurement itself could not be made."""
    tmpRoot = tempfile.mkdtemp(prefix="jac-routes-")
    try:
        print("  ROUTE-AWARE HALF (the gate's clauses 1-3) -- the package is LOADED at both ends")
        before = routeRowsAt(start, "before", tmpRoot)
        after = routeRowsAt(head, "after", tmpRoot)
    finally:
        shutil.rmtree(tmpRoot, ignore_errors=True)
    if before is None or after is None:
        print("      NOT MEASURED.  Clauses 1-3 are UNKNOWN, which is not the same as clean.")
        return None

    def buckets(rows):
        out = defaultdict(int)
        for _, (_, b, _, _) in rows.items():
            out[b] += 1
        return out

    b0, b1 = buckets(before), buckets(after)
    print(f"      promised constructable types   {len(before)} -> {len(after)}")
    print("      buckets  " + "   ".join(
        f"{k} {b0.get(k, 0)} -> {b1.get(k, 0)}" for k in ("absorbing", "marker", "valuetype", "unmeasurable")
        if b0.get(k, 0) or b1.get(k, 0)))

    shared = sorted(set(before) & set(after))
    lostRoute, fieldListMoved, lostField = [], [], []
    for name in shared:
        f0, k0, a0, n0 = before[name]
        f1, k1, a1, n1 = after[name]
        gone = sorted(a0 - a1)
        if gone:
            lostRoute.append(f"{name}: accepted {sorted(a0)} -> {sorted(a1)};  {gone} no longer accepted")
        # clause (2) is scoped by the bucket the type had BEFORE: that is the promise that was standing
        if k0 == "valuetype" and n0 != n1:
            fieldListMoved.append(f"{name}: fields {n0} -> {n1}")
        missing = [f for f in n0 if f not in n1]
        if missing:
            lostField.append(f"{name} ({k0}): lost or renamed {missing};  now {n1}")

    for title, rows in (("(1) LOST A CONSTRUCTION ROUTE", lostRoute),
                        ("(2) A VALUE TYPE CHANGED ITS FIELD LIST", fieldListMoved),
                        ("(3) LOST OR RENAMED A FIELD -- property access breaks for every bucket", lostField)):
        print(f"\n      {title}")
        if rows:
            for r in rows:
                print(f"          {r}")
        else:
            print("          (none)")

    newly = sorted(set(after) - set(before))
    dropped = sorted(set(before) - set(after))
    if newly or dropped:
        print(f"\n      promised set membership: {len(newly)} added, {len(dropped)} removed"
              " -- the export half above is what judges this")
    return not (lostRoute or fieldListMoved or lostField)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--weeks", type=int, default=6,
                    help="the window the condition asks for; item 3 says six")
    ap.add_argument("--verbose", action="store_true", help="list every touching commit, not a count")
    ap.add_argument("--routes", action="store_true",
                    help="also check the gate's clauses 1-3, which need the package LOADED at both ends of the "
                         "window;  two throw-away worktrees, about a minute for the pair")
    a = ap.parse_args()

    since = f"{a.weeks * 7} days ago"
    start = git("rev-list", "-1", f"--before={since}", "HEAD").strip()
    if not start:
        print(f"  no commit older than {since}; the history is shorter than the window.")
        return 1
    head = git("rev-parse", "HEAD").strip()
    startDate = git("show", "-s", "--format=%ci", start).strip()[:10]
    headDate = git("show", "-s", "--format=%ci", head).strip()[:10]

    print(f"  [API-STABILITY]  item 3's 1.0.0 gate, measured over {a.weeks} weeks")
    print(f"  window  {start[:8]} ({startDate})  ->  {head[:8]} ({headDate})\n")

    e0, f0, u0 = parseSurface(start)
    e1, f1, u1 = parseSurface(head)
    p0, p1 = packageExports(start), packageExports(head)

    #  THE PACKAGE LIST IS THE PROMISE AND LEADS THE REPORT;  the module-level superset follows, because
    #  a name reachable only as `Basics.x` is not what 1.0.0 would be promising to keep.
    pAdd, pRem = sorted(p1 - p0), sorted(p0 - p1)
    print(f"  PACKAGE-LEVEL EXPORTS (the promised surface)   {len(p0)} -> {len(p1)}")
    for n in pAdd:    print(f"      + {n}")
    for n in pRem:    print(f"      - {n}")
    if not pAdd and not pRem:   print("      no promised name added or removed")

    added, removed = sorted(e1 - e0), sorted(e0 - e1)
    print(f"\n  module-level exports (a SUPERSET, reachable only as `Module.x`)   {len(e0)} -> {len(e1)}")
    print(f"      {len(added)} added, {len(removed)} removed -- not the promise surface, listed for context")

    #  the struct half:  a field gained or lost in ANY struct that both revisions carry
    changed, newStructs, goneStructs = {}, sorted(set(f1) - set(f0)), sorted(set(f0) - set(f1))
    for name in sorted(set(f0) & set(f1)):
        if f0[name] != f1[name]:
            changed[name] = (sorted(set(f1[name]) - set(f0[name])), sorted(set(f0[name]) - set(f1[name])))
    print(f"\n  STRUCTS          {len(f0)} -> {len(f1)}")
    for name, (plus, minus) in changed.items():
        if plus and minus:
            print(f"      ~ {name}: +{plus} -{minus}   <-- a RENAME reads this way; check which it is")
        elif plus:
            print(f"      ~ {name}: gained {plus}")
        else:
            print(f"      ~ {name}: lost {minus}")
    for n in newStructs:   print(f"      + struct {n}")
    for n in goneStructs:  print(f"      - struct {n}")
    if not changed and not newStructs and not goneStructs:
        print("      no struct gained or lost a field")
    if u0 or u1:
        print(f"      [unparsed, reported rather than skipped: {len(set(u0) | set(u1))}]")
        for n in sorted(set(u0) | set(u1))[:8]:   print(f"        ? {n}")

    #  the half no tool can decide: hand the human the commits that could carry it
    touching = []
    for sha in git("rev-list", f"{start}..{head}", "--", "src/").split():
        d = git("show", "--format=", "--unified=0", sha, "--", "src/")
        if any(re.match(r"^[+-]\s*export\s", l) or re.match(r"^[+-]\s*[A-Za-z_][A-Za-z0-9_!]*\s*::", l)
               for l in d.splitlines()):
            touching.append((sha, git("show", "-s", "--format=%s", sha).strip()))
    print(f"\n  COMMITS TOUCHING AN EXPORT LINE OR A STRUCT FIELD: {len(touching)}")
    for sha, subj in (touching if a.verbose else touching[:12]):
        print(f"      {sha[:8]}  {subj[:96]}")
    if not a.verbose and len(touching) > 12:
        print(f"      ... and {len(touching) - 12} more (--verbose for all)")

    # WHAT THE TEXT HALF MAY AND MAY NOT CONCLUDE -- corrected 11-Dec-2026, the day option C was measured for
    # the first time and this verdict was caught still implementing the OLD gate.  It had declared the condition
    # unmet, and the clock restarted, on the strength of 17 ADDED exports and 47 NEW structs.  Under option C
    # neither breaks anything: a name that did not exist cannot have been called, and the gate's four clauses are
    # about what a user LOSES.  So additions are information, and only a REMOVED promised name is a violation
    # here.  The struct diff above carries no verdict at all now -- clauses 1-3 supersede it, and it was the
    # clause that option C refuted.
    nameRemoved = bool(pRem)

    # the route-aware half, which is what the gate has asked for since it was re-worded on 11-Dec-2026
    routes = None
    if a.routes:
        print("\n  " + "-" * 96)
        routes = reportRoutes(start, head)

    print("\n  " + "=" * 96)
    if nameRemoved:
        print(f"  A PROMISED NAME WAS REMOVED ({', '.join(pRem)}) -- that is breaking, and the clock restarts there.")
        print("  WHETHER IT BREAKS A CALLER IS STILL A JUDGEMENT: a name carrying a docstring and ZERO METHODS")
        print("  could never be called at all, which is exactly what `integrate` was when it went on 08-Dec-2026")
        print("  (item 3 clause (d)).  Read the commit before letting a removal reset the window.")
    else:
        print("  NO PROMISED NAME WAS REMOVED across the window.")
    if pAdd or changed or newStructs or goneStructs:
        print(f"  The {len(pAdd)} added name(s), {len(changed)} changed struct(s) and {len(newStructs)} new struct(s)"
              " above are INFORMATION, not")
        print("  violations: option C asks what a user LOSES, and the struct field diff is the clause it refuted.")

    if routes is True and not nameRemoved:
        print("\n  CLAUSES 1-3 ARE CLEAN: no promised type lost a construction route, no value type changed")
        print("  its field list, and no promised type lost or renamed a field.  With no name removed either,")
        print("  THE MECHANICAL HALF OF THE GATE IS MET across this window.")
    elif routes is True:
        print("\n  CLAUSES 1-3 ARE CLEAN: no promised type lost a construction route, no value type changed")
        print("  its field list, and no promised type lost or renamed a field.  The removed name above is what")
        print("  stands between this window and a met condition.")
    elif routes is False:
        print("\n  CLAUSES 1-3 ARE NOT CLEAN -- see the rows above;  the clock restarts on the newest of them.")
    elif a.routes:
        print("\n  CLAUSES 1-3 WERE NOT MEASURED;  treat them as UNKNOWN rather than clean.")
    else:
        print("\n  NO VERDICT IS GIVEN: clauses 1-3 were not asked for, and since 11-Dec-2026 the gate is about")
        print("  CONSTRUCTION ROUTES and FIELD NAMES, which no text parser can see.  Pass --routes.  This run")
        print("  has reported what it can read and deliberately stops short of a verdict it cannot support.")

    print("\n  AND CLAUSE (4) IS A JUDGEMENT THAT IS NEVER DECIDED HERE: an exported name can keep its name and")
    print("  its signature while its MEANING changes -- a return unit, a keyword default, a field's units, which")
    print("  branch a scheme takes -- and every clause above reports that as stable.  Read the commits listed")
    print("  above before calling the condition met;  a clean run is NECESSARY, never SUFFICIENT.")

    # 0 a clean verdict, 2 a violation, 1 no verdict could be formed -- which is NOT the same as clean
    if routes is None:
        return 1
    if routes is False or nameRemoved:
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
