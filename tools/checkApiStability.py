#!/usr/bin/env python3
"""
[API-STABILITY]  Item 3 (1.0.0) made the release gate a CONDITION rather than a date:

    "1.0.0 when no public struct has gained or lost a field, and no exported name has changed
     meaning, for SIX CONSECUTIVE WEEKS."

The item calls that "checkable from git in one command", and until 08-Dec-2026 no such command
existed -- so the gate for the whole item had never once been measured.  This is that command.

WHAT IT MEASURES, mechanically and from git alone (no checkout, no package load):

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

RUN:  python3 tools/checkApiStability.py [--weeks N] [--verbose]
"""
import argparse
import re
import subprocess
import sys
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--weeks", type=int, default=6,
                    help="the window the condition asks for; item 3 says six")
    ap.add_argument("--verbose", action="store_true", help="list every touching commit, not a count")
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

    mechanical = not (pAdd or pRem or changed or newStructs or goneStructs)
    print("\n  " + "=" * 96)
    if mechanical:
        print("  THE MECHANICAL HALF IS CLEAN: no export and no struct field changed across the window.")
    else:
        print("  THE MECHANICAL HALF IS NOT CLEAN, so the condition is NOT met and the clock restarts.")
    print("  THE OTHER HALF IS A JUDGEMENT AND IS NOT DECIDED HERE: an exported name can keep its")
    print("  signature and change MEANING -- a return unit, a keyword default, which branch a scheme")
    print("  takes -- and this tool reports that as stable.  Read the commits above before calling the")
    print("  condition met;  a clean run is NECESSARY, never SUFFICIENT.")
    return 0 if mechanical else 2


if __name__ == "__main__":
    sys.exit(main())
