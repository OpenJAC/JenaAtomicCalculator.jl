#!/usr/bin/env python3
"""
auditDeadSettingsFields.py -- find a field of a `*Settings` struct that is DECLARED, carried through the
constructors, printed by `Base.show` ... and READ BY NOTHING.

WHY THIS EXISTS.  `Atomic.warnAboutUnusedSettings` warns at the start of every run about an ignored settings
field, but its subject is an `Atomic.Computation`'s OWN four `AsfSettings` fields: it asks which PATH the
computation will take and names the settings that path cannot read.  It never descends into a process
`Settings` struct.  Two dead fields have been found there by hand and by accident -- `AsfSettings.shellSequenceScf`
(22-Nov-2026, now raises) and `RadiativeAuger.Settings.maxKappa` (18-Dec-2026, removed, `e6f9d839`) -- and how
many more exist has never been measured.  Priority item 3, filed 22-Dec-2026.

WHY THE OBVIOUS VERSION FAILS, measured 18-Dec-2026: a sweep that counts references to a field name WITHIN ONE
FILE reported 100 hits across 24 modules, nearly all false, because a module's reads mostly live in its `-inc-`
siblings -- `multipoles` has 49 other files, `printBefore` 67, `lineSelection` 36.  So this tool FOLLOWS
`include`s and counts over a module's whole file group.

WHAT COUNTS AS A READ.  Every `<receiver>.<field>` occurrence outside comments and docstrings, classified by the
top-level definition that encloses it.  Four enclosing definitions are NOT reads, because a dead field has them
all: a constructor of the owning struct, `Base.show`, `Base.:(==)` and `Base.hash`.  Anything else is a read.

THE TWO TIERS, and the second one is not optional.
  TIER 1  zero reads ANYWHERE in `src/`.  Certainly dead: no name collision can mask it.
  TIER 2  zero reads inside the owning module's own file group, but read somewhere else in `src/` under the same
          field NAME.  Each of these must be READ by a person -- the outside read may belong to a different
          module's identically-named field.

WHAT THIS DETECTOR WOULD MISS, stated because a detector owes this sentence: a dead field whose NAME is also a
live field of another module's `Settings` never reaches tier 1.  That is not hypothetical -- it is the exact
shape of the only case we have: `maxKappa` was dead in `RadiativeAuger` while live in `PhotonScattering`, where
it is read at `module-PhotonScattering-inc-pair-creation.jl:122`.  Had this tool existed, that field would have
been TIER 2.  A run that reports an empty tier 1 and a non-empty tier 2 has found nothing and excused nothing.

It also cannot see: a field read only through `getfield`/`getproperty` or reflection; a field read only from
`examples/`, `test/` or `tools/` (only `src/` is scanned, deliberately -- a field no module reads is dead
whatever a script does with it); and a field that IS read but whose read can never execute, which is a different
defect entirely and the one `warnAboutUnusedSettings` was built for.

Usage:  python3 tools/auditDeadSettingsFields.py [--src DIR] [--all]
        --all also prints every field judged live, with where it is read.
"""

import os, re, sys, argparse
from collections import defaultdict

NEUTRAL_KINDS = ("constructor", "show", "equality", "hash")


def stripNoise(text):
    """Blank out docstrings and comments, keeping the line count so line numbers stay true."""
    out, inDoc = [], False
    for line in text.split("\n"):
        if inDoc:
            out.append("")
            if '"""' in line:
                inDoc = False
            continue
        stripped = line.strip()
        if stripped.startswith('"""'):
            # a one-line docstring opens and closes on the same line
            if stripped.count('"""') == 1:
                inDoc = True
            out.append("")
            continue
        line = re.sub(r"#.*$", "", line)
        out.append(line)
    return "\n".join(out)


def fileGroups(srcDir):
    """module name -> [files], following include() from each top-level module file."""
    groups = {}
    for name in sorted(os.listdir(srcDir)):
        if not name.endswith(".jl") or "-inc-" in name or name.endswith("-inc.jl"):
            continue
        path = os.path.join(srcDir, name)
        seen, stack = [], [path]
        while stack:
            f = stack.pop(0)
            if f in seen or not os.path.exists(f):
                continue
            seen.append(f)
            body = open(f, encoding="utf-8", errors="replace").read()
            for inc in re.findall(r'include\(\s*"([^"]+)"\s*\)', body):
                stack.append(os.path.join(srcDir, inc))
        key = name[len("module-"):-3] if name.startswith("module-") else name[:-3]
        groups[key] = seen
    return groups


def settingsStructs(files):
    """[(structName, [fields], file, line)] for every struct whose name ends in Settings."""
    found = []
    for f in files:
        lines = [t for _, t, _ in preparedLines(f)]
        i = 0
        while i < len(lines):
            m = re.match(r"\s*(?:mutable\s+)?struct\s+([A-Za-z_][A-Za-z0-9_]*)", lines[i])
            if m and m.group(1).endswith("Settings"):
                name, fields, j = m.group(1), [], i + 1
                while j < len(lines) and not re.match(r"\s*end\s*$", lines[j]):
                    fm = re.match(r"\s*([a-z][A-Za-z0-9_]*)\s*::", lines[j])
                    if fm:
                        fields.append(fm.group(1))
                    j += 1
                if fields:
                    found.append((name, fields, f, i + 1))
                i = j
            i += 1
    return found


def defKind(defName, structName):
    """Which of the four neutral definitions encloses an occurrence -- or `code`, meaning a real read."""
    if defName is None:
        return "toplevel"
    if defName.startswith("Base.show"):
        return "show"
    if "==" in defName:
        return "equality"
    if defName.startswith("Base.hash"):
        return "hash"
    if defName.split(".")[-1] == structName.split(".")[-1]:
        return "constructor"
    return "code"


_CACHE = {}


def preparedLines(path):
    """[(lineno, text, enclosingDef)] with comments and docstrings blanked -- computed once per file."""
    if path not in _CACHE:
        prepared, cur = [], None
        for n, line in enumerate(stripNoise(open(path, encoding="utf-8", errors="replace").read()).split("\n"), 1):
            # Capture the function NAME ONLY, up to the opening parenthesis.  Taking the whole head is the
            # bug that made the first version useless: `function foo(settings::Module.Settings` then ended in
            # ".Settings", whose last dotted component equals the struct name, so EVERY read of the commonest
            # shape of all was classified as a constructor.  Found 22-Dec-2026 on `includeNuclearZeeman`, which
            # the tool called dead while `module-HfsPaschenBack.jl:313` reads it.
            dm = re.match(r"\s*function\s+(Base\.:\(==\)|[A-Za-z_][A-Za-z0-9_.!]*)", line)
            if dm:
                cur = dm.group(1)
            prepared.append((n, line, cur))
        _CACHE[path] = prepared
    return _CACHE[path]


def occurrences(files, field):
    """[(file, line, enclosingDef, receiver)] for every `<recv>.<field>` outside comments/docstrings."""
    pat = re.compile(r"([A-Za-z_][A-Za-z0-9_]*)\s*\.\s*" + re.escape(field) + r"\b")
    hits = []
    for f in files:
        for n, line, cur in preparedLines(f):
            if field not in line:
                continue
            for m in pat.finditer(line):
                hits.append((f, n, cur, m.group(1)))
    return hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=None)
    ap.add_argument("--all", action="store_true")
    args = ap.parse_args()
    srcDir = args.src or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src")
    srcDir = os.path.normpath(srcDir)

    groups = fileGroups(srcDir)
    allFiles = sorted({f for fs in groups.values() for f in fs})
    # A struct belongs to the SMALLEST group containing the file that declares it.  Without this, the package
    # file `JenaAtomicCalculator.jl` -- which includes every module -- owns every struct a second time, and every
    # field is reported twice.  Found by reading the first run's tier 1: it held 20 rows for 10 distinct fields.
    owner = {}
    for mod, files in groups.items():
        for f in files:
            if f not in owner or len(files) < len(groups[owner[f]]):
                owner[f] = mod
    print("AUDIT OF DECLARED-BUT-DEAD `*Settings` FIELDS      src = %s" % srcDir)
    print("%d module file groups, %d files reached by include()\n" % (len(groups), len(allFiles)))

    tier1, tier2, live = [], [], []
    nStructs = nFields = 0
    for mod in sorted(groups):
        for structName, fields, sf, sl in settingsStructs(groups[mod]):
            if owner.get(sf) != mod:
                continue
            nStructs += 1
            for field in fields:
                nFields += 1
                own = [h for h in occurrences(groups[mod], field) if defKind(h[2], structName) == "code"]
                if own:
                    live.append((mod, structName, field, own))
                    continue
                outside = [h for h in occurrences([f for f in allFiles if f not in groups[mod]], field)
                           if defKind(h[2], structName) == "code"]
                row = (mod, structName, field, sf, sl, outside)
                (tier1 if not outside else tier2).append(row)

    print("%d `*Settings` structs, %d declared fields\n" % (nStructs, nFields))

    print("=" * 110)
    print("TIER 1 -- READ NOWHERE IN src/.  Certainly dead;  no name collision can mask these.")
    print("=" * 110)
    if not tier1:
        print("  (none)")
    for mod, st, field, sf, sl, _ in tier1:
        print("  %-28s %-14s %-24s  declared %s:%d" % (mod, st, field, os.path.basename(sf), sl))

    print()
    print("=" * 110)
    print("TIER 2 -- read NOWHERE in the owning module's own file group, but read elsewhere under the same NAME.")
    print("          EACH ONE MUST BE READ BY A PERSON: the outside read may be a different module's field.")
    print("=" * 110)
    if not tier2:
        print("  (none)")
    for mod, st, field, sf, sl, outside in tier2:
        where = ", ".join(sorted({os.path.basename(h[0]) for h in outside})[:3])
        print("  %-28s %-14s %-24s  %2d outside read(s): %s%s"
              % (mod, st, field, len(outside), where, " ..." if len(outside) > 3 else ""))

    if args.all:
        print("\n" + "=" * 110)
        print("LIVE -- read inside the owning module's own file group")
        print("=" * 110)
        for mod, st, field, own in live:
            f, n, d, _ = own[0]
            print("  %-28s %-14s %-24s  %s:%d in %s" % (mod, st, field, os.path.basename(f), n, d or "<top level>"))

    print("\nSUMMARY:  tier 1 = %d,  tier 2 = %d,  live = %d,  of %d declared fields"
          % (len(tier1), len(tier2), len(live), nFields))
    print("READ THE ROWS, DO NOT COUNT THEM.  Tier 2 is where the only known case would have landed.")


if __name__ == "__main__":
    main()
