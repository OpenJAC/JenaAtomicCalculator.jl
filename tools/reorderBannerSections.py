#  REORDER THE FUNCTION BLOCKS OF A BANNER SECTION INTO ALPHABETICAL ORDER -- Rule 15.2, priority item 35.
#
#  WHY A TOOL AND NOT AN EDITOR.  The dimension is 72 sections across 67 files, and -- measured, which is the whole
#  point -- **303 function blocks must MOVE**, not 72 swaps: `tools/auditHygiene.py` reports one offending PAIR per
#  section, while the work is to sort the whole section.  Twenty sections need a single block moved;  two need
#  thirty or more.
#
#  WHAT MAKES IT VERIFIABLE, which is why it is a tool and not a sed loop:
#    * IT MOVES WHOLE BLOCKS OF TEXT AND NEVER REWRITES A LINE.  A block is one name's docstring, the comment run
#      above it, and every consecutive method of that name.  Blank lines are carried as their own TEXT, so a
#      blank line holding trailing whitespace stays exactly that -- the first version normalised nine files'
#      whitespace-only lines to empty and was caught by the invariant below, not by reading.
#    * THE GAP SEQUENCE IS POSITIONAL.  The blank lines between blocks stay at the positions they were in, so the
#      file's blank-line profile is untouched and every OTHER `auditHygiene` counter must come back identical.
#    * SO THE RESULT IS A PERMUTATION OF THE FILE'S LINES, and `sort file | md5sum` must be unchanged.  That is a
#      decidable, free check over the whole tree;  `--verify` runs it.
#    * A FIXTURE IS A BARRIER.  A top-level statement that is not a function -- `module X`, `using`, `export`,
#      `const`, `include`, the closing `end # module` -- is never moved and nothing is reordered across it.
#    * IT REFUSES RATHER THAN GUESSES: an unbalanced `end`, or a section with no run of two function blocks.
#
#  WHAT THE PERMUTATION INVARIANT DOES NOT CATCH, since a check that is not calibrated is decoration: a block cut
#  at the WRONG BOUNDARY -- a docstring left behind, or a function split -- is also a permutation.  Only the Julia
#  side settles that, by comparing the method table and the docstring bindings before and after;  see the
#  companion check in `tools/checkMethodTableIdentity.jl`.
#
#  AND WHAT NO CHECK HERE CAN SEE: whether a block BELONGS in this section.  Rule 15.2 exists to keep a topic's
#  methods together, and a method filed under the wrong banner is sorted neatly into the wrong place, exactly as
#  `auditHygiene` already reports it as correctly ordered.  Nor can it judge the known false-positive class -- a
#  one-use helper placed beside its caller, which Rule 15's "READ THESE RULES WITH TOLERANCE" protects -- so each
#  section is READ before `--write` is given, and `--skip` leaves one alone.
#
#  USAGE   python3 tools/reorderBannerSections.py --all                  report over all of src/
#          python3 tools/reorderBannerSections.py module-Math.jl         report for one file
#          python3 tools/reorderBannerSections.py module-Math.jl --write rewrite it in place
#          ... --skip name1,name2       leave the section whose first block has that name untouched
#          ... --verify                 after writing, test the permutation invariant against git HEAD

import os, re, sys, bisect, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
_src = open(os.path.join(HERE, "auditHygiene.py")).read()
_src = "\n".join(l for l in _src.split("\n") if l.strip() != "main()")
_ns  = {"__name__": "ah", "__file__": os.path.join(HERE, "auditHygiene.py")}
exec(compile(_src, "auditHygiene.py", "exec"), _ns)
docMask, disabledMask, FUNANY = _ns["docMask"], _ns["disabledMask"], _ns["FUNANY"]
PIN = _ns["PIN"]          # the protected one-use-helper pairs;  defined ONCE, in auditHygiene.py
SRC, SKIP = _ns["SRC"], _ns["SKIP"]

#  PARKED UNDER RULE 13, SO OUT OF SCOPE FOR ANY HYGIENE PASS AT ALL (Rule 15.9).  The test is a `STATUS, ` block
#  AND a parking raise;  `module-SpinAngularGaigalas.jl` carries no raise but is named in Rule 15.9 itself.
#  SHRUNK 11-Dec-2026:  `module-PhotoExcitationAutoion.jl` and `module-PhotoExcitationFluores.jl` were RETIRED,
#  so there is no file to exclude;  and
#  `module-MultipoleMoment.jl` is no longer parked -- its `transitionAmplitude` was retired the same day and its
#  STATUS block now records a parking LIFTED, which puts the module back in scope for a hygiene pass.
PARKED = {"module-RayleighCompton.jl", "module-SpinAngularGaigalas.jl"}

OPENKW = {"function", "if", "for", "while", "begin", "let", "do", "quote", "try", "macro", "module", "struct"}


def codeOnly(l):
    """The line with string literals and any trailing comment removed, so keyword counting cannot be fooled."""
    l = re.sub(r'"(?:[^"\\]|\\.)*"', '""', l)
    l = re.sub(r"'(?:[^'\\]|\\.)'", "''", l)
    return l.split("#")[0]


def blockEnd(L, i, doc, dis):
    """The last line index of the top-level `function` that begins at line i, or None if the `end`s do not
       balance.  An `end` inside brackets (`a[2:end]`) is skipped by tracking bracket depth."""
    depth, brk = 0, 0
    for k in range(i, len(L)):
        if doc[k] or dis[k]:  continue
        for tok in re.finditer(r'\b\w+\b|[()\[\]]', codeOnly(L[k])):
            t = tok.group(0)
            if   t in "([":          brk += 1
            elif t in ")]":          brk = max(0, brk - 1)
            elif brk > 0:            continue
            elif t == "end":         depth -= 1
            elif t in OPENKW:        depth += 1
        if depth == 0 and k > i:  return k
        if depth < 0:             return None
    return None


def parseSection(L, lo, hi, doc, dis):
    """Split lines [lo,hi) into items.  items[k] = (kind, name, lines) with kind in {"fn","fix"};
       gaps[k] = the actual blank LINES that followed item k, carried as text.  `attached` names the blocks
       that picked up a comment run standing a blank line above them -- the one judgement in this parse, and so
       reported rather than made silently.  Returns (items, gaps, attached, reason)."""
    i, items, gaps, attached = lo, [], [], []
    pending, detached = [], False

    def add(kind, name, lines):
        items.append((kind, name, lines));   gaps.append([])

    while i < hi:
        l = L[i]
        if l.strip() == "":
            run = []
            while i < hi and L[i].strip() == "":  run.append(L[i]);  i += 1
            if   pending:   detached = True;   pending.extend(run)
            elif gaps:      gaps[-1].extend(run)
            else:           add("fix", None, run)
            continue
        if dis[i] or doc[i] or (l.lstrip().startswith("#")):
            k = i
            if   dis[i]:  
                while k < hi and dis[k]:  k += 1
            elif doc[i]:  
                while k < hi and doc[k]:  k += 1
            else:
                while k < hi and L[k].lstrip().startswith("#") and not doc[k] and not dis[k]:  k += 1
            pending.extend(L[i:k]);   i = k;   continue
        m = FUNANY.match(l)
        if not m or m.group(1):
            if pending:   add("fix", None, pending + [l]);   pending, detached = [], False
            else:         add("fix", None, [l])
            i += 1;   continue
        j = blockEnd(L, i, doc, dis)
        if j is None:    return None, None, None, "unbalanced `end` from line %d" % (i + 1)
        name = m.group(2).split(".")[-1]
        if detached and any(x.strip() for x in pending):   attached.append(name)
        body = pending + L[i:j+1];   pending, detached = [], False
        if items and items[-1][0] == "fn" and items[-1][1].lower() == name.lower():
            items[-1][2].extend(gaps.pop() + body);   gaps.append([])
        else:
            add("fn", name, body)
        i = j + 1
    if pending:   add("fix", None, pending)
    return items, gaps, attached, None


def lisKeep(keys):
    """Size of a longest non-decreasing subsequence -- the blocks that need not move."""
    tails = []
    for x in keys:
        j = bisect.bisect_right(tails, x)
        if j == len(tails):  tails.append(x)
        else:                tails[j] = x
    return len(tails)


def process(path, write=False, skip=()):
    fn   = os.path.basename(path)
    text = open(path, errors="replace").read()
    L    = text.split("\n")
    doc, _ = docMask(L);   dis = disabledMask(L)
    hasBanner = any(re.match(r'^\s*#{5,}', x) for x in L)
    bounds, start = [], 0
    if hasBanner:
        for i, l in enumerate(L):
            if re.match(r'^\s*#{5,}', l):   bounds.append((start, i));   start = i + 1
    bounds.append((start, len(L)))

    out, acted, notes = list(L), [], []
    for lo, hi in sorted(bounds, reverse=True):                      # back to front: indices stay valid
        names, hasStruct = [], False
        for i in range(lo, hi):
            if doc[i] or dis[i] or L[i].strip().startswith("#"):  continue
            if re.match(r'^(struct|mutable\s+struct|abstract\s+type)\b', L[i]):  hasStruct = True
            m = FUNANY.match(L[i])
            if m and not m.group(1) and not m.group(2).startswith("Base."):
                names.append(m.group(2).split(".")[-1])
        seen = [n for k, n in enumerate(names) if k == 0 or n.lower() != names[k-1].lower()]
        tag  = "%s:%d" % (fn.replace("module-", ""), lo + 1)
        if len(seen) <= 2 or hasStruct:                 continue
        if [x.lower() for x in seen] == sorted(x.lower() for x in seen):   continue
        items, gaps, attached, reason = parseSection(L, lo, hi, doc, dis)
        if reason:   notes.append("   REFUSED  %-46s %s" % (tag, reason));   continue
        #  merge each pinned helper into the adjacent caller it belongs to, keeping their present order
        pinned = []
        merged = True
        while merged:
            merged = False
            for k in range(len(items) - 1):
                if items[k][0] != "fn" or items[k+1][0] != "fn":  continue
                a, b = items[k][1], items[k+1][1]
                if   (a, b) in PIN:   keep, drop, name = k, k+1, b
                elif (b, a) in PIN:   keep, drop, name = k, k+1, a
                else:                 continue
                body = items[k][2] + gaps[k] + items[k+1][2]
                items[k:k+2] = [("fn", name, body)];    g = gaps.pop(k)
                pinned.append("%s+%s" % (a, b));        merged = True;    break
        runs, k = [], 0
        while k < len(items):
            if items[k][0] != "fn":   k += 1;   continue
            a = k
            while k < len(items) and items[k][0] == "fn":  k += 1
            if k - a > 1:   runs.append((a, k))
        if not runs:
            notes.append("   REFUSED  %-46s no run of two or more function blocks" % tag);   continue
        first = next(it[1] for it in items if it[0] == "fn")
        if first in skip:
            notes.append("   SKIPPED  %-46s by request (%s)" % (tag, first));   continue
        new, moved, nb = list(items), 0, 0
        for a, b in runs:
            order  = sorted(range(a, b), key=lambda k: items[k][1].lower())
            moved += (b - a) - lisKeep([items[k][1].lower() for k in range(a, b)])
            nb    += b - a
            new[a:b] = [items[k] for k in order]
        if moved == 0:
            notes.append("   BARRIER  %-46s out of order only ACROSS a fixture" % tag);   continue
        body = []
        for pos, it in enumerate(new):
            body.extend(it[2]);   body.extend(gaps[pos])
        out[lo:hi] = body
        acted.append((tag, nb, moved, first, next(it[1] for it in new if it[0] == "fn"), attached, pinned))
    if write and acted:
        open(path, "w").write("\n".join(out))
    return acted, notes


def main():
    write  = "--write"  in sys.argv
    verify = "--verify" in sys.argv
    skip   = ()
    args   = [a for a in sys.argv[1:] if not a.startswith("--")]
    if "--skip" in sys.argv:
        val  = sys.argv[sys.argv.index("--skip") + 1]
        skip = tuple(val.split(","));   args = [a for a in args if a != val]
    #  `--except` holds back a file for a reason that belongs to the SESSION and not to the repository -- above
    #  all, a file the other session has live (see the two-session discipline: a shared tree is protected by
    #  each session staying off the other's modules).  It is a flag rather than a table for exactly that reason.
    never = set()
    if "--except" in sys.argv:
        val   = sys.argv[sys.argv.index("--except") + 1]
        never = set(val.split(","));   args = [a for a in args if a != val]
    files = ([os.path.join(SRC, f) for f in sorted(os.listdir(SRC))
              if f.endswith(".jl") and f not in SKIP and f not in never]
             if "--all" in sys.argv else
             [a if os.path.sep in a else os.path.join(SRC, a) for a in args if os.path.basename(a) not in never])
    tA = tM = tR = tS = tB = 0
    touched = []
    for p in files:
        if os.path.basename(p) in PARKED:
            if "--all" not in sys.argv:
                print("   PARKED   %s -- out of scope for a hygiene pass (Rule 15.9)" % os.path.basename(p))
            continue
        acted, notes = process(p, write, skip)
        if acted:  touched.append(p)
        for tag, n, moved, was, now, attached, pinned in acted:
            print("   %-8s %-46s %2d blocks, %2d moved   %s -> %s"
                  % ("WRITTEN" if write else "would do", tag, n, moved, was, now))
            if attached:
                print("            comment run attached to: %s" % ", ".join(sorted(set(attached))))
            if pinned:
                print("            pinned to its caller:    %s" % ", ".join(pinned))
            tA += 1;   tM += moved
        for s in notes:
            print(s)
            tR += s.startswith("   REFUSED");  tS += s.startswith("   SKIPPED");  tB += s.startswith("   BARRIER")
    print("\n   %d sections %s, %d blocks moved;  %d refused, %d barrier-only, %d skipped"
          % (tA, "WRITTEN" if write else "would be reordered", tM, tR, tB, tS))

    if verify and write:
        print("\n   PERMUTATION INVARIANT against git HEAD -- a block move may not change the file's line multiset")
        bad = 0
        for p in touched:
            rel = os.path.relpath(p, os.path.join(SRC, ".."))
            try:
                head = subprocess.run(["git", "show", "HEAD:%s" % rel], cwd=os.path.join(SRC, ".."),
                                      capture_output=True, text=True, check=True).stdout
            except subprocess.CalledProcessError:
                print("      no HEAD version: %s" % rel);   bad += 1;   continue
            if sorted(head.split("\n")) != sorted(open(p, errors="replace").read().split("\n")):
                print("      FAILED  %s" % rel);   bad += 1
        print("      %d of %d files are a pure permutation of their HEAD version"
              % (len(touched) - bad, len(touched)))


main()
