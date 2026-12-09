#!/usr/bin/env python3
"""Measure the Rule 15 code-hygiene criteria over src/.  READ-ONLY -- it changes nothing.

    usage:   python3 tools/auditHygiene.py [--json out.json] [--files] [--sample [N]]

    `--sample` PRINTS N FLAGGED LINES PER ACTIONABLE CATEGORY, with their file and line number, so that the
    one step this file exists to enforce -- READ A SAMPLE BEFORE BELIEVING THE COUNT -- is a single command
    rather than a script written afresh each time.  It was added 08-Nov-2026 after twenty of this project's
    hygiene detectors were found to be wrong, EVERY ONE of them over-reporting, and after each was caught the
    same way: by reading a handful of what it flagged.  Default N is 3.

WHY THIS FILE EXISTS AT ALL.  Five separate hygiene detectors were written against this
codebase and FIVE OF THEM LIED, each by a factor between three and fifty, and each in a way
that looked entirely plausible until a sample was read by eye.  A hygiene count that nobody
can re-derive is worth nothing, so the measurement lives here rather than in a session.
Every calibration below was paid for with a wrong answer; do not simplify one away without
reading a sample of what it changes.

    1. AN ARGUMENT LIST MUST BE SPLIT AT BRACE DEPTH ZERO.  Splitting on every comma reads
       `Array{Tuple{Int64,Float64},1}` as two arguments with no type, and reported 30 % of
       all functions as untyped where the true figure is 1.3 %.
    2. A DOCSTRING HEADER IS COMPARED ON ITS FIRST BACKTICKED NAME, not its last.  Taking
       the last reported 14 header mismatches, every one of them an artifact of a signature
       wrapped over two lines.
    3. A DOCSTRING'S CLOSING TRIPLE QUOTE IS NOT A NEW DEFINITION.  Counting it as one
       reported 4159 definitions with too few blank lines above them; the true figure is 291.
    4. A CONTINUATION LINE IS NOT A BAD INDENT.  A line aligned under an open bracket, or
       under a `using`/`export` list, or a wrapped line of comment prose, is correct where it
       is.  Counting them reported 3282 indent violations where there are, in practice, none.
    5. `Module.` IN A DOCSTRING SIGNATURE IS THE CONVENTION, NOT A DEFECT.  JAC writes
       ``Hfs.Settings(set::Hfs.Settings; ...)`` in the docstring above `function Settings(...)`.
       2017 docstrings differ from their function line for that reason alone.
    6. THE TWO `RacahAlgebra-inc-` FILES ARE OUT OF SCOPE ENTIRELY -- the maintainer's
       decision of 28-Aug-2026.  Their `#` lines are structural to how the sum rules are
       written out.
    7. A `struct` BLOCK MAKES A NESTED `function` AN INNER CONSTRUCTOR, which is correctly
       indented by four.  Counting those reported 10 top-level definitions off column 1 where
       there are 8.
    8. THE BLANK-LINE RULE IS ABOUT THE GAP BETWEEN TWO CODE BLOCKS, so the line above the gap
       must be an `end`.  Counting a gap after a `using`, `include` or `export` line as well
       reported 101 defects that the rule does not cover, and made the sweep look as though it
       had left work behind when it had correctly skipped them.
    9. `=== nothing` AND `!== nothing` ARE THE IDIOMATIC FORM, and are what `isnothing`
       compiles to.  A regex for `== nothing` matches the tail of both and reported 19 guards
       to repair where `src/` holds none at all.
   10. A COMMENT INSIDE A `#= ... =#` BLOCK is part of a deliberately disabled block, which
       Rule 15 keeps verbatim;  it is counted separately rather than offered as work.
   11. A NESTED LOCAL HELPER NEEDS NO DOCSTRING OF ITS OWN.  `module-RadialIntegrals.jl`
       defines the Slater kernel as a two-line `ul(r, s)` inside each parent whose docstring
       already states the integral;  all ten of that file's reported missing docstrings are of
       that kind.  Counting them put the tree-wide figure at 154 against a true 36.
   12. A DOCSTRING MAY WRAP ITS OWN RETURN STATEMENT ACROSS A LINE BREAK, so the text must be
       flattened before the search.  83 do, and counting line by line put the missing-return
       figure at 602 where it is 519 -- and would have appended a SECOND return sentence to
       docstrings that already carried one.
   13. A DOCSTRING'S SIGNATURE MAY SPAN MANY LINES, so the search window is the whole docstring.
       A four-line window saw an opening backtick with no closing one and reported 148 docstrings
       as carrying no signature where 88 do -- and the 60 extra were the very docstrings this
       project had just corrected to reproduce the function's full typed header.
   14. A GENERIC `function name end` DECLARATION HAS NO BODY and therefore no return value and no
       signature of its own;  `module-Basics.jl` holds 103 of them, some with a docstring.  They
       were excluded from the missing-docstring count and not from the others.
   15. THE MAINTAINER'S RULINGS OF 08-Nov-2026 CHANGED WHAT IS A DEFECT HERE, and two counters moved:
       `textBanner` is RETIRED, because every `#####` separator is now kept untouched whatever it carries --
       the old test flagged three good section labels;  and `noReturnStated` is a JUDGEMENT rather than a
       defect, since a return value may be left unsaid where the method's NAME settles it, so there is no
       count to drive to zero.  An appended `##` is now a defect like a standalone one, with the single
       exception in note 16.
   16. AN APPENDED `##` IN A DATA TABLE IS A ROW INDEX.  `module-LSjj-inc.jl` alone carries
       20541 of them, numbering the jj-LS coefficient rows against the published tables.
       They are reported separately from ordinary appended comments and are never swept.
   17. A BARE `#` WITH A COMMENT LINE BOTH ABOVE AND BELOW IT IS A PARAGRAPH SEPARATOR
       (Rule 15.8's 08-Nov amendment) AND IS NOT A DEFECT.  This branch was never updated for
       that amendment; `module-RacahAlgebra-inc-integralrules.jl`'s ASCII-art integral diagrams
       alone accounted for 30 of the 47 it flagged tree-wide, measured 07-Dec-2026.
"""
import os, re, sys, json, collections

SRC  = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src")
#  THE WHOLE `RacahAlgebra-inc-` FAMILY IS OUT OF SCOPE -- the maintainer's instruction, 09-Dec-2026, widening
#  Rule 15.0, which had named only `-inc-sumrules` and `-inc-special`.  The two further files are
#  `-inc-differentiationrules` and `-inc-integralrules`, and they are written the same way: a rule's `#` lines
#  and its layout are structural to how the rule is set out, not clutter around it.  A prefix test rather than a
#  list, so a fifth file added to the family is exempt the day it appears.
SKIP = {f for f in os.listdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
        if f.startswith("module-RacahAlgebra-inc-")}
DATA = {"module-LSjj-inc.jl", "module-LSjj.jl", "module-PeriodicTable.jl",
        "module-Empirical-inc-freefree-gaunt-data.jl", "module-SpinAngularTables-inc-data.jl"}

FUNANY = re.compile(r'^(\s*)function\s+([A-Za-z_][\w.!]*)\s*\(')
FUNCOL = re.compile(r'^function\s+(.+?)\s*$')
GENDEC = re.compile(r'^\s*function\s+[A-Za-z_][\w.!]*\s*end\s*$')
BLOCK  = re.compile(r'^\s*(module|function|for|while|if|let|begin|try|quote|struct|mutable\s+struct|macro)\b')
TRIVIAL = re.compile(r'^(Base\.(show|string|isless|unique|hash|length|getindex|==))')


#  A ONE-USE HELPER PLACED BESIDE ITS CALLER IS NOT A VIOLATION, AND IS EXEMPT FROM THE ORDER TEST.  Rule 15's
#  "READ THESE RULES WITH TOLERANCE" protects it, and the item that opened this work named the first entry
#  below as its own sampled false positive.  A pinned helper is MERGED INTO ITS CALLER'S BLOCK and the pair
#  then sorts under the CALLER's name, so adjacency survives and everything else is still ordered.
#
#  THE LIST IS HAND-MAINTAINED AND EACH ENTRY CARRIES WHAT EARNED IT, deliberately, for the reason Rule 17
#  step 3a keeps `PARTNER_LIMITED` out of a harness's hands: "this helper belongs beside that caller" is a
#  readability judgement, not a measurement.  What IS mechanical is the candidate test, and all three parts of
#  it must hold -- the name is exported nowhere in src/, it is called from exactly ONE top-level function in
#  all of src/, and that function is the block immediately beside it.  Measured 09-Dec-2026: 12 of the 303
#  blocks that must move.  An earlier form of that test used only "called at most once in src/" and flagged
#  280 of 303, because a function called nowhere in `src/` is the ordinary shape of a public entry point
#  called from `examples/` and of a `testModule_*` called from `test/runtests.jl`.
PIN = {("meanEnergyInClosedForm",       "determineMeanEnergy"),          # the item's own sampled false positive
       ("runRasStep!",                  "generate"),
       ("electrostaticIntegral",        "reducedMatrixElement"),
       ("reducedMatrixElement",         "computeInteractionMatrix"),
       ("racahW",                       "reducedBif"),
       ("resonanceAutoionizationWidth", "resonanceAutoionizationWidths"),
       ("solveAverageAtomSpectra",      "solveAverageAtomField"),
       ("openShells",                   "computeCoefficientsNonScalar"),
       ("shellReducedWUncached",        "shellReducedW"),
       ("junctionFactor",               "treeRecoupling"),
       ("computeAmplitude",             "computeAboveThresholdIonizationSpectrum"),
       ("testCompareLines",             "testCompareFiles")}


OPENKW = {"module", "function", "for", "while", "if", "let", "begin", "try", "quote", "struct", "macro", "do"}


def blockDelta(l):
    """The block openings and closings a single line performs, in order, as (+1, kind) / (-1, None) pairs.
       Keywords inside a string, a comment or brackets (`a[2:end]`) do not count, so a one-line
       `if x   y = 1   else   y = 2   end` nets zero and `ovl = try ... catch ... end` likewise."""
    c = re.sub(r'"(?:[^"\\]|\\.)*"', '""', l)
    c = re.sub(r"'(?:[^'\\]|\\.)'", "''", c).split("#")[0]
    out, brk = [], 0
    for tok in re.finditer(r'\b\w+\b|[()\[\]]', c):
        t = tok.group(0)
        if   t in "([":      brk += 1
        elif t in ")]":      brk = max(0, brk - 1)
        elif brk > 0:        continue
        elif t == "end":     out.append((-1, None))
        elif t in OPENKW:    out.append((+1, "function" if t == "function" else
                                             "struct"   if t == "struct"   else "other"))
    return out
RETURNED = re.compile(r'is returned|are returned|returns|nothing is returned', re.I)


def docMask(L):
    """-> (inside-docstring flag per line, is-an-opening-delimiter flag per line)."""
    inDoc, doc, opener = False, [False]*len(L), [False]*len(L)
    for i, l in enumerate(L):
        q = l.count('"""')
        if not inDoc and q:
            doc[i] = True
            if q == 1:  inDoc = True;  opener[i] = True
        elif inDoc:
            doc[i] = True
            if q:  inDoc = False
    return doc, opener


def splitArgs(s):
    """Split an argument list at brace, bracket and paren depth zero."""
    out, cur, d = [], "", 0
    for ch in s:
        if   ch in "({[":  d += 1
        elif ch in ")}]":  d -= 1
        if ch in ",;" and d == 0:  out.append(cur);  cur = ""
        else:                      cur += ch
    if cur.strip():  out.append(cur)
    return [a for a in out if a.strip()]


def signature(L, k):
    """The full signature at line k, continued over wrapped lines and CUT at the close of the
    argument list.  A one-line definition puts its body on the same line, so returning the whole
    line reported `determinePolarizationLambda(kind::LeftCircular)   return(  1 )    end` as
    disagreeing with a docstring that states the signature correctly:  7 of 115."""
    sig, t = FUNCOL.match(L[k]).group(1) if FUNCOL.match(L[k]) else L[k].strip(), k
    while sig.count("(") > sig.count(")") and t+1 < len(L):
        t += 1;  sig += " " + L[t].strip()
    q = argParen(sig)
    if q >= 0:
        d = 0
        for i in range(q, len(sig)):
            if   sig[i] == "(":  d += 1
            elif sig[i] == ")":
                d -= 1
                if d == 0:  return sig[:i+1] + whereOf(sig[i+1:])
    return sig


def whereOf(tail):
    """The ` where {...}` clause of a signature, which belongs to it, or an empty string."""
    m = re.match(r'\s*(where\s+\S+)', tail)
    return " " + m.group(1) if m else ""


def argParen(s):
    """Index of the parenthesis that opens the ARGUMENT list, or -1.

    `Base.:(==)(confa::Configuration, confb::Configuration)` carries an earlier parenthesis that
    belongs to the operator's NAME, and splitting at the first one reads the name as `Base.:` and
    the argument list as `(==)(confa...)`.  That was symmetric between docstring and code and so
    hid, until the name was also required to be an identifier:  17 `Base.:(==)` methods were then
    reported as documenting no signature at all.
    """
    for i, ch in enumerate(s):
        if ch == "(" and (i == 0 or s[i-1] != ":"):  return i
    return -1


def splitSig(s):
    """-> (bare name, normalised argument list with `Module.` prefixes dropped), or None."""
    p = argParen(s)
    if p < 0:  return None
    name = s[:p].strip()
    name = name.split(".")[-1] if "." in name else name
    args = re.sub(r'\b[A-Za-z_]\w*\.(?=[A-Z])', '', s[p:].split(" where")[0])
    return name, re.sub(r'\s+', '', args)


def headersOf(head):
    """-> (candidate signatures, headers).  Both are backticked fragments that START a line and name
       a function, joined across the backtick pairs they span;  a HEADER is additionally followed by the
       `...` that opens a description.  The looser set answers "which signature does this docstring
       state", the stricter one "how many things does it document", and they must stay separate:
       requiring the `...` of the first reported 56 docstrings as carrying no signature where 23 do,
       while not requiring it of the second reported 106 families where there are 24."""
    spans = [(m.start(1), m.end(1), m.group(1)) for m in re.finditer(r'`([^`]+)`', head, re.S)]
    cands, heads, i = [], [], 0
    while i < len(spans):
        b, e, txt = spans[i]
        ## THREE TESTS, AND ALL THREE ARE NEEDED.  Requiring only "starts a line" read a tuple, a
        ## formula and a cited call as headers and reported 106 family docstrings where there are 37:
        ## `(orbitals, chemMu, ...)` opening a returned NamedTuple, `n = (2 temp)^(3/2) ...` opening a
        ## displayed equation, and `minimum(g.meanEnergy for g in groupsPerStage[i+1])` opening a
        ## sentence all start a line and all carry a parenthesis.
        bol = head.rfind("\n", 0, b) + 1
        if head[bol:b-1].strip().strip('"') != "" or "(" not in txt:  i += 1;  continue
        ## (2) THE NAME MUST BE A DOTTED IDENTIFIER, which an equation and a tuple are not.
        q = argParen(txt)
        if q < 0 or not re.match(r'^[A-Za-z_]\w*(\.([A-Za-z_]\w*|:\([^)]*\)|:\S+))*[!?]?$', txt[:q].strip()):
            i += 1;  continue
        ## A WRAPPED SIGNATURE IS CONTINUED ALONG THE DOCSTRING'S OWN LINES, backticked or not, and
        ## the walk STOPS at a blank line or at the line that opens the description.  Joining across
        ## backtick SPANS instead, which ignores the text and the blank lines between them, mangled 13
        ## of 122 reported mismatches:  `Hfs.Settings(; calcM1::Bool=true,` closes its backtick in
        ## mid-signature and the remainder of the keyword list is unbackticked, so the walk ended at
        ## the `settings::Hfs.Settings` of the return sentence four lines below.
        acc, endPos = txt, e+1
        while acc.count("(") > acc.count(")"):
            eol  = head.find("\n", endPos)
            if eol < 0:  eol = len(head)
            rest = head[endPos:eol]
            if rest.strip():
                acc += rest.replace("`", "");  endPos = eol
                if acc.count("(") <= acc.count(")"):  break
            if eol >= len(head):  break
            nEnd = head.find("\n", eol+1)
            if nEnd < 0:  nEnd = len(head)
            if not head[eol+1:nEnd].strip() or head[eol+1:nEnd].strip().startswith(("...", "+")):  break
            endPos = eol + 1
        j = i
        while j+1 < len(spans) and spans[j+1][0] < endPos:  j += 1
        ## (3) A HEADER IS FOLLOWED BY THE `...` THAT OPENS ITS DESCRIPTION, on the rest of its own
        ## line or on the next non-blank one.  This is what separates a header from a cited call.
        eol  = head.find("\n", endPos)
        tail = head[endPos : eol if eol >= 0 else len(head)].strip().strip("`").strip()
        if not tail:
            rest = head[eol+1:] if eol >= 0 else ""
            tail = next((l.strip() for l in rest.split("\n") if l.strip()), "")
        cands.append(acc)
        if tail.startswith("..."):  heads.append(acc)
        i = j+1
    return cands, heads


def disabledMask(L):
    """-> flag per line: inside a `#= ... =#` block, which Rule 15 keeps verbatim."""
    out, depth = [False]*len(L), 0
    for i, l in enumerate(L):
        out[i] = depth > 0
        if depth:
            depth = max(0, depth + l.count("#=") - l.count("=#"));  continue
        if "#=" in l and "=#" not in l.split("#=", 1)[1]:  depth = 1
    return out


def audit(path):
    fn = os.path.basename(path)
    L  = open(path, errors="replace").read().split("\n")
    doc, opener = docMask(L)
    dis = disabledMask(L)
    r = collections.Counter()
    r["lines"] = len(L)
    sites = collections.defaultdict(list)

    # ---------------------------------------------------------------- comments and whitespace
    depth = 0
    for i, l in enumerate(L):
        s = l.strip()
        if len(l) > 140:
            if doc[i] or s.startswith("#"):  r["longProse"] += 1;  sites["longProse"].append(i+1)
            elif fn in DATA:                 r["longData"]  += 1
            else:                            r["longCode"]  += 1
        if doc[i]:  continue
        if dis[i]:  r["inDisabledBlock"] += 1;  continue
        if re.match(r'^\s*#\s*$', l):
            ## CALIBRATION 15, 07-Dec-2026.  Rule 15.8's 08-Nov amendment: a bare `#` with a comment line
            ## BOTH immediately above and below it is a paragraph separator inside a multi-line comment
            ## block and STAYS -- replacing it with a blank line would split one comment block into three.
            ## This branch had never been updated for that amendment.  It also missed the ONE-SIDED case:
            ## the opening or closing border of an indented ASCII-art formula block (Rule 15.5's formula
            ## exception), where the code that starts or ends the block sits on the OTHER side -- e.g.
            ## `module-RacahAlgebra-inc-integralrules.jl:16`, code above, a 3-line boxed integral below.
            ## So the test is widened to: comment on both immediate sides, OR a run of >=2 comment lines
            ## on either side (the formula block itself).  30 of the tree-wide 47 sat in that one file.
            def commentRun(step):
                n, j = 0, i + step
                while 0 <= j < len(L) and L[j].strip().startswith("#"):
                    n += 1;  j += step
                return n
            above = L[i-1].strip() if i > 0 else ""
            below = L[i+1].strip() if i+1 < len(L) else ""
            bothSides  = above.startswith("#") and below.startswith("#")
            formulaEdge = commentRun(-1) >= 2 or commentRun(1) >= 2
            if not (bothSides or formulaEdge):
                r["emptyHash"] += 1;  sites["emptyHash"].append(i+1)
        if re.match(r'^\s*#{5,}\s*$', l):    r["hashRule"]  += 1
        elif re.match(r'^\s*#{5,}', l) and re.sub(r'[#\s]', '', l):
            r["textBanner"] += 1;  sites["textBanner"].append(i+1)
        elif re.match(r'^\s*##[^#]', l):     r["standalone2"] += 1;  sites["standalone2"].append(i+1)
        elif re.search(r'\S\s+##[^#]', l) and not s.startswith("#"):
            key = "appended2Data" if fn in DATA else "appended2"
            ## RECORD THE SITE, not only the count.  Until 08-Nov-2026 this branch incremented the
            ## counter alone, so `--json` gave a number with no line numbers behind it and the one
            ## real site could not be found from the report -- it had to be re-derived by grep.  A
            ## count a later pass cannot act on is barely better than no count.
            r[key] += 1;  sites[key].append(i+1)
        if re.search(r'(?<![=!])==\s*nothing', l):
            r["eqNothing"] += 1;  sites["eqNothing"].append(i+1)
        if s and not s.startswith("#") and depth == 0:
            ind = len(l) - len(l.lstrip())
            if ind % 4 and ind < 40:  r["indentOdd"] += 1
        if not s.startswith("#"):
            code = re.sub(r'".*?"', '', l)
            depth = max(0, depth + code.count("(") + code.count("[") - code.count(")") - code.count("]"))

    # ------------------------------------------------- Rule 15.2: alphabetical order WITHIN a banner section
    #  ADDED 08-Dec-2026, the dimension this file did not check at all (priority item 35).  Rule 15.2: the
    #  `#####` banners fix the order of the SECTIONS, and alphabetical order arranges the methods INSIDE each
    #  one;  sorting a file end to end would scatter a topic's methods and destroy the grouping the banners
    #  carry.  A section is counted ONCE however many names are out of place, because the unit a `/hygiene`
    #  pass would act on is the section.
    #
    #  FOUR CALIBRATIONS, each anticipating the over-count that every previous detector in this file made:
    #    (a) A SECTION CONTAINING A `struct` IS EXEMPT.  Rule 15.1 puts each struct together with its
    #        constructors and its `Base.show` FIRST, so that block is ordered by GROUPING, not alphabetically,
    #        and testing it would flag the convention itself.  Counted separately as `bannerStruct`.
    #    (b) `Base.*` METHODS ARE SKIPPED.  They belong to their struct by Rule 15.1, and sorting `Base.show`
    #        under "show" inserts a spurious step into an otherwise ordered run.
    #    (c) SEVERAL METHODS OF ONE NAME ARE ONE ENTRY.  A function with five methods appears five times and
    #        is not five violations;  consecutive repeats are collapsed before the order is tested.
    #    (d) THE `Module.` PREFIX IS STRIPPED.  JAC writes `function PhotoEmission.computeLines`, and the order
    #        a reader scans is by the bare name.
    #  Sections of at most two distinct names are not tested, matching item 35's own measurement.
    #
    #  WHAT IT WOULD MISS, since a quiet detector has been read as good news here before: a method filed under
    #  the WRONG BANNER reads as perfectly ordered.  This tests order within a section, never whether the
    #  section is the right one -- and a topic's method sitting in a neighbouring section is the defect Rule
    #  15.2 exists to prevent, invisible to any alphabetical test.
    #  AND A FILE WITH NO BANNER AT ALL IS TESTED AS ONE WHOLE SECTION -- Rule 15.2's own closing clause, "in a
    #  file with no banners, alphabetical order applies to the file as a whole".  Measured 08-Dec-2026: 165 of
    #  213 files carry no `#####` separator, so a loop that only tests BETWEEN separators silently skips 77 % of
    #  `src/`.  The first version of this detector did exactly that and reported 31 sections where the one-off
    #  script of 07-Dec had reported 195;  the gap was this, not a disagreement about ordering.
    hasBanner = any(re.match(r'^\s*#{5,}', x) for x in L)
    secNames, secHasStruct, inSection = [], False, not hasBanner
    def closeSection(idx):
        nonlocal secNames, secHasStruct
        seen = [n for k, n in enumerate(secNames) if k == 0 or n.lower() != secNames[k-1].lower()]
        #  DROP A PINNED HELPER THAT STANDS BESIDE ITS CALLER (see PIN above).  Without this the detector
        #  reports the protected class as a violation for ever, and a residue nobody can explain is a residue
        #  a reader learns to discount -- which is how a quiet detector came to be read as good news here
        #  before.  The helper is dropped, never the caller, so the section is still tested as a whole.
        def isPinnedHelper(k):
            nb = seen[max(0, k-1):k] + seen[k+1:k+2]
            return any((seen[k], o) in PIN for o in nb)
        seen = [n for k, n in enumerate(seen) if not isPinnedHelper(k)]
        if len(seen) > 2:
            if secHasStruct:
                r["bannerStruct"] += 1
            elif [x.lower() for x in seen] != sorted(x.lower() for x in seen):
                #  RECORD THE FIRST OFFENDING PAIR, not the section's start line.  A sample that prints the
                #  banner line teaches nobody anything -- the reader needs the two names that are the wrong way
                #  round, which is what makes `--sample` the one-command version of "read what it flagged".
                pair = next(("%s before %s" % (seen[k], seen[k+1])
                             for k in range(len(seen)-1) if seen[k].lower() > seen[k+1].lower()), "")
                r["bannerOrder"] += 1;  sites["bannerOrder"].append((idx, pair))
            else:
                r["bannerOk"] += 1
        secNames, secHasStruct = [], False
    secStart = 1
    for i, l in enumerate(L):
        if re.match(r'^\s*#{5,}', l):
            if inSection:  closeSection(secStart)
            inSection, secStart = True, i + 1
            continue
        if doc[i] or dis[i] or l.strip().startswith("#"):  continue
        if re.match(r'^(struct|mutable\s+struct|abstract\s+type)\b', l):  secHasStruct = True
        m = FUNANY.match(l)
        if m and not m.group(1):
            nm = m.group(2)
            if nm.startswith("Base."):  continue
            secNames.append(nm.split(".")[-1])
    if inSection:  closeSection(secStart)

    # ---------------------------------------------------------------- functions
    stack = []
    for i, l in enumerate(L):
        if GENDEC.match(l):  r["genericDecl"] += 1;  continue
        m = FUNANY.match(l)
        if m:
            r["funcs"] += 1
            name = m.group(2)
            r["qualified" if "." in name else "bare"] += 1
            nested = bool(m.group(1)) and ("function" in stack or "struct" in stack)
            if not m.group(1):                 pass
            elif nested:                       r["nestedFunc"] += 1
            else:  r["indentedTop"] += 1;      sites["indentedTop"].append(i+1)
            args = splitArgs(signature(L, i).split("(", 1)[-1].rsplit(")", 1)[0])
            if args and not all("::" in a or "=" in a or "..." in a for a in args):
                r["untyped"] += 1;  sites["untyped"].append(i+1)
            # docstring immediately above?
            j = i-1
            while j >= 0 and L[j].strip() == "":  j -= 1
            if j >= 0 and L[j].strip().endswith('"""') and doc[j]:
                pass
            elif TRIVIAL.match(name):  r["noDocTrivial"] += 1
            elif nested:               r["noDocNested"] += 1
            else:                      r["noDoc"] += 1;  sites["noDoc"].append(i+1)
        if doc[i] or l.strip().startswith("#"):  continue
        #  THE NESTING STACK IS DRIVEN BY THE LINE'S NET BLOCK BALANCE, NOT BY WHAT IT STARTS WITH -- corrected
        #  09-Dec-2026, and the correction was forced by a REAL misreading.  The old test pushed only when a line
        #  BEGAN with a block keyword, so `spectrum = function(lev::Level, ...)` and `drawPair() = begin` pushed
        #  nothing while their `end` still popped.  The stack then lost the ENCLOSING function, and every nested
        #  helper after that point in the file was counted as a top-level function with no docstring.
        #  **THAT MADE THREE COUNTERS DEPEND ON THE ORDER OF THE FUNCTIONS IN THE FILE** (`indentedTop`, `noDoc`
        #  against `noDocNested`, and `nestedFunc`), which came out on 09-Dec when the Rule 15.2 reordering pass
        #  of item 35 moved `testModule_CrystalField` and `indentedTop` went 0 -> 1 with no line rewritten.  A
        #  detector that answers differently depending on where a function sits cannot verify a pass that moves
        #  functions.  Measured over `src/`: 49 lines bind a block keyword after `=`.
        for d, kind in blockDelta(l):
            if   d > 0:   stack.append(kind)
            elif stack:   stack.pop()

    # ---------------------------------------------------------------- docstring bodies
    i = 0
    while i < len(L):
        if not (opener[i] and L[i].startswith('"""')):  i += 1;  continue
        j = i+1
        while j < len(L) and '"""' not in L[j]:  j += 1
        k = j+1
        while k < len(L) and L[k].strip() == "":  k += 1
        ## A GENERIC `function name end` DECLARATION HAS NO BODY, so it can state no return value
        ## and has no signature of its own.  `module-Basics.jl` holds 103 of them, several carrying
        ## a docstring, and counting them put the missing-return figure one too high per docstring.
        if k < len(L) and FUNCOL.match(L[k]) and not GENDEC.match(L[k]):
            r["funcDocs"] += 1
            ## THE WHITESPACE IS NORMALISED BEFORE THE SEARCH.  A docstring may wrap its own return
            ## statement across a line break -- "Nothing is\n              returned." -- and 83 of
            ## them do;  searching line by line put the figure at 602 where it was 519.
            body = re.sub(r'\s+', ' ', "\n".join(L[i:j+1]))
            if not RETURNED.search(body):  r["noReturnStated"] += 1;  sites["noReturnStated"].append(k+1)
            ## THE WINDOW IS THE WHOLE DOCSTRING, not its first four lines.  A copy-constructor
            ## signature reproduced from the code can run to eight lines, and a four-line window
            ## then sees an opening backtick with no closing one and reports "no signature at
            ## all" -- it put the figure at 148 where it is 88, and every one of the 60 extra was
            ## a docstring this project had just CORRECTED.
            cands, heads = headersOf("\n".join(L[i:j]))
            if not cands:
                r["noSigInDoc"] += 1;  sites["noSigInDoc"].append(k+1)
            else:
                ## A DOCSTRING CARRYING MORE THAN ONE HEADER DOCUMENTS MORE THAN ONE THING, which
                ## Rule 15.3 does not allow:  a reader arriving at one method must find ITS
                ## description attached to it.  Two shapes occur -- several methods sharing one
                ## docstring, and one method whose two call forms are written as two headers --
                ## and both end at one docstring per method whose header matches the code.
                if len(heads) > 1:  r["docFamily"] += 1;  sites["docFamily"].append(k+1)
                b = splitSig(signature(L, k))
                if b and not any(splitSig(h) == b for h in cands  if splitSig(h)):
                    r["sigMismatch"] += 1;  sites["sigMismatch"].append(k+1)
        i = j+1

    # ---------------------------------------------------------------- blank-line separation
    for i, l in enumerate(L):
        if GENDEC.match(l) or (doc[i] and not opener[i]):  continue
        isDoc = opener[i] and l.startswith('"""')
        isFun = bool(FUNCOL.match(l))
        if not (isDoc or isFun):  continue
        if isFun and i and L[i-1].strip().endswith('"""'):  continue
        n, j = 0, i-1
        while j >= 0 and L[j].strip() == "":  n += 1;  j -= 1
        if j < 0 or re.match(r'^\s*#', L[j]) or L[j].strip().startswith("export"):  continue
        if not re.match(r'^\s*end\b', L[j]):  r["sepNotAfterEnd"] += 1;  continue
        if   n == 0:  r["sep0"] += 1;  sites["sep0"].append(i+1)
        elif n == 1:  r["sep1"] += 1;  sites["sep1"].append(i+1)
        else:         r["sep2plus"] += 1
    # ---------------------------------------------------------------- a docstring documenting a docstring
    # THIS ONE IS A LOAD ERROR, not a style defect, and it is the only check here that is.  Julia's `@doc`
    # validates its target when the module is EVALUATED, so two docstring blocks with nothing documentable
    # between them raise "cannot document the following expression" at precompile -- and `Meta.parseall`
    # cannot see it, because the file PARSES perfectly.  Added 08-Nov-2026, after a docstring pass created
    # exactly this in two files and shipped it: the pass had been proven docstring-only by a strip-and-compare
    # and clean by `parseall`, and both proofs were silent.  THE SUITE IS WHAT CAUGHT IT, which is why
    # `/hygiene` step 6 asks for the suite and not for a parse.
    #
    # Both sites arose the same way: the function ALREADY had a docstring, which the missing-docstring count
    # had not seen because something sat BETWEEN the docstring and the `function` line -- a commented-out
    # signature in one file, 25 lines and another method in the other.  So this check also guards the
    # `noDoc` count, which over-reports whenever a docstring is separated from what it documents.
    closed = -1
    for i, l in enumerate(L):
        q = l.strip()
        if opener[i] and q.startswith('"""'):
            if closed >= 0 and all(not L[j].strip() for j in range(closed + 1, i)):
                r["docOnDoc"] += 1;  sites["docOnDoc"].append(i + 1)
        if doc[i] and not opener[i] and q.endswith('"""'):  closed = i
    return r, sites


ROWS = [("funcs",           "function definitions"),
        ("genericDecl",     "generic `function name end` declarations"),
        ("funcDocs",        "docstrings attached to a function"),
        ("", ""),
        ("standalone2",     "standalone `##` comment lines        -> `#`"),
        ("appended2",       "appended `##` on a code line        -> `#`"),
        ("emptyHash",       "empty `#` lines                      -> a blank line"),
        ("sep1",            "definitions with only 1 blank line   -> 2"),
        ("sep0",            "definitions with no blank line above"),
        ("sepNotAfterEnd",  "   gaps not after an `end`, so out of scope"),
        ("longProse",       "docstring/comment lines over 140     -> re-flow"),
        ("eqNothing",       "`== nothing` guards                  -> `isnothing`"),
        ("indentedTop",     "top-level functions not at column 1"),
        ## `textBanner` IS RETIRED, 08-Nov-2026:  the maintainer keeps EVERY `#####` separator untouched,
        ## whatever it carries, so there is nothing here to report.  It is counted below, with the other
        ## things that are kept, purely so the number does not look lost.  What WOULD be worth reporting is
        ## the narrow shape Rule 15.7 now names -- a separator block ENCLOSING A PARAGRAPH of prose -- and
        ## that is a different test from "the line carries text", which flagged three good labels.
        ("inDisabledBlock",  "   comment lines inside `#= ... =#`, kept"),
        ("", ""),
        ("docOnDoc",        "A DOCSTRING DOCUMENTING A DOCSTRING -- A LOAD ERROR"),
        ("noDoc",           "functions with no docstring"),
        ("noDocTrivial",    "   also: trivial Base.* methods (exempt)"),
        ("noDocNested",     "   also: nested local helpers (exempt)"),
        ("noReturnStated",  "   docstrings not stating a return value (JUDGEMENT, not a defect)"),
        ("sigMismatch",     "docstring signatures disagreeing with the code"),
        ("docFamily",       "docstrings carrying more than one header"),
        ("noSigInDoc",      "docstrings carrying no signature at all"),
        ("untyped",         "functions with an argument lacking a type"),
        ("", ""),
        ("bannerOrder",     "banner sections out of alphabetical order (Rule 15.2)"),
        ("bannerOk",        "   banner sections correctly ordered"),
        ("bannerStruct",    "   banner sections holding a struct, ordered by GROUPING (exempt)"),
        ("textBanner",      "`#####` separators carrying a label (kept, Rule 15.7)"),
        ("nestedFunc",      "nested helper functions (correctly indented)"),
        ("hashRule",        "pure `#####` separators (kept)"),
        ("longCode",        "code lines over 140 (alignment, not prose)"),
        ("longData",        "data-table lines over 140 (kept)"),
        ("appended2Data",   "appended `##` row indices in a data table (kept, the one exception)"),
        ("indentOdd",       "indents not a multiple of 4 (see note 4)"),
        ("qualified",       "`function Module.name(` definitions"),
        ("bare",            "`function name(` definitions")]


#  A HELPER PLACED BESIDE ITS CALLER IS THE KNOWN FALSE-POSITIVE CLASS OF `bannerOrder`, found by reading a
#  sample on 08-Dec-2026: `meanEnergyInClosedForm` sits between two `Basics.determineMeanEnergy` methods in
#  `module-BasicsAZ-inc-AG.jl` and is flagged, yet putting a one-use helper next to the function that uses it is
#  a readability choice Rule 15's own "READ THESE RULES WITH TOLERANCE" protects.  The count is therefore an
#  upper bound on what a pass should ACT on, and the sample exists so the judgement is made per section.


def actionable(key):
    """True for a row a pass would ACT on, as against a total or a deliberately kept form.  Only these are
    worth sampling;  printing three of the 324 kept separators teaches nobody anything."""
    return key in {"standalone2", "appended2", "emptyHash", "sep1", "sep0", "longProse", "eqNothing",
                   "indentedTop", "noDoc", "sigMismatch", "docFamily", "noSigInDoc", "untyped", "docOnDoc",
                   "bannerOrder"}


def main():
    want  = "--files" in sys.argv
    jpath = sys.argv[sys.argv.index("--json")+1] if "--json" in sys.argv else None
    files = sorted(f for f in os.listdir(SRC) if f.endswith(".jl") and f not in SKIP)
    per, allSites, tot = {}, {}, collections.Counter()
    for f in files:
        r, s = audit(os.path.join(SRC, f))
        per[f] = dict(r);  allSites[f] = {k: v for k, v in s.items()}
        tot.update(r)
    print("src/ hygiene, %d files, %d lines   (the RacahAlgebra-inc- family is out of scope)"
          % (len(files), tot["lines"]))
    print("-" * 78)
    for key, label in ROWS:
        if not key:  print();  continue
        n = tot[key]
        nf = sum(1 for f in files if per[f].get(key))
        print("   %-52s %6d  in %3d files" % (label, n, nf))
    if want:
        print("\n" + "-" * 78)
        for key, label in ROWS:
            if not key or not tot[key]:  continue
            top = sorted(((per[f].get(key, 0), f) for f in files), reverse=True)[:6]
            print("   %-46s %s" % (label, ", ".join("%s %d" % (f.replace("module-", "").replace(".jl", ""), n)
                                                    for n, f in top if n)))
    if "--sample" in sys.argv:
        i = sys.argv.index("--sample")
        n = int(sys.argv[i+1]) if i+1 < len(sys.argv) and sys.argv[i+1].isdigit() else 3
        print("\n" + "-" * 78)
        print("   A SAMPLE OF WHAT EACH ACTIONABLE COUNT FLAGGED -- read these before acting on the number.")
        for key, label in ROWS:
            if not key or not actionable(key) or not tot[key]:  continue
            print("\n   %s  (%d in %d files)" % (label.strip(), tot[key],
                                                  sum(1 for f in files if per[f].get(key))))
            shown = 0
            for f in files:
                for site in allSites[f].get(key, []):
                    if shown >= n:  break
                    #  A SITE MAY CARRY A NOTE as `(line, note)` where the flagged LINE is not the useful thing
                    #  to print -- `bannerOrder`'s line is the banner, while what a reader needs is the two
                    #  names the wrong way round.  Plain integers keep behaving exactly as before.
                    ln, note = site if isinstance(site, tuple) else (site, None)
                    L = open(os.path.join(SRC, f), encoding="utf-8", errors="replace").read().split("\n")
                    text = note if note else (L[ln-1].strip() if 0 < ln <= len(L) else "<out of range>")
                    print("      %-44s %s" % ("%s:%d" % (f.replace("module-", ""), ln), text[:88]))
                    shown += 1
                if shown >= n:  break
            if shown == 0:  print("      (this count records no sites -- see note 15)")

    if jpath:
        json.dump({"totals": dict(tot), "perFile": per, "sites": allSites}, open(jpath, "w"), indent=0)
        print("\n   per-file counts and line numbers written to %s" % jpath)


main()
