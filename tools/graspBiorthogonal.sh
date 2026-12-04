#!/bin/bash
#
# graspBiorthogonal.sh -- drive GRASP2018 for TWO SEPARATELY OPTIMISED states and print their E1
#                         lines twice:  once with the orthogonality of the two orbital sets ASSUMED,
#                         and once after `rbiotransform` has treated it properly.
#
#   usage:  tools/graspBiorthogonal.sh <Z> <core> "<confs A>" "<2J A>" "<confs B>" "<2J B>" \
#                                      "<active set>" [keepdir]
#
#   e.g.    tools/graspBiorthogonal.sh 6 0 "1s(2,*)2s(2,*);1s(2,*)2p(2,*)" "0,0" \
#                                          "1s(2,*)2s(1,*)2p(1,*);1s(1,*)2p(3,*)" "2,2" "2s,2p"
#
#           tools/graspBiorthogonal.sh 66 3 "3d(10,i)4s(1,*)4p(6,i)4d(10,i)5s(2,i)5p(6,i)6s(2,i)" "1,1" \
#                                           "3d(10,i)4s(2,i)4p(5,*)4d(10,i)5s(2,i)5p(6,i)6s(2,i)" "1,3" "6s,6p,4d"
#
# WHY THIS EXISTS, and how it differs from its sibling.  `tools/graspTransitions.sh` deliberately uses
# ONE orbital set for both states, and says so: "with two different sets, GRASP must go through
# `rbiotransform` and JAC through its own biorthogonal transformation, and the comparison would then
# also be testing two implementations of that transformation."  THAT is exactly what this script is
# for.  GRASP2018's `rbiotransform` is the reference implementation of Olsen, Godefroid, Jonsson,
# Malmqvist & Froese Fischer, Phys. Rev. E 52, 4499 (1995), which is the algorithm JAC's
# `BiOrthogonal` module implements, so it is the only independent check that module has.
#
# THE OBSERVABLE IS EACH CODE'S OWN RATIO (transformation on / off), NOT AN ABSOLUTE RATE.  The two
# codes do not share a radial grid or an SCF, so their absolute rates differ for reasons that have
# nothing to do with the transformation.  The ratio is dimensionless and those differences largely
# cancel in it, which is what makes the comparison meaningful at all.  The JAC side is
# `tools/probeBiorthogonalVsGrasp.jl`.
#
# WHAT THIS CANNOT CHECK, and it is the limitation that matters.  Every transition here keeps the
# ELECTRON COUNT FIXED, so the two orbital sets are two solutions for the same number of electrons and
# relax only slightly:  measured 04-Dec-2026, the worst DIAGONAL overlap deviation |<a|a'>| - 1 came
# to 7.7e-07, 9.1e-05 and 6.2e-04 over three cases including a deep 4s/4p hole pair.  An AUGER
# transition goes from N to N-1 electrons -- the final state is an ion -- so the screening changes by
# a full unit and every orbital changes shape by over a per cent;  the Ho-163 N1 case sits at 1.5e-02,
# between 25 and 20000 times further.  Since GRASP2018 carries no general Auger module, that regime is
# outside this oracle entirely, and a clean result here says nothing about it.  Do not read agreement
# here as validation there.
#
# WHAT IS PINNED, each choice forced rather than chosen -- the same discipline as the sibling scripts:
#   * a POINT nucleus (mass number 0), Coulomb only, no Breit and no QED (`rci` is NOT run);
#   * TWO separate `rmcdhf` runs, one per state, which is the whole point;
#   * HOW MANY levels per block enter the optimisation is set by GRASP_LEVELS, default ALL.  Average-level optimisation over a whole
#     hole manifold does NOT converge:  measured 04-Dec-2026 on a 4p-hole state with two reference
#     configurations, `rmcdhf` was still drifting at the 100-cycle cap and at 400 cycles the energy
#     had MOVED 32 Hartree and was still wandering;  GRASP_LEVELS=1 converges in 7 to 14.  But note the
#     cost of that setting: it leaves `rtransition` only those few levels, so the LINE LIST shrinks and
#     is no longer comparable with JAC's.  Use it only where the default will not converge, and compare
#     line counts before trusting a summed ratio.
#   * the CORE is given by GRASP's own keyword, never by marking subshells inactive by hand.  A
#     13-subshell `1s(2,i)...` line makes `rcsfgenerate` emit ZERO CSFs and then complain that 2J
#     should be even, because it believes the system has no electrons.  Cores: 0 none, 1 He, 2 Ne,
#     3 Ar, 4 Kr, 5 Xe, 6 Rn.
#
# NON-CONVERGENCE IS REFUSED, NOT REPORTED AS A NUMBER.  If either `rmcdhf` reaches the cycle cap the
# script exits non-zero and prints nothing, because a wandering orbital set is not a reference.
#
# `rbiotransform` TAKES FIVE ANSWERS and the fifth is in none of the documentation -- it is visible
# only in GRASP's own grasptest/example9 script and in biotr.f90 plus fname.f90:
#     y        Default settings?
#     n        Input from a CI calculation?   (n -> read rmcdhf's .m files, not rci's .cm)
#     <name1>  Name of the Initial state
#     <name2>  Name of the Final state
#     y        Transformation of all J symmetries?
#
# OUTPUT:  two blocks, OFF then ON, each row
#     <upper file:level> <lower file:level>  <E in Kays>  <A_Coulomb>  <A_Babushkin>
set -e

Z="$1";  CORE="$2";  CA="$3";  JA="$4";  CB="$5";  JB="$6";  ACTIVE="$7";  KEEP="${8:-}"
[ -n "$ACTIVE" ] || { >&2 echo "usage: $0 <Z> <core 0-6> \"<confs A>\" \"<2J A>\" \"<confs B>\" \"<2J B>\" \"<active>\" [keepdir]"; exit 2; }
B="${GRASP_BINDIR:-$HOME/grasp-oracle/bin}"
for exe in rnucleus rcsfgenerate rwfnestimate rangular rmcdhf rbiotransform rtransition; do
    [ -x "$B/$exe" ] || { >&2 echo "ERROR: $B/$exe missing"; exit 127; }
done
MAXCYC="${GRASP_MAXCYC:-200}"
# GRASP_LEVELS SELECTS HOW MANY ASFs PER BLOCK ENTER THE OPTIMISATION, AND IT IS A REAL TRADE-OFF.
#   all  (default) -- every level of every block, so `rtransition` later has every level to work with
#                     and the line list is comparable with JAC's;
#   1              -- the lowest level of each block only.  Needed where the average-level functional
#                     will not converge (a hole manifold: measured 04-Dec-2026, still drifting at the
#                     100-cycle cap and 32 Hartree adrift at 400), but it also TRUNCATES the transition
#                     list to those few levels, which is why it is not the default.
LEVELS="${GRASP_LEVELS:-all}"
case "$LEVELS" in all|1) ;; *) >&2 echo "ERROR: GRASP_LEVELS must be 'all' or '1', got '$LEVELS'"; exit 2;; esac

# A KEEPDIR IS OFFERED BECAUSE THE LOGS ARE THE ONLY RECORD OF WHAT GRASP WAS ACTUALLY ASKED.  The
# prompt answers below are positional, so reading rmcdhf.log afterwards is the only way to confirm
# which levels entered the optimisation and under which weighting.
if [ -n "$KEEP" ]; then mkdir -p "$KEEP";  WORK=$(cd "$KEEP" && pwd)
else WORK=$(mktemp -d "${TMPDIR:-/tmp}/graspBio.XXXXXXXX");  trap 'rm -rf "$WORK"' EXIT
fi
cd "$WORK"

"$B/rnucleus" > rnucleus.log 2>&1 <<EOF
$Z
0
1.0
0
0
0
EOF
[ -s isodata ] || { >&2 echo "ERROR: rnucleus produced no isodata"; exit 1; }

# ---- one state:  generate its CSF list, estimate orbitals, and optimise ITS OWN orbital set
oneState() {   # $1 = name,  $2 = reference configurations (semicolon separated),  $3 = 2J range
    mkdir -p "$WORK/$1" && cd "$WORK/$1" && cp ../isodata .
    { echo "*"; echo "$CORE"; echo "$2" | tr ';' '\n'; echo ""; echo "$ACTIVE"; echo "$3"; echo "0"; echo "n"; } > gen.in
    "$B/rcsfgenerate" > rcsfgenerate.log 2>&1 < gen.in  || true
    [ -f rcsf.out ] || { >&2 echo "ERROR [$1]: rcsfgenerate produced no rcsf.out"; exit 1; }
    mv -f rcsf.out rcsf.inp
    # THE BLOCK STRUCTURE IS READ BACK, NOT TYPED.  rmcdhf asks for the ASF serial numbers of each
    # block in turn, and how many blocks there are is whatever rcsfgenerate decided;  a hard-coded
    # list mis-assigns silently the moment the configuration list changes.
    awk '/block  *J\/P/{f=1;next} f&&NF==3{print $3} f&&NF<3{f=0}' rcsfgenerate.log > blocks.txt
    NB=$(grep -c . blocks.txt)
    [ "$NB" -ge 1 ] || { >&2 echo "ERROR [$1]: could not read the block structure"; exit 1; }
    { echo "y"
      while read -r n; do [ "$LEVELS" = all ] && echo "1-$n" || echo "1"; done < blocks.txt
      echo "1"; echo "5"; echo "*"; echo ""; echo "$MAXCYC"; } > scf.in
    "$B/rwfnestimate" > rwfnestimate.log 2>&1 <<EOF
y
2
*
EOF
    "$B/rangular" > rangular.log 2>&1 <<< "y"  || true
    # `|| true` IS NOT LAXNESS:  under `set -e` a non-zero exit here aborts the script BEFORE the checks
    # below can say what went wrong, so a real GRASP failure surfaces as silence.  Measured 04-Dec-2026,
    # that is exactly how the 6p grid overflow below first presented itself.
    "$B/rmcdhf"   > rmcdhf.log    2>&1 < scf.in   || true
    if  grep -q "dimensional limit" rmcdhf.log 2>/dev/null; then
        >&2 echo "ERROR [$1]: GRASP's radial grid is too short for these orbitals --"
        >&2 grep -A3 "dimensional limit" rmcdhf.log | head -4 >&2
        >&2 echo "            Its default grid holds 220 points, which a diffuse outer orbital (a 6p of a"
        >&2 echo "            near-neutral heavy ion, say) outgrows.  That is GRASP's analogue of JAC's"
        >&2 echo "            Rule 12, and it BOUNDS what this oracle can test: choose a case whose"
        >&2 echo "            orbitals are more compact, rather than enlarging one code's grid alone."
        exit 1
    fi
    [ -f rwfn.out ] || { >&2 echo "ERROR [$1]: rmcdhf produced no rwfn.out -- see $WORK/$1/rmcdhf.log"; exit 1; }
    NIT=$(grep -c 'Average energy' rmcdhf.log || true)
    if [ "$NIT" -ge "$MAXCYC" ]; then
        >&2 echo "ERROR [$1]: rmcdhf reached the $MAXCYC-cycle cap ($NIT iterations) -- NOT CONVERGED."
        >&2 echo "            A wandering orbital set is not a reference;  refusing to print rates."
        >&2 grep 'Average energy' rmcdhf.log | tail -3 >&2
        exit 1
    fi
    echo "# $1: $(grep -c . blocks.txt) block(s) [$(tr '\n' ' ' < blocks.txt)], levels=$LEVELS, $NIT SCF iterations of at most $MAXCYC, E = $(grep 'Average energy' rmcdhf.log | tail -1 | awk '{print $4}')"
    cd "$WORK"
}
oneState sA "$CA" "$JA" > sA.hdr
oneState sB "$CB" "$JB" > sB.hdr

# ---- the two legs.  OFF copies .w to .bw, which is GRASP's own instruction when no transformation is
#      wanted;  ON runs rbiotransform.  Each leg gets its own directory because rbiotransform
#      overwrites exactly the files the OFF leg fabricates.
oneLeg() {   # $1 = notrans | trans
    mkdir -p "$WORK/$1" && cd "$WORK/$1" && cp ../isodata .
    for s in sA sB; do cp "../$s/rcsf.inp" "$s.c"; cp "../$s/rwfn.out" "$s.w"; cp "../$s/rmix.out" "$s.m"; done
    if [ "$1" = notrans ]; then
        for s in sA sB; do cp "$s.w" "$s.bw"; cp "$s.m" "$s.bm"; done
    else
        printf 'y\nn\nsA\nsB\ny\n' | "$B/rbiotransform" > rbiotransform.log 2>&1  || true
        for f in sA.bw sB.bw sA.bm sB.bm; do
            [ -f "$f" ] || { >&2 echo "ERROR: rbiotransform produced no $f -- see $WORK/$1/rbiotransform.log"; exit 1; }
        done
    fi
    printf 'y\nn\nsA\nsB\nE1\n' | "$B/rtransition" > rtransition.log 2>&1  || true
    [ -f sA.sB.t ] || { >&2 echo "ERROR: rtransition produced no table -- see $WORK/$1/rtransition.log"; exit 1; }
    # GRASP row:  f<n> <lev> <2J> <P>  f<n> <lev> <2J> <P>  <E/Kays>  C <A> <gf> <S>  then a B line
    awk '/^ f[12] / {
            u=$1 ":" $2;  l=$5 ":" $6;  ee=$9;
            if ($10 != "C") next;  ac=$11;
            getline;  if ($1 != "B") next;  ab=$2;
            gsub("D","E",ac);  gsub("D","E",ab);  gsub("D","E",ee);
            printf "  %-10s %-10s %18.4f %16.6e %16.6e\n", u, l, ee+0, ac+0, ab+0
         }' sA.sB.t
    cd "$WORK"
}

echo "# graspBiorthogonal.sh   Z = $Z   core = $CORE   active = $ACTIVE"
echo "# A: $CA   2J = $JA"
echo "# B: $CB   2J = $JB"
echo "# oracle commit $(cd "$(dirname "$B")" && git rev-parse --short HEAD 2>/dev/null || echo unknown)"
cat sA.hdr sB.hdr
echo "# TWO separately optimised orbital sets;  point nucleus;  Coulomb only;  no Breit;  no QED"
echo "# the observable is the ON/OFF RATIO within this code, not the absolute rate"
echo ""
echo "## OFF -- orthogonality of the two orbital sets ASSUMED (.w copied to .bw)"
echo "#   upper      lower            E[Kays]        A_Coulomb      A_Babushkin"
oneLeg notrans
echo ""
echo "## ON -- rbiotransform applied"
echo "#   upper      lower            E[Kays]        A_Coulomb      A_Babushkin"
oneLeg trans
