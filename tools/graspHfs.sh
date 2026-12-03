#!/bin/bash
#
# graspHfs.sh -- drive GRASP2018 for ONE Dirac-Hartree-Fock case and print its magnetic-dipole
#                hyperfine A constant.
#
#   usage:  tools/graspHfs.sh <Z> "<configuration>" "<active set>" "<2J lower,2J higher>" <I> <mu>
#   e.g.    tools/graspHfs.sh 1  "1s(1,*)"            "1s"      "1,1"              0.5  2.792847
#           tools/graspHfs.sh 26 "1s(2,*)2s(1,*)"     "1s,2s"   "1,1"              0.5  2.792847
#
# The hyperfine third of the cross-code benchmark (challenges list S45, piece 1); the level half is
# tools/graspLevels.sh, the transition half tools/graspTransitions.sh, and the JAC half of all three
# is tools/crossCheckBenchmark.jl.
#
# WHAT THIS ROW IS FOR, AND WHY IT IS NOT "MORE OF THE SAME".  Every Tier-1 row until now compares a
# LEVEL ENERGY or a RATE built from the orbitals at ordinary radii.  The magnetic-dipole hyperfine
# operator T^(1) is weighted as 1/r^2 near the origin, so the A constant is sensitive to the electron
# density AT the nucleus in a way no energy comparison tests -- two codes can agree on a level energy
# to nine digits while differing badly at the one place this quantity is actually sensitive to.
#
# WHAT IS PINNED, same discipline as graspLevels.sh and graspTransitions.sh:
#   * a POINT nucleus (mass number 0 to rnucleus), so no finite-nucleus model enters either side;
#   * NO Breit, NO QED -- rmcdhf alone, rci is NOT run;
#   * a SINGLE reference configuration, so the CSF list is trivially identical in both codes;
#   * GRASP's OWN DEFAULT grid (see graspLevels.sh's header for why the grids are deliberately not
#     matched -- the same reasoning applies here unchanged);
#   * the SAME nuclear spin I and magnetic dipole moment mu on both sides, via GRASP's `isodata` and
#     JAC's `Nuclear.Model` copy-constructor -- values are arbitrary (this is a code-against-code
#     comparison, not a measured isotope), but they must be identical, and the quadrupole moment is
#     left at zero throughout so no B(E2) constant enters.
#
# THE A CONSTANT IS READ FROM `name.h`, NOT FROM STDOUT.  `rhfs` appends its diagonal "Interaction
# constants" table (A, B, g_J, delta g_J, total g_J, all in MHz) to a file opened by SETSUM -- `xx.h`
# when the mixing is NOT from a CI calculation, which is the case here since only rmcdhf ran.
#
# OUTPUT:  one line -- A (MHz) -- with the row's own header lines for the record.
set -e

Z="$1";  CONF="$2";  ACTIVE="$3";  JRANGE="$4";  SPIN_I="$5";  MU="$6";  KEEP="${7:-}"
[ -n "$MU" ] || { >&2 echo "usage: $0 <Z> \"<configuration>\" \"<active set>\" \"<2J lo,2J hi>\" <I> <mu> [keepdir]"
                  exit 2; }
B="${GRASP_BINDIR:-$HOME/grasp-oracle/bin}"
for exe in rnucleus rcsfgenerate rwfnestimate rangular rmcdhf rhfs; do
    [ -x "$B/$exe" ] || { >&2 echo "ERROR: $B/$exe missing"; exit 127; }
done
if [ -n "$KEEP" ]; then
    mkdir -p "$KEEP";  WORK=$(cd "$KEEP" && pwd)
else
    WORK=$(mktemp -d "${TMPDIR:-/tmp}/graspHfs.XXXXXXXX");  trap 'rm -rf "$WORK"' EXIT
fi
cd "$WORK"

# rnucleus:  Z, mass number 0 = POINT nucleus, neutral mass (irrelevant for a point nucleus), then
# the nuclear spin I, the magnetic dipole moment mu, and a zero quadrupole moment.
"$B/rnucleus" > rnucleus.log 2>&1 <<EOF
$Z
0
1.0
$SPIN_I
$MU
0
EOF

{ echo "*"; echo "0"
  echo "$CONF"
  echo ""
  echo "$ACTIVE"; echo "$JRANGE"; echo "0"; echo "n"; } > gen.in
"$B/rcsfgenerate" > rcsfgenerate.log 2>&1 < gen.in
mv -f rcsf.out rcsf.inp

awk '/block  *J\/P/{f=1;next} f&&NF==3{print $3} f&&NF<3{f=0}' rcsfgenerate.log > blocks.txt
NB=$(grep -c . blocks.txt)
[ "$NB" -ge 1 ] || { >&2 echo "ERROR: could not read the block structure"; exit 1; }
{ echo "y"; while read -r n; do echo "1-$n"; done < blocks.txt; echo "1"; echo "5"; echo "*"
  echo "*"; echo "100"; } > scf.in

"$B/rwfnestimate" > rwfnestimate.log 2>&1 <<EOF
y
2
*
EOF
"$B/rangular" > rangular.log 2>&1 <<< "y"
"$B/rmcdhf"   > rmcdhf.log    2>&1 < scf.in

cp rcsf.inp xx.c;  cp rwfn.out xx.w;  cp rmix.out xx.m
# "Default settings?" y;  "Name of state" xx;  "Mixing coefficients from a CI calc.?" n (rmcdhf only, no rci).
printf 'y\nxx\nn\n' | "$B/rhfs" > rhfs.log 2>&1

echo "# graspHfs.sh   Z = $Z   conf = $CONF   active = $ACTIVE   2J = $JRANGE   I = $SPIN_I   mu = $MU"
echo "# oracle commit $(cd "$(dirname "$B")" && git rev-parse --short HEAD 2>/dev/null || echo unknown)"
echo "# grid: GRASP default for a POINT nucleus -- RNT = exp(-65/16)/Z, H = 0.0625, HP = 0, N = 220"
echo "# level    A[MHz]           B[MHz]"
# format 403: 1X,1I3,5X,2A4,1P,5D20.10 -- level, J, parity, then A, B, g_J, delta g_J, total g_J.
awk '/^ *[0-9]+ +[0-9]+\/?[0-9]* *[+-] / {
        a = $4;  b = $5;  gsub("D","E",a);  gsub("D","E",b)
        printf "  %-6s %18.10e %18.10e\n", $1, a+0, b+0
     }' xx.h
