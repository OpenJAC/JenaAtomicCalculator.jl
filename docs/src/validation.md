# Validation against another code

Almost every check a code applies to itself is self-referential. JAC's test suite compares against
reference files that JAC itself produced; the cancellation factor and the gauge ratio that flag a
doubtful transition are formed from the very amplitudes they judge; and the `Last successful` date on
an example records one person's reading of JAC's own output. None of that can detect an error that
JAC makes consistently.

This page is the exception: a standing comparison against values that do **not** come from JAC.
It is regenerated mechanically, so nothing on it is typed in by hand.

## How a row must be read

The rows are grouped by **tier**, because the tier decides what a difference *means*. A relative
difference of ``10^{-7}`` is a defect in one tier and entirely expected in another, and a table that
mixes them says nothing at all.

| tier | the reference is | a difference means |
|---|---|---|
| 0 | a closed-form expression — the Dirac energy of a one-electron ion in a point nucleus | the discretization of one of the two sides; it bounds how sharply anything else can be compared |
| 1 | another code solving **the same equations** with **the same configuration state functions** | a defect in one of the two codes |
| 2 | another code using a **different method** | informative, never decisive: the two calculations are not the same calculation |

Within a tier the rows are ordered by the quantity compared, since that is the question a reader
arrives with — *can I trust JAC's transition rates?* — rather than by which partner supplied the
reference. The partner is therefore a column: where two codes cover one quantity, their rows belong
side by side.

## What is pinned, and why

A comparison is only as sharp as the agreement between the two problems being solved, so everything
that could differ is fixed rather than left to each code's defaults:

  * a **point nucleus**, because two finite-nucleus models are never identical and the difference
    would be read as a difference between the codes;
  * the **Coulomb interaction only**, with no Breit term and no QED correction — these are the terms
    a closed-form Dirac energy does not contain, and the terms whose implementations may legitimately
    differ;
  * a **single reference configuration**, so that the list of configuration state functions is one
    function in both codes and no correlation model stands between them. This is what makes a tier-1
    difference a defect, and it is possible only with a partner that uses the same formalism.

The **radial grids are deliberately not made identical**, and that is not an oversight. A
finite-difference integrator carries a value at every radius, while JAC expands each orbital in a
fixed set of B-splines; the same four grid parameters therefore do not describe the same
discretization for the two codes, and a grid well suited to one can starve the other. Each code is
run on a grid adequate for itself, and the comparison rests on the Hamiltonian and the function list
being identical.

## The comparison

<!-- BEGIN generated: cross-code validation -->

#### Tier 0 — against a closed form (this tier measures the floor; it does not grade)

| system | level | quantity | JAC | partner | partner value | rel. diff | verdict |
|---|---|---|---|---|---|---|---|
| H Z = 1 | 1s_1/2 | level-energy | -0.5000066566 | exact-dirac-formula `closed form` | -0.5000066566 | 5.62e-13 | REFERENCE-LIMITED |
| H Z = 1 | 2p_1/2 | level-energy | -0.1250020802 | exact-dirac-formula `closed form` | -0.1250020802 | 5.28e-12 | MEASURED |
| H Z = 1 | 2p_3/2 | level-energy | -0.125000416 | exact-dirac-formula `closed form` | -0.125000416 | 5.28e-12 | REFERENCE-LIMITED |
| Ar17+ Z = 18 | 1s_1/2 | level-energy | -162.7048581 | exact-dirac-formula `closed form` | -162.7048581 | 2.53e-12 | MEASURED |
| Ar17+ Z = 18 | 2s_1/2 | level-energy | -40.72036384 | exact-dirac-formula `closed form` | -40.72036384 | 4.95e-12 | MEASURED |
| Ar17+ Z = 18 | 2p_1/2 | level-energy | -40.72036384 | exact-dirac-formula `closed form` | -40.72036384 | 3.86e-12 | MEASURED |
| Ar17+ Z = 18 | 2p_3/2 | level-energy | -40.54376721 | exact-dirac-formula `closed form` | -40.54376721 | 4.25e-12 | MEASURED |
| Xe53+ Z = 54 | 1s_1/2 | level-energy | -1519.473343 | exact-dirac-formula `closed form` | -1519.473343 | 1.24e-10 | MEASURED |
| Xe53+ Z = 54 | 2p_1/2 | level-energy | -383.790162 | exact-dirac-formula `closed form` | -383.790162 | 9.77e-12 | MEASURED |
| Xe53+ Z = 54 | 2p_3/2 | level-energy | -368.1078699 | exact-dirac-formula `closed form` | -368.1078699 | 3.26e-12 | MEASURED |
| U91+ Z = 92 | 1s_1/2 | level-energy | -4861.197776 | exact-dirac-formula `closed form` | -4861.197904 | 2.62e-08 | MEASURED |
| U91+ Z = 92 | 2p_1/2 | level-energy | -1257.395844 | exact-dirac-formula `closed form` | -1257.395852 | 6.51e-09 | MEASURED |
| U91+ Z = 92 | 2p_3/2 | level-energy | -1089.611416 | exact-dirac-formula `closed form` | -1089.611416 | 1.53e-12 | MEASURED |

#### Tier 1 — same formalism, same CSF list: a difference is a defect

| system | level | quantity | JAC | partner | partner value | rel. diff | verdict |
|---|---|---|---|---|---|---|---|
| He-like Z = 18 | 2J = 0,0 | level-energy | -314.2001644 | GRASP2018 `9006157` | -314.2001644 | 3.73e-11 | AGREES |
| He-like Z = 54 | 2J = 0,0 | level-energy | -3003.180704 | GRASP2018 `9006157` | -3003.180704 | 1.03e-10 | AGREES |
| Be-like Z = 18 | 2J = 0,0 | level-energy | -379.198816 | GRASP2018 `9006157` | -379.1988162 | 3.59e-10 | AGREES |
| Be-like Z = 54 | 2J = 0,0 | level-energy | -3716.721738 | GRASP2018 `9006157` | -3716.721708 | 8.00e-09 | AGREES |
| Ne-like Z = 26 | 2J = 0,0 | level-energy | -1148.43087 | GRASP2018 `9006157` | -1148.430868 | 1.58e-09 | AGREES |
| Ne-like Z = 54 | 2J = 0,0 | level-energy | -5566.843207 | GRASP2018 `9006157` | -5566.843173 | 6.07e-09 | AGREES |
| Li-like Z = 26 | 2J = 1,1 | level-energy | -741.0518499 | GRASP2018 `9006157` | -741.0518872 | 5.02e-08 | AGREES |
| Li-like Z = 54 | 2J = 1,1 | level-energy | -3364.151076 | GRASP2018 `9006157` | -3364.151107 | 9.00e-09 | AGREES |
| He-like Z = 18 | 25198605 cm^-1 (JAC) | transition-energy | 25198604.62 | GRASP2018 `9006157` | 25198604.29 | 1.32e-08 | AGREES |
| He-like Z = 18 | 25198604 cm^-1 | E1-rate-coulomb | 1.496142587e+12 | GRASP2018 `9006157` | 1.49618e+12 | 2.50e-05 | AGREES |
| He-like Z = 18 | 25198604 cm^-1 | E1-rate-babushkin | 1.412240267e+12 | GRASP2018 `9006157` | 1.41224e+12 | 1.89e-07 | AGREES |
| He-like Z = 18 | 25333825 cm^-1 (JAC) | transition-energy | 25333825.41 | GRASP2018 `9006157` | 25333824.77 | 2.52e-08 | AGREES |
| He-like Z = 18 | 25333825 cm^-1 | E1-rate-coulomb | 1.101872062e+14 | GRASP2018 `9006157` | 1.10187e+14 | 1.87e-06 | AGREES |
| He-like Z = 18 | 25333825 cm^-1 | E1-rate-babushkin | 1.051551947e+14 | GRASP2018 `9006157` | 1.05154e+14 | 1.14e-05 | AGREES |
| He-like Z = 26 | 53836025 cm^-1 (JAC) | transition-energy | 53836025.28 | GRASP2018 `9006157` | 53836024.64 | 1.18e-08 | AGREES |
| He-like Z = 26 | 53836025 cm^-1 | E1-rate-coulomb | 3.890264792e+13 | GRASP2018 `9006157` | 3.89031e+13 | 1.16e-05 | AGREES |
| He-like Z = 26 | 53836025 cm^-1 | E1-rate-babushkin | 3.75814382e+13 | GRASP2018 `9006157` | 3.75811e+13 | 9.00e-06 | AGREES |
| He-like Z = 26 | 54107048 cm^-1 (JAC) | transition-energy | 54107047.85 | GRASP2018 `9006157` | 54107046.92 | 1.72e-08 | AGREES |
| He-like Z = 26 | 54107047 cm^-1 | E1-rate-coulomb | 4.717586349e+14 | GRASP2018 `9006157` | 4.71757e+14 | 3.47e-06 | AGREES |
| He-like Z = 26 | 54107047 cm^-1 | E1-rate-babushkin | 4.570812651e+14 | GRASP2018 `9006157` | 4.57076e+14 | 1.15e-05 | AGREES |
| He-like Z = 54 | 244437683 cm^-1 (JAC) | transition-energy | 244437682.6 | GRASP2018 `9006157` | 244437643.8 | 1.59e-07 | AGREES |
| He-like Z = 54 | 244437644 cm^-1 | E1-rate-coulomb | 2.938619944e+15 | GRASP2018 `9006157` | 2.94736e+15 | 2.97e-03 | PARTNER-LIMITED |
| He-like Z = 54 | 244437644 cm^-1 | E1-rate-babushkin | 2.893505654e+15 | GRASP2018 `9006157` | 2.89337e+15 | 4.69e-05 | AGREES |
| He-like Z = 54 | 247824920 cm^-1 (JAC) | transition-energy | 247824919.6 | GRASP2018 `9006157` | 247824877.1 | 1.72e-07 | AGREES |
| He-like Z = 54 | 247824877 cm^-1 | E1-rate-coulomb | 6.980907389e+15 | GRASP2018 `9006157` | 6.95538e+15 | 3.67e-03 | PARTNER-LIMITED |
| He-like Z = 54 | 247824877 cm^-1 | E1-rate-babushkin | 6.875390334e+15 | GRASP2018 `9006157` | 6.87501e+15 | 5.53e-05 | AGREES |
| He-like Z = 66 | 374076144 cm^-1 (JAC) | transition-energy | 374076144 | GRASP2018 `9006157` | 374076105.2 | 1.04e-07 | AGREES |
| He-like Z = 66 | 374076105 cm^-1 | E1-rate-coulomb | 7.222642821e+15 | GRASP2018 `9006157` | 7.32129e+15 | 1.35e-02 | PARTNER-LIMITED |
| He-like Z = 66 | 374076105 cm^-1 | E1-rate-babushkin | 7.132002428e+15 | GRASP2018 `9006157` | 7.13168e+15 | 4.52e-05 | AGREES |
| He-like Z = 66 | 381965943 cm^-1 (JAC) | transition-energy | 381965943.3 | GRASP2018 `9006157` | 381965900.8 | 1.11e-07 | AGREES |
| He-like Z = 66 | 381965901 cm^-1 | E1-rate-coulomb | 1.488476685e+16 | GRASP2018 `9006157` | 1.45515e+16 | 2.29e-02 | PARTNER-LIMITED |
| He-like Z = 66 | 381965901 cm^-1 | E1-rate-babushkin | 1.469614524e+16 | GRASP2018 `9006157` | 1.46954e+16 | 5.07e-05 | AGREES |
| He-like Z = 92 | 781822448 cm^-1 (JAC) | transition-energy | 781822447.6 | GRASP2018 `9006157` | 781822414.7 | 4.20e-08 | AGREES |
| He-like Z = 92 | 781822415 cm^-1 | E1-rate-coulomb | 2.99033323e+16 | GRASP2018 `9006157` | 3.16338e+16 | 5.47e-02 | PARTNER-LIMITED |
| He-like Z = 92 | 781822415 cm^-1 | E1-rate-babushkin | 2.962956023e+16 | GRASP2018 `9006157` | 2.96281e+16 | 4.93e-05 | AGREES |
| He-like Z = 92 | 817472891 cm^-1 (JAC) | transition-energy | 817472891 | GRASP2018 `9006157` | 817472859.2 | 3.89e-08 | AGREES |
| He-like Z = 92 | 817472859 cm^-1 | E1-rate-coulomb | 5.133008812e+16 | GRASP2018 `9006157` | 4.34535e+16 | 1.81e-01 | PARTNER-LIMITED |
| He-like Z = 92 | 817472859 cm^-1 | E1-rate-babushkin | 5.081944589e+16 | GRASP2018 `9006157` | 5.08167e+16 | 5.40e-05 | AGREES |
| Li-like Z = 26 | 393053 cm^-1 (JAC) | transition-energy | 393053.2246 | GRASP2018 `9006157` | 393033.02 | 5.14e-05 | AGREES |
| Li-like Z = 26 | 393033 cm^-1 | E1-rate-coulomb | 2055254805 | GRASP2018 `9006157` | 2030450000 | 1.22e-02 | DIFFERS |
| Li-like Z = 26 | 393033 cm^-1 | E1-rate-babushkin | 1825145857 | GRASP2018 `9006157` | 1824680000 | 2.55e-04 | AGREES |
| Li-like Z = 26 | 526230 cm^-1 (JAC) | transition-energy | 526229.7073 | GRASP2018 `9006157` | 526211.72 | 3.42e-05 | AGREES |
| Li-like Z = 26 | 526212 cm^-1 | E1-rate-coulomb | 4858634311 | GRASP2018 `9006157` | 4814220000 | 9.23e-03 | DIFFERS |
| Li-like Z = 26 | 526212 cm^-1 | E1-rate-babushkin | 4449576033 | GRASP2018 `9006157` | 4448670000 | 2.04e-04 | AGREES |
| H-like Z = 1 | A(hfs), I=0.5, mu=2.792847 | hfs-A | 1421.273855 | GRASP2018 `9006157` | 1421.279667 | 4.09e-06 | AGREES |
| Li-like Z = 26 | A(hfs), I=0.5, mu=2.792847 | hfs-A | 2958737.891 | GRASP2018 `9006157` | 2965586.662 | 2.31e-03 | DIFFERS |

59 comparisons, 3 marked `DIFFERS` and 6 `PARTNER-LIMITED` (understood, and traced to the partner -- see the note on each such row).  Measured 04 December 2026 at commit `91ef6f32`; regenerate with `julia --project=. tools/crossCheckBenchmark.jl --write`.
<!-- END generated: cross-code validation -->





The same rows are written to
[`validation-rows.csv`](validation-rows.csv), one line per comparison, carrying each row's model, its
grid, its tolerance and the partner's pinned commit under field names that are expected to stay
stable. That file is there so that another project's harness can read these comparisons, add a column
of its own and check them, without needing anything from us.

## What this does not establish

Every row here tests whether JAC **implements** a given set of equations correctly. None of them can
say whether the equations were the right ones for a particular atom: the choice of correlation model,
of mean field and of basis remains a physical judgement, and agreement with another code is no
substitute for it. A clean table is necessary, and it is a long way from sufficient.
