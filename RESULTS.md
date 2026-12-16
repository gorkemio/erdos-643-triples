# Results (machine-generated, 2026-12-10 10:42:30)

`g_3(n)`: the maximum number of triples on `[n]` such that no two different pairs of disjoint triples have the same union. In the notation of erdosproblems.com/643, `f(n;3) = g_3(n) + 1`.

## 1. Exact values

| n | g_3(n) | f(n;3) | evidence level | lower bound (witness) |
|---|---|---|---|---|
| 3 | 1 | 2 | (a) elementary | all triples (n < 6) / one full complementary pair (n = 6) |
| 4 | 4 | 5 | (a) elementary | all triples (n < 6) / one full complementary pair (n = 6) |
| 5 | 10 | 11 | (a) elementary | all triples (n < 6) / one full complementary pair (n = 6) |
| 6 | 11 | 12 | (a) elementary | all triples (n < 6) / one full complementary pair (n = 6) |
| 7 | 17 | 18 | computed and certified: DRAT proof checked by drat-trim; also two independent 0-1 models (HiGHS, SCIP) | `witnesses/t3_n7_construction.json` |
| 8 | 23 | 24 | computed and certified: DRAT proof checked by drat-trim; also two independent 0-1 models (HiGHS, SCIP) | `witnesses/t3_n8_construction.json` |
| 9 | 30 | 31 | computed, label (d): two independent 0-1 models and two solvers (HiGHS, SCIP); no proof certificate | `witnesses/t3_n9_construction.json` |

## 2. Upper-bound evidence, run by run

- **n = 7** (upper bound 17)
  - line A (agent-written model, HiGHS): plain maximisation: optimal; HiGHS 1.16.0; 0.1507374169304967 s; uses none; `evidence/A_ilp-max_n7_max_20261123-113928.json`
  - line A (agent-written model, HiGHS): plain maximisation: optimal; HiGHS 1.16.0; 0.14809791697189212 s; uses none; `evidence/A_ilp-max_n7_max_20261209-140913.json`
  - line B (reference model): plain maximisation: optimal; SCIP 10.0 (pyscipopt 6.3.0); 0.22 s; uses none; `evidence/B_ilp-max_n7_max_20261123-111058.json`
  - line B (reference model): exactly 18: UNSAT, DRAT verified; CaDiCaL 3.1.0; 0.26 s; uses g(6)=11; `evidence/B_sat-drat_n7_m18_20261123-111102.json`
  - line B (reference model): exactly 18: UNSAT, DRAT verified; CaDiCaL 3.1.0; 0.26 s; uses g(6)=11; `evidence/B_sat-drat_n7_m18_20261124-035241.json`
  - line B (reference model): exactly 24: UNSAT, DRAT verified; CaDiCaL 3.1.0; 0.01 s; uses g(6)=11; `evidence/B_sat-drat_n7_m24_20261124-035223.json`
- **n = 8** (upper bound 23)
  - line A (agent-written model, HiGHS): plain maximisation: optimal; HiGHS 1.16.0; 1.1271149589447305 s; uses none; `evidence/A_ilp-max_n8_max_20261123-113929.json`
  - line A (agent-written model, HiGHS): plain maximisation: optimal; HiGHS 1.16.0; 1.1038997080177069 s; uses none; `evidence/A_ilp-max_n8_max_20261209-140919.json`
  - line B (reference model): plain maximisation: optimal; SCIP 10.0 (pyscipopt 6.3.0); 3.52 s; uses none; `evidence/B_ilp-max_n8_max_20261123-111101.json`
  - line B (reference model): exactly 24: UNSAT, DRAT verified; CaDiCaL 3.1.0; 120.88 s; uses g(6)=11, g(7)=17; `evidence/B_sat-drat_n8_m24_20261124-034456.json`
- **n = 9** (upper bound 30)
  - line A (agent-written model, HiGHS): exists >= 31: infeasible; HiGHS 1.16.0; 747.2955214589601 s; uses g(6)=11, g(7)=17, g(8)=23; `evidence/A_ilp-exists_n9_m31_20261123-121626.json`
  - line A (agent-written model, HiGHS): exists >= 31: infeasible; HiGHS 1.16.0; 67.68644820805639 s; uses g(6)=11, g(7)=17, g(8)=23; `evidence/A_ilp-exists_n9_m31_20261209-141038.json`
  - line B (reference model): exists >= 31: infeasible; SCIP 10.0 (pyscipopt 6.3.0); 202.73 s; uses g(6)=11, g(7)=17, g(8)=23; `evidence/B_ilp-exists_n9_m31_20261123-120634.json`
- **n = 10** (upper bound 39)
  - line A (agent-written model, HiGHS): exists >= 40: infeasible; HiGHS 1.16.0; 729679.642614834 s; uses g(6)=11, g(7)=17, g(8)=23, g(9)=30; `evidence/A_ilp-exists_n10_m40_20261208-230828.json`

Line A is a 0-1 model written by an AI coding agent; line B is a separately written reference model (SCIP) and a SAT encoding (CaDiCaL, proofs replayed by drat-trim). Both 0-1 models must pass the same gate test (`tools/gate.py`): on 248 fixed families their verdict has to coincide with `verify.py`. An "infeasible" answer of a floating-point MIP solver is not a proof certificate.

## 3. Classification of the maximum families

- **n = 7**, 17 edges: exactly **1** isomorphism class(es); list in `classification/extremal_n7.json`; completeness: final CNF (sha256 `7615cb7bcdf55f27...`) is UNSAT, DRAT proof verified by drat-trim. |Aut| of the classes: 72.
- **n = 8**, 23 edges: exactly **1** isomorphism class(es); list in `classification/extremal_n8.json`; completeness: final CNF (sha256 `fdfda0b76db5eb55...`) is UNSAT, DRAT proof verified by drat-trim. |Aut| of the classes: 72.

## 4. Audit of the inequality 2|E| <= |shadow| + |D| (arXiv:2610.34038, Theorem 1.3)

`Z(n)` = maximum of `2|E| - |shadow| - |D|` over avoiding families on `[n]` (the empty family gives 0).

| n | line A (agent model, HiGHS) | line B (reference model, SCIP) |
|---|---|---|
| 5 | 0 | 0 |
| 6 | 0 | 0 |
| 7 | 0 | 0 |
| 8 | 0 | 0 |

Label (d): computational only. A value 0 means: no counterexample to the inequality on n points.

## 5. Best known lower bounds, n = 7..25

| n | best verified family | star+matching C(n-1,2)+floor((n-1)/3) | C(n,2) | witness |
|---|---|---|---|---|
| 7 | 17 | 17 | 21 | `witnesses/t3_n7_construction.json` |
| 8 | 23 | 23 | 28 | `witnesses/t3_n8_construction.json` |
| 9 | 30 | 30 | 36 | `witnesses/t3_n9_construction.json` |
| 10 | 39 | 39 | 45 | `witnesses/t3_n10_construction.json` |
| 11 | 48 | 48 | 55 | `witnesses/t3_n11_construction.json` |
| 12 | 58 | 58 | 66 | `witnesses/t3_n12_construction.json` |
| 13 | 70 | 70 | 78 | `witnesses/t3_n13_construction.json` |
| 14 | 82 | 82 | 91 | `witnesses/t3_n14_construction.json` |
| 15 | 95 | 95 | 105 | `witnesses/t3_n15_construction.json` |
| 16 | 110 | 110 | 120 | `witnesses/t3_n16_construction.json` |
| 17 | 125 | 125 | 136 | `witnesses/t3_n17_construction.json` |
| 18 | 141 | 141 | 153 | `witnesses/t3_n18_construction.json` |
| 19 | 159 | 159 | 171 | `witnesses/t3_n19_construction.json` |
| 20 | 180 **(beats star+matching)** | 177 | 190 | `witnesses/t3_n20_construction_180.json` |
| 21 | 210 **(beats star+matching)** | 196 | 210 | `witnesses/t3_n21_construction_210.json` |
| 22 | 217 | 217 | 231 | `witnesses/t3_n22_construction.json` |
| 23 | 238 | 238 | 253 | `witnesses/t3_n23_construction.json` |
| 24 | 264 **(beats star+matching)** | 260 | 276 | `witnesses/t3_n24_construction_264.json` |
| 25 | 300 **(beats star+matching)** | 284 | 300 | `witnesses/t3_n25_construction_300.json` |

## 6. Where does star+matching stop being optimal?

`g_3(n)` equals the star+matching value for every n in [6, 9] (section 1), and exceeds it for n = 20, 21, 24, 25 (section 5). Hence the smallest n with `g_3(n) > C(n-1,2) + floor((n-1)/3)` lies in the interval [10, 20].
