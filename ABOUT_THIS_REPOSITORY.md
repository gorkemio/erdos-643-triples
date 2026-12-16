# About this repository

This file records facts about the repository that the generated files (`README.md`, `RESULTS.md`, `CLAIMS.md`, `REPRODUCE.md`) do not state. The author's own account of the work is `WRITEUP.md`. This file was drafted by an AI assistant (Claude Code, model Claude Fable 5.2) from the records in this repository and checked against them; see `AI_DISCLOSURE.md`.

Notation: `g_3(n)` is the maximum size of a family of triples on `n` points with no two different pairs of disjoint triples having the same union. `YE(n) = C(n-1,2) + floor((n-1)/3)` is the size of the star plus matching family.

## 1. Status of n = 10

`g_3(10) <= 39` is reported by one solver only. It is not listed among the exact values in `RESULTS.md` section 1, in `CLAIMS.md` or in `data.json`, because the project's rule is that a computed value counts as exact only when two independently written models, run by two different solvers, agree.

| | |
|---|---|
| Record | `evidence/A_ilp-exists_n10_m40_20261208-230828.json` |
| Question | Is there an avoiding family on 10 points with at least 40 triples? |
| Answer | `INFEASIBLE` (line A: the model in `lineA_ilp/`, solver HiGHS 1.16.0) |
| Bounds used as constraints | `g_3(6) <= 11`, `g_3(7) <= 17`, `g_3(8) <= 23`, `g_3(9) <= 30` |
| Search | 22,708,414 branch-and-bound nodes, 6 threads |
| Code | tree hash `31bc34b8c825…`, the hash in `ledger/gate_A.json` |
| Solver log | `lineA_ilp/logs/exists_n10_m40_20261130-081307.log`, sha256 `ed21ba85664d3db59657b6480a357dd58e60c988617c62db8f0d0b7937f7c1f9` (the value stored in the record) |
| Certificate | none |

What this does and does not give:

- Together with the 39-triple family `witnesses/t3_n10_construction.json`, it gives `g_3(10) = 39` and `g_3(10) = YE(10)` at the level of one floating-point MIP solver. An infeasibility answer of such a solver is not a proof certificate.
- It rests on `g_3(9) <= 30`, which itself has no certificate (two solvers, `RESULTS.md` section 2).
- The interval for the smallest `n` with `g_3(n) > YE(n)` is `[10, 20]` on the two-solver values (`RESULTS.md` section 6) and `[11, 20]` only if the single-solver bound is accepted.
- The reference model (line B, SCIP) has not finished this case; see section 3. This file will be updated with the outcome of a line-B run, whatever it is.

Three time figures exist for the run and they measure different things:

| Figure | Source |
|---|---|
| 729,679.6 s (202.7 h) | `details.seconds` in the record, measured by the calling process |
| 744,578.2 s (206.8 h) | the `Timing` line at the end of the HiGHS log |
| 206.9 h | wall clock from start (2026-11-30 08:13:07) to end (2026-12-08 23:08:28), `ledger/LOGBOOK.md` |

To repeat the run (expect about nine days on six threads):

```
python3 run_lineA.py 10 40 --threads 6 --hours 504
```

`run_lineA.py` calls `lineA_ilp.api.solve_exists` as specified in `docs/API_A.md` and reads the four bounds above from `data.json`.

## 2. Records made with two versions of the line-A code

The line-A model was tuned once after its first records were made (`reports/A2_speedup.md`). The records of November 2026 for n = 7, 8, 9 and for the inequality audit were made with the earlier code, which is not in this repository. On 9 December 2026 the same runs were repeated with the published code; every result is identical.

| Run | November record (earlier code) | December record (published code) | Result |
|---|---|---|---|
| n = 7, maximum | `A_ilp-max_n7_max_20261123-113928` | `A_ilp-max_n7_max_20261209-140913` | 17 |
| n = 8, maximum | `A_ilp-max_n8_max_20261123-113929` | `A_ilp-max_n8_max_20261209-140919` | 23 |
| n = 9, at least 31? | `A_ilp-exists_n9_m31_20261123-121626` | `A_ilp-exists_n9_m31_20261209-141038` | infeasible |
| audit, n = 5..8 | `A_zhang_n*_audit_20261124-*` | `A_zhang_n*_audit_20261209-*` | 0 |

Code hashes: `77e424a6f2ad…` (November, extremal model), `fde62620b4fe…` (November, audit model); `31bc34b8c825…` and `877e84b7bce5…` (published code, equal to `ledger/gate_A.json` and `ledger/gate_ZA.json`). The n = 10 record was made with the published code.

## 3. Runs for n = 10 that did not finish

`ledger/LOGBOOK.md` lists every start. Before the run of section 1, the question "at least 40 triples on 10 points?" was started and stopped without an answer several times. No record exists for these runs; an unfinished run means "unknown".

- Line A (HiGHS): four runs, stopped after about 2.4 h, 1.8 h, 4.4 h and 101.8 h. Their logs are in `lineA_ilp/logs/` and end without a status line.
- Line B (SCIP): six starts between 23 and 30 November 2026, with limits from 12 h to 504 h. None wrote a result.

## 4. Other notes on the records

- **An unrelated record.** `evidence/B_sat-drat_n7_m24_20261124-035223.json` ("no avoiding family with exactly 24 triples on 7 points") is correct and certified, but it answers a question that no claim uses.
- **Signatures.** Each record carries an HMAC-SHA256 `signature`. Its key is private and is not published, so a reader cannot check the signatures. Inside the project they show that a record was written by the kit's own runner and not by an AI agent. The way to check a record is to re-run it (`REPRODUCE.md`, `run_lineA.py`).
- **DRAT proofs.** The proof files are not stored here. `python3 reproduce.py sat 7 18` and `python3 reproduce.py sat 8 24` regenerate and re-check them.
- **`PROBLEM_tr.md` section 2.** Its table of values was written before the computations and still shows "?" for n = 9 and n = 10. The same section says that the records, not that table, decide which values are exact. The file is kept unchanged because the agents worked from it.
- **`PROBLEM_tr.md` section 7.** Section 7 of `PROBLEM_tr.md` gives 27 October 2026 for v1 of arXiv:2610.34038, whereas the arXiv record shows 25 October 2026.
- **Paths in the reports.** `reports/` and `teamwork/` were written inside the original working directory. Commands such as `./py tools/gate.py --line A` and paths such as `ledger/evidence/` or `PROBLEM.md` refer to that layout: `./py` is a pinned Python interpreter, `ledger/evidence/` is `evidence/` here, and `PROBLEM.md` is `PROBLEM_tr.md`.
- **Excluded files.** Compiled libraries (`search/**/*.so`) are left out; their C sources are included.

## 5. Related public sources

Nothing in this repository depends on the sources below, and no priority is claimed over them.

- Erdős Problem a Day, working report on problem 643 (28 July 2026): `g_3(7) = 17` and `g_3(8) = 23` by two solvers, no certificate. <https://erdosproblemaday.com/report/643>
- A. Albayrak, issue 630 of `teorth/erdosproblems` (1 December 2026): `g_3(9) = 30` and `g_3(10) = 39` by a decomposition over the link graph of a vertex with SAT and CP solvers; `48 <= g_3(11) <= 53`; families for n = 20 and 21. <https://github.com/teorth/erdosproblems/issues/630>
- Y. Liu, *Extremal Uniform Hypergraphs with Distinct Unions of Disjoint Edges*, manuscript dated 27 September 2026, with a Lean formalisation by its author: Theorem II.1 is the inequality audited in `RESULTS.md` section 4, for every n; it gives `g_3(n) <= C(n,2)`. <https://github.com/icekylinx/jsp-000523-proof>
- H. Huang, J. Ma, T. Yang, *Extremal hypergraphs without generalized 4-cycles*, arXiv:2609.37744.
- L. Zhang, *Extremal 3-uniform hypergraphs without generalized 4-cycles*, arXiv:2610.34038.

The models in this repository for n = 9 and n = 10 are single 0-1 programs with no decomposition over a vertex, so their agreement with the values of issue 630 is an independent check of those values, not a first determination. The Lean formalisation of Liu's manuscript was not built or checked in this project.
