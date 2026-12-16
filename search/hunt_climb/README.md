# Erdos #643 (t = 3) Local Search / SA / Tabu / ILS Counterexample Hunt (`search/hunt_climb/`)

Heuristic search suite targeting `V(H) = 2|E(H)| - |shadow(H)| - |D(H)|` over
avoiding 3-uniform hypergraphs `H` on `[n]` for `n = 8..14`, auditing `[Z26]`
Theorem 1.3 (`2|E(H)| <= |shadow(H)| + |D(H)|`, `PROBLEM.md` sections 1, 7, 8).

All heuristic search results provide lower bounds only and never prove `Z(n) = 0`.

## Architecture

- `z_engine.c` / `libzengine.so`: Compiled C engine (`clang -O3 -Wall -Wextra -shared -fPIC`)
  with exact incremental state maintenance:
  - Avoidance violations: flat L1-resident `u_cnt[1 << n]` tracking disjoint-pair union counts,
    giving `O(|E|)` exact `delta_viol_add` / `delta_viol_del`.
  - Shadow `|shadow(H)|`: pair codegree array giving `O(1)` exact `delta_shadow`.
  - `|D(H)|`: per-pair link bitmasks `link_mask[p]` plus vertex bitmasks `d_adj[x]` (`d_cnt > 0`)
    and `d_one[x]` (`d_cnt == 1`), giving `O(1)` exact `delta_D` via three popcounts.
  - Algorithms implemented:
    1. `run_penalty_sa`: Penalty-guided Simulated Annealing with cyclic reheating,
       strategic oscillation of avoidance penalty `lambda`, single-edge toggles,
       1-for-1 swaps, 1-for-2 / 2-for-1 swaps, `K_5`-block & vertex-link moves,
       optional perturbed-weight `(w_shadow, w_D)` exploration + exact `(1,1)` strict
       polish, optional anti-`K_5` pressure, and opportunistic greedy conflict repair
       (~1.9M steps/s at `n = 14`).
    2. `run_tabu`: Full-neighborhood Tabu Search scanning all `C(n,3)` single-edge moves
       every step with adaptive penalty, aspiration, and structural diversification kicks
       (~46.5k full-neighborhood steps/s at `n = 14`).
    3. `run_strict_ils`: Strictly-avoiding Iterated Local Search (1-add/del, full 1-for-1
       swaps, targeted 1-for-2 and 2-for-1 swaps, `K_5`-block / vertex-link /
       penalty-excursion-and-repair kicks, and plateau walks for `V = 0` harvesting).
    4. `run_min_viol_vpos`: Direct `V(H) >= 1` violation-minimization SA that heavily
       penalizes dropping below `V = 1` and minimizes `viol(H)` from low-violation
       infeasible `V > 0` seeds (overlapping `K_5`, `H(3)`, `H(4)`, `K_6`, dense random).
- `iso.py`: Exact backtracking hypergraph isomorphism checker (1-WL color refinement +
  backtracking) and structural analyzer decomposing `K_5` and `H(k) = C(A,2) x B` blocks.
- `climb_driver.py`: Self-test (`--selftest` verifying 250k random incremental deltas and
  100% agreement against `tools/verify.py --stats`), 5 diverse seed families (`empty`/
  `random_small`, `full_star`, `star_matching`, `K_5` blocks, `random avoiding`), and
  Phase 1 multi-regime campaign (504 jobs).
- `deep_hunt.py`: Phase 2 deep hunt (284 jobs: `V >= 1` violation minimization,
  high-density sweeps above max `V = 0` edge counts, deep `V = 0` harvesting, unified
  deduplication into `results/final/`).
- `probe_blockfree.py`: Phase 3 block-free (`K_5`-free and `H(3)`-free) probe (49 jobs)
  plus full batch verification via `./py tools/verify.py --stats` and pairwise
  non-isomorphism verification of all 131 discovered `V = 0` classes.

## Summary of Results (`n = 8..14`)

- **Total effort**: 837 jobs (2 workers max), `548.3M` penalty/perturbed SA steps,
  `200.0M` targeted `V >= 1` min-violation SA steps, `6.79M` full-neighborhood Tabu steps,
  `20,580` strict ILS outer iterations; `144.7s` total wall clock (`70.9s + 65.7s + 8.1s`).
- **Counterexamples (`V > 0`)**: **None found** across `n = 8..14`.
  Direct `V >= 1` violation minimization hit a uniform barrier of `min_viol(V >= 1) = 3`
  (at `V = 1`) for every `n = 8..14`.
- **Equality cases (`V = 0`, non-empty)**: **131 distinct isomorphism classes** discovered
  and verified (`3, 4, 8, 15, 17, 32, 52` for `n = 8..14`). Every single class (`131/131`)
  decomposes into an edge-disjoint union of three atomic `V = 0` building blocks:
  - `K_5`: 5 vertices, `|E| = 10, |shadow| = 10, |D| = 10, V = 0`.
  - `H(3) = C(A,2) x B` (`|A|=3, |B|=3`): 6 vertices, `|E| = 9, |shadow| = 12, |D| = 6, V = 0`.
  - `H(4) = C(A,2) x B` (`|A|=3, |B|=4`): 7 vertices, `|E| = 12, |shadow| = 15, |D| = 9, V = 0`.
  These blocks combine not only via Lemma 5 (`|B_i cap B_j| <= 1`), but also via
  2-vertex-overlapping gluings between `H(k)` blocks where one shared vertex lies in
  `A_1 cap B_2` and the other in `B_1 cap B_2` (disjoint shadows, disjoint `D`-sets,
  and avoiding because `A_1` is absent).
- **Block-free families (no `K_5` and no `H(3)`)**: Best observed `V = -1` (e.g., `H(2)` with
  `|E|=6, |shadow|=9, |D|=4`).

All 159 saved JSON files under `search/hunt_climb/results/final/` pass
`./py tools/verify.py --stats` with `[ OK ]`. See `results/final_summary.json` for the
complete machine-readable index.

## Reproducing

```sh
clang -O3 -Wall -Wextra -shared -fPIC search/hunt_climb/z_engine.c -o search/hunt_climb/libzengine.so -lm
./py search/hunt_climb/climb_driver.py --selftest
./py search/hunt_climb/climb_driver.py --ns 8,9,10,11,12,13,14 --workers 2 --scale 1.0 --phase phase1_main
./py search/hunt_climb/deep_hunt.py
./py search/hunt_climb/probe_blockfree.py
```
