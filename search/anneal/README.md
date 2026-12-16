# Erdos #643 (t = 3) Local Search & Metaheuristic Suite (`search/anneal/`)

Heuristic search suite for 3-uniform avoiding hypergraphs on `[n]` (`n = 10..19`)
targeting families with `|F| > YE(n) = C(n-1, 2) + floor((n-1)/3)` and non-isomorphic
families with `|F| = YE(n)` (`max_deg < C(n-1, 2)` by `PROBLEM.md` Lemma 6).

All search results are heuristic lower bounds only and never prove optimality or
non-existence.

## Architecture & Files

- `engine.c` / `libengine.so`: Compiled C engine (`clang -O3 -shared -fPIC`) using
  flat L2-resident bitmask union counters `cnt[1 << n]` (at most 512 KB for `n <= 19`)
  for `O(|F|)` incremental violation updates and `O(n_viol * 10)` exact violating-edge
  extraction. Implements four distinct algorithms:
  1. `run_tabu_breakout`: Fixed-size conflict-directed Tabu Search with dynamic
     6-set Breakout (PAWS) weighting, aspiration, linear/quadratic violation modes,
     degree caps, and `k`-swap kicks.
  2. `run_fixed_sa`: Fixed-size focused Simulated Annealing with periodic reheating
     (up to ~3.5M steps/s on a single core).
  3. `run_ruin_recreate`: Variable-size strictly-avoiding Iterated Local Search
     (`V = 0` invariant) with 1-for-1 plateau walks, 1-for-2 ejection improvements,
     5 randomized greedy recreate heuristics (uniform, codegree-2 block-forming,
     min-disjoint, min-max-degree, hybrid), and 4 structured ruin operators
     (random deletion, star-busting + 5-block injection, block injection,
     vertex-neighborhood deletion).
  4. `run_var_sa`: Variable-size soft-penalty Simulated Annealing with strategic
     oscillation of violation penalty `lambda` and opportunistic greedy conflict
     repair (up to ~5M steps/s).
- `driver.py`: Python `ctypes` wrapper, self-test/benchmark, seed generators
  (`empty`, `star_gentle`, `star_perturbed`, `two_star`, punctured `PG(2,4)` /
  `AG(2,5)`, external teammate seed discovery), 2-worker execution, and automatic
  `tools/verify.py` verification.
- `ladder.py`: Graduated edge-by-edge ladder climbing (`m -> m+1 -> ...`) across
  regular, intermediate, and unrestricted non-star degree regimes.
- `deep_probe.py`: Deep multi-regime probes on `n = 10..14` and 5-line-breaking
  perturbations on `n = 17..19` (deliberately deleting 1..3 complete 5-blocks from
  punctured `PG(2,4)` before re-optimizing).
- `run_teammate_seeds.py`: Targeted ladder climbs from verified seeds shared by
  `@symmetric`, `@extend`, and `@designs`.
- `results/`: Checkpointed JSON logs for all 5 phases (`216` jobs, `3,350.4` CPU
  job-seconds, `586M+` logged incremental moves plus ladder-climb sub-runs).
- `candidates/`: `73` verified candidate JSON families (all passing
  `./py tools/verify.py` with `[ OK ]`).

## Summary of Results (`n = 10..19`)

No avoiding family with `|F| > YE(n)` was found. Verified non-isomorphic `YE(n)`
families (`max_deg = C(n-1, 2) - 1`) were found for all `n = 0 (mod 3)`:
`witnesses/t3_n12_agent_58.json` (first submitted here and confirmed by `@verifier`),
plus independent rediscoveries at `n = 9, 15, 18` kept in `candidates/`.

| n  | YE(n) | Best non-star verified | Best low-deg verified (max_deg) | Min V at YE(n)+1 | Min V at non-star YE(n) | Design ridge wall (`m0 -> m0+1`) |
|----|-------|------------------------|---------------------------------|------------------|-------------------------|----------------------------------|
| 10 | 39    | 38                     | 32 (20 / 36)                    | 5                | 2                       | -                                |
| 11 | 48    | 47                     | 40 (12 / 45)                    | 4                | 1                       | -                                |
| 12 | 58    | 58 (witness)           | 49 (13 / 55)                    | 3                | 0                       | -                                |
| 13 | 70    | 69                     | 54 (16 / 66)                    | 5                | 2                       | -                                |
| 14 | 82    | 81                     | 65 (17 / 78)                    | 4                | 1                       | -                                |
| 15 | 95    | 95 (candidates)        | 79 (16 / 91)                    | 3                | 0                       | 79 -> 80: V >= 2                 |
| 16 | 110   | 109                    | 90 (17 / 105)                   | 5                | 2                       | 90 -> 91: V >= 3                 |
| 17 | 125   | 124                    | 108 (20 / 120)                  | 4                | 1                       | 108 -> 109: V >= 6               |
| 18 | 141   | 141 (candidates)       | 129 (22 / 136)                  | 3                | 0                       | 129 -> 130: V >= 9               |
| 19 | 159   | 158                    | 153 (25 / 153)                  | 5                | 2                       | 153 -> 154: V >= 15              |

## Key Structural Walls Observed

1. **Period-3 near-star barrier**: With the Lemma 6 degree cap
   `max_deg <= C(n-1, 2) - 1`, minimum violations at `m = YE(n)` follow an exact
   period-3 pattern `(2, 1, 0)` for `n = (1, 2, 0) mod 3`, matching the number of
   unmatched leftover vertices `(0, 1, 2)` outside the star-matching on `[n-1]`:
   adding one non-star triple hits `(3, 2, 1)` matching triples, and deleting one
   star edge resolves one conflict. Similarly `min_V(YE(n)+1) = (5, 4, 3)`.
   Tightening the cap to `C(n-1, 2) - 2` at `n = 12, m = 58` stalled at `V = 2`
   (best avoiding `57`).
2. **Rigid punctured-PG(2,4) basin (`n = 15..19`)**: At `n = 19`, ladder climbing
   from `@designs`'s `137`-edge seed self-assembled `12` complete 5-blocks to reach
   `153` (`[25^3, 24^16]`), matching `PG(2,4) - 2pts`, where adding a 154th edge
   stalled at `V = 15`. Deliberately deleting 1..3 complete 5-lines (10..30 edges)
   and running up to 57M SA/Tabu/ILS moves repeatedly reconstructed `153` without
   breaking the `V = 15` barrier at `154`.

## Reproducing

```sh
clang -O3 -Wall -Wextra -shared -fPIC search/anneal/engine.c -o search/anneal/libengine.so -lm
./py search/anneal/driver.py --selftest
./py search/anneal/driver.py --ns 10,11,12,13,14 --phase phase1_small --time 6 --workers 2
./py search/anneal/driver.py --ns 15,16,17,18,19 --phase phase1_large --time 8 --workers 2
./py search/anneal/ladder.py --ns 19,18,17,16,15 --phase phase2_ladder_large --rung-time 8 --max-total 50 --workers 2
./py search/anneal/deep_probe.py --workers 2 --phase phase3_deep
./py search/anneal/run_teammate_seeds.py
```
