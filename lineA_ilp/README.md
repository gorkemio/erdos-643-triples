# Line A 0-1 ILP Module (`lineA_ilp`)

HiGHS-based (`highspy`) 0-1 integer linear programming module for Erdos #643 (`t = 3`), implementing the contract in `docs/API_A.md` directly from the definition and allowed strengthenings in `PROBLEM.md` sections 1, 4, and 5.

## Files

- `lineA_ilp/__init__.py`: Package initialization and public re-exports (no computation or I/O on import).
- `lineA_ilp/model.py`: Pure ILP construction (`enumerate_triples`, `enumerate_six_partitions`, `validate_known_g`, `build_model`) using HiGHS sparse column/row APIs.
- `lineA_ilp/api.py`: Public contract entry points (`feasible_fixed`, `solve_max`, `solve_exists`) and centralized HiGHS solver/thread-scheduler setup.
- `lineA_ilp/NOTES.md`: Self-contained mathematical specification, correctness proofs, and solver configuration notes.

## Public API (`lineA_ilp/api.py`)

- `feasible_fixed(n: int, edges: list, known_g: dict) -> bool`
  Fixes every binary edge variable `x_e` to the exact indicator of `edges` and checks feasibility under the definition constraints and all applicable `G_k` bounds in `known_g`. Runs HiGHS silently with `threads = 2`.
- `solve_max(n: int, threads: int, time_limit_s: float, log_path: str) -> dict`
  Maximizes the number of edges in the plain model (definition constraints only; no `G_k` or extra constraints).
- `solve_exists(n: int, m: int, known_g: dict, threads: int, time_limit_s: float, log_path: str) -> dict`
  Checks whether an avoiding family on `[n]` with at least `m` edges exists. For `m >= 1`, uses the `EXACT` cardinality equality `sum_e x_e = m` (`PROBLEM.md` section 5, Lemma 1), encodes `G_{n-1}` via the algebraically equivalent sparser Lemma 4 vertex-degree lower bound `deg(v) >= m - known_g[n - 1]`, omits LP-redundant `G_6` rows when `known_g[6] >= 11`, retains explicit `G_k` rows for all other `6 <= k <= n - 2`, and minimizes `sum_p y_p` with `mip_max_improving_sols = 1` (terminating immediately on the first verified feasible family while breaking LP dual degeneracy on `y_p` and enabling strong branching). For `m <= 0`, falls back to `sum_e x_e >= m` with a zero objective.

## Solver Configuration

- Solver: HiGHS (`highspy`), configured through `_create_solver` in `lineA_ilp/api.py`.
- `threads` and `time_limit` are passed directly to HiGHS on every instance; `highspy.Highs.resetGlobalScheduler(True)` is called automatically before changing thread counts within the same process.
- `mip_rel_gap = 0.0` and `mip_abs_gap = 0.0` so integer optima are solved to zero gap.
- Solver logs are written to `log_path` (`log_file`). Console logging is disabled unless the `KIT643_VERBOSE` environment variable is set to a truthy value.
- All numerical feasibility and integrality tolerances remain at HiGHS defaults.

## Verification

Run the gate test from the workspace root:

```bash
./py tools/gate.py --line A
```
