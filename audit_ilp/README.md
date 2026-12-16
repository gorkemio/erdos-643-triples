# Audit 0-1 ILP Module (`audit_ilp`)

HiGHS-based (`highspy`) 0-1 integer linear programming module for the independent small-`n` audit of the inequality `2|E(H)| <= |shadow(H)| + |D(H)|` ([Z26] Theorem 1.3), implementing the contract in `docs/API_Z.md` from `PROBLEM.md` sections 1, 4, and 8.

## Files

- `audit_ilp/__init__.py`: Package initialization and public re-exports (no computation or I/O on import).
- `audit_ilp/model.py`: Audit ILP builder (`build_audit_model`, `compute_audit_stats`, `enumerate_pairs`, `validate_weight`) reusing the avoiding-family definition constraints and `G_k` rows from `lineA_ilp.model`.
- `audit_ilp/api.py`: Public contract entry points (`zhang_fixed`, `solve_zhang`) using `_create_audit_solver` (wrapping `lineA_ilp.api._create_solver` with unconditional HiGHS global thread-scheduler resets).
- `audit_ilp/NOTES.md`: Self-contained mathematical specification, optimality proof (`OPT = W(n; a, b)` including exact indicator behavior of `s_p` and `d_p`), soundness of allowed extra constraints, and solver notes.

## Public API (`audit_ilp/api.py`)

- `zhang_fixed(n: int, edges: list, w_shadow: int, w_d: int, known_g: dict) -> int | None`
  Fixes every binary edge variable `x_e` to the exact indicator of `edges` and returns the optimal audit objective `2|E| - w_shadow*|shadow| - w_d*|D|` as an `int`, or `None` if the family is not avoiding, malformed, or violates a `G_k` row of `known_g`. Runs HiGHS silently with `threads = 2` and no `SORT` constraints.
- `solve_zhang(n: int, w_shadow: int, w_d: int, known_g: dict, threads: int, time_limit_s: float, log_path: str) -> dict`
  Maximizes `2|E| - w_shadow*|shadow| - w_d*|D|` over all avoiding 3-uniform families on `[n]`, using only the definition constraints and the supplied `G_k` rows for `6 <= k <= n` (`k = n` caps total edge count). No bound derived from [Z26] is ever added.

## Solver Configuration

- Solver: HiGHS (`highspy`), configured through `_create_audit_solver` in `audit_ilp/api.py` (delegating to `_create_solver` in `lineA_ilp/api.py`).
- `threads` and `time_limit` are explicitly passed to every HiGHS instance; `highspy.Highs.resetGlobalScheduler(True)` is called unconditionally before each solve so switching thread counts across modules or direct `highspy` callers within the same process is always safe.
- `mip_rel_gap = 0.0` and `mip_abs_gap = 0.0` so integer optima are solved to zero gap.
- Solver logs are written to `log_path` (`log_file`). Console logging is disabled unless `KIT643_VERBOSE` is set to a truthy value.
- All HiGHS numerical tolerances remain at their default values.

## Verification

Run the gate tests from the workspace root:

```bash
./py tools/gate.py --line ZA
./py tools/gate.py --line A
```
