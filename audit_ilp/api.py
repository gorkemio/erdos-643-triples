"""Public API for the Erdos #643 (t = 3) inequality audit module.

Implements the two contract functions specified in docs/API_Z.md:
    - zhang_fixed(n, edges, w_shadow, w_d, known_g) -> int | None
    - solve_zhang(n, w_shadow, w_d, known_g, threads, time_limit_s, log_path) -> dict
"""
from __future__ import annotations

import os
import sys
import time
from typing import Optional

import highspy

try:
    from lineA_ilp.api import (
        _INT_TOL,
        _OPT_GAP_TOL,
        _create_solver,
        _extract_edges,
        _finite_float,
        _make_result,
        _node_count,
        _parse_fixed_edges,
        _solver_label,
        _write_trivial_log,
    )
    from lineA_ilp.model import validate_known_g
except ImportError:  # pragma: no cover - fallback when loaded directly by path
    _WS_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if _WS_ROOT not in sys.path:
        sys.path.insert(0, _WS_ROOT)
    from lineA_ilp.api import (
        _INT_TOL,
        _OPT_GAP_TOL,
        _create_solver,
        _extract_edges,
        _finite_float,
        _make_result,
        _node_count,
        _parse_fixed_edges,
        _solver_label,
        _write_trivial_log,
    )
    from lineA_ilp.model import validate_known_g

try:
    from audit_ilp.model import build_audit_model, compute_audit_stats, validate_weight
except ImportError:  # pragma: no cover - fallback when loaded directly by path
    from model import build_audit_model, compute_audit_stats, validate_weight


def _create_audit_solver(
    threads: int,
    time_limit_s: Optional[float],
    log_path: Optional[str],
    *,
    allow_console_log: bool = True,
) -> highspy.Highs:
    """Create a configured HiGHS solver and safely reset its global thread scheduler.

    Delegates argument validation, banner suppression, log setup, and gap options to
    `lineA_ilp.api._create_solver`, then unconditionally resets HiGHS's process-wide
    thread scheduler via `Highs.resetGlobalScheduler(True)`. This guarantees safe
    execution even if another module instance (such as `lineA_ilp/api.py` loaded via
    `importlib.util.spec_from_file_location`) or a direct `highspy` call changed the
    process-wide thread count outside `lineA_ilp.api`'s module-local state.
    """
    solver = _create_solver(
        threads=threads,
        time_limit_s=time_limit_s,
        log_path=log_path,
        allow_console_log=allow_console_log,
    )
    highspy.Highs.resetGlobalScheduler(True)
    return solver


def zhang_fixed(n: int, edges: list, w_shadow: int, w_d: int, known_g: dict) -> Optional[int]:
    """Fix the edge variables to EXACTLY the family `edges` and return the optimal value of the
    audit model as an int, or None if the fixed model is infeasible (the family is not
    avoiding, or it violates a G_k row of known_g).
    For an avoiding family the value must equal 2|E| - w_shadow*|shadow| - w_d*|D|."""
    validated_w_shadow = validate_weight(w_shadow, "w_shadow")
    validated_w_d = validate_weight(w_d, "w_d")
    validated_g = validate_known_g(known_g)

    if not isinstance(n, int) or isinstance(n, bool) or n < 0:
        return None

    fixed_set = _parse_fixed_edges(n, edges)
    if fixed_set is None:
        return None

    if n < 3:
        # No 3-element subsets exist when n < 3; only the empty family is valid, with value 0.
        return 0 if len(fixed_set) == 0 else None

    solver = _create_audit_solver(
        threads=2,
        time_limit_s=None,
        log_path=None,
        allow_console_log=False,
    )
    build_audit_model(
        solver,
        n,
        validated_w_shadow,
        validated_w_d,
        known_g=validated_g,
        gk_min_k=3,
        gk_max_k=n,
        fixed_edges=fixed_set,
    )

    run_status = solver.run()
    if run_status == highspy.HighsStatus.kError:
        raise RuntimeError("HiGHS returned kError during zhang_fixed")

    model_status = solver.getModelStatus()
    if model_status == highspy.HighsModelStatus.kInfeasible:
        return None
    if model_status != highspy.HighsModelStatus.kOptimal:
        raise RuntimeError(
            f"Unexpected HiGHS model status in zhang_fixed: {model_status}"
        )

    info = solver.getInfo()
    obj_val = _finite_float(info.objective_function_value)
    if obj_val is None:
        raise RuntimeError("HiGHS returned a non-finite objective in zhang_fixed")

    obj_int = int(round(obj_val))
    if abs(obj_val - obj_int) > _INT_TOL:
        raise RuntimeError(
            f"HiGHS returned a non-integer objective {obj_val!r} in zhang_fixed"
        )

    dual_bound = _finite_float(info.mip_dual_bound)
    if dual_bound is not None and abs(dual_bound - obj_int) >= _OPT_GAP_TOL:
        raise RuntimeError(
            f"HiGHS dual bound {dual_bound!r} disagrees with objective {obj_int} in zhang_fixed"
        )

    return obj_int


def solve_zhang(
    n: int,
    w_shadow: int,
    w_d: int,
    known_g: dict,
    threads: int,
    time_limit_s: float,
    log_path: str,
) -> dict:
    """Maximise 2|E| - w_shadow*|shadow| - w_d*|D| over all avoiding families on [n].
    known_g: certified values g(k) that may be used as G_k rows for 6 <= k <= n
    (k = n is the cap on the total number of edges). The weights are non-negative integers."""
    t0 = time.perf_counter()
    default_solver = _solver_label()

    if not isinstance(n, int) or isinstance(n, bool) or n < 0:
        return _make_result(
            "ERROR", None, None, None, default_solver, 0, time.perf_counter() - t0
        )

    try:
        validated_w_shadow = validate_weight(w_shadow, "w_shadow")
        validated_w_d = validate_weight(w_d, "w_d")
        validated_g = validate_known_g(known_g)

        solver = _create_audit_solver(
            threads=threads,
            time_limit_s=time_limit_s,
            log_path=log_path,
            allow_console_log=True,
        )
        solver_name = _solver_label(solver)

        if n < 3:
            _write_trivial_log(
                log_path,
                f"{solver_name}: n={n} < 3 has 0 triples; optimal empty family has audit value 0.",
            )
            return _make_result(
                "OPTIMAL", 0, 0.0, [], solver_name, 0, time.perf_counter() - t0
            )

        all_edges = build_audit_model(
            solver,
            n,
            validated_w_shadow,
            validated_w_d,
            known_g=validated_g,
            gk_min_k=6,
            gk_max_k=n,
            fixed_edges=None,
        )

        run_status = solver.run()
    except Exception:
        return _make_result(
            "ERROR", None, None, None, default_solver, 0, time.perf_counter() - t0
        )

    elapsed = time.perf_counter() - t0
    info = solver.getInfo()
    nodes = _node_count(info)
    model_status = solver.getModelStatus()

    if run_status == highspy.HighsStatus.kError:
        return _make_result("ERROR", None, None, None, solver_name, nodes, elapsed)

    if model_status == highspy.HighsModelStatus.kOptimal:
        chosen = _extract_edges(solver, all_edges)
        dual_bound = _finite_float(info.mip_dual_bound)
        obj_val = _finite_float(info.objective_function_value)
        if chosen is None or dual_bound is None or obj_val is None:
            return _make_result("ERROR", None, dual_bound, None, solver_name, nodes, elapsed)
        e_cnt, s_cnt, d_cnt = compute_audit_stats(chosen)
        obj_int = 2 * e_cnt - validated_w_shadow * s_cnt - validated_w_d * d_cnt
        if (
            abs(dual_bound - obj_int) >= _OPT_GAP_TOL
            or abs(obj_val - obj_int) >= _INT_TOL
        ):
            return _make_result(
                "ERROR", obj_int, dual_bound, chosen, solver_name, nodes, elapsed
            )
        return _make_result(
            "OPTIMAL", obj_int, dual_bound, chosen, solver_name, nodes, elapsed
        )

    if model_status == highspy.HighsModelStatus.kTimeLimit:
        chosen = _extract_edges(solver, all_edges)
        if chosen is not None:
            e_cnt, s_cnt, d_cnt = compute_audit_stats(chosen)
            obj_int: Optional[int] = (
                2 * e_cnt - validated_w_shadow * s_cnt - validated_w_d * d_cnt
            )
        else:
            obj_int = None
        dual_bound = _finite_float(info.mip_dual_bound)
        return _make_result(
            "TIME_LIMIT", obj_int, dual_bound, chosen, solver_name, nodes, elapsed
        )

    return _make_result("ERROR", None, None, None, solver_name, nodes, elapsed)
