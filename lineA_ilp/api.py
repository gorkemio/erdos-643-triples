"""Public API for the Line A 0-1 ILP module (Erdos #643, t = 3).

Implements the three contract functions specified in docs/API_A.md:
    - feasible_fixed(n, edges, known_g) -> bool
    - solve_max(n, threads, time_limit_s, log_path) -> dict
    - solve_exists(n, m, known_g, threads, time_limit_s, log_path) -> dict
"""
from __future__ import annotations

import math
import os
import sys
import time
from typing import Any, Dict, List, Optional, Set

import highspy

try:
    from lineA_ilp.model import Triple, build_model, validate_known_g
except ImportError:  # pragma: no cover - fallback when loaded directly by path
    from model import Triple, build_model, validate_known_g


# Track the last thread count used by HiGHS in this process so the global thread
# scheduler can be reset before switching thread counts (see docs/API_A.md).
_LAST_THREADS: Optional[int] = None

# Track whether HiGHS's one-time C++ startup banner has already been handled in
# this process so silent runs do not pollute stdout (e.g. gate.py --json).
_HIGHS_BANNER_HANDLED: bool = False

# Tolerance used to verify integrality of extracted binary edge variables.
_INT_TOL: float = 1e-5

# Maximum allowed gap between objective and dual_bound when certifying OPTIMAL.
_OPT_GAP_TOL: float = 1e-6


def _is_verbose() -> bool:
    """Return True when KIT643_VERBOSE is set in the environment to a truthy value."""
    val = os.environ.get("KIT643_VERBOSE")
    if val is None:
        return False
    return val.strip().lower() not in ("", "0", "false", "no")


def _construct_highs(console_log: bool) -> highspy.Highs:
    """Instantiate a HiGHS solver, suppressing its one-time C++ banner when silent.

    HiGHS writes a two-line copyright banner directly to file descriptor 1 on its
    first construction in a process before Python options can be set. When console
    logging is disabled, temporarily redirect fd 1 to os.devnull so silent callers
    (including JSON CLI consumers) receive no stray stdout output.
    """
    global _HIGHS_BANNER_HANDLED

    if console_log or _HIGHS_BANNER_HANDLED:
        _HIGHS_BANNER_HANDLED = True
        return highspy.Highs()

    try:
        sys.stdout.flush()
    except Exception:
        pass

    saved_fd: Optional[int] = None
    devnull_fd: Optional[int] = None
    try:
        saved_fd = os.dup(1)
        devnull_fd = os.open(os.devnull, os.O_WRONLY)
        os.dup2(devnull_fd, 1)
        solver = highspy.Highs()
    except OSError:
        solver = highspy.Highs()
    finally:
        if saved_fd is not None:
            try:
                os.dup2(saved_fd, 1)
            finally:
                os.close(saved_fd)
        if devnull_fd is not None:
            os.close(devnull_fd)

    _HIGHS_BANNER_HANDLED = True
    return solver


def _set_option(solver: highspy.Highs, name: str, value: Any) -> None:
    """Set a HiGHS option and raise RuntimeError if HiGHS reports an error."""
    status = solver.setOptionValue(name, value)
    if status == highspy.HighsStatus.kError:
        raise RuntimeError(f"HiGHS rejected option {name}={value!r}")


def _create_solver(
    threads: int,
    time_limit_s: Optional[float],
    log_path: Optional[str],
    *,
    allow_console_log: bool = True,
) -> highspy.Highs:
    """Create and configure a HiGHS solver instance with safe thread scheduling.

    HiGHS maintains a single global thread scheduler per process. Running two solves
    with different thread counts in the same process fails unless the global scheduler
    is reset first. This helper centralizes thread configuration and resets the global
    scheduler whenever the requested thread count differs from the previous solve.

    Args:
        threads: Positive integer number of solver threads.
        time_limit_s: Optional finite positive wall-clock time limit in seconds.
        log_path: Optional file path for the HiGHS solver log.
        allow_console_log: If True, mirror log output to the console when
            KIT643_VERBOSE is set; if False, keep console output disabled.

    Returns:
        A freshly configured `highspy.Highs` instance.
    """
    global _LAST_THREADS

    if not isinstance(threads, int) or isinstance(threads, bool) or threads < 1:
        raise ValueError(f"threads must be a positive integer, got {threads!r}")
    thread_count = threads

    limit: Optional[float] = None
    if time_limit_s is not None:
        if not isinstance(time_limit_s, (int, float)) or isinstance(time_limit_s, bool):
            raise ValueError(
                f"time_limit_s must be finite and positive, got {time_limit_s!r}"
            )
        limit = float(time_limit_s)
        if limit <= 0.0 or not math.isfinite(limit):
            raise ValueError(
                f"time_limit_s must be finite and positive, got {time_limit_s!r}"
            )

    resolved_log_path: Optional[str] = None
    if log_path is not None and log_path != "":
        if not isinstance(log_path, (str, os.PathLike)):
            raise TypeError(
                f"log_path must be a string, PathLike, or None, got {type(log_path).__name__}"
            )
        resolved_log_path = os.fspath(log_path)
        if os.path.isdir(resolved_log_path):
            raise IsADirectoryError(f"log_path is a directory: {resolved_log_path!r}")
        parent = os.path.dirname(os.path.abspath(resolved_log_path))
        if parent:
            os.makedirs(parent, exist_ok=True)
        # Verify the log path is writable before handing it to HiGHS.
        with open(resolved_log_path, "a", encoding="utf-8"):
            pass

    if _LAST_THREADS != thread_count:
        highspy.Highs.resetGlobalScheduler(True)
        _LAST_THREADS = thread_count

    console_log = allow_console_log and _is_verbose()
    solver = _construct_highs(console_log)

    _set_option(solver, "log_to_console", console_log)
    if resolved_log_path is not None:
        _set_option(solver, "output_flag", True)
        _set_option(solver, "log_file", resolved_log_path)
    else:
        _set_option(solver, "output_flag", console_log)

    _set_option(solver, "threads", thread_count)
    _set_option(solver, "mip_rel_gap", 0.0)
    _set_option(solver, "mip_abs_gap", 0.0)
    if limit is not None:
        _set_option(solver, "time_limit", limit)

    return solver


def _solver_label(solver: Optional[highspy.Highs] = None) -> str:
    """Return the HiGHS version string formatted as 'HiGHS X.Y.Z'."""
    if solver is not None:
        return f"HiGHS {solver.version()}"
    return (
        f"HiGHS {highspy.HIGHS_VERSION_MAJOR}."
        f"{highspy.HIGHS_VERSION_MINOR}."
        f"{highspy.HIGHS_VERSION_PATCH}"
    )


def _parse_fixed_edges(n: int, edges: list) -> Optional[Set[Triple]]:
    """Validate and normalize an edge list into a set of sorted triples in [0, n).

    Returns None if the input is malformed (non-integer vertex, out-of-range vertex,
    wrong triple length, repeated vertex inside a triple, or duplicate triple).
    """
    if not isinstance(edges, (list, tuple)):
        return None
    parsed: Set[Triple] = set()
    for raw_edge in edges:
        if not isinstance(raw_edge, (list, tuple)) or len(raw_edge) != 3:
            return None
        verts: List[int] = []
        for v in raw_edge:
            if not isinstance(v, int) or isinstance(v, bool) or v < 0 or v >= n:
                return None
            verts.append(v)
        triple = tuple(sorted(verts))
        if len(set(triple)) != 3:
            return None
        if triple in parsed:
            return None
        parsed.add(triple)  # type: ignore[arg-type]
    return parsed


def _extract_edges(
    solver: highspy.Highs, all_edges: List[Triple]
) -> Optional[List[List[int]]]:
    """Extract the selected triples from a HiGHS primal solution.

    Verifies that every edge variable is within `_INT_TOL` of 0 or 1. Returns None
    if the primal solution is unavailable or violates integrality.
    """
    info = solver.getInfo()
    if info.primal_solution_status != highspy.SolutionStatus.kSolutionStatusFeasible:
        return None
    col_values = solver.getSolution().col_value
    num_e = len(all_edges)
    if len(col_values) < num_e:
        return None
    chosen: List[List[int]] = []
    for idx in range(num_e):
        val = float(col_values[idx])
        rounded = round(val)
        if rounded not in (0, 1) or abs(val - rounded) > _INT_TOL:
            return None
        if rounded == 1:
            chosen.append(list(all_edges[idx]))
    return chosen


def _finite_float(val: Any) -> Optional[float]:
    """Convert `val` to float if finite, otherwise return None."""
    try:
        fval = float(val)
    except (TypeError, ValueError):
        return None
    return fval if math.isfinite(fval) else None


def _node_count(info: Any) -> int:
    """Safely extract the non-negative branch-and-bound node count from HighsInfo."""
    try:
        cnt = int(info.mip_node_count)
        return cnt if cnt >= 0 else 0
    except (TypeError, ValueError, AttributeError):
        return 0


def _make_result(
    status: str,
    objective: Optional[int],
    dual_bound: Optional[float],
    edges: Optional[List[List[int]]],
    solver_name: str,
    nodes: int,
    seconds: float,
) -> Dict[str, Any]:
    """Assemble the standardized result dictionary specified in docs/API_A.md."""
    return {
        "status": status,
        "objective": objective,
        "dual_bound": dual_bound,
        "edges": edges,
        "solver": solver_name,
        "nodes": nodes,
        "seconds": float(seconds),
    }


def _write_trivial_log(log_path: Optional[str], message: str) -> None:
    """Write a short log entry when a degenerate instance (n < 3) has no variables."""
    line = message.rstrip() + "\n"
    if _is_verbose():
        sys.stdout.write(line)
        sys.stdout.flush()
    if not log_path:
        return
    resolved = os.fspath(log_path)
    parent = os.path.dirname(os.path.abspath(resolved))
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(resolved, "w", encoding="utf-8") as fh:
        fh.write(line)


def feasible_fixed(n: int, edges: list, known_g: dict) -> bool:
    """Check whether a fixed 3-uniform family is feasible in the ILP model.

    Fixes every edge variable x_e to 1 if e is in `edges` and to 0 otherwise, then
    checks feasibility under the avoidance definition constraints (PROBLEM.md section 1)
    and all applicable G_k induced-subhypergraph constraints in `known_g`.

    Args:
        n: Number of vertices.
        edges: List of triples [[a, b, c], ...] with 0 <= a < b < c < n.
        known_g: Mapping {k: bound} of integer G_k upper bounds (may be empty).

    Returns:
        True if the fixed-edge ILP model is feasible, False if infeasible or
        if the input family is malformed.

    Raises:
        TypeError: If `known_g` is not a dict/None or has non-integer keys/values.
        RuntimeError: If HiGHS returns an error or unexpected solver status.
    """
    validated_g = validate_known_g(known_g)

    if not isinstance(n, int) or isinstance(n, bool) or n < 0:
        return False

    fixed_set = _parse_fixed_edges(n, edges)
    if fixed_set is None:
        return False

    if n < 3:
        # No 3-element subsets exist when n < 3, so only the empty family is valid.
        return len(fixed_set) == 0

    solver = _create_solver(
        threads=2,
        time_limit_s=None,
        log_path=None,
        allow_console_log=False,
    )
    build_model(
        solver,
        n,
        maximize_edges=False,
        min_edges=None,
        known_g=validated_g,
        gk_min_k=3,
        gk_max_k=n,
        fixed_edges=fixed_set,
    )

    run_status = solver.run()
    if run_status == highspy.HighsStatus.kError:
        raise RuntimeError("HiGHS returned kError during feasible_fixed")

    model_status = solver.getModelStatus()
    if model_status == highspy.HighsModelStatus.kOptimal:
        return True
    if model_status == highspy.HighsModelStatus.kInfeasible:
        return False
    raise RuntimeError(
        f"Unexpected HiGHS model status in feasible_fixed: {model_status}"
    )


def solve_max(n: int, threads: int, time_limit_s: float, log_path: str) -> dict:
    """Maximize the number of edges in the plain avoiding-family ILP model.

    Solves the exact maximization problem for g_3(n) using ONLY the definition
    constraints from PROBLEM.md section 1 (no G_k bounds and no extra symmetry
    or strengthening constraints).

    Args:
        n: Number of vertices.
        threads: Number of HiGHS solver threads.
        time_limit_s: Wall-clock time limit in seconds.
        log_path: Path where HiGHS writes its solver log.

    Returns:
        Result dictionary with keys: status, objective, dual_bound, edges,
        solver, nodes, seconds.
    """
    t0 = time.perf_counter()
    default_solver = _solver_label()

    if not isinstance(n, int) or isinstance(n, bool) or n < 0:
        return _make_result(
            "ERROR", None, None, None, default_solver, 0, time.perf_counter() - t0
        )

    try:
        solver = _create_solver(
            threads=threads,
            time_limit_s=time_limit_s,
            log_path=log_path,
            allow_console_log=True,
        )
        solver_name = _solver_label(solver)

        if n < 3:
            _write_trivial_log(
                log_path,
                f"{solver_name}: n={n} < 3 has 0 triples; optimal empty family has 0 edges.",
            )
            return _make_result(
                "OPTIMAL", 0, 0.0, [], solver_name, 0, time.perf_counter() - t0
            )

        all_edges = build_model(
            solver,
            n,
            maximize_edges=True,
            min_edges=None,
            known_g=None,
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
        obj_int = len(chosen)
        if (
            abs(dual_bound - obj_int) >= _OPT_GAP_TOL
            or abs(obj_val - obj_int) >= _INT_TOL
        ):
            return _make_result("ERROR", obj_int, dual_bound, chosen, solver_name, nodes, elapsed)
        return _make_result(
            "OPTIMAL", obj_int, dual_bound, chosen, solver_name, nodes, elapsed
        )

    if model_status == highspy.HighsModelStatus.kTimeLimit:
        chosen = _extract_edges(solver, all_edges)
        obj_int = len(chosen) if chosen is not None else None
        dual_bound = _finite_float(info.mip_dual_bound)
        return _make_result(
            "TIME_LIMIT", obj_int, dual_bound, chosen, solver_name, nodes, elapsed
        )

    return _make_result("ERROR", None, None, None, solver_name, nodes, elapsed)


def solve_exists(
    n: int,
    m: int,
    known_g: dict,
    threads: int,
    time_limit_s: float,
    log_path: str,
) -> dict:
    """Decide whether an avoiding 3-uniform family on [n] with at least m edges exists.

    Builds the ILP with definition constraints (PROBLEM.md section 1), the exact
    cardinality constraint sum_e x_e == m for m >= 1 (EXACT, PROBLEM.md section 5,
    justified by Lemma 1; falls back to sum_e x_e >= m when m <= 0), and the G_k
    induced-subhypergraph constraints for integer k in `known_g` with 6 <= k <= n - 1:
        - k = 6 with known_g[6] >= 11 is omitted because it is algebraically implied
          by the LP relaxation of the definition constraints.
        - k = n - 1 (under EXACT, m >= 1) is encoded via the algebraically equivalent
          and sparser Lemma 4 vertex-degree lower bound deg(v) >= m - known_g[n - 1].
        - All remaining k in [6, n - 2] are emitted as explicit G_k rows.

    For m >= 1, minimizes the auxiliary pair-variable sum sum_p y_p with
    `mip_max_improving_sols = 1` so HiGHS stops immediately on the first feasible
    avoiding family while breaking LP dual degeneracy on y_p and enabling strong
    branching during infeasibility proofs.

    Args:
        n: Number of vertices.
        m: Minimum required number of edges.
        known_g: Mapping {k: g_3(k)} of certified integer bounds (keys are integers).
        threads: Number of HiGHS solver threads.
        time_limit_s: Wall-clock time limit in seconds.
        log_path: Path where HiGHS writes its solver log.

    Returns:
        Result dictionary with keys: status, objective, dual_bound, edges,
        solver, nodes, seconds.
    """
    t0 = time.perf_counter()
    default_solver = _solver_label()

    if (
        not isinstance(n, int)
        or isinstance(n, bool)
        or n < 0
        or not isinstance(m, int)
        or isinstance(m, bool)
    ):
        return _make_result(
            "ERROR", None, None, None, default_solver, 0, time.perf_counter() - t0
        )

    use_exact = m >= 1

    try:
        validated_g = validate_known_g(known_g)
        solver = _create_solver(
            threads=threads,
            time_limit_s=time_limit_s,
            log_path=log_path,
            allow_console_log=True,
        )
        solver_name = _solver_label(solver)

        if n < 3:
            if m <= 0:
                _write_trivial_log(
                    log_path,
                    f"{solver_name}: n={n} < 3, m={m} <= 0; empty family is feasible.",
                )
                return _make_result(
                    "FEASIBLE", 0, None, [], solver_name, 0, time.perf_counter() - t0
                )
            _write_trivial_log(
                log_path,
                f"{solver_name}: n={n} < 3 has 0 triples < m={m}; infeasible.",
            )
            return _make_result(
                "INFEASIBLE", None, None, None, solver_name, 0, time.perf_counter() - t0
            )

        if use_exact:
            # Stop immediately once any feasible avoiding family of size m is found.
            _set_option(solver, "mip_max_improving_sols", 1)

        all_edges = build_model(
            solver,
            n,
            maximize_edges=False,
            minimize_aux=use_exact,
            min_edges=m,
            exact_edges=use_exact,
            known_g=validated_g,
            gk_min_k=6,
            gk_max_k=n - 1,
            omit_redundant_g6=True,
            use_lemma4_degree_lb=use_exact,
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

    if model_status in (
        highspy.HighsModelStatus.kOptimal,
        highspy.HighsModelStatus.kSolutionLimit,
    ):
        chosen = _extract_edges(solver, all_edges)
        if chosen is None or len(chosen) < m:
            return _make_result("ERROR", None, None, None, solver_name, nodes, elapsed)
        if use_exact and len(chosen) != m:
            return _make_result("ERROR", None, None, None, solver_name, nodes, elapsed)
        return _make_result(
            "FEASIBLE", len(chosen), None, chosen, solver_name, nodes, elapsed
        )

    if model_status == highspy.HighsModelStatus.kInfeasible:
        return _make_result(
            "INFEASIBLE", None, None, None, solver_name, nodes, elapsed
        )

    if model_status == highspy.HighsModelStatus.kTimeLimit:
        return _make_result(
            "TIME_LIMIT", None, None, None, solver_name, nodes, elapsed
        )

    return _make_result("ERROR", None, None, None, solver_name, nodes, elapsed)
