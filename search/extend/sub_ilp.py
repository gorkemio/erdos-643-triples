"""Exact sparse Sub-ILP solver for vertex extension and Large Neighborhood Search (LNS).

Given a current avoiding family F_cur on [n], a fixed subset Fixed1 <= F_cur, and a
candidate set Free disjoint from Fixed1 (all other triples implicitly fixed to 0),
this module constructs the EXACT avoiding-family sub-ILP over Free using HiGHS:
  - Prunes any free triple that conflicts with an existing Fixed1-Fixed1 6-set union.
  - Emits direct pairwise cuts x_a + x_b <= 1 for Free-Free pairs on Fixed1-Fixed1 unions.
  - Emits direct clique cuts sum x_e <= 1 on 6-sets with only Half-Fixed partitions.
  - Creates continuous auxiliary pair variables y_p in [0, 1] ONLY on 6-sets with at
    least one Both-Free partition and total potential partitions >= 2.

This keeps the sub-ILP compact enough to solve exactly in milliseconds to seconds
even for n = 15..19.
"""
from __future__ import annotations

import time
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import highspy
import numpy as np

from search.extend.common import (
    Triple,
    check_avoiding_fast,
    create_highs,
    normalize_edges,
)


def _triple_mask(t: Triple) -> int:
    return (1 << t[0]) | (1 << t[1]) | (1 << t[2])


def solve_sub_ilp(
    n: int,
    fixed1_edges: Sequence[Triple],
    free_edges: Sequence[Triple],
    *,
    cur_in_free: Optional[Set[Triple]] = None,
    max_drops: Optional[int] = None,
    max_deg: Optional[int] = None,
    vertex_max_deg: Optional[Dict[int, int]] = None,
    min_total_edges: Optional[int] = None,
    weights: Optional[Dict[Triple, float]] = None,
    threads: int = 2,
    time_limit_s: float = 20.0,
) -> Dict[str, object]:
    """Solve the exact avoiding-family sub-ILP over `free_edges` given `fixed1_edges`.

    Args:
        n: Number of vertices.
        fixed1_edges: Avoiding set of triples fixed to 1.
        free_edges: Disjoint list of candidate triples with binary variables x_e in {0, 1}.
        cur_in_free: Optional subset of `free_edges` that belong to the current family
            (used for `max_drops` constraint).
        max_drops: Optional maximum number of triples in `cur_in_free` allowed to be dropped.
        max_deg: Optional global upper bound on vertex degree in Fixed1 U chosen(Free).
        vertex_max_deg: Optional per-vertex upper bound {v: bound}.
        min_total_edges: Optional lower bound on |Fixed1| + sum x_e.
        weights: Optional objective coefficients per free triple (default 1.0).
        threads: Number of HiGHS threads (max 2).
        time_limit_s: HiGHS wall-clock time limit in seconds.

    Returns:
        Dictionary with status, edges (full family Fixed1 U chosen), num_edges,
        num_active_free, num_y, num_rows, seconds, nodes, dual_bound.
    """
    t0 = time.perf_counter()

    f1_list: List[Triple] = sorted(set(fixed1_edges))
    f1_set: Set[Triple] = set(f1_list)
    free_list: List[Triple] = sorted(set(free_edges) - f1_set)

    # Verify Fixed1 vertex degrees against any degree cap.
    fixed_deg = [0] * n
    for a, b, c in f1_list:
        fixed_deg[a] += 1
        fixed_deg[b] += 1
        fixed_deg[c] += 1

    # Compute per-vertex upper bounds.
    v_ub: List[Optional[int]] = [max_deg] * n
    if vertex_max_deg:
        for v, cap in vertex_max_deg.items():
            if v_ub[v] is None or cap < v_ub[v]:
                v_ub[v] = cap
    for v in range(n):
        if v_ub[v] is not None and fixed_deg[v] > v_ub[v]:
            return {
                "status": "INFEASIBLE",
                "edges": None,
                "num_edges": None,
                "num_active_free": 0,
                "num_y": 0,
                "num_rows": 0,
                "seconds": round(time.perf_counter() - t0, 4),
                "nodes": 0,
                "dual_bound": None,
            }

    f1_masks = [_triple_mask(t) for t in f1_list]
    num_f1 = len(f1_masks)

    # Step 1: All 6-set masks already having a Fixed1-Fixed1 disjoint pair.
    always_on: Set[int] = set()
    for i in range(num_f1):
        mi = f1_masks[i]
        for j in range(i + 1, num_f1):
            mj = f1_masks[j]
            if (mi & mj) == 0:
                always_on.add(mi | mj)

    # Step 2: Check Fixed1-Free disjoint pairs; prune free triples conflicting with always_on.
    pruned = [False] * len(free_list)
    half_fixed_raw: Dict[int, List[int]] = {}
    free_masks = [_triple_mask(t) for t in free_list]

    for idx, me in enumerate(free_masks):
        # Also prune if any vertex in triple is already at its degree cap.
        a, b, c = free_list[idx]
        if (
            (v_ub[a] is not None and fixed_deg[a] >= v_ub[a])
            or (v_ub[b] is not None and fixed_deg[b] >= v_ub[b])
            or (v_ub[c] is not None and fixed_deg[c] >= v_ub[c])
        ):
            pruned[idx] = True
            continue

        dead = False
        pairs_u: List[int] = []
        for mf in f1_masks:
            if (me & mf) == 0:
                u = me | mf
                if u in always_on:
                    dead = True
                    break
                pairs_u.append(u)
        if dead:
            pruned[idx] = True
        else:
            for u in pairs_u:
                half_fixed_raw.setdefault(u, []).append(idx)

    # Step 3: Compact active free variables.
    orig_to_col: Dict[int, int] = {}
    active_free: List[Triple] = []
    active_masks: List[int] = []
    for idx, t in enumerate(free_list):
        if not pruned[idx]:
            orig_to_col[idx] = len(active_free)
            active_free.append(t)
            active_masks.append(free_masks[idx])

    num_x = len(active_free)
    if num_x == 0:
        ok_min = min_total_edges is None or num_f1 >= min_total_edges
        if not ok_min:
            return {
                "status": "INFEASIBLE",
                "edges": None,
                "num_edges": None,
                "num_active_free": 0,
                "num_y": 0,
                "num_rows": 0,
                "seconds": round(time.perf_counter() - t0, 4),
                "nodes": 0,
                "dual_bound": None,
            }
        edges_out = [list(t) for t in f1_list]
        return {
            "status": "OPTIMAL",
            "edges": edges_out,
            "num_edges": len(edges_out),
            "num_active_free": 0,
            "num_y": 0,
            "num_rows": 0,
            "seconds": round(time.perf_counter() - t0, 4),
            "nodes": 0,
            "dual_bound": float(len(edges_out)),
        }

    # Remap half_fixed to compacted column indices.
    half_fixed: Dict[int, List[int]] = {}
    for u, idxs in half_fixed_raw.items():
        cols = [orig_to_col[i] for i in idxs if i in orig_to_col]
        if cols:
            half_fixed[u] = cols

    # Step 4: Scan active Free-Free disjoint pairs.
    pairwise_forbid: List[Tuple[int, int]] = []
    both_free: Dict[int, List[Tuple[int, int]]] = {}
    for i in range(num_x):
        mi = active_masks[i]
        for j in range(i + 1, num_x):
            mj = active_masks[j]
            if (mi & mj) == 0:
                u = mi | mj
                if u in always_on:
                    pairwise_forbid.append((i, j))
                else:
                    both_free.setdefault(u, []).append((i, j))

    # Step 5: Assemble rows and auxiliary y variables.
    y_pairs: List[Tuple[int, int]] = []
    six_constraints: List[Tuple[List[int], List[int]]] = []  # (hf_cols, y_local_indices)

    all_u = set(half_fixed.keys()) | set(both_free.keys())
    for u in all_u:
        hf = half_fixed.get(u, [])
        bf = both_free.get(u, [])
        if len(hf) + len(bf) <= 1:
            continue
        if not bf:
            six_constraints.append((hf, []))
        else:
            y_ids: List[int] = []
            for pair in bf:
                y_ids.append(len(y_pairs))
                y_pairs.append(pair)
            six_constraints.append((hf, y_ids))

    num_y = len(y_pairs)
    num_cols = num_x + num_y

    solver = create_highs(threads=threads, time_limit_s=time_limit_s, log_to_console=False)
    inf = highspy.kHighsInf

    costs = np.zeros(num_cols, dtype=np.float64)
    if weights is None:
        costs[:num_x] = 1.0
    else:
        for c, t in enumerate(active_free):
            costs[c] = float(weights.get(t, 1.0))

    col_lb = np.zeros(num_cols, dtype=np.float64)
    col_ub = np.ones(num_cols, dtype=np.float64)
    empty_i32 = np.empty(0, dtype=np.int32)
    empty_f64 = np.empty(0, dtype=np.float64)

    solver.addCols(num_cols, costs, col_lb, col_ub, 0, empty_i32, empty_i32, empty_f64)
    solver.changeObjectiveSense(highspy.ObjSense.kMaximize)

    integrality = [highspy.HighsVarType.kInteger] * num_x + [
        highspy.HighsVarType.kContinuous
    ] * num_y
    solver.changeColsIntegrality(num_cols, np.arange(num_cols, dtype=np.int32), integrality)

    row_lb: List[float] = []
    row_ub: List[float] = []
    row_starts: List[int] = []
    row_idx: List[int] = []
    row_val: List[float] = []

    def add_row(lb: float, ub: float, terms: Iterable[Tuple[int, float]]) -> None:
        row_starts.append(len(row_idx))
        row_lb.append(lb)
        row_ub.append(ub)
        for col, val in terms:
            row_idx.append(col)
            row_val.append(val)

    # Pairwise exclusions on always_on 6-sets: x_a + x_b <= 1.
    for a, b in pairwise_forbid:
        add_row(-inf, 1.0, ((a, 1.0), (b, 1.0)))

    # Linking constraints for auxiliary y variables: x_a + x_b - y_p <= 1.
    for y_local, (a, b) in enumerate(y_pairs):
        y_col = num_x + y_local
        add_row(-inf, 1.0, ((a, 1.0), (b, 1.0), (y_col, -1.0)))

    # Local 6-set avoidance constraints: sum_{c in hf} x_c + sum_{y in y_ids} y <= 1.
    for hf, y_ids in six_constraints:
        terms = [(c, 1.0) for c in hf] + [(num_x + y_l, 1.0) for y_l in y_ids]
        add_row(-inf, 1.0, terms)

    # Optional max_drops constraint.
    if max_drops is not None and cur_in_free is not None:
        cur_cols = [c for c, t in enumerate(active_free) if t in cur_in_free]
        dropped_by_prune = len(cur_in_free - f1_set) - len(cur_cols)
        rem_drops = max_drops - dropped_by_prune
        if rem_drops < 0:
            return {
                "status": "INFEASIBLE",
                "edges": None,
                "num_edges": None,
                "num_active_free": num_x,
                "num_y": num_y,
                "num_rows": 0,
                "seconds": round(time.perf_counter() - t0, 4),
                "nodes": 0,
                "dual_bound": None,
            }
        min_keep = max(0, len(cur_cols) - rem_drops)
        if min_keep > 0:
            add_row(float(min_keep), inf, ((c, 1.0) for c in cur_cols))

    # Optional minimum total edges constraint.
    if min_total_edges is not None:
        need = min_total_edges - num_f1
        if need > 0:
            add_row(float(need), inf, ((c, 1.0) for c in range(num_x)))

    # Optional degree upper bounds.
    if any(ub is not None for ub in v_ub):
        v_cols: List[List[int]] = [[] for _ in range(n)]
        for c, (a, b, d) in enumerate(active_free):
            v_cols[a].append(c)
            v_cols[b].append(c)
            v_cols[d].append(c)
        for v in range(n):
            if v_ub[v] is not None and v_cols[v]:
                rem = v_ub[v] - fixed_deg[v]
                add_row(-inf, float(rem), ((c, 1.0) for c in v_cols[v]))

    num_rows = len(row_lb)
    if num_rows > 0:
        solver.addRows(
            num_rows,
            np.asarray(row_lb, dtype=np.float64),
            np.asarray(row_ub, dtype=np.float64),
            len(row_idx),
            np.asarray(row_starts, dtype=np.int32),
            np.asarray(row_idx, dtype=np.int32),
            np.asarray(row_val, dtype=np.float64),
        )

    run_status = solver.run()
    elapsed = time.perf_counter() - t0
    info = solver.getInfo()
    nodes = max(0, int(getattr(info, "mip_node_count", 0)))
    model_status = solver.getModelStatus()

    status_map = {
        highspy.HighsModelStatus.kOptimal: "OPTIMAL",
        highspy.HighsModelStatus.kInfeasible: "INFEASIBLE",
        highspy.HighsModelStatus.kTimeLimit: "TIME_LIMIT",
    }
    status_str = status_map.get(model_status, f"OTHER({model_status})")
    if run_status == highspy.HighsStatus.kError:
        status_str = "ERROR"

    edges_out: Optional[List[List[int]]] = None
    if info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible:
        col_val = solver.getSolution().col_value
        chosen: List[Triple] = list(f1_list)
        ok_int = True
        for c in range(num_x):
            val = float(col_val[c])
            r = round(val)
            if abs(val - r) > 1e-4 or r not in (0, 1):
                ok_int = False
                break
            if r == 1:
                chosen.append(active_free[c])
        if ok_int:
            edges_out = normalize_edges(chosen)
            ok_av, why = check_avoiding_fast(n, edges_out)
            if not ok_av:
                raise RuntimeError(f"Internal bug: sub-ILP returned non-avoiding family: {why}")

    dual = float(info.mip_dual_bound)
    dual_bound = (dual + num_f1) if (weights is None and np.isfinite(dual)) else None

    return {
        "status": status_str,
        "edges": edges_out,
        "num_edges": len(edges_out) if edges_out is not None else None,
        "num_active_free": num_x,
        "num_y": num_y,
        "num_rows": num_rows,
        "seconds": round(elapsed, 4),
        "nodes": nodes,
        "dual_bound": dual_bound,
    }
