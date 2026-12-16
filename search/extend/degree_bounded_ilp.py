"""Approach 1b: Custom HiGHS degree-bounded ILP probes for non-star avoiding families.

Builds the exact avoiding-family ILP with certified G_k bounds plus explicit vertex
degree bounds (deg(v) <= max_deg, optional deg(v) >= min_deg) and optional symmetry
breaking (deg(0) >= deg(1) >= ... >= deg(n-1)).

This directly targets:
  1. Non-star extremal families (|F| == YE(n) with max_deg <= C(n-1, 2) - 1).
  2. Beating families (|F| >= YE(n) + 1) in restricted degree regimes.
  3. High-density balanced / non-star seeds on n = 9, 10, 11 for extension and LNS.
"""
from __future__ import annotations

import json
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import highspy
import numpy as np

WORKSPACE_ROOT = Path(__file__).resolve().parents[2]
if str(WORKSPACE_ROOT) not in sys.path:
    sys.path.insert(0, str(WORKSPACE_ROOT))

from lineA_ilp.model import build_model, enumerate_triples
from search.extend.common import (
    EXTEND_DIR,
    KNOWN_G_CERTIFIED,
    LOGS_DIR,
    SEEDS_DIR,
    create_highs,
    degree_sequence,
    is_non_star,
    save_and_verify_candidate,
    save_witness_payload,
    star_degree,
    ye_bound,
)


def solve_degree_bounded(
    n: int,
    *,
    maximize: bool,
    min_edges: Optional[int] = None,
    exact_edges: Optional[int] = None,
    max_deg: Optional[int] = None,
    min_deg: Optional[int] = None,
    sort_degrees: bool = True,
    known_g: Optional[Dict[int, int]] = None,
    threads: int = 2,
    time_limit_s: float = 60.0,
    log_path: Optional[Path] = None,
) -> Dict[str, Any]:
    """Solve a degree-bounded avoiding-family ILP on [n] using HiGHS."""
    t0 = time.perf_counter()
    solver = create_highs(
        threads=threads,
        time_limit_s=time_limit_s,
        log_path=str(log_path) if log_path else None,
        log_to_console=False,
    )
    use_g = {k: v for k, v in (known_g or {}).items() if 6 <= k <= n - 1}
    all_edges = build_model(
        solver,
        n,
        maximize_edges=maximize,
        min_edges=min_edges if exact_edges is None else None,
        known_g=use_g,
        gk_min_k=6,
        gk_max_k=n - 1,
        fixed_edges=None,
    )
    num_e = len(all_edges)
    inf = highspy.kHighsInf

    # Build vertex incidence lists.
    inc: List[List[int]] = [[] for _ in range(n)]
    for idx, (a, b, c) in enumerate(all_edges):
        inc[a].append(idx)
        inc[b].append(idx)
        inc[c].append(idx)

    row_lower: List[float] = []
    row_upper: List[float] = []
    row_starts: List[int] = []
    row_indices: List[int] = []
    row_values: List[float] = []

    def add_row(lb: float, ub: float, terms: List[Tuple[int, float]]) -> None:
        row_starts.append(len(row_indices))
        row_lower.append(lb)
        row_upper.append(ub)
        for col, val in terms:
            row_indices.append(col)
            row_values.append(val)

    if exact_edges is not None:
        add_row(float(exact_edges), float(exact_edges), [(i, 1.0) for i in range(num_e)])

    if max_deg is not None or min_deg is not None:
        lb = float(min_deg) if min_deg is not None else -inf
        ub = float(max_deg) if max_deg is not None else inf
        for v in range(n):
            add_row(lb, ub, [(idx, 1.0) for idx in inc[v]])

    if sort_degrees:
        # Valid symmetry breaking: relabel vertices so deg(0) >= deg(1) >= ... >= deg(n-1).
        for v in range(n - 1):
            set_v = set(inc[v])
            set_next = set(inc[v + 1])
            only_v = sorted(set_v - set_next)
            only_next = sorted(set_next - set_v)
            terms = [(idx, 1.0) for idx in only_v] + [(idx, -1.0) for idx in only_next]
            add_row(0.0, inf, terms)

    if row_lower:
        status = solver.addRows(
            len(row_lower),
            np.asarray(row_lower, dtype=np.float64),
            np.asarray(row_upper, dtype=np.float64),
            len(row_indices),
            np.asarray(row_starts, dtype=np.int32),
            np.asarray(row_indices, dtype=np.int32),
            np.asarray(row_values, dtype=np.float64),
        )
        if status == highspy.HighsStatus.kError:
            raise RuntimeError("HiGHS addRows failed in solve_degree_bounded")

    run_status = solver.run()
    elapsed = time.perf_counter() - t0
    info = solver.getInfo()
    nodes = max(0, int(getattr(info, "mip_node_count", 0)))
    model_status = solver.getModelStatus()

    edges: Optional[List[List[int]]] = None
    if info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible:
        col_val = solver.getSolution().col_value
        chosen: List[List[int]] = []
        ok_int = True
        for i in range(num_e):
            v = float(col_val[i])
            r = round(v)
            if abs(v - r) > 1e-4 or r not in (0, 1):
                ok_int = False
                break
            if r == 1:
                chosen.append(list(all_edges[i]))
        if ok_int:
            edges = chosen

    status_map = {
        highspy.HighsModelStatus.kOptimal: "OPTIMAL" if maximize else "FEASIBLE",
        highspy.HighsModelStatus.kInfeasible: "INFEASIBLE",
        highspy.HighsModelStatus.kTimeLimit: "TIME_LIMIT",
    }
    status_str = status_map.get(model_status, f"OTHER({model_status})")
    if run_status == highspy.HighsStatus.kError:
        status_str = "ERROR"

    dual = float(info.mip_dual_bound)
    dual_bound = dual if np.isfinite(dual) else None

    return {
        "n": n,
        "maximize": maximize,
        "min_edges": min_edges,
        "exact_edges": exact_edges,
        "max_deg": max_deg,
        "min_deg": min_deg,
        "sort_degrees": sort_degrees,
        "status": status_str,
        "objective": len(edges) if edges is not None else None,
        "dual_bound": dual_bound,
        "nodes": nodes,
        "seconds": round(elapsed, 3),
        "edges": edges,
        "degrees": degree_sequence(n, edges) if edges is not None else None,
    }


def main() -> int:
    # Carefully chosen suite of degree-bounded probes on n=9, 10, 11.
    probes = [
        # --- n = 9 (YE(9) = 30, star_deg = 28) ---
        # Probe 1: Any non-star extremal family at n=9, m=30?
        dict(label="n9_m30_nonstar", n=9, maximize=False, exact_edges=30, max_deg=27, min_deg=7, limit=60.0),
        # Probe 2: Max avoiding family on n=9 with max_deg <= 27 (non-star)
        dict(label="n9_max_d27", n=9, maximize=True, max_deg=27, limit=45.0),
        # Probe 3: Balanced / near-regular non-star seeds on n=9
        dict(label="n9_max_d18", n=9, maximize=True, max_deg=18, limit=30.0),
        dict(label="n9_max_d12", n=9, maximize=True, max_deg=12, limit=30.0),
        dict(label="n9_max_d10", n=9, maximize=True, max_deg=10, limit=30.0),

        # --- n = 10 (YE(10) = 39, star_deg = 36) ---
        # Probe 4: Non-star YE(10) = 39 family (deg <= 35)
        dict(label="n10_m39_d35", n=10, maximize=False, exact_edges=39, max_deg=35, min_deg=9, limit=90.0),
        # Probe 5: Near-regular / balanced YE(10) = 39 (avg deg = 11.7)
        dict(label="n10_m39_d20", n=10, maximize=False, exact_edges=39, max_deg=20, min_deg=9, limit=60.0),
        dict(label="n10_m39_d15", n=10, maximize=False, exact_edges=39, max_deg=15, min_deg=9, limit=60.0),
        # Probe 6: Beating YE(10): m=40 in near-regular regimes (by Lemma 4, deg >= 10, avg=12)
        dict(label="n10_m40_d15", n=10, maximize=False, exact_edges=40, max_deg=15, min_deg=10, limit=90.0),
        dict(label="n10_m40_d13", n=10, maximize=False, exact_edges=40, max_deg=13, min_deg=10, limit=60.0),
        # Probe 7: Max non-star seed on n=10 with max_deg <= 15 and <= 24
        dict(label="n10_max_d15", n=10, maximize=True, max_deg=15, limit=45.0),
        dict(label="n10_max_d24", n=10, maximize=True, max_deg=24, limit=45.0),

        # --- n = 11 (YE(11) = 48, star_deg = 45) ---
        # Probe 8: Non-star YE(11) = 48 family (deg <= 44)
        dict(label="n11_m48_d44", n=11, maximize=False, exact_edges=48, max_deg=44, limit=90.0),
        # Probe 9: Near-regular YE(11) = 48 (avg deg = 13.09) and m=49 (avg deg = 13.36)
        dict(label="n11_m48_d16", n=11, maximize=False, exact_edges=48, max_deg=16, limit=60.0),
        dict(label="n11_m49_d16", n=11, maximize=False, exact_edges=49, max_deg=16, limit=60.0),
        # Probe 10: High-density balanced non-star seed on n=11
        dict(label="n11_max_d16", n=11, maximize=True, max_deg=16, limit=45.0),
    ]

    summary_list: List[Dict[str, Any]] = []
    for p in probes:
        label = p["label"]
        n = p["n"]
        log_path = LOGS_DIR / f"deg_ilp_{label}.log"
        print(f"[Approach 1b] Running {label} (n={n}, max_deg={p.get('max_deg')}, limit={p['limit']}s)...", flush=True)
        res = solve_degree_bounded(
            n=n,
            maximize=p["maximize"],
            min_edges=p.get("min_edges"),
            exact_edges=p.get("exact_edges"),
            max_deg=p.get("max_deg"),
            min_deg=p.get("min_deg"),
            sort_degrees=True,
            known_g=KNOWN_G_CERTIFIED,
            threads=2,
            time_limit_s=p["limit"],
            log_path=log_path,
        )
        edges = res.pop("edges")
        res["label"] = label
        res["ye"] = ye_bound(n)

        if edges is not None:
            m = len(edges)
            non_star = is_non_star(n, edges)
            res["non_star"] = non_star
            # Save every non-star family as a seed for Approach 2 and @anneal.
            if non_star:
                seed_path = SEEDS_DIR / f"seed_{label}_n{n}_m{m}.json"
                save_witness_payload(
                    seed_path,
                    n,
                    edges,
                    method=f"degree-bounded HiGHS ILP ({label}, max_deg<={p.get('max_deg')})",
                )
                res["seed_path"] = str(seed_path.relative_to(WORKSPACE_ROOT))
            # Verify and promote if notable (|F| >= YE(n) and (beats or non-star)).
            if m > ye_bound(n) or (m == ye_bound(n) and non_star):
                ver = save_and_verify_candidate(
                    n=n,
                    edges=edges,
                    method=f"degree-bounded HiGHS ILP ({label})",
                    tag=f"degilp_{label}",
                    promote_to_witnesses=True,
                )
                res["verification"] = ver
                print(f"[Approach 1b] NOTABLE {label}: n={n} m={m} (YE={ye_bound(n)}) non_star={non_star} degs={res['degrees']}", flush=True)

        print(
            f"[Approach 1b] {label}: status={res['status']} obj={res['objective']} "
            f"dual={res['dual_bound']} nodes={res['nodes']} sec={res['seconds']}s degs={res['degrees']}",
            flush=True,
        )
        summary_list.append(res)

        # Checkpoint after each probe so partial results are always saved on disk.
        with open(EXTEND_DIR / "degree_bounded_results.json", "w", encoding="utf-8") as fh:
            json.dump(summary_list, fh, indent=2)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
