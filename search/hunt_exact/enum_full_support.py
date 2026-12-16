"""Exact enumeration of full-support avoiding families with V(H) >= 0.

Key exact reduction:
Every non-empty avoiding family H on [n] with V(H) >= 0 has a unique support
S = {v in [n] : deg_H(v) >= 1} of size s in {3, ..., n}. Deleting the n - s
isolated vertices preserves avoidance, |E|, |shadow|, |D|, and V(H).
Hence the isomorphism classes of non-empty avoiding families on [n] with
V(H) >= 0 are in exact bijection with the disjoint union over s = 3..n of the
isomorphism classes of FULL-SUPPORT avoiding families on [s] with V(H) >= 0.
"""
from __future__ import annotations

import json
import os
import sys
import time
from typing import Dict, List, Optional, Set, Tuple

import highspy

from search.hunt_exact.exact_ilp import (
    CERTIFIED_G,
    Triple,
    _create_solver,
    add_nogood_cut,
    all_labeled_copies,
    build_base_model,
    canonical_form,
    compute_stats,
    describe_structure,
    extract_solution_edges,
    is_avoiding,
    save_family_json,
    solve_once,
)
from tools.verify import check as verify_check, zhang_stats


def enumerate_full_support_v_ge_0(
    s: int,
    *,
    use_sort: bool = False,
    d_convex_cuts: bool = False,
    max_orbit_without_sort: int = 250,
    threads: int = 2,
    total_time_limit_s: float = 240.0,
) -> Dict[str, object]:
    """Enumerate ALL isomorphism classes of full-support avoiding families on [s]
    with V(H) >= 0.

    Returns a dictionary containing:
        - s, complete (bool), status, classes (list of dicts),
        - max_v_found, total_seconds, total_solves, used_sort, urgent_v_pos (bool)
    """
    t_start = time.perf_counter()
    kg = {k: v for k, v in CERTIFIED_G.items() if 6 <= k <= s}

    found_canon: Set[Tuple[Triple, ...]] = set()
    found_classes: List[Dict[str, object]] = []
    blocked_copies: Set[Tuple[Triple, ...]] = set()
    urgent_v_pos = False
    solves = 0
    total_nodes = 0

    def _run_loop(sort_flag: bool) -> Tuple[bool, str]:
        nonlocal solves, total_nodes, urgent_v_pos
        while True:
            remaining = total_time_limit_s - (time.perf_counter() - t_start)
            if remaining <= 1.0:
                return False, "TIME_LIMIT"

            # Using objective_mode="feasibility" with min_v=0 finds any remaining
            # V >= 0 family immediately without re-proving V <= 0 on every step;
            # once no V >= 0 family remains, HiGHS proves INFEASIBLE in one final solve,
            # certifying BOTH completeness of V = 0 classes and non-existence of V > 0.
            res = solve_once(
                s,
                objective_mode="feasibility",
                known_g=kg,
                min_edges=1,
                min_v=0,
                full_support=True,
                use_sort=sort_flag,
                d_convex_cuts=d_convex_cuts,
                forbidden_families=[set(c) for c in blocked_copies],
                threads=threads,
                time_limit_s=remaining,
            )
            solves += 1
            total_nodes += int(res.get("nodes", 0))
            status = str(res["status"])

            if status == "INFEASIBLE":
                return True, "COMPLETE"
            if status != "OPTIMAL":
                return False, status

            edges: List[Triple] = res["edges"]  # type: ignore[assignment]
            e_cnt, sh_cnt, d_cnt, v_val = compute_stats(edges)
            # Independent check via tools/verify.py functions.
            ok, m_chk, why = verify_check(s, 3, [list(e) for e in edges])
            assert ok and m_chk == e_cnt, f"verify.check failed: {why}"
            assert zhang_stats(s, [list(e) for e in edges]) == (e_cnt, sh_cnt, d_cnt)

            if v_val > 0:
                urgent_v_pos = True
                canon = canonical_form(s, edges)
                found_canon.add(canon)
                found_classes.append({
                    "canonical_edges": [list(e) for e in canon],
                    "stats": {"E": e_cnt, "shadow": sh_cnt, "D": d_cnt, "V": v_val},
                    "structure": describe_structure(s, canon),
                    "solve_seconds": res["seconds"],
                    "solve_nodes": res["nodes"],
                })
                return False, "URGENT_V_POS"

            canon = canonical_form(s, edges)
            if canon in found_canon:
                raise RuntimeError(
                    f"Duplicate canonical class encountered on s={s} despite blocking!"
                )

            # Compute labeled orbit to block.
            orbit_full = all_labeled_copies(s, canon, sort_only=sort_flag)
            if (not sort_flag) and len(orbit_full) > max_orbit_without_sort:
                # Switch to SORT mode to keep the number of no-good cuts small!
                found_canon.add(canon)
                found_classes.append({
                    "canonical_edges": [list(e) for e in canon],
                    "stats": {"E": e_cnt, "shadow": sh_cnt, "D": d_cnt, "V": v_val},
                    "structure": describe_structure(s, canon),
                    "full_orbit_size": len(orbit_full),
                    "solve_seconds": res["seconds"],
                    "solve_nodes": res["nodes"],
                })
                return False, "SWITCH_TO_SORT"

            found_canon.add(canon)
            found_classes.append({
                "canonical_edges": [list(e) for e in canon],
                "stats": {"E": e_cnt, "shadow": sh_cnt, "D": d_cnt, "V": v_val},
                "structure": describe_structure(s, canon),
                "blocked_orbit_size": len(orbit_full),
                "solve_seconds": res["seconds"],
                "solve_nodes": res["nodes"],
            })
            for copy in orbit_full:
                blocked_copies.add(copy)
            print(
                f"  [s={s}] found class #{len(found_classes)}: "
                f"E={e_cnt} sh={sh_cnt} D={d_cnt} V={v_val} "
                f"orbit({ 'SORT' if sort_flag else 'full' })={len(orbit_full)} "
                f"({res['seconds']:.2f}s, {res['nodes']} nodes) "
                f"| {describe_structure(s, canon)['label']}",
                flush=True,
            )

    used_sort = use_sort
    complete, status = _run_loop(used_sort)
    if status == "SWITCH_TO_SORT":
        print(f"  [s={s}] switching to SORT mode to keep orbit cuts compact...", flush=True)
        used_sort = True
        blocked_copies = set()
        for cls in found_classes:
            canon_t = tuple(tuple(e) for e in cls["canonical_edges"])  # type: ignore[misc]
            for copy in all_labeled_copies(s, canon_t, sort_only=True):
                blocked_copies.add(copy)
        complete, status = _run_loop(True)

    elapsed = time.perf_counter() - t_start
    return {
        "s": s,
        "complete": complete,
        "status": status,
        "num_classes": len(found_classes),
        "classes": found_classes,
        "total_solves": solves,
        "total_nodes": total_nodes,
        "total_seconds": elapsed,
        "used_sort": used_sort,
        "urgent_v_pos": urgent_v_pos,
    }


def main() -> None:
    targets = [int(a) for a in sys.argv[1:]] if len(sys.argv) > 1 else [3, 4, 5, 6, 7]
    for s in targets:
        print(f"=== Full-support V >= 0 enumeration for s = {s} ===", flush=True)
        res = enumerate_full_support_v_ge_0(s, use_sort=False, total_time_limit_s=240.0)
        print(
            f"[DONE s={s}] status={res['status']} complete={res['complete']} "
            f"classes={res['num_classes']} solves={res['total_solves']} "
            f"nodes={res['total_nodes']} time={res['total_seconds']:.2f}s "
            f"used_sort={res['used_sort']}",
            flush=True,
        )
        if res["urgent_v_pos"]:
            print("!!! URGENT V > 0 FOUND !!!", flush=True)
            sys.exit(99)


if __name__ == "__main__":
    main()
