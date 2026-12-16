"""Targeted deep 5-line-unfixing HiGHS LNS probe on punctured PG(2,4) (n=15..19).

Explicitly identifies all 5-lines (K_5^(3) cliques of 10 edges) inside the punctured
PG(2,4) seeds (`search/designs/seeds/seed_n{15..19}_approach1_*.json`), unfixes
k = 2, 3, 4, 5 complete 5-lines (20..50 edges) together with ALL remaining triples in
C([n], 3) that survive Fixed1 conflict pruning, and solves the exact HiGHS sub-ILP.
"""
from __future__ import annotations

import json
import random
import sys
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

WORKSPACE_ROOT = Path(__file__).resolve().parents[2]
if str(WORKSPACE_ROOT) not in sys.path:
    sys.path.insert(0, str(WORKSPACE_ROOT))

from search.extend.common import (
    EXTEND_DIR,
    Triple,
    degree_sequence,
    load_edges_from_json,
    save_and_verify_candidate,
    ye_bound,
)
from search.extend.sub_ilp import solve_sub_ilp


def find_k5_lines(n: int, edges: Set[Triple]) -> List[Tuple[int, ...]]:
    """Return all 5-vertex subsets whose C(5,3)=10 triples are all in `edges`."""
    # Fast detection via pairs with codegree >= 3.
    pair_neighbors: Dict[Tuple[int, int], List[int]] = {}
    for a, b, c in edges:
        pair_neighbors.setdefault((a, b), []).append(c)
        pair_neighbors.setdefault((a, c), []).append(b)
        pair_neighbors.setdefault((b, c), []).append(a)
    lines: Set[Tuple[int, ...]] = set()
    for (u, v), nbrs in pair_neighbors.items():
        if len(nbrs) >= 3:
            for c3 in combinations(nbrs, 3):
                cand = tuple(sorted((u, v, c3[0], c3[1], c3[2])))
                if all(t in edges for t in combinations(cand, 3)):
                    lines.add(cand)
    return sorted(lines)


def main() -> int:
    rng = random.Random(20260643)
    seed_files = [
        (15, WORKSPACE_ROOT / "search/designs/seeds/seed_n15_approach1_79.json"),
        (16, WORKSPACE_ROOT / "search/designs/seeds/seed_n16_approach1_90.json"),
        (17, WORKSPACE_ROOT / "search/designs/seeds/seed_n17_approach1_108.json"),
        (18, WORKSPACE_ROOT / "search/designs/seeds/seed_n18_approach1_129.json"),
        (19, WORKSPACE_ROOT / "search/designs/seeds/seed_n19_approach1_153.json"),
    ]
    results: List[Dict[str, Any]] = []

    for n, path in seed_files:
        _, raw_edges = load_edges_from_json(path)
        edge_set: Set[Triple] = {(a, b, c) for a, b, c in raw_edges}
        lines = find_k5_lines(n, edge_set)
        all_triples = list(combinations(range(n), 3))
        non_cur = [t for t in all_triples if t not in edge_set]
        print(f"[Deep PG24 LNS] n={n} m={len(edge_set)} YE={ye_bound(n)} K5_lines={len(lines)}", flush=True)

        for k_unfix in (2, 3, 4):
            if k_unfix > len(lines):
                continue
            for trial in range(2):
                picked = rng.sample(lines, k_unfix)
                unfix_cur: Set[Triple] = set()
                for line in picked:
                    for t in combinations(line, 3):
                        unfix_cur.add((t[0], t[1], t[2]))
                fixed1 = sorted(edge_set - unfix_cur)
                # Pass ALL non_cur triples; solve_sub_ilp prunes any triple conflicting
                # with Fixed1-Fixed1 6-sets before creating variables!
                free = sorted(unfix_cur) + non_cur
                res = solve_sub_ilp(
                    n=n,
                    fixed1_edges=fixed1,
                    free_edges=free,
                    threads=2,
                    time_limit_s=15.0,
                )
                row = {
                    "n": n,
                    "init_m": len(edge_set),
                    "ye": ye_bound(n),
                    "num_k5_lines": len(lines),
                    "unfixed_k5_lines": k_unfix,
                    "trial": trial,
                    "fixed1": len(fixed1),
                    "active_free": res["num_active_free"],
                    "num_y": res["num_y"],
                    "status": res["status"],
                    "best_m": res["num_edges"],
                    "dual_bound": res["dual_bound"],
                    "seconds": res["seconds"],
                    "nodes": res["nodes"],
                }
                if res["edges"] is not None and len(res["edges"]) > len(edge_set):
                    ver = save_and_verify_candidate(
                        n=n,
                        edges=res["edges"],
                        method=f"deep PG24 {k_unfix}-line-unfixing exact sub-ILP",
                        tag=f"pg24_k{k_unfix}_t{trial}",
                        promote_to_witnesses=True,
                    )
                    row["verification"] = ver
                    print(f"  *** IMPROVED n={n}: {len(edge_set)} -> {len(res['edges'])}!", flush=True)
                print(
                    f"  k={k_unfix} t={trial}: fixed1={len(fixed1)} active_free={res['num_active_free']} "
                    f"status={res['status']} m={res['num_edges']} dual={res['dual_bound']} ({res['seconds']}s)",
                    flush=True,
                )
                results.append(row)

    out_path = EXTEND_DIR / "pg24_deep_lns_results.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"[Deep PG24 LNS] Saved to {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
