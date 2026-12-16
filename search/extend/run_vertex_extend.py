"""Approach 2a: Exact ILP vertex-extension beam search (n-1 -> n) with optional edge drops.

Given an avoiding family F on [n-1], adds vertex (n-1) and uses the exact sparse
HiGHS sub-ILP (sub_ilp.py) to pick the maximum avoiding set of new triples containing
(n-1), optionally allowing up to d existing triples from F to be dropped so the new
vertex can integrate better.

Maintains a diverse beam of avoiding families at each n = 8..19 (tracking both best
overall and best non-star families), starting from:
  - structure/extremal_n7.json, structure/extremal_n8.json
  - witnesses/t3_n*_construction.json
  - non-star seeds discovered in Approach 1b (search/extend/seeds/)
  - any external seeds discovered by peer workers (search/designs/, search/symmetric/)
"""
from __future__ import annotations

import json
import random
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

WORKSPACE_ROOT = Path(__file__).resolve().parents[2]
if str(WORKSPACE_ROOT) not in sys.path:
    sys.path.insert(0, str(WORKSPACE_ROOT))

from search.extend.common import (
    EXTEND_DIR,
    SEEDS_DIR,
    Triple,
    WITNESSES_DIR,
    degree_sequence,
    is_non_star,
    load_edges_from_json,
    save_and_verify_candidate,
    save_witness_payload,
    star_degree,
    ye_bound,
)
from search.extend.sub_ilp import solve_sub_ilp


def _to_tuples(edges: Sequence[Sequence[int]]) -> List[Triple]:
    return sorted((int(a), int(b), int(c)) for a, b, c in edges)


def extend_one_vertex(
    n_prev: int,
    prev_edges: Sequence[Sequence[int]],
    *,
    max_drops: int = 0,
    unfix_existing_cap: int = 40,
    max_deg: Optional[int] = None,
    rng: Optional[random.Random] = None,
    time_limit_s: float = 20.0,
) -> Dict[str, Any]:
    """Extend an avoiding family on [n_prev] to [n_prev + 1] via exact HiGHS sub-ILP."""
    n = n_prev + 1
    new_v = n_prev
    prev_tuples = _to_tuples(prev_edges)
    prev_set = set(prev_tuples)

    # All C(n_prev, 2) new triples containing vertex new_v.
    new_triples: List[Triple] = [(a, b, new_v) for a, b in combinations(range(n_prev), 2)]

    if max_drops <= 0:
        fixed1 = prev_tuples
        free = new_triples
        cur_in_free: Optional[Set[Triple]] = None
    else:
        # Unfix either all existing edges (if small) or a biased subset of existing edges
        # (preferring edges on highest-degree vertices + random edges) to allow up to max_drops.
        if len(prev_tuples) <= unfix_existing_cap:
            unfixed_prev = list(prev_tuples)
        else:
            r = rng or random.Random(42)
            # Compute degrees in prev_edges.
            deg = [0] * n_prev
            for a, b, c in prev_tuples:
                deg[a] += 1
                deg[b] += 1
                deg[c] += 1
            max_v = max(range(n_prev), key=lambda v: deg[v])
            star_prev = [t for t in prev_tuples if max_v in t]
            other_prev = [t for t in prev_tuples if max_v not in t]
            r.shuffle(star_prev)
            r.shuffle(other_prev)
            take_other = min(len(other_prev), unfix_existing_cap // 2)
            take_star = min(len(star_prev), unfix_existing_cap - take_other)
            unfixed_prev = other_prev[:take_other] + star_prev[:take_star]

        unfixed_set = set(unfixed_prev)
        fixed1 = [t for t in prev_tuples if t not in unfixed_set]
        free = unfixed_prev + new_triples
        cur_in_free = unfixed_set

    # Small random tie-breaking weights (< 0.3 total) so equal-size extensions diversify.
    weights: Optional[Dict[Triple, float]] = None
    if rng is not None and free:
        eps_scale = 0.25 / max(1, len(free))
        weights = {t: 1.0 + rng.uniform(-eps_scale, eps_scale) for t in free}

    res = solve_sub_ilp(
        n=n,
        fixed1_edges=fixed1,
        free_edges=free,
        cur_in_free=cur_in_free,
        max_drops=max_drops if max_drops > 0 else None,
        max_deg=max_deg,
        weights=weights,
        threads=2,
        time_limit_s=time_limit_s,
    )
    return res


def discover_external_seeds() -> Dict[int, List[Tuple[str, List[List[int]]]]]:
    """Load available seeds by n from structure/, witnesses/, search/extend/seeds/, and peers."""
    by_n: Dict[int, List[Tuple[str, List[List[int]]]]] = {}

    def add_seed(n: int, label: str, edges: List[List[int]]) -> None:
        by_n.setdefault(n, []).append((label, edges))

    # Structure extremal classifications (n=7, 8).
    for fn in ["extremal_n7.json", "extremal_n8.json"]:
        p = WORKSPACE_ROOT / "structure" / fn
        if p.exists():
            n, edges = load_edges_from_json(p)
            add_seed(n, fn, edges)

    # Certified / baseline constructions (n=6..19).
    for n in range(6, 20):
        p = WITNESSES_DIR / f"t3_n{n}_construction.json"
        if p.exists():
            _, edges = load_edges_from_json(p)
            add_seed(n, f"star_matching_n{n}", edges)

    # Non-star seeds produced by Approach 1b or peer workers.
    seed_dirs = [
        SEEDS_DIR,
        WORKSPACE_ROOT / "search" / "designs" / "seeds",
        WORKSPACE_ROOT / "search" / "designs" / "candidates",
        WORKSPACE_ROOT / "search" / "symmetric" / "seeds",
        WORKSPACE_ROOT / "search" / "symmetric" / "candidates",
    ]
    for sdir in seed_dirs:
        if not sdir.exists():
            continue
        for p in sorted(sdir.glob("*.json")):
            try:
                n, edges = load_edges_from_json(p)
                if 6 <= n <= 19 and edges:
                    add_seed(n, f"{sdir.parent.name}/{p.stem}", edges)
            except Exception:
                continue

    return by_n


def main() -> int:
    rng = random.Random(20261124)
    seeds_by_n = discover_external_seeds()
    print(
        "[Approach 2a] Loaded initial seeds:",
        {k: len(v) for k, v in sorted(seeds_by_n.items())},
        flush=True,
    )

    # Beam at each n: list of (label, edges, deg_seq, non_star)
    beam: Dict[int, List[Dict[str, Any]]] = {}
    notable: List[Dict[str, Any]] = []
    best_by_n: Dict[int, Dict[str, Any]] = {}

    def register_family(n: int, label: str, edges: List[List[int]], source: str) -> None:
        m = len(edges)
        ye = ye_bound(n)
        degs = degree_sequence(n, edges)
        ns = is_non_star(n, edges)
        entry = {
            "n": n,
            "m": m,
            "ye": ye,
            "non_star": ns,
            "degrees": degs,
            "label": label,
            "source": source,
            "edges": edges,
        }
        beam.setdefault(n, []).append(entry)

        # Update per-n best tracking (both overall and non-star).
        rec = best_by_n.setdefault(
            n,
            {
                "n": n,
                "ye": ye,
                "best_m": 0,
                "best_label": None,
                "best_nonstar_m": 0,
                "best_nonstar_label": None,
                "best_nonstar_degrees": None,
            },
        )
        if m > rec["best_m"]:
            rec["best_m"] = m
            rec["best_label"] = label
        if ns and m > rec["best_nonstar_m"]:
            rec["best_nonstar_m"] = m
            rec["best_nonstar_label"] = label
            rec["best_nonstar_degrees"] = degs
            # Save best non-star family for each n >= 9 as seed for LNS & @anneal.
            if n >= 9:
                sp = SEEDS_DIR / f"ext_best_nonstar_n{n}_m{m}.json"
                save_witness_payload(sp, n, edges, method=f"vertex extension ({source})")

        if n >= 10 and (m > ye or (m == ye and ns)):
            ver = save_and_verify_candidate(
                n=n,
                edges=edges,
                method=f"exact ILP vertex extension ({source})",
                tag=f"vext_{label}",
                promote_to_witnesses=True,
            )
            notable.append({"label": label, "source": source, "verification": ver})
            print(
                f"[Approach 2a] *** NOTABLE n={n} m={m} (YE={ye}) non_star={ns} "
                f"degs={degs} -> {ver.get('witness_path') or ver.get('candidate_path')}",
                flush=True,
            )

    # Seed initial beam.
    for n, items in sorted(seeds_by_n.items()):
        for label, edges in items:
            register_family(n, label, edges, source=f"seed:{label}")

    def select_beam_parents(n_prev: int, max_parents: int = 6) -> List[Dict[str, Any]]:
        """Select a diverse set of parents at n_prev: top non-star families + top overall."""
        pool = beam.get(n_prev, [])
        if not pool:
            return []
        # Deduplicate by (m, tuple(degrees)).
        seen_sig: Set[Tuple[int, Tuple[int, ...]]] = set()
        uniq: List[Dict[str, Any]] = []
        for item in sorted(pool, key=lambda x: (x["m"], x["non_star"]), reverse=True):
            sig = (item["m"], tuple(item["degrees"]))
            if sig not in seen_sig:
                seen_sig.add(sig)
                uniq.append(item)
        nonstars = [x for x in uniq if x["non_star"]]
        stars = [x for x in uniq if not x["non_star"]]
        chosen = nonstars[: max_parents - 1] + stars[:1]
        if len(chosen) < max_parents:
            for x in uniq:
                if x not in chosen:
                    chosen.append(x)
                if len(chosen) >= max_parents:
                    break
        return chosen[:max_parents]

    step_logs: List[Dict[str, Any]] = []

    for n_prev in range(7, 19):
        n = n_prev + 1
        parents = select_beam_parents(n_prev, max_parents=5)
        print(
            f"[Approach 2a] Extending n={n_prev} -> {n} from {len(parents)} parents "
            f"(YE({n})={ye_bound(n)})...",
            flush=True,
        )
        for p_idx, parent in enumerate(parents):
            p_edges = parent["edges"]
            p_label = parent["label"]
            sd = star_degree(n)

            # Mode A: Exact d=0 extension (unconstrained).
            res0 = extend_one_vertex(
                n_prev, p_edges, max_drops=0, rng=rng, time_limit_s=15.0
            )
            if res0["edges"] is not None:
                register_family(
                    n,
                    f"d0_p{p_idx}",
                    res0["edges"],
                    source=f"extend(d=0) from {p_label} (n={n_prev},m={parent['m']})",
                )
            step_logs.append(
                {
                    "n": n,
                    "parent": p_label,
                    "parent_m": parent["m"],
                    "mode": "d0",
                    "status": res0["status"],
                    "m": res0["num_edges"],
                    "sec": res0["seconds"],
                    "active_free": res0["num_active_free"],
                }
            )

            # Mode B: Exact d=0 extension forced NON-STAR (max_deg <= C(n-1,2) - 1).
            res0_ns = extend_one_vertex(
                n_prev,
                p_edges,
                max_drops=0,
                max_deg=sd - 1,
                rng=rng,
                time_limit_s=15.0,
            )
            if res0_ns["edges"] is not None:
                register_family(
                    n,
                    f"d0ns_p{p_idx}",
                    res0_ns["edges"],
                    source=f"extend(d=0,nonstar) from {p_label}",
                )

            # Mode C: Extension allowing up to d drops (d=3 for n<=14, d=4 for n>=15)
            # BOTH unconstrained and non-star capped!
            drops = 3 if n <= 14 else 4
            unfix_cap = 35 if n <= 13 else 28
            res_d = extend_one_vertex(
                n_prev,
                p_edges,
                max_drops=drops,
                unfix_existing_cap=unfix_cap,
                rng=rng,
                time_limit_s=20.0,
            )
            if res_d["edges"] is not None:
                register_family(
                    n,
                    f"d{drops}_p{p_idx}",
                    res_d["edges"],
                    source=f"extend(d={drops}) from {p_label}",
                )
            step_logs.append(
                {
                    "n": n,
                    "parent": p_label,
                    "parent_m": parent["m"],
                    "mode": f"d{drops}",
                    "status": res_d["status"],
                    "m": res_d["num_edges"],
                    "sec": res_d["seconds"],
                    "active_free": res_d["num_active_free"],
                }
            )

            # Mode D: Non-star drop extension with stronger cap (max_deg <= sd - 3)
            # to push away from star+matching basin.
            res_dns = extend_one_vertex(
                n_prev,
                p_edges,
                max_drops=drops,
                unfix_existing_cap=unfix_cap,
                max_deg=sd - 3,
                rng=rng,
                time_limit_s=20.0,
            )
            if res_dns["edges"] is not None:
                register_family(
                    n,
                    f"d{drops}ns3_p{p_idx}",
                    res_dns["edges"],
                    source=f"extend(d={drops},deg<={sd-3}) from {p_label}",
                )

        rec = best_by_n.get(n, {})
        print(
            f"[Approach 2a] n={n} done: YE={ye_bound(n)}, best_m={rec.get('best_m')}, "
            f"best_nonstar_m={rec.get('best_nonstar_m')} degs={rec.get('best_nonstar_degrees')}",
            flush=True,
        )

    out_summary = {
        "best_by_n": {str(k): v for k, v in sorted(best_by_n.items())},
        "notable": notable,
        "num_steps": len(step_logs),
        "steps": step_logs,
    }
    out_path = EXTEND_DIR / "vertex_extend_results.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out_summary, fh, indent=2)
    print(f"[Approach 2a] Saved summary to {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
