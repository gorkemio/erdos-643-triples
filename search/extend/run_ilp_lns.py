"""Approach 2b: Multi-neighborhood Exact HiGHS ILP Large Neighborhood Search (LNS).

Runs exact HiGHS sub-ILP Large Neighborhood Search across n = 10..19 starting from
diverse initial avoiding families:
  1. Induced subhypergraphs of PG(2,4) (n=21, m=210) and AG(2,5) (n=25, m=300)
     obtained via greedy minimum-degree vertex deletion (strong non-star bases
     especially for n = 15..19).
  2. Star+matching with targeted star-breaking neighborhoods (jointly unfixing
     star edges on a vertex subset W and non-star triples on W, with and without
     max_deg < C(n-1, 2) escape steps).
  3. Best non-star seeds from Approach 1b, Approach 2a, and any peer seeds
     (search/designs/, search/symmetric/).

Every improved or non-star YE(n) family is verified via tools/verify.py and promoted
per AGENTS.md section 6.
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
    check_avoiding_fast,
    degree_sequence,
    is_non_star,
    load_edges_from_json,
    save_and_verify_candidate,
    save_witness_payload,
    star_degree,
    star_matching_edges,
    ye_bound,
)
from search.extend.sub_ilp import solve_sub_ilp


def _to_tuples(edges: Sequence[Sequence[int]]) -> List[Triple]:
    return sorted((int(a), int(b), int(c)) for a, b, c in edges)


def induced_subhypergraph(
    edges: Sequence[Triple], keep_vertices: Sequence[int]
) -> List[Triple]:
    """Return relabeled induced subhypergraph on `keep_vertices` -> [0..len-1]."""
    vmap = {v: i for i, v in enumerate(sorted(keep_vertices))}
    keep_set = set(vmap.keys())
    out: List[Triple] = []
    for a, b, c in edges:
        if a in keep_set and b in keep_set and c in keep_set:
            t = tuple(sorted((vmap[a], vmap[b], vmap[c])))
            out.append((t[0], t[1], t[2]))
    return sorted(out)


def greedy_delete_to_n(
    n_src: int, src_edges: Sequence[Triple], target_n: int, rng: random.Random
) -> List[Triple]:
    """Iteratively delete a minimum-degree vertex (random tie-break) down to target_n."""
    verts = list(range(n_src))
    cur = list(src_edges)
    while len(verts) > target_n:
        deg = {v: 0 for v in verts}
        for a, b, c in cur:
            deg[a] += 1
            deg[b] += 1
            deg[c] += 1
        min_d = min(deg.values())
        cands = [v for v, d in deg.items() if d == min_d]
        drop_v = rng.choice(cands)
        verts.remove(drop_v)
        cur = [e for e in cur if drop_v not in e]
    return induced_subhypergraph(cur, verts)


def _vertex_degrees(n: int, edges: Sequence[Triple]) -> List[int]:
    deg = [0] * n
    for a, b, c in edges:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
    return deg


def build_neighborhood(
    n: int,
    cur_edges: List[Triple],
    all_triples: List[Triple],
    mode: str,
    rng: random.Random,
    max_free: int = 240,
) -> Tuple[List[Triple], List[Triple], Optional[int]]:
    """Build (fixed1, free, optional_max_deg) for one LNS iteration."""
    cur_set = set(cur_edges)
    non_cur = [t for t in all_triples if t not in cur_set]
    deg = _vertex_degrees(n, cur_edges)
    max_v = max(range(n), key=lambda v: deg[v])
    sd = star_degree(n)

    if mode == "full_augment":
        # Drop a few random edges (or 0 on first call) and try ALL surviving non-cur triples.
        drop_k = rng.choice([0, 4, 8, 12])
        if drop_k == 0 or drop_k >= len(cur_edges):
            unfix_cur: List[Triple] = []
        else:
            unfix_cur = rng.sample(cur_edges, drop_k)
        unfix_cur_set = set(unfix_cur)
        fixed1 = [t for t in cur_edges if t not in unfix_cur_set]
        # Note: solve_sub_ilp prunes conflicts with fixed1 automatically; pass all non_cur
        # if total is manageable, else sample heavily around vertices of unfix_cur.
        if len(non_cur) <= 500:
            free = unfix_cur + non_cur
        else:
            touched = {v for t in unfix_cur for v in t}
            near = [t for t in non_cur if len(touched.intersection(t)) >= 2]
            far = [t for t in non_cur if len(touched.intersection(t)) < 2]
            rng.shuffle(near)
            rng.shuffle(far)
            cap_add = max(120, max_free - len(unfix_cur))
            free = unfix_cur + (near + far)[:cap_add]
        return fixed1, free, None

    if mode == "star_block_trade":
        # Pick a subset W of 5..7 vertices excluding max_v.
        # Unfix all star edges {max_v, x, y} with x, y in W, plus all non-star edges
        # with >= 2 vertices in W. Jointly trades off star edges vs dense blocks!
        others = [v for v in range(n) if v != max_v]
        w_size = min(len(others), rng.choice([5, 6, 7]))
        W = set(rng.sample(others, w_size))
        free_set: Set[Triple] = set()
        for t in all_triples:
            if max_v in t:
                rem = [v for v in t if v != max_v]
                if rem[0] in W and rem[1] in W:
                    free_set.add(t)
            else:
                if sum(1 for v in t if v in W) >= 2:
                    free_set.add(t)
        # Also include all current non-star edges so matching can reorganize.
        for t in cur_edges:
            if max_v not in t:
                free_set.add(t)
        free = sorted(free_set)
        if len(free) > max_free:
            in_cur = [t for t in free if t in cur_set]
            out_cur = [t for t in free if t not in cur_set]
            rng.shuffle(out_cur)
            free = in_cur + out_cur[: max(40, max_free - len(in_cur))]
        free_set = set(free)
        fixed1 = [t for t in cur_edges if t not in free_set]
        # Occasionally cap max_deg < star_degree to force escaping star+matching.
        cap_deg = (sd - rng.choice([1, 2, 4, 6])) if rng.random() < 0.4 else None
        return fixed1, free, cap_deg

    if mode == "vertex_subset":
        # Pick 3 or 4 vertices and unfix triples sharing >= 2 vertices with them.
        k = 4 if n <= 13 else rng.choice([3, 4])
        # Bias slightly toward highest/lowest degree vertices.
        order = sorted(range(n), key=lambda v: deg[v], reverse=True)
        if rng.random() < 0.5:
            V_sub = set(rng.sample(order[: min(n, k + 3)], k))
        else:
            V_sub = set(rng.sample(range(n), k))
        free = [t for t in all_triples if sum(1 for v in t if v in V_sub) >= 2]
        if len(free) > max_free:
            in_cur = [t for t in free if t in cur_set]
            out_cur = [t for t in free if t not in cur_set]
            rng.shuffle(in_cur)
            rng.shuffle(out_cur)
            take_in = min(len(in_cur), max_free // 2)
            free = in_cur[:take_in] + out_cur[: max_free - take_in]
        free_set = set(free)
        fixed1 = [t for t in cur_edges if t not in free_set]
        return fixed1, free, None

    if mode == "line_break":
        # Detect dense 5-blocks (K_5^(3) lines, as in PG(2,4)-k pts) and unfix 1-3 lines
        # or a 6..8 vertex cluster together with missing triples so LNS can escape locked
        # 5-line basins (including n=15..19 design seeds).
        pair_count: Dict[Tuple[int, int], int] = {}
        for a, b, c in cur_edges:
            pair_count[(a, b)] = pair_count.get((a, b), 0) + 1
            pair_count[(a, c)] = pair_count.get((a, c), 0) + 1
            pair_count[(b, c)] = pair_count.get((b, c), 0) + 1
        hot_pairs = [p for p, cnt in pair_count.items() if cnt >= 2]
        if hot_pairs:
            # Pick 1 or 2 hot pairs to span 1-2 intersecting or disjoint 5-lines.
            num_lines = rng.choice([1, 2])
            W: Set[int] = set()
            for _ in range(num_lines):
                p0 = rng.choice(hot_pairs)
                W.update(p0)
                for a, b, c in cur_edges:
                    if p0[0] in (a, b, c) and p0[1] in (a, b, c):
                        W.update((a, b, c))
                if len(W) >= 8:
                    break
            # Add 1-2 extra vertices to allow cross-line reconfiguration.
            others = [v for v in range(n) if v not in W]
            if others and len(W) < 8:
                W.update(rng.sample(others, min(len(others), 2)))
            free_set: Set[Triple] = {
                t for t in all_triples if sum(1 for v in t if v in W) >= 2
            }
            free = sorted(free_set)
            if len(free) > max_free:
                in_cur = [t for t in free if t in cur_set]
                out_cur = [t for t in free if t not in cur_set]
                rng.shuffle(in_cur)
                rng.shuffle(out_cur)
                take_in = min(len(in_cur), max_free // 2)
                free = in_cur[:take_in] + out_cur[: max_free - take_in]
            free_set = set(free)
            fixed1 = [t for t in cur_edges if t not in free_set]
            return fixed1, free, None

    # Default: "random_lns" (25-40% neighborhood).
    frac_cur = rng.uniform(0.22, 0.38)
    k_cur = max(6, min(len(cur_edges), int(len(cur_edges) * frac_cur), max_free // 2))
    unfix_cur = rng.sample(cur_edges, k_cur)
    k_non = min(len(non_cur), max_free - k_cur)
    unfix_non = rng.sample(non_cur, k_non) if k_non > 0 else []
    unfix_cur_set = set(unfix_cur)
    fixed1 = [t for t in cur_edges if t not in unfix_cur_set]
    free = unfix_cur + unfix_non
    return fixed1, free, None


def run_lns_on_seed(
    n: int,
    seed_label: str,
    init_edges: List[Triple],
    all_triples: List[Triple],
    *,
    num_iters: int,
    step_time_limit: float,
    force_nonstar_first: bool,
    rng: random.Random,
) -> Dict[str, Any]:
    """Run multi-neighborhood ILP-LNS from a single initial family on [n]."""
    cur = list(init_edges)
    best_edges = list(cur)
    best_m = len(best_edges)
    best_nonstar_edges: Optional[List[Triple]] = list(cur) if is_non_star(n, cur) else None
    best_nonstar_m = len(best_nonstar_edges) if best_nonstar_edges is not None else 0

    sd = star_degree(n)
    stagnation = 0
    modes = ["full_augment", "line_break", "vertex_subset", "star_block_trade", "random_lns"]
    t_start = time.perf_counter()

    for it in range(num_iters):
        if it == 0 and force_nonstar_first:
            mode = "star_block_trade"
        elif it == 0 and not force_nonstar_first:
            mode = "full_augment"
        else:
            mode = modes[it % len(modes)]

        max_free = 260 if n <= 14 else 220
        fixed1, free, cap_deg = build_neighborhood(
            n, cur, all_triples, mode=mode, rng=rng, max_free=max_free
        )

        # Force escape from star basin on first step if requested, or when stagnating on star.
        if (it == 0 and force_nonstar_first) or (
            stagnation >= 4 and not is_non_star(n, cur)
        ):
            cap_deg = sd - rng.choice([2, 4, 6, 8])

        # Tiny random perturbation preserves exact integer cardinality optimality while
        # walking across equal-size plateaus.
        eps_scale = 0.25 / max(1, len(free))
        weights = {t: 1.0 + rng.uniform(-eps_scale, eps_scale) for t in free}

        # When doing an explicit ruin/escape step on stagnation, temporarily drop a few edges.
        if stagnation >= 5 and cap_deg is None:
            drop_cnt = min(len(fixed1), 5)
            if drop_cnt > 0:
                ruin = set(rng.sample(fixed1, drop_cnt))
                fixed1 = [t for t in fixed1 if t not in ruin]
            stagnation = 0

        res = solve_sub_ilp(
            n=n,
            fixed1_edges=fixed1,
            free_edges=free,
            max_deg=cap_deg,
            weights=weights,
            threads=2,
            time_limit_s=step_time_limit,
        )

        if res["edges"] is None:
            stagnation += 1
            continue

        cand = _to_tuples(res["edges"])
        cand_m = len(cand)
        cand_ns = is_non_star(n, cand)

        # Acceptance: always accept if >= cur (plateau walk), OR if this was a deliberate
        # non-star escape step and cand_m >= len(cur) - 4.
        if cand_m >= len(cur):
            if cand_m > len(cur):
                stagnation = 0
            else:
                stagnation += 1
            cur = cand
        elif cap_deg is not None and cand_m >= len(cur) - 4:
            cur = cand
            stagnation = 0
        else:
            stagnation += 1

        if cand_m > best_m:
            best_m = cand_m
            best_edges = cand
        if cand_ns and cand_m > best_nonstar_m:
            best_nonstar_m = cand_m
            best_nonstar_edges = cand

        # Immediately stop early if we beat YE(n)!
        if best_m > ye_bound(n):
            break

    elapsed = round(time.perf_counter() - t_start, 2)
    return {
        "n": n,
        "seed": seed_label,
        "init_m": len(init_edges),
        "best_m": best_m,
        "best_edges": [list(t) for t in best_edges],
        "best_degrees": degree_sequence(n, best_edges),
        "best_non_star": is_non_star(n, best_edges),
        "best_nonstar_m": best_nonstar_m,
        "best_nonstar_edges": [list(t) for t in best_nonstar_edges] if best_nonstar_edges else None,
        "best_nonstar_degrees": degree_sequence(n, best_nonstar_edges) if best_nonstar_edges else None,
        "iters": num_iters,
        "seconds": elapsed,
    }


def load_pg_ag_bases() -> Tuple[List[Triple], List[Triple]]:
    """Load PG(2,4) (n=21, m=210) and AG(2,5) (n=25, m=300) from witnesses/."""
    _, pg_raw = load_edges_from_json(WITNESSES_DIR / "t3_n21_construction_210.json")
    _, ag_raw = load_edges_from_json(WITNESSES_DIR / "t3_n25_construction_300.json")
    return _to_tuples(pg_raw), _to_tuples(ag_raw)


def gather_best_seeds_for_n(n: int) -> List[Tuple[str, List[Triple]]]:
    """Gather diverse non-star seeds for n: top design seed, top symmetric seed, top extend seed."""
    sd = star_degree(n)
    source_groups = [
        ("designs", [WORKSPACE_ROOT / "search" / "designs" / "seeds"]),
        ("symmetric", [WORKSPACE_ROOT / "search" / "symmetric" / "seeds"]),
        ("extend", [SEEDS_DIR]),
    ]
    selected: List[Tuple[str, List[Triple]]] = []
    seen: Set[Tuple[int, Tuple[int, ...]]] = set()

    for grp_name, dirs in source_groups:
        grp_items: List[Tuple[str, List[Triple], int]] = []
        for d in dirs:
            if not d.exists():
                continue
            for p in sorted(d.glob("*.json")):
                try:
                    pn, edges = load_edges_from_json(p)
                    if pn == n and edges:
                        tups = _to_tuples(edges)
                        degs = degree_sequence(n, tups)
                        if degs[0] < sd:
                            grp_items.append((f"{grp_name}/{p.stem}", tups, degs[0]))
                except Exception:
                    continue
        if not grp_items:
            continue
        # For designs and symmetric, prioritize best low-degree seed (max_deg <= sd // 2)
        # so design/group structures are not crowded out by near-star families.
        low_deg = [x for x in grp_items if x[2] <= sd // 2]
        pool = low_deg if (grp_name in ("designs", "symmetric") and low_deg) else grp_items
        pool.sort(key=lambda x: len(x[1]), reverse=True)
        for label, tups, _ in pool:
            sig = (len(tups), tuple(degree_sequence(n, tups)))
            if sig not in seen:
                seen.add(sig)
                selected.append((label, tups))
                break
    return selected


def main() -> int:
    start_n = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    rng = random.Random(6432026 + start_n)
    pg21, ag25 = load_pg_ag_bases()

    out_path = EXTEND_DIR / "ilp_lns_results.json"
    all_results: Dict[str, Any] = {}
    notable: List[Dict[str, Any]] = []
    if start_n > 10 and out_path.exists():
        with open(out_path, encoding="utf-8") as fh:
            prev = json.load(fh)
        all_results = prev.get("by_n", {})
        notable = prev.get("notable", [])

    # Process n = start_n..19 (prioritizing both small n=10..13 and PG(2,4)-adjacent n=16..19).
    for n in range(start_n, 20):
        ye = ye_bound(n)
        all_triples = list(combinations(range(n), 3))
        print(f"\n[Approach 2b] === ILP-LNS for n={n} (YE({n})={ye}, C(n,3)={len(all_triples)}) ===", flush=True)

        starts: List[Tuple[str, List[Triple], bool]] = []

        # Start 1: Best greedy vertex deletion of PG(2,4) down to n (try 5 random tie-breaks, pick max edges).
        best_pg = max(
            (greedy_delete_to_n(21, pg21, n, rng) for _ in range(5)),
            key=len,
        )
        starts.append(("pg24_del", best_pg, False))

        # Start 2: Best greedy vertex deletion of AG(2,5) down to n (for n >= 14).
        if n >= 14:
            best_ag = max(
                (greedy_delete_to_n(25, ag25, n, rng) for _ in range(5)),
                key=len,
            )
            starts.append(("ag25_del", best_ag, False))

        # Start 3: Star+matching with forced star-breaking first move.
        sm = _to_tuples(star_matching_edges(n))
        starts.append(("star_break", sm, True))

        # Start 4: Best external / Approach 1b / 2a non-star seeds for n.
        for slabel, sedges in gather_best_seeds_for_n(n):
            starts.append((slabel, sedges, False))

        n_runs: List[Dict[str, Any]] = []
        best_overall_m = 0
        best_nonstar_m = 0
        best_nonstar_degs = None

        iters_per_start = 10
        step_lim = 6.0 if n >= 18 else (8.0 if n <= 15 else 10.0)

        for slabel, init_edges, force_ns in starts:
            print(
                f"[Approach 2b] n={n} seed={slabel} init_m={len(init_edges)} "
                f"(non_star={is_non_star(n, init_edges)}, iters={iters_per_start})...",
                flush=True,
            )
            run = run_lns_on_seed(
                n,
                slabel,
                init_edges,
                all_triples,
                num_iters=iters_per_start,
                step_time_limit=step_lim,
                force_nonstar_first=force_ns,
                rng=rng,
            )

            b_edges = run.pop("best_edges")
            bns_edges = run.pop("best_nonstar_edges")

            if run["best_m"] > best_overall_m:
                best_overall_m = run["best_m"]
            if run["best_nonstar_m"] > best_nonstar_m:
                best_nonstar_m = run["best_nonstar_m"]
                best_nonstar_degs = run["best_nonstar_degrees"]
                if bns_edges:
                    sp = SEEDS_DIR / f"lns_best_nonstar_n{n}_m{best_nonstar_m}.json"
                    save_witness_payload(
                        sp, n, bns_edges, method=f"ILP-LNS from {slabel}"
                    )

            # Verify & promote any beating family or non-star YE(n) family!
            if run["best_m"] > ye:
                ver = save_and_verify_candidate(
                    n=n,
                    edges=b_edges,
                    method=f"exact HiGHS ILP-LNS from {slabel}",
                    tag=f"lns_{slabel.replace('/', '_')}",
                    promote_to_witnesses=True,
                )
                run["verification_beat"] = ver
                notable.append({"n": n, "type": "BEATS_YE", "seed": slabel, "verification": ver})
                print(f"[Approach 2b] *** BEATS YE({n})={ye}: m={run['best_m']} -> {ver}", flush=True)

            if bns_edges is not None and run["best_nonstar_m"] >= ye:
                ver = save_and_verify_candidate(
                    n=n,
                    edges=bns_edges,
                    method=f"non-star exact HiGHS ILP-LNS from {slabel}",
                    tag=f"lns_ns_{slabel.replace('/', '_')}",
                    promote_to_witnesses=True,
                )
                run["verification_nonstar"] = ver
                notable.append({"n": n, "type": "NONSTAR_YE", "seed": slabel, "verification": ver})
                print(
                    f"[Approach 2b] *** NON-STAR >= YE({n})={ye}: m={run['best_nonstar_m']} "
                    f"degs={run['best_nonstar_degrees']} -> {ver}",
                    flush=True,
                )

            print(
                f"[Approach 2b] n={n} seed={slabel}: {run['init_m']} -> best={run['best_m']} "
                f"(best_nonstar={run['best_nonstar_m']}, degs={run['best_nonstar_degrees']}, {run['seconds']}s)",
                flush=True,
            )
            n_runs.append(run)

        all_results[str(n)] = {
            "n": n,
            "ye": ye,
            "best_m": best_overall_m,
            "best_nonstar_m": best_nonstar_m,
            "best_nonstar_degrees": best_nonstar_degs,
            "runs": n_runs,
        }
        # Checkpoint after every n.
        out_path = EXTEND_DIR / "ilp_lns_results.json"
        with open(out_path, "w", encoding="utf-8") as fh:
            json.dump({"by_n": all_results, "notable": notable}, fh, indent=2)

    print("\n[Approach 2b] Completed ILP-LNS across n=10..19.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
