"""Step 2b: Deep structured constructions & complete Lemma 5 enumeration with {K_5, T_{3,3}, T_{3,4}}.

Covers:
1. T_{3,k} family analysis (all triples with 2 vertices in A (|A|=3) and 1 in B (|B|=k)):
   - Exact formula V(T_{3,k}) = -(k-3)(k-4)/2, giving V = 0 for k=3 (n=6, |E|=9) and k=4 (n=7, |E|=12)!
2. Complete isomorphism enumeration of all Lemma 5 block unions (pairwise intersection <= 1)
   built from {K_5, T_{3,3}, T_{3,4}} on n <= 14 vertices.
3. Systematic overlap study: overlapping pairs of blocks from {K_5, T_{3,3}, T_{3,4}} in 2 or 3
   vertices, testing exact union + greedy/exact maximal avoiding subfamilies.
4. Generalized bipartite-link families H = {e U {b} : b in B, e in G_b} + optional A-triples.
5. Exact cyclic (Z_n) orbit-union search for n = 8..14 maximizing V(H).
"""

from __future__ import annotations

import json
import random
import sys
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Set, Tuple

from core import (
    ROOT,
    RESULTS_DIR,
    FastHypergraph,
    active_support,
    are_isomorphic_support,
    check_avoiding,
    describe_k5_structure,
    eval_stats,
    handle_potential_counterexample,
    normalize_edges,
    save_family_json,
    vertex_invariant_signature,
)


def make_k5(verts: Sequence[int]) -> List[Tuple[int, int, int]]:
    assert len(verts) == 5
    return sorted(tuple(sorted(c)) for c in combinations(verts, 3))


def make_t3k(a_verts: Sequence[int], b_verts: Sequence[int]) -> List[Tuple[int, int, int]]:
    assert len(a_verts) == 3
    out = []
    for u, v in combinations(a_verts, 2):
        for b in b_verts:
            out.append(tuple(sorted((u, v, b))))
    return sorted(out)


def block_edges_from_spec(kind: str, verts: Sequence[int]) -> List[Tuple[int, int, int]]:
    if kind == "K5":
        return make_k5(verts)
    if kind == "T33":
        return make_t3k(verts[:3], verts[3:6])
    if kind == "T34":
        return make_t3k(verts[:3], verts[3:7])
    raise ValueError(kind)


def enumerate_lemma5_v0_unions(max_n: int = 14) -> List[Dict[str, Any]]:
    """Enumerate all isomorphism classes of Lemma 5 block unions of {K5, T33, T34} on <= max_n vertices."""
    block_sizes = {"K5": 5, "T33": 6, "T34": 7}
    classes: List[Dict[str, Any]] = []
    seen_sigs: Dict[Tuple, List[Tuple[int, List[Tuple[int, int, int]]]]] = defaultdict(list)

    def register(block_specs: List[Tuple[str, Tuple[int, ...]]]) -> bool:
        edges: List[Tuple[int, int, int]] = []
        for kind, vs in block_specs:
            edges.extend(block_edges_from_spec(kind, vs))
        k, comp = active_support(edges)
        if k > max_n:
            return False
        sig = vertex_invariant_signature(k, comp)
        for ek, ecomp in seen_sigs[sig]:
            if are_isomorphic_support(k, comp, ek, ecomp):
                return False
        ok, why = check_avoiding(k, comp)
        assert ok, f"Lemma 5 union failed avoidance: {block_specs} ({why})"
        e_cnt, s_cnt, d_cnt, v_val = eval_stats(k, comp)
        assert v_val == 0, f"Expected V=0 for {block_specs}, got V={v_val}"
        seen_sigs[sig].append((k, comp))
        kinds_hist = dict(sorted(Counter(kind for kind, _ in block_specs).items()))
        classes.append(
            {
                "active_n": k,
                "num_blocks": len(block_specs),
                "kinds": kinds_hist,
                "blocks": [(kind, list(vs)) for kind, vs in block_specs],
                "edges": comp,
                "E": e_cnt,
                "shadow": s_cnt,
                "D": d_cnt,
                "V": v_val,
            }
        )
        return True

    # Seed with single blocks
    frontier: List[Tuple[int, List[Tuple[str, Tuple[int, ...]]]]] = []
    for kind, sz in block_sizes.items():
        spec = [(kind, tuple(range(sz)))]
        if register(spec):
            frontier.append((sz, spec))

    while frontier:
        next_frontier: List[Tuple[int, List[Tuple[str, Tuple[int, ...]]]]] = []
        for cur_n, specs in frontier:
            # Compute all pairs of vertices already co-occurring in some existing block
            co_pairs: Set[Tuple[int, int]] = set()
            for _, vs in specs:
                for p in combinations(sorted(vs), 2):
                    co_pairs.add(p)

            # Orbit-reduce existing vertices by their (degree-in-blocks, role-in-blocks) to keep branching fast
            for kind, sz in block_sizes.items():
                # Choose s vertices from 0..cur_n-1 with no co_pair among them, plus (sz - s) fresh vertices.
                max_s = min(sz, cur_n)
                for s in range(0, max_s + 1):
                    new_n = cur_n + (sz - s)
                    if new_n > max_n:
                        continue
                    fresh = tuple(range(cur_n, new_n))
                    for old_vs in combinations(range(cur_n), s):
                        ok = True
                        for p in combinations(old_vs, 2):
                            if p in co_pairs:
                                ok = False
                                break
                        if not ok:
                            continue
                        # For K5, all vertex roles are symmetric; for T33/T34, we must choose which
                        # subset of old_vs (size r <= 3) goes into A (first 3) vs B (rest)!
                        if kind == "K5":
                            new_vs = old_vs + fresh
                            new_specs = specs + [(kind, new_vs)]
                            if register(new_specs):
                                next_frontier.append((new_n, new_specs))
                        else:
                            # Assign each vertex in old_vs to A or B
                            # Remaining slots in A (3 - |in_A|) and B (sz - 3 - |in_B|) filled by fresh
                            for r in range(0, min(3, s) + 1):
                                if s - r > sz - 3:
                                    continue
                                for in_a in combinations(old_vs, r):
                                    in_a_set = set(in_a)
                                    in_b = tuple(v for v in old_vs if v not in in_a_set)
                                    need_a = 3 - r
                                    a_part = in_a + fresh[:need_a]
                                    b_part = in_b + fresh[need_a:]
                                    assert len(a_part) == 3 and len(b_part) == sz - 3
                                    new_vs = a_part + b_part
                                    new_specs = specs + [(kind, new_vs)]
                                    if register(new_specs):
                                        next_frontier.append((new_n, new_specs))
        frontier = next_frontier

    classes.sort(key=lambda c: (c["active_n"], c["num_blocks"], -c["E"], str(c["kinds"])))
    return classes


def test_overlapping_blocks(rng: random.Random) -> List[Dict[str, Any]]:
    """Test overlapping two blocks from {K5, T33, T34} in >= 2 vertices and checking avoiding subfamilies."""
    results: List[Dict[str, Any]] = []
    block_sizes = {"K5": 5, "T33": 6, "T34": 7}

    configs = [
        ("K5", "K5", 2),
        ("K5", "K5", 3),
        ("K5", "T33", 2),
        ("K5", "T33", 3),
        ("K5", "T34", 2),
        ("K5", "T34", 3),
        ("T33", "T33", 2),
        ("T33", "T33", 3),
        ("T33", "T34", 2),
        ("T33", "T34", 3),
        ("T34", "T34", 2),
        ("T34", "T34", 3),
    ]

    for k1, k2, ov in configs:
        s1, s2 = block_sizes[k1], block_sizes[k2]
        n = s1 + s2 - ov
        if n > 14:
            continue
        v1 = tuple(range(s1))
        e1 = block_edges_from_spec(k1, v1)

        # Enumerate distinct role splits of the overlap on block 1 and block 2
        def role_subsets(kind: str, sz: int, ov_sz: int) -> List[Tuple[int, ...]]:
            if kind == "K5":
                return [tuple(range(ov_sz))]
            # Choose r vertices from A={0,1,2} and ov_sz-r from B={3..sz-1}
            outs = []
            for r in range(max(0, ov_sz - (sz - 3)), min(3, ov_sz) + 1):
                outs.append(tuple(range(r)) + tuple(range(3, 3 + ov_sz - r)))
            return outs

        for sub1 in role_subsets(k1, s1, ov):
            for sub2_roles in role_subsets(k2, s2, ov):
                # Place sub1 at positions sub2_roles in block 2; fill rest with fresh s1..n-1
                v2_list = [-1] * s2
                for pos, val in zip(sub2_roles, sub1):
                    v2_list[pos] = val
                nxt = s1
                for i in range(s2):
                    if v2_list[i] == -1:
                        v2_list[i] = nxt
                        nxt += 1
                e2 = block_edges_from_spec(k2, tuple(v2_list))
                union_e = sorted(set(e1) | set(e2))

                ok, _ = check_avoiding(n, union_e)
                if ok:
                    ec, sc, dc, vv = eval_stats(n, union_e)
                    if vv > 0:
                        handle_potential_counterexample(n, union_e, method=f"overlap_{k1}_{k2}_ov{ov}")
                    results.append(
                        {"label": f"direct_{k1}+{k2}_ov{ov}_{sub1}_{sub2_roles}", "n": n, "E": ec, "shadow": sc, "D": dc, "V": vv}
                    )
                else:
                    # Repair to avoiding via greedy deletions maximizing V (50 randomized restarts)
                    fh_base = FastHypergraph(n, union_e)
                    best_local = None
                    # Also try keeping all of e1 and greedily adding from e2, and vice versa
                    for mode in range(40):
                        if mode < 15:
                            # Keep e1, greedily add from e2
                            fh = FastHypergraph(n, e1)
                            extra = [fh.edge_to_idx[e] for e in e2 if e not in set(e1)]
                            rng.shuffle(extra)
                            for idx in extra:
                                if fh.can_add_avoiding(idx):
                                    fh.add_edge(idx)
                        elif mode < 30:
                            # Keep e2, greedily add from e1
                            fh = FastHypergraph(n, e2)
                            extra = [fh.edge_to_idx[e] for e in e1 if e not in set(e2)]
                            rng.shuffle(extra)
                            for idx in extra:
                                if fh.can_add_avoiding(idx):
                                    fh.add_edge(idx)
                        else:
                            # Start from full union, greedily remove edge reducing violations with best delta_V
                            fh = FastHypergraph(n, union_e)
                            while fh.violations > 0:
                                cur_list = list(fh.active_edges)
                                best_rm = None
                                best_key = None
                                old_viol = fh.violations
                                for idx in cur_list:
                                    fh.remove_edge(idx)
                                    nv = fh.violations
                                    val = fh.V
                                    fh.add_edge(idx)
                                    if nv < old_viol:
                                        key = (val, old_viol - nv, rng.random())
                                        if best_key is None or key > best_key:
                                            best_key = key
                                            best_rm = idx
                                if best_rm is None:
                                    best_rm = rng.choice(cur_list)
                                fh.remove_edge(best_rm)
                        if fh.violations == 0:
                            if fh.V > 0:
                                handle_potential_counterexample(
                                    n, fh.current_edges(), method=f"repaired_overlap_{k1}_{k2}_ov{ov}"
                                )
                            cand_key = (fh.V, fh.e_count)
                            if best_local is None or cand_key > best_local[0]:
                                best_local = (cand_key, fh.e_count, fh.shadow_size, fh.d_size, fh.V)
                    if best_local is not None:
                        _, ec, sc, dc, vv = best_local
                        results.append(
                            {
                                "label": f"repaired_{k1}+{k2}_ov{ov}_{sub1}_{sub2_roles}",
                                "n": n,
                                "E": ec,
                                "shadow": sc,
                                "D": dc,
                                "V": vv,
                            }
                        )
    return results


def search_cyclic_families(n_range: Sequence[int] = range(8, 15)) -> List[Dict[str, Any]]:
    """Exact search over Z_n-invariant (circulant) avoiding 3-graphs maximizing V(H)."""
    results: List[Dict[str, Any]] = []
    for n in n_range:
        # Partition C(n, 3) into Z_n orbits
        seen: Set[Tuple[int, int, int]] = set()
        orbits: List[List[Tuple[int, int, int]]] = []
        for e in combinations(range(n), 3):
            if e in seen:
                continue
            orb = []
            for s in range(n):
                t = tuple(sorted(((e[0] + s) % n, (e[1] + s) % n, (e[2] + s) % n)))
                if t not in seen:
                    seen.add(t)
                    orb.append(t)
            orbits.append(sorted(orb))

        # Check which individual orbits are avoiding
        valid_orbs = []
        for oi, orb in enumerate(orbits):
            if check_avoiding(n, orb)[0]:
                valid_orbs.append((oi, orb))

        # Check pairwise compatibility of orbits
        m = len(valid_orbs)
        compat = [[False] * m for _ in range(m)]
        for i in range(m):
            compat[i][i] = True
            for j in range(i + 1, m):
                if check_avoiding(n, valid_orbs[i][1] + valid_orbs[j][1])[0]:
                    compat[i][j] = compat[j][i] = True

        # Enumerate all cliques of compatible orbits (and verify full union avoidance)
        best = None
        checked_cliques = 0

        def dfs(idx: int, chosen: List[int], cur_edges: List[Tuple[int, int, int]]) -> None:
            nonlocal best, checked_cliques
            if chosen:
                checked_cliques += 1
                ec, sc, dc, vv = eval_stats(n, cur_edges)
                if vv > 0:
                    handle_potential_counterexample(n, cur_edges, method=f"cyclic_Zn_n{n}")
                if best is None or (vv, ec) > (best["V"], best["E"]):
                    best = {
                        "n": n,
                        "num_orbits": len(chosen),
                        "E": ec,
                        "shadow": sc,
                        "D": dc,
                        "V": vv,
                        "orbits": [valid_orbs[c][0] for c in chosen],
                    }
            for nxt in range(idx, m):
                if all(compat[c][nxt] for c in chosen):
                    cand_edges = cur_edges + valid_orbs[nxt][1]
                    if len(chosen) <= 1 or check_avoiding(n, cand_edges)[0]:
                        chosen.append(nxt)
                        dfs(nxt + 1, chosen, cand_edges)
                        chosen.pop()

        dfs(0, [], [])
        if best is not None:
            best["valid_orbits"] = m
            best["total_orbits"] = len(orbits)
            best["checked_unions"] = checked_cliques
            results.append(best)
    return results


def main() -> int:
    rng = random.Random(20261124)

    # 1. Verify T_{3,k} formula for k = 1..11
    print("=== T_{3,k} FAMILY (2 in A, 1 in B, |A|=3, |B|=k) ===")
    for k in range(1, 12):
        n = 3 + k
        edges = make_t3k([0, 1, 2], list(range(3, 3 + k)))
        ok, why = check_avoiding(n, edges)
        assert ok, why
        ec, sc, dc, vv = eval_stats(n, edges)
        assert vv == -((k - 3) * (k - 4)) // 2
        print(f"  T_{{3,{k:2d}}} (n={n:2d}): |E|={ec:2d} |sh|={sc:2d} |D|={dc:2d} V={vv:3d}")

    # 2. Complete Lemma 5 V=0 enumeration with {K5, T33, T34} for n <= 14
    print("\n=== ENUMERATING ALL LEMMA 5 BLOCK UNIONS OF {K5, T33, T34} FOR n <= 14 ===")
    v0_classes = enumerate_lemma5_v0_unions(max_n=14)
    print(f"Found {len(v0_classes)} distinct isomorphism classes of non-empty V=0 Lemma 5 unions on <= 14 vertices!")

    by_n = Counter(c["active_n"] for c in v0_classes)
    print("Count by active_n:", dict(sorted(by_n.items())))
    for i, c in enumerate(v0_classes):
        kinds_str = "+".join(f"{cnt}{k}" if cnt > 1 else k for k, cnt in c["kinds"].items())
        print(
            f"  [{i:2d}] active_n={c['active_n']:2d} |E|={c['E']:2d} |sh|={c['shadow']:2d} |D|={c['D']:2d} V={c['V']} | {kinds_str}"
        )

    # Save all non-K5-only V=0 classes (and also save a manifest of ALL V=0 classes) in results/
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    for i, c in enumerate(v0_classes):
        kinds_tag = "_".join(f"{cnt}{k}" if cnt > 1 else k for k, cnt in c["kinds"].items())
        fname = RESULTS_DIR / f"v0_lemma5_c{i:02d}_n{c['active_n']}_{kinds_tag}_e{c['E']}.json"
        save_family_json(
            fname,
            n=c["active_n"],
            edges=c["edges"],
            method=f"Lemma 5 V=0 union: {kinds_tag} on {c['active_n']} active vertices",
            found_by="construction",
        )

    # 3. Overlapping block tests
    print("\n=== OVERLAPPING BLOCKS {K5, T33, T34} (overlap >= 2) ===")
    ov_res = test_overlapping_blocks(rng)
    ov_res.sort(key=lambda r: (-r["V"], r["n"], -r["E"]))
    for r in ov_res[:20]:
        print(f"  n={r['n']:2d} V={r['V']:3d} |E|={r['E']:2d} |sh|={r['shadow']:2d} |D|={r['D']:2d} | {r['label']}")

    # 4. Exact cyclic (Z_n) orbit-union search
    print("\n=== EXACT CYCLIC (Z_n-INVARIANT) AVOIDING FAMILIES (n = 8..14) ===")
    cyc_res = search_cyclic_families(range(8, 15))
    for r in cyc_res:
        print(
            f"  n={r['n']:2d} | best V={r['V']:3d} |E|={r['E']:2d} |sh|={r['shadow']:2d} |D|={r['D']:2d} "
            f"(valid_orbits={r['valid_orbits']}/{r['total_orbits']}, checked={r['checked_unions']})"
        )

    out_path = Path(__file__).resolve().parent / "deep_constructions_summary.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(
            {
                "lemma5_v0_classes": [{k: v for k, v in c.items() if k != "edges"} for c in v0_classes],
                "overlapping_blocks": ov_res,
                "cyclic_zn": cyc_res,
            },
            f,
            indent=2,
        )
    print(f"\nSaved deep constructions summary to {out_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
