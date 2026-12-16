"""Cross-check exact ILP models against exhaustive enumeration for n = 3..6
and benchmark HiGHS settings on n = 7.
"""
from __future__ import annotations

from itertools import combinations, product
import time

from search.hunt_exact.exact_ilp import (
    CERTIFIED_G,
    all_labeled_copies,
    canonical_form,
    compute_stats,
    describe_structure,
    enumerate_triples,
    is_avoiding,
    solve_once,
)
from tools.verify import zhang_stats


def brute_force_n345(n: int) -> None:
    edges_all = enumerate_triples(n)
    m = len(edges_all)
    v_ge_0_classes = set()
    max_e_v0 = -1
    max_v_nonempty = -999
    max_v_full = -999
    max_v_non_k5 = -999
    k5_canon = canonical_form(n, list(combinations(range(5), 3))) if n >= 5 else None

    for mask in range(1, 1 << m):
        fam = [edges_all[i] for i in range(m) if (mask >> i) & 1]
        e, s, d, v = compute_stats(fam)
        if v > max_v_nonempty:
            max_v_nonempty = v
        if v >= 0:
            c = canonical_form(n, fam)
            v_ge_0_classes.add(c)
            if e > max_e_v0:
                max_e_v0 = e
        verts = set(x for t in fam for x in t)
        if len(verts) == n and v > max_v_full:
            max_v_full = v
        if k5_canon is None or canonical_form(n, fam) != k5_canon:
            if v > max_v_non_k5:
                max_v_non_k5 = v
    print(
        f"[BRUTE n={n}] total_nonempty={(1<<m)-1} "
        f"max_V_nonempty={max_v_nonempty} max_E(V>=0)={max_e_v0} "
        f"classes(V>=0)={len(v_ge_0_classes)} max_V_full={max_v_full} "
        f"max_V_non_K5={max_v_non_k5}"
    )
    for c in sorted(v_ge_0_classes):
        print("   class:", describe_structure(n, c)["label"])


def brute_force_n6() -> None:
    """Exhaustively enumerate ALL 255,879 avoiding families on n = 6."""
    t0 = time.perf_counter()
    # Partition the 20 triples into 10 complementary pairs.
    pairs = []
    first = 0
    for p in combinations(range(1, 6), 2):
        a = (first, p[0], p[1])
        b = tuple(x for x in range(6) if x not in a)
        pairs.append((a, b))
    assert len(pairs) == 10

    # Precompute bitmasks for pairs (15 pairs) and D-set witnesses.
    # For speed, compute shadow and D with integer bitmasks!
    pair_list = list(combinations(range(6), 2))
    pair_bit = {p: (1 << i) for i, p in enumerate(pair_list)}

    edge_shadow_mask = []
    # Map each pair (a, b) to list of (edge_idx, x) -> for D(H).
    all_20 = [a for a, _ in pairs] + [b for _, b in pairs]
    for u, v, w in all_20:
        edge_shadow_mask.append(pair_bit[(u, v)] | pair_bit[(u, w)] | pair_bit[(v, w)])

    # For each edge in pairs[i]: choice 0=none, 1=A, 2=B, 3=both (at most one i has 3).
    # We'll iterate over:
    #   case A: no pair has both -> 3^10 = 59,049
    #   case B: pair k has both (k=0..9), others in {0,1,2} -> 10 * 3^9 = 196,830
    pair_shadow_opts = []
    pair_edges_opts = []
    for i, (a, b) in enumerate(pairs):
        sa = edge_shadow_mask[i]
        sb = edge_shadow_mask[10 + i]
        pair_shadow_opts.append((0, sa, sb, sa | sb))
        pair_edges_opts.append(((), (a,), (b,), (a, b)))

    # Precompute for each of the 20 edges, for each of the 15 pairs p, which vertex x it adds to link[p].
    # Better: represent link[p] as a 6-bit mask of vertices!
    # Even faster: popcount of shadow_mask and D_mask!
    # For a pair p = {a,b}, if link_mask has >= 2 bits, all pairs of bits in link_mask are in D.
    # Precompute table: for any 6-bit mask of vertices, what 15-bit D-pair mask does it contribute!
    d_from_vert_mask = [0] * 64
    for vm in range(64):
        vs = [v for v in range(6) if (vm >> v) & 1]
        dm = 0
        for x, y in combinations(vs, 2):
            dm |= pair_bit[(x, y)]
        d_from_vert_mask[vm] = dm

    # For each edge e = (u, v, w), its 3 (pair_idx, vert_bit) contributions.
    pair_idx_map = {p: i for i, p in enumerate(pair_list)}
    edge_links = []
    for u, v, w in all_20:
        edge_links.append((
            (pair_idx_map[(v, w)], 1 << u),
            (pair_idx_map[(u, w)], 1 << v),
            (pair_idx_map[(u, v)], 1 << w),
        ))

    # Precompute for each pair-slot i and option opt in {0,1,2,3}:
    # (num_edges, shadow_mask, vert_mask, list of (p_idx, v_bit))
    slot_info = []
    for i in range(10):
        opts = []
        a_links = edge_links[i]
        b_links = edge_links[10 + i]
        a_vm = sum(1 << x for x in pairs[i][0])
        b_vm = sum(1 << x for x in pairs[i][1])
        opts.append((0, 0, 0, ()))
        opts.append((1, edge_shadow_mask[i], a_vm, a_links))
        opts.append((1, edge_shadow_mask[10 + i], b_vm, b_links))
        opts.append((2, edge_shadow_mask[i] | edge_shadow_mask[10 + i], 63, a_links + b_links))
        slot_info.append(opts)

    v_ge_0_fams = []
    best_full_v = -999
    best_full_fams = []
    best_non_k5_v = -999
    best_non_k5_fams = []
    k5_canon = canonical_form(6, list(combinations(range(5), 3)))

    # Recursive DFS over the 10 slots keeping link_masks[15] incrementally!
    link_masks = [0] * 15
    chosen_opts = [0] * 10
    total_checked = 0

    def dfs(slot: int, used_both: bool, e_cnt: int, sh_mask: int, v_mask: int) -> None:
        nonlocal total_checked, best_full_v, best_non_k5_v
        if slot == 10:
            if e_cnt == 0:
                return
            total_checked += 1
            d_mask = 0
            for lm in link_masks:
                d_mask |= d_from_vert_mask[lm]
            v_val = 2 * e_cnt - sh_mask.bit_count() - d_mask.bit_count()
            if v_val >= 0 or (v_mask == 63 and v_val >= best_full_v) or v_val >= best_non_k5_v:
                fam = []
                for idx in range(10):
                    fam.extend(pair_edges_opts[idx][chosen_opts[idx]])
                if v_val >= 0:
                    v_ge_0_fams.append((v_val, e_cnt, fam))
                if v_mask == 63:
                    if v_val > best_full_v:
                        best_full_v = v_val
                        best_full_fams.clear()
                        best_full_fams.append(fam)
                    elif v_val == best_full_v and len(best_full_fams) < 200:
                        best_full_fams.append(fam)
                if v_val >= best_non_k5_v:
                    # Check if K_5 quickly: K_5 has e_cnt == 10 and v_mask.bit_count() == 5
                    is_k5 = (e_cnt == 10 and v_mask.bit_count() == 5)
                    if not is_k5:
                        if v_val > best_non_k5_v:
                            best_non_k5_v = v_val
                            best_non_k5_fams.clear()
                            best_non_k5_fams.append(fam)
                        elif v_val == best_non_k5_v and len(best_non_k5_fams) < 200:
                            best_non_k5_fams.append(fam)
            return

        max_opt = 3 if used_both else 4
        for opt in range(max_opt):
            de, dsh, dvm, links = slot_info[slot][opt]
            chosen_opts[slot] = opt
            for pi, vb in links:
                link_masks[pi] |= vb
            dfs(slot + 1, used_both or (opt == 3), e_cnt + de, sh_mask | dsh, v_mask | dvm)
            for pi, vb in links:
                link_masks[pi] ^= vb

    dfs(0, False, 0, 0, 0)
    elapsed = time.perf_counter() - t0
    v_ge_0_classes = {canonical_form(6, fam) for _, _, fam in v_ge_0_fams}
    full_classes = {canonical_form(6, fam) for fam in best_full_fams}
    non_k5_classes = {canonical_form(6, fam) for fam in best_non_k5_fams}
    assert all(c != k5_canon for c in non_k5_classes)
    print(
        f"[BRUTE n=6] checked={total_checked} (expected 255878 nonempty) "
        f"in {elapsed:.2f}s | V>=0 labeled={len(v_ge_0_fams)} classes={len(v_ge_0_classes)} "
        f"| best_full_V={best_full_v} (sample classes={len(full_classes)}) "
        f"| best_non_K5_V={best_non_k5_v}"
    )
    for c in sorted(v_ge_0_classes):
        print("   V>=0 class:", describe_structure(6, c)["label"])
    for c in sorted(full_classes)[:5]:
        print("   best full class:", describe_structure(6, c)["label"], compute_stats(c))


def bench_ilp() -> None:
    print("\n--- ILP cross-check & benchmark ---")
    for n in (3, 4, 5, 6, 7):
        kg = {k: v for k, v in CERTIFIED_G.items() if 6 <= k <= n}
        r_maxe = solve_once(n, objective_mode="max_edges", known_g=kg, min_edges=1, min_v=0)
        print(
            f"[ILP n={n}] max_edges(V>=0, |E|>=1): status={r_maxe['status']} "
            f"obj={r_maxe.get('objective')} stats={r_maxe.get('stats')} "
            f"nodes={r_maxe['nodes']} sec={r_maxe['seconds']:.3f}"
        )
        if r_maxe["status"] == "OPTIMAL":
            edges = r_maxe["edges"]
            assert zhang_stats(n, edges) == (
                r_maxe["stats"]["E"], r_maxe["stats"]["shadow"], r_maxe["stats"]["D"]
            )

    # Benchmark n=7 full_support and non_K5 with plain vs d_convex_cuts vs use_sort.
    n = 7
    kg = {6: 11, 7: 17}
    k5_copies_7 = [set(combinations(sub, 3)) for sub in combinations(range(7), 5)]
    for label, kwargs in [
        ("full_support plain", dict(objective_mode="max_v", known_g=kg, full_support=True, d_convex_cuts=False, use_sort=False)),
        ("full_support d_cuts", dict(objective_mode="max_v", known_g=kg, full_support=True, d_convex_cuts=True, use_sort=False)),
        ("full_support SORT", dict(objective_mode="max_v", known_g=kg, full_support=True, d_convex_cuts=False, use_sort=True)),
        ("non_K5 plain (21 cuts)", dict(objective_mode="max_v", known_g=kg, min_edges=1, forbidden_families=k5_copies_7, d_convex_cuts=False, use_sort=False)),
        ("non_K5 d_cuts (21 cuts)", dict(objective_mode="max_v", known_g=kg, min_edges=1, forbidden_families=k5_copies_7, d_convex_cuts=True, use_sort=False)),
        ("max_E(V>=0) plain", dict(objective_mode="max_edges", known_g=kg, min_edges=1, min_v=0, d_convex_cuts=False, use_sort=False)),
        ("max_E(V>=0) d_cuts", dict(objective_mode="max_edges", known_g=kg, min_edges=1, min_v=0, d_convex_cuts=True, use_sort=False)),
    ]:
        r = solve_once(n, **kwargs)
        print(
            f"[BENCH n=7] {label:25s}: status={r['status']} obj={r.get('objective')} "
            f"stats={r.get('stats')} nodes={r['nodes']} sec={r['seconds']:.3f}"
        )


if __name__ == "__main__":
    for n in (3, 4, 5):
        brute_force_n345(n)
    brute_force_n6()
    bench_ilp()
