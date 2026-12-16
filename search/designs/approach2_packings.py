"""Approach 2: Optimal (K5, K4, K3) packings, large-block star+matching linear spaces,
and resolvable/GDD/KTS designs + exact HiGHS completion beyond Lemma 5."""

import json
import os
import random
import sys
import time
from collections import Counter
from itertools import combinations

import highspy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (
    ag2_4,
    blocks_to_edges,
    check_avoiding,
    degree_sequence,
    exact_complete,
    is_star_matching,
    pg2_3,
    save_witness_json,
    star_matching_edges,
    verify_with_tool,
    ye_bound,
)

SEEDS_DIR = "search/designs/seeds"
CAND_DIR = "search/designs/candidates"
LOG_PATH = "search/designs/logs/approach2_results.json"


def solve_k5_k4_packing(n, allow_k4=True, allow_k3=False, time_limit=20.0, threads=2, fix_first_k5=True):
    """Solve packing of K5 (weight 10), optional K4 (weight 4), K3 (weight 1) pairwise intersecting <= 1.

    Uses HiGHS directly when n <= 16, or restricted/symmetry-broken + greedy+swap for n=17..19.
    """
    t0 = time.time()
    blocks = []
    weights = []

    # When fixing first block B0 = {0,1,2,3,4}, any other block can intersect B0 in at most 1 vertex.
    b0 = (0, 1, 2, 3, 4)
    b0_set = set(b0)

    def valid_with_b0(b):
        if not fix_first_k5:
            return True
        return len(b0_set.intersection(b)) <= 1

    if n <= 17 or not allow_k4:
        if fix_first_k5:
            blocks.append(b0)
            weights.append(10.0)
        for b in combinations(range(n), 5):
            if b == b0:
                continue
            if valid_with_b0(b):
                blocks.append(b)
                weights.append(10.0)
        if allow_k4:
            for b in combinations(range(n), 4):
                if valid_with_b0(b):
                    blocks.append(b)
                    weights.append(4.0)
        if allow_k3 and n <= 13:
            for b in combinations(range(n), 3):
                if valid_with_b0(b):
                    blocks.append(b)
                    weights.append(1.0)
    else:
        # For n=18, 19 with both K5 and K4: include all K5 compatible with b0, and optimize K5 first,
        # then pack K4 on remaining pairs!
        if fix_first_k5:
            blocks.append(b0)
            weights.append(10.0)
        for b in combinations(range(n), 5):
            if b != b0 and valid_with_b0(b):
                blocks.append(b)
                weights.append(10.0)

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", int(threads))
    h.setOptionValue("time_limit", float(time_limit))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)

    nb = len(blocks)
    inf = highspy.kHighsInf
    lb = [0.0] * nb
    ub = [1.0] * nb
    if fix_first_k5:
        lb[0] = 1.0
    h.addVars(nb, lb, ub)
    for i in range(nb):
        h.changeColCost(i, weights[i])
        h.changeColIntegrality(i, highspy.HighsVarType.kInteger)

    # Pair constraints: each pair in [n] covered at most once
    pair_to_blocks = {}
    for bi, b in enumerate(blocks):
        for p in combinations(b, 2):
            pair_to_blocks.setdefault(p, []).append(bi)
    for cols in pair_to_blocks.values():
        if len(cols) >= 2:
            h.addRow(-inf, 1.0, len(cols), cols, [1.0] * len(cols))

    h.run()
    sol = h.getSolution()
    info = h.getInfo()
    chosen = []
    if len(sol.col_value) >= nb and info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible:
        for i in range(nb):
            if sol.col_value[i] > 0.5:
                chosen.append(blocks[i])

    # If n >= 18 and allow_k4 was requested, pack K4 (and K3) greedily/ILP on uncovered pairs
    if n >= 18 and allow_k4:
        covered = set()
        for b in chosen:
            for p in combinations(b, 2):
                covered.add(p)
        k4_cands = [b for b in combinations(range(n), 4) if all(p not in covered for p in combinations(b, 2))]
        if k4_cands:
            h2 = highspy.Highs()
            h2.setOptionValue("output_flag", False)
            h2.setOptionValue("threads", int(threads))
            h2.setOptionValue("time_limit", 10.0)
            h2.changeObjectiveSense(highspy.ObjSense.kMaximize)
            m2 = len(k4_cands)
            h2.addVars(m2, [0.0] * m2, [1.0] * m2)
            for i in range(m2):
                h2.changeColCost(i, 4.0)
                h2.changeColIntegrality(i, highspy.HighsVarType.kInteger)
            p2b = {}
            for bi, b in enumerate(k4_cands):
                for p in combinations(b, 2):
                    p2b.setdefault(p, []).append(bi)
            for cols in p2b.values():
                if len(cols) >= 2:
                    h2.addRow(-inf, 1.0, len(cols), cols, [1.0] * len(cols))
            h2.run()
            s2 = h2.getSolution()
            i2 = h2.getInfo()
            if len(s2.col_value) >= m2 and i2.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible:
                for i in range(m2):
                    if s2.col_value[i] > 0.5:
                        chosen.append(k4_cands[i])

    return chosen, str(h.getModelStatus()), time.time() - t0


def solve_large_block_plus_packing(n, k_big, time_limit=15.0, threads=2):
    """Fix one large block B0 = {0..k_big-1} (filled with star+matching YE(k_big)),
    and pack optimal K5, K4 blocks on remaining pairs (each hitting B0 in <= 1 pt)."""
    b0 = tuple(range(k_big))
    b0_set = set(b0)
    # Candidate extra blocks of size 5 and 4 hitting B0 in <= 1 vertex
    cands = []
    weights = []
    for sz, w in ((5, 10.0), (4, 4.0)):
        for b in combinations(range(n), sz):
            if len(b0_set.intersection(b)) <= 1:
                cands.append(b)
                weights.append(w)

    if not cands:
        return [b0]

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", int(threads))
    h.setOptionValue("time_limit", float(time_limit))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    nb = len(cands)
    inf = highspy.kHighsInf
    h.addVars(nb, [0.0] * nb, [1.0] * nb)
    for i in range(nb):
        h.changeColCost(i, weights[i])
        h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
    p2b = {}
    for bi, b in enumerate(cands):
        for p in combinations(b, 2):
            p2b.setdefault(p, []).append(bi)
    for cols in p2b.values():
        if len(cols) >= 2:
            h.addRow(-inf, 1.0, len(cols), cols, [1.0] * len(cols))
    h.run()
    sol = h.getSolution()
    info = h.getInfo()
    chosen = [b0]
    if len(sol.col_value) >= nb and info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible:
        for i in range(nb):
            if sol.col_value[i] > 0.5:
                chosen.append(cands[i])
    return chosen


def td_3_5_lifted(r):
    """Three 5-groups (15 pts) + TD(3,5) decomposed into 5 parallel classes,
    lifting r parallel classes (0 <= r <= 4) with r points at infinity (n = 15 + r)."""
    groups = [tuple(range(0, 5)), tuple(range(5, 10)), tuple(range(10, 15))]
    # Parallel class t (t=0..4): triples (i, 5 + (i+t)%5, 10 + (2*i+t)%5)
    # Check: for fixed t, as i=0..4, i covers 0..4, (i+t)%5 covers 0..4, (2i+t)%5 covers 0..4!
    # Wait: do two triples from different t share >= 2 points?
    # Same first & second -> i1=i2 and i1+t1 = i2+t2 => t1=t2.
    # Same first & third -> i1=i2 and 2i1+t1 = 2i2+t2 => t1=t2.
    # Same second & third -> i1+t1 = i2+t2 and 2i1+t1 = 2i2+t2 => i1=i2 => t1=t2!
    # Yes! Exact resolvable TD(3,5)!
    pclasses = []
    for t in range(5):
        cls = [(i, 5 + (i + t) % 5, 10 + (2 * i + t) % 5) for i in range(5)]
        pclasses.append(cls)

    blocks = list(groups)
    inf_pts = list(range(15, 15 + r))
    for idx, cls in enumerate(pclasses):
        if idx < r:
            p_inf = inf_pts[idx]
            for tri in cls:
                blocks.append(tuple(sorted(tri + (p_inf,))))
        else:
            for tri in cls:
                blocks.append(tuple(sorted(tri)))
    if r >= 3:
        blocks.append(tuple(inf_pts))
    return 15 + r, blocks


def td_4_3_lifted(r):
    """TD(4,3) on 12 pts (4 groups of 3 + 9 blocks of 4 = AG(2,3) + 3 infinity pts?
    Actually 3 groups of 3 = AG(2,3) has 4 parallel classes of 3 triples; adding 3+r pts!)."""
    # AG(2,3) on 9 pts: 4 parallel classes of 3 triples each
    pts = [(x, y) for x in range(3) for y in range(3)]
    idx = {p: i for i, p in enumerate(pts)}
    pclasses = []
    for m in range(3):
        pclasses.append([tuple(sorted(idx[(x, (m * x + b) % 3)] for x in range(3))) for b in range(3)])
    pclasses.append([tuple(sorted(idx[(c, y)] for y in range(3))) for c in range(3)])
    # Add r infinity points (1 <= r <= 4 -> n = 10..13)
    blocks = []
    inf_pts = list(range(9, 9 + r))
    for ci, cls in enumerate(pclasses):
        if ci < r:
            for tri in cls:
                blocks.append(tuple(sorted(tri + (inf_pts[ci],))))
        else:
            for tri in cls:
                blocks.append(tri)
    if r >= 3:
        blocks.append(tuple(inf_pts))
    return 9 + r, blocks


def kts15_lifted(r):
    """Kirkman Triple System KTS(15): 7 parallel classes of 5 triples on 15 pts,
    lifted by r points at infinity (0 <= r <= 4 -> n = 15..19)."""
    # Standard cyclic construction of KTS(15) over Z_7 x {0, 1} U {infty=14}
    # Actually let's use the classic PG(3,2) = 15 points, 35 lines of size 3, with a packing into 7 spreads!
    # Explicit verified 7 parallel classes (spreads) of PG(3,2) via exact search or standard table:
    # Let's construct PG(3,2) (nonzero vectors in GF(2)^4) and find a packing of 7 spreads quickly via HiGHS!
    vecs = [v for v in range(1, 16)]
    v_to_i = {v: i for i, v in enumerate(vecs)}
    lines = set()
    for a in vecs:
        for b in vecs:
            if a < b:
                c = a ^ b
                lines.add(tuple(sorted((v_to_i[a], v_to_i[b], v_to_i[c]))))
    lines = sorted(lines)
    assert len(lines) == 35

    # Find all spreads (sets of 5 disjoint lines)
    spreads = []
    # Backtrack quickly
    line_masks = [(1 << a) | (1 << b) | (1 << c) for a, b, c in lines]
    by_first = [[] for _ in range(15)]
    for li, l in enumerate(lines):
        by_first[l[0]].append((li, line_masks[li]))

    def bt(used_mask, chosen):
        if used_mask == (1 << 15) - 1:
            spreads.append(tuple(chosen))
            return
        # Lowest unused vertex
        v = 0
        while (used_mask >> v) & 1:
            v += 1
        for li, lm in by_first[v]:
            if (used_mask & lm) == 0:
                bt(used_mask | lm, chosen + [li])

    bt(0, [])
    # Solve exact cover of 35 lines by 7 spreads via HiGHS
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 2)
    ns = len(spreads)
    h.addVars(ns, [0.0] * ns, [1.0] * ns)
    for i in range(ns):
        h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
    l2s = [[] for _ in range(35)]
    for si, sp in enumerate(spreads):
        for li in sp:
            l2s[li].append(si)
    for li in range(35):
        h.addRow(1.0, 1.0, len(l2s[li]), l2s[li], [1.0] * len(l2s[li]))
    h.run()
    sol = h.getSolution()
    pclasses = []
    for si in range(ns):
        if sol.col_value[si] > 0.5:
            pclasses.append([lines[li] for li in spreads[si]])
    assert len(pclasses) == 7

    blocks = []
    inf_pts = list(range(15, 15 + r))
    for ci, cls in enumerate(pclasses):
        if ci < r:
            for tri in cls:
                blocks.append(tuple(sorted(tri + (inf_pts[ci],))))
        else:
            for tri in cls:
                blocks.append(tri)
    if r >= 3:
        blocks.append(tuple(inf_pts))
    return 15 + r, blocks


def maybe_record_witness(n, edges, method, tag):
    m = len(edges)
    ye = ye_bound(n)
    non_star = not is_star_matching(n, edges)
    cand_path = os.path.join(CAND_DIR, f"t3_n{n}_{tag}_{m}.json")
    save_witness_json(cand_path, n, edges, method)
    ok, out = verify_with_tool(cand_path)
    if not ok:
        print(f"  [ERROR] verify.py failed on {cand_path}: {out}")
        return None
    if m > ye or (m == ye and non_star):
        w_path = f"witnesses/t3_n{n}_agent_{m}.json"
        if not os.path.exists(w_path):
            save_witness_json(w_path, n, edges, method)
            wok, wout = verify_with_tool(w_path)
            if wok:
                print(f"  [PROMOTED] {w_path} | {wout}")
            else:
                os.remove(w_path)
                print(f"  [DELETED INVALID] {w_path}: {wout}")
        else:
            print(f"  [EXISTS] {w_path}; kept {cand_path}")
    return out


def run_experiments():
    all_results = []
    best_by_n = {}

    def update_best(n, total, edges, name, detail):
        prev = best_by_n.get(n)
        if prev is None or total > prev["total"]:
            best_by_n[n] = {
                "n": n,
                "total": total,
                "ye": ye_bound(n),
                "name": name,
                "detail": detail,
                "non_star": not is_star_matching(n, edges),
                "deg_seq": degree_sequence(n, edges),
                "edges": edges,
            }

    print("=" * 90)
    print("APPROACH 2A: Optimal K5 and (K5, K4) Packings + Exact HiGHS Completion (n=10..19)")
    print("=" * 90)
    for n in range(10, 20):
        ye = ye_bound(n)
        # 1) Pure K5 packing
        b_k5, st5, dt5 = solve_k5_k4_packing(n, allow_k4=False, time_limit=25.0, threads=2)
        e_k5 = blocks_to_edges(b_k5)
        res5 = exact_complete(n, e_k5, time_limit=35.0, threads=2, max_cand_vars=650)
        print(
            f"  n={n:2d} K5-only ({len(b_k5):2d} blocks, {st5[:7]} {dt5:.1f}s) base={len(e_k5):3d} "
            f"compat={res5['n_compat']:3d} -> +{res5['added']:3d} = {res5['total']:3d}/{ye:3d} "
            f"(UB={res5['upper_bound']}, {res5['status']}, {res5['elapsed']:.1f}s)"
        )
        rec5 = {
            "n": n, "ye": ye, "name": "k5_packing", "n_blocks": len(b_k5),
            "base": len(e_k5), "n_compat": res5["n_compat"], "added": res5["added"],
            "total": res5["total"], "ub": res5["upper_bound"], "status": res5["status"],
            "non_star": not is_star_matching(n, res5["edges"]),
        }
        all_results.append(rec5)
        update_best(n, res5["total"], res5["edges"], "k5_packing_comp", rec5)
        if res5["total"] >= ye:
            maybe_record_witness(n, res5["edges"], "K5-packing + exact HiGHS completion", "k5pack")

        # 2) Weighted (K5, K4) packing
        b_k54, st54, dt54 = solve_k5_k4_packing(n, allow_k4=True, time_limit=30.0, threads=2)
        szc = dict(sorted(Counter(len(b) for b in b_k54).items(), reverse=True))
        e_k54 = blocks_to_edges(b_k54)
        res54 = exact_complete(n, e_k54, time_limit=35.0, threads=2, max_cand_vars=650)
        print(
            f"  n={n:2d} K5+K4   ({str(szc):14s}, {dt54:.1f}s) base={len(e_k54):3d} "
            f"compat={res54['n_compat']:3d} -> +{res54['added']:3d} = {res54['total']:3d}/{ye:3d} "
            f"(UB={res54['upper_bound']}, {res54['status']}, {res54['elapsed']:.1f}s)"
        )
        rec54 = {
            "n": n, "ye": ye, "name": "k5_k4_packing", "block_sizes": szc,
            "base": len(e_k54), "n_compat": res54["n_compat"], "added": res54["added"],
            "total": res54["total"], "ub": res54["upper_bound"], "status": res54["status"],
            "non_star": not is_star_matching(n, res54["edges"]),
        }
        all_results.append(rec54)
        update_best(n, res54["total"], res54["edges"], "k5k4_packing_comp", rec54)
        if res54["total"] >= ye:
            maybe_record_witness(n, res54["edges"], "K5+K4 packing + exact HiGHS completion", "k5k4pack")

    print("\n" + "=" * 90)
    print("APPROACH 2B: Large Block B0 (size k>=6, star+matching) + (K5,K4) Packing + Exact Completion")
    print("=" * 90)
    for n in range(10, 20):
        ye = ye_bound(n)
        # Try representative large block sizes k from 6 to n-2 (focusing on k with high density & large k)
        ks = sorted(set([6, 7, max(6, n // 2), n - 4, n - 3, n - 2]))
        ks = [k for k in ks if 6 <= k <= n - 2]
        for k in ks:
            blocks = solve_large_block_plus_packing(n, k, time_limit=12.0, threads=2)
            base_edges = blocks_to_edges(blocks, use_star_for_large=True)
            # Test BOTH pure completion AND non-star-enforced completion!
            res = exact_complete(n, base_edges, time_limit=20.0, threads=2, max_cand_vars=500)
            szc = dict(sorted(Counter(len(b) for b in blocks).items(), reverse=True))
            non_star = not is_star_matching(n, res["edges"])
            print(
                f"  n={n:2d} bigB={k:2d} {str(szc):16s} base={len(base_edges):3d} "
                f"compat={res['n_compat']:3d} -> +{res['added']:3d} = {res['total']:3d}/{ye:3d} "
                f"(non_star={str(non_star):5s}, {res['status']}, {res['elapsed']:.1f}s)"
            )
            rec = {
                "n": n, "ye": ye, "name": f"bigblock_k{k}", "block_sizes": szc,
                "base": len(base_edges), "n_compat": res["n_compat"], "added": res["added"],
                "total": res["total"], "ub": res["upper_bound"], "status": res["status"],
                "non_star": non_star,
            }
            all_results.append(rec)
            # Only record in best_by_n if non-star (or beats YE) so seeds are interesting non-star structures
            if non_star or res["total"] > ye:
                update_best(n, res["total"], res["edges"], f"bigblock_k{k}", rec)
            if res["total"] > ye or (res["total"] == ye and non_star):
                maybe_record_witness(n, res["edges"], f"big-block k={k} + packing + HiGHS completion", f"bigb_k{k}")

    print("\n" + "=" * 90)
    print("APPROACH 2C: Resolvable / GDD / KTS Lifted Designs + Exact Completion")
    print("=" * 90)
    special_designs = []
    for r in range(1, 5):
        n_d, blks = td_4_3_lifted(r)
        special_designs.append((n_d, f"ag23_lifted_r{r}", blks))
    for r in range(0, 5):
        n_d, blks = td_3_5_lifted(r)
        special_designs.append((n_d, f"td35_lifted_r{r}", blks))
    for r in range(0, 5):
        n_d, blks = kts15_lifted(r)
        special_designs.append((n_d, f"kts15_lifted_r{r}", blks))

    for n, name, blks in special_designs:
        ye = ye_bound(n)
        base_edges = blocks_to_edges(blks)
        res = exact_complete(n, base_edges, time_limit=25.0, threads=2, max_cand_vars=550)
        szc = dict(sorted(Counter(len(b) for b in blks).items(), reverse=True))
        print(
            f"  n={n:2d} {name:18s} {str(szc):16s} base={len(base_edges):3d} "
            f"compat={res['n_compat']:3d} -> +{res['added']:3d} = {res['total']:3d}/{ye:3d} "
            f"(UB={res['upper_bound']}, {res['status']}, {res['elapsed']:.1f}s)"
        )
        rec = {
            "n": n, "ye": ye, "name": name, "block_sizes": szc,
            "base": len(base_edges), "n_compat": res["n_compat"], "added": res["added"],
            "total": res["total"], "ub": res["upper_bound"], "status": res["status"],
            "non_star": not is_star_matching(n, res["edges"]),
        }
        all_results.append(rec)
        update_best(n, res["total"], res["edges"], name, rec)
        if res["total"] >= ye:
            maybe_record_witness(n, res["edges"], f"{name} + exact HiGHS completion", name)

    print("\n" + "=" * 90)
    print("APPROACH 2 SUMMARY (Best non-star per n, saved to search/designs/seeds/)")
    print("=" * 90)
    summary = {}
    for n in range(10, 20):
        b = best_by_n.get(n)
        if b is None:
            continue
        seed_path = os.path.join(SEEDS_DIR, f"seed_n{n}_approach2_{b['total']}.json")
        save_witness_json(seed_path, n, b["edges"], f"approach2 best ({b['name']})")
        ok, _ = verify_with_tool(seed_path)
        assert ok
        summary[n] = {
            "total": b["total"],
            "ye": b["ye"],
            "gap": b["ye"] - b["total"],
            "name": b["name"],
            "non_star": b["non_star"],
            "max_deg": b["deg_seq"][0],
            "seed_path": seed_path,
        }
        print(
            f"  n={n:2d} | YE={b['ye']:3d} | best={b['total']:3d} (gap={b['ye']-b['total']:+3d}) "
            f"| non_star={str(b['non_star']):5s} | max_deg={b['deg_seq'][0]:3d} | {b['name']} -> {seed_path}"
        )

    os.makedirs(os.path.dirname(LOG_PATH), exist_ok=True)
    with open(LOG_PATH, "w", encoding="utf-8") as f:
        json.dump({"results": all_results, "summary": summary}, f, indent=2)


if __name__ == "__main__":
    run_experiments()
