"""Approach 3: Non-Lemma-5 hybrids:
  3A) Star-deficient sunflower perturbations (exact non-star YE(n) for n=12,15,18 + local ILP search)
  3B) Overlapping block unions (breaking |B_i cap B_j| <= 1) & double-star + block ILPs
  3C) PG(2,4)-derived partial-unfreeze & non-linear parallel-class replacement ILPs for n=16..19.
"""

import json
import os
import random
import sys
import time
from itertools import combinations
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (
    ag2_4,
    blocks_to_edges,
    check_avoiding,
    degree_sequence,
    exact_complete,
    is_star_matching,
    pg2_4,
    puncture_blocks,
    save_witness_json,
    verify_with_tool,
    ye_bound,
)

SEEDS_DIR = "search/designs/seeds"
CAND_DIR = "search/designs/candidates"
LOG_PATH = "search/designs/logs/approach3_results.json"


def construct_sunflower_nonstar(n):
    """Construct star-deficient 2-sunflower + matching family on [n] for n = 0 (mod 3), n >= 6.

    On [n] with center 0 and n-1 = 5 + 3*k vertices outside 0:
      - Star edges: all {0, x, y} EXCEPT {0, 4, 5}  -> C(n-1, 2) - 1 edges
      - 2-sunflower on {1,2,3,4,5}: {1,2,3} and {1,4,5}  -> +2 edges
      - k disjoint triples on {6..n-1}: {6,7,8}, {9,10,11}, ... -> +k edges
    Total = C(n-1, 2) - 1 + 2 + (n-6)//3 = C(n-1, 2) + (n-3)//3 = YE(n),
    with max degree C(n-1, 2) - 1 (provably non-isomorphic to star+matching).
    """
    assert n >= 6 and n % 3 == 0
    edges = []
    for a, b in combinations(range(1, n), 2):
        if (a, b) == (4, 5):
            continue
        edges.append((0, a, b))
    edges.append((1, 2, 3))
    edges.append((1, 4, 5))
    for i in range(6, n, 3):
        edges.append((i, i + 1, i + 2))
    edges.sort()
    return edges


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
    promoted = None
    if m > ye or (m == ye and non_star):
        w_path = f"witnesses/t3_n{n}_agent_{m}.json"
        if not os.path.exists(w_path):
            save_witness_json(w_path, n, edges, method)
            wok, wout = verify_with_tool(w_path)
            if wok:
                promoted = w_path
                print(f"  [PROMOTED] {w_path} | {wout}")
            else:
                os.remove(w_path)
                print(f"  [DELETED INVALID] {w_path}: {wout}")
        else:
            print(f"  [EXISTS] {w_path}; kept {cand_path}")
    return {"cand_path": cand_path, "promoted": promoted, "out": out}


def run_approach3a(all_results, best_nonstar):
    print("=" * 90)
    print("APPROACH 3A: Star-Deficient Sunflower Non-Star YE(n) & Local Perturbation ILP")
    print("=" * 90)
    # 1) Exact sunflower construction for n = 12, 15, 18 + exact completion test
    for n in (12, 15, 18):
        ye = ye_bound(n)
        edges = construct_sunflower_nonstar(n)
        ok, why = check_avoiding(n, edges)
        assert ok and len(edges) == ye and not is_star_matching(n, edges), (ok, len(edges), why)
        # Check if ANY extra edge can be added to this non-star YE(n) family!
        res = exact_complete(n, edges, time_limit=15.0, threads=2)
        dseq = degree_sequence(n, edges)
        print(
            f"  n={n:2d} sunflower_nonstar: edges={len(edges)}/{ye} max_deg={dseq[0]} "
            f"(star={comb(n-1,2)}) compat={res['n_compat']} -> +{res['added']} = {res['total']}"
        )
        info = maybe_record_witness(
            n,
            res["edges"],
            f"star-deficient 2-sunflower + matching (non-isomorphic to star+matching, max_deg={dseq[0]})",
            "sunflower_nonstar",
        )
        rec = {
            "n": n, "ye": ye, "name": "sunflower_nonstar", "total": res["total"],
            "non_star": not is_star_matching(n, res["edges"]),
            "max_deg": degree_sequence(n, res["edges"])[0],
            "deg_seq": degree_sequence(n, res["edges"]),
            "n_compat": res["n_compat"], "status": res["status"],
            "promoted": info["promoted"] if info else None,
            "cand_path": info["cand_path"] if info else None,
        }
        all_results.append(rec)
        best_nonstar[n] = (res["total"], res["edges"], "sunflower_nonstar")

    # 2) Systematic Near-Star Local Replacement ILP for n = 10..19 (especially n != 0 mod 3!):
    # Fix star edges touching vertices >= w (and matching on them), FREE all triples inside {0..w-1}
    # with forbid_full_star=True to test whether ANY local perturbation on w vertices beats or ties YE(n)!
    print("\n  -- Near-Star Local Replacement ILP (freeing W of size w=6..8 + center 0, forbid_full_star=True) --")
    for n in range(10, 20):
        ye = ye_bound(n)
        # Choose w so that remaining n-w vertices partition into 3-sets (matching) with remainder 0..2
        for w in (6, 7, 8):
            if w >= n:
                continue
            rem = list(range(w, n))
            # Fixed edges:
            # - all star edges {0, x, y} where at least one of x, y is in rem
            # - maximal matching on rem
            fixed = []
            for a, b in combinations(range(1, n), 2):
                if a >= w or b >= w:
                    fixed.append((0, a, b))
            for i in range(0, len(rem) - 2, 3):
                fixed.append((rem[i], rem[i + 1], rem[i + 2]))
            # Candidate pool: ALL triples inside {0..w-1} (plus triples using leftover vertices of rem!)
            leftover = rem[3 * (len(rem) // 3):]
            active_verts = list(range(w)) + leftover
            cands = list(combinations(active_verts, 3))
            res = exact_complete(
                n, fixed, candidate_edges=cands, time_limit=20.0, threads=2,
                forbid_full_star=True, max_cand_vars=400,
            )
            non_star = not is_star_matching(n, res["edges"])
            print(
                f"  n={n:2d} w={w} (active={len(active_verts)}) fixed={len(fixed):3d} "
                f"compat={res['n_compat']:3d} -> total={res['total']:3d}/{ye:3d} "
                f"(UB={res['upper_bound']}, non_star={non_star}, {res['status']}, {res['elapsed']:.1f}s)"
            )
            rec = {
                "n": n, "ye": ye, "name": f"near_star_w{w}", "total": res["total"],
                "ub": res["upper_bound"], "non_star": non_star, "status": res["status"],
            }
            all_results.append(rec)
            if non_star and (n not in best_nonstar or res["total"] > best_nonstar[n][0]):
                best_nonstar[n] = (res["total"], res["edges"], f"near_star_w{w}")
            if res["total"] > ye or (res["total"] == ye and non_star):
                maybe_record_witness(n, res["edges"], f"near-star local ILP (w={w}, non-star)", f"nearstar_w{w}")


def run_approach3b(all_results, best_nonstar):
    print("\n" + "=" * 90)
    print("APPROACH 3B: Overlapping Block Unions (Breaking Lemma 5) & Double-Star Hybrids")
    print("=" * 90)
    rng = random.Random(64303)

    # 1) Overlapping 5-blocks: construct cyclic/overlapping collections of 5-sets where pairs CAN repeat
    # (|B_i cap B_j| = 2 allowed!), take the union of all triples in those blocks, and solve exact ILP!
    for n in range(10, 17):
        ye = ye_bound(n)
        # Cyclic overlapping 5-blocks: B_i = {i, i+1, i+2, i+4, i+7} mod n (or best difference shifts)
        # Choose a 5-subset S of Z_n with as few repeated differences as possible (near-difference-set!)
        best_shifts = None
        best_unique_diffs = -1
        for _ in range(200):
            s = [0] + sorted(rng.sample(range(1, n), 4))
            diffs = set((b - a) % n for a in s for b in s if a != b)
            if len(diffs) > best_unique_diffs:
                best_unique_diffs = len(diffs)
                best_shifts = s
        blocks = [tuple(sorted((x + i) % n for x in best_shifts)) for i in range(n)]
        pool = sorted(set(tri for b in blocks for tri in combinations(b, 3)))
        # Solve exact ILP on this overlapping-block triple pool!
        res = exact_complete(n, [], candidate_edges=pool, time_limit=30.0, threads=2, max_cand_vars=450)
        # Then complete on ALL triples in [n]
        res2 = exact_complete(n, res["edges"], time_limit=20.0, threads=2, max_cand_vars=500)
        non_star = not is_star_matching(n, res2["edges"])
        print(
            f"  n={n:2d} cyclic_overlap5 (S={best_shifts}, pool={len(pool):3d}) "
            f"-> ILP={res['total']:3d} ({res['status']}) -> comp={res2['total']:3d}/{ye:3d} "
            f"(non_star={non_star}, {res['elapsed']+res2['elapsed']:.1f}s)"
        )
        all_results.append({
            "n": n, "ye": ye, "name": "cyclic_overlap5", "shifts": best_shifts,
            "pool": len(pool), "ilp_total": res["total"], "total": res2["total"],
            "non_star": non_star, "status": res["status"],
        })
        if non_star and (n not in best_nonstar or res2["total"] > best_nonstar[n][0]):
            best_nonstar[n] = (res2["total"], res2["edges"], "cyclic_overlap5")
        if res2["total"] > ye or (res2["total"] == ye and non_star):
            maybe_record_witness(n, res2["edges"], f"overlapping cyclic 5-blocks {best_shifts} + ILP", "overlap5")

    # 2) Double-star + 5-blocks hybrid pool for n = 10..15:
    # Pool = all triples touching {0, 1} + a disjoint set of 5-blocks on {2..n-1}
    print("\n  -- Double-Star ({0,1}) + 5-Blocks Pool ILP (forbid_full_star=True) --")
    for n in range(10, 16):
        ye = ye_bound(n)
        pool = set()
        # All triples containing 0 or 1
        for a, b, c in combinations(range(n), 3):
            if a == 0 or a == 1:
                pool.add((a, b, c))
        # Plus disjoint 5-blocks on {2..n-1}
        for i in range(2, n - 4, 5):
            for tri in combinations(range(i, i + 5), 3):
                pool.add(tri)
        # Also disjoint 3-sets on {2..n-1}
        for i in range(2, n - 2, 3):
            pool.add((i, i + 1, i + 2))
        pool = sorted(pool)
        res = exact_complete(
            n, [], candidate_edges=pool, time_limit=30.0, threads=2,
            forbid_full_star=True, max_cand_vars=450,
        )
        non_star = not is_star_matching(n, res["edges"])
        print(
            f"  n={n:2d} double_star_hybrid (pool={len(pool):3d}) -> total={res['total']:3d}/{ye:3d} "
            f"(UB={res['upper_bound']}, non_star={non_star}, {res['status']}, {res['elapsed']:.1f}s)"
        )
        all_results.append({
            "n": n, "ye": ye, "name": "double_star_hybrid", "pool": len(pool),
            "total": res["total"], "ub": res["upper_bound"], "non_star": non_star,
            "status": res["status"],
        })
        if non_star and (n not in best_nonstar or res["total"] > best_nonstar[n][0]):
            best_nonstar[n] = (res["total"], res["edges"], "double_star_hybrid")
        if res["total"] > ye or (res["total"] == ye and non_star):
            maybe_record_witness(n, res["edges"], "double-star + blocks ILP (non-star)", "dstar_hybrid")


def run_approach3c(all_results, best_nonstar):
    print("\n" + "=" * 90)
    print("APPROACH 3C: PG(2,4) Partial-Unfreeze & Overlapping Block Replacement (n=16..19)")
    print("=" * 90)
    pg = pg2_4()

    # For n=19 (PG(2,4)-2pts): 12 five-lines, 8 four-lines (2 parallel classes on 16 affine pts), 1 three-line
    # Test overlapping block replacements!
    # In particular: what if we keep 12 five-lines (120 edges), and instead of 8 four-lines,
    # we form OVERLAPPING 5-blocks by adding an infinity point to the 4-lines (breaking Lemma 5!),
    # OR we drop 1..3 five-lines and optimize over ALL triples inside the freed 5-lines + 4-lines + cross triples?
    n19, blocks19 = puncture_blocks(21, pg["lines"], list(pg["lines"][0])[:2])
    b5 = [b for b in blocks19 if len(b) == 5]
    b4 = [b for b in blocks19 if len(b) == 4]
    b3 = [b for b in blocks19 if len(b) == 3]
    inf_pts = list(b3[0])  # the 3 remaining points on the punctured line
    aff_pts = [v for v in range(19) if v not in inf_pts]

    # Experiment 3C-1: Keep 12 five-lines (120 edges), optimize over ALL triples on the 16 affine pts
    # that do NOT share 2 points with any of the 12 five-lines? Wait: Approach 1B already tested ALL
    # compatible triples with the 12 five-lines!
    # What if we UNFREEZE 1 triple from each of the 12 five-lines, OR unfreeze ALL triples containing inf_pts[0]?!
    # Let's test!
    # (a) Keep all 5-lines NOT containing inf_pts[0] (8 five-lines = 80 edges) + all 4-lines (8 four-lines = 32 edges) = 112 fixed,
    #     optimize over ALL compatible triples (especially triples involving inf_pts[0])!
    b5_no_inf0 = [b for b in b5 if inf_pts[0] not in b]
    b5_no_inf01 = [b for b in b5 if inf_pts[0] not in b and inf_pts[1] not in b]
    # Also test: drop 1 edge per 5-line? No, drop 1, 2, 3, 4 five-lines through inf_pts[0] AND drop the 8 four-lines!
    cases_3c = [
        (19, "n19_unfreeze_inf0_lines_keep4", b5_no_inf0 + b4, 60.0),
        (19, "n19_unfreeze_inf0_and_b4", b5_no_inf0, 60.0),
        (19, "n19_keep_8x5_drop_inf0_and_b3", b5_no_inf0 + b4[:4], 60.0),
    ]
    # Also test adding a STAR at inf_pts[0] while keeping only blocks NOT hitting inf_pts[0]!
    # Wait: if we put a partial star at inf_pts[0] + the 8 five-lines not hitting inf_pts[0] (80 edges)?
    # Let's check: how many star edges through inf_pts[0] are compatible with the 8 five-lines?
    # Each 5-line L not containing inf_pts[0] allows AT MOST ONE triple {inf_pts[0], x, y} with x,y in L!
    # And exact_complete with fixed = b5_no_inf0 ALREADY tests that automatically!

    # For n=18 (PG(2,4)-3 triangle): 9 five-lines, 9 four-lines, 3 three-lines.
    # Unfreeze all lines through one vertex of max/min degree!
    _, b18 = puncture_blocks(21, pg["lines"], pg["hyperoval"][:3])
    b18_5 = [b for b in b18 if len(b) == 5]
    b18_4 = [b for b in b18 if len(b) == 4]
    # Find a vertex in fewest 5-lines
    v18_cnt = [sum(1 for b in b18_5 if v in b) for v in range(18)]
    v_min = min(range(18), key=lambda v: v18_cnt[v])
    v_max = max(range(18), key=lambda v: v18_cnt[v])
    cases_3c.extend([
        (18, "n18_unfreeze_vmin_lines", [b for b in b18_5 + b18_4 if v_min not in b], 60.0),
        (18, "n18_unfreeze_vmax_lines", [b for b in b18_5 + b18_4 if v_max not in b], 60.0),
    ])

    # For n=17 (PG(2,4)-4arc): 7 five-lines, 8 four-lines, 6 three-lines.
    _, b17 = puncture_blocks(21, pg["lines"], pg["hyperoval"][:4])
    b17_5 = [b for b in b17 if len(b) == 5]
    b17_4 = [b for b in b17 if len(b) == 4]
    v17_cnt = [sum(1 for b in b17_5 if v in b) for v in range(17)]
    v17_min = min(range(17), key=lambda v: v17_cnt[v])
    cases_3c.append((17, "n17_unfreeze_vmin_lines", [b for b in b17_5 + b17_4 if v17_min not in b], 60.0))

    # For n=16 (AG(2,4)): keep 3 parallel classes (12 four-lines = 48 edges) + allow overlapping 5-blocks!
    a4 = ag2_4()
    cases_3c.append((16, "ag24_keep_15_lines_of_4", a4["lines"][:15], 60.0))

    for n, name, kept_blocks, tlim in cases_3c:
        ye = ye_bound(n)
        fixed_edges = blocks_to_edges(kept_blocks)
        res = exact_complete(n, fixed_edges, time_limit=tlim, threads=2, max_cand_vars=700)
        non_star = not is_star_matching(n, res["edges"])
        print(
            f"  n={n:2d} {name:30s} fixed={len(fixed_edges):3d} compat={res['n_compat']:3d} "
            f"-> +{res['added']:3d} = {res['total']:3d}/{ye:3d} "
            f"(UB={res['upper_bound']}, non_star={non_star}, {res['status']}, {res['elapsed']:.1f}s)"
        )
        all_results.append({
            "n": n, "ye": ye, "name": name, "fixed": len(fixed_edges),
            "n_compat": res["n_compat"], "added": res["added"], "total": res["total"],
            "ub": res["upper_bound"], "non_star": non_star, "status": res["status"],
        })
        if non_star and (n not in best_nonstar or res["total"] > best_nonstar[n][0]):
            best_nonstar[n] = (res["total"], res["edges"], name)
        if res["total"] > ye or (res["total"] == ye and non_star):
            maybe_record_witness(n, res["edges"], f"{name} + exact HiGHS completion", name)


def run_experiments():
    all_results = []
    best_nonstar = {}

    run_approach3a(all_results, best_nonstar)
    run_approach3b(all_results, best_nonstar)
    run_approach3c(all_results, best_nonstar)

    print("\n" + "=" * 90)
    print("APPROACH 3 SUMMARY (Best non-star per n, saved to search/designs/seeds/)")
    print("=" * 90)
    summary = {}
    for n in range(10, 20):
        if n not in best_nonstar:
            continue
        tot, edges, name = best_nonstar[n]
        ye = ye_bound(n)
        seed_path = os.path.join(SEEDS_DIR, f"seed_n{n}_approach3_{tot}.json")
        save_witness_json(seed_path, n, edges, f"approach3 best ({name})")
        ok, _ = verify_with_tool(seed_path)
        assert ok
        dseq = degree_sequence(n, edges)
        summary[n] = {
            "total": tot, "ye": ye, "gap": ye - tot, "name": name,
            "max_deg": dseq[0], "seed_path": seed_path,
        }
        print(
            f"  n={n:2d} | YE={ye:3d} | best={tot:3d} (gap={ye-tot:+3d}) "
            f"| max_deg={dseq[0]:3d} | {name} -> {seed_path}"
        )

    os.makedirs(os.path.dirname(LOG_PATH), exist_ok=True)
    with open(LOG_PATH, "w", encoding="utf-8") as f:
        json.dump({"results": all_results, "summary": summary}, f, indent=2)


if __name__ == "__main__":
    run_experiments()
