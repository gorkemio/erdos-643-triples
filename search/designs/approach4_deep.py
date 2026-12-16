"""Approach 4: Deep design probes:
  4A) Exact/strong K5-packings on n=16..19 with degree <= 3 (testing if n=17,18 can pack 8..10 K5s!)
      plus non-PG(2,4) 12xK5 packings on n=19 (e.g. non-isomorphic Latin square pairs!) + completion.
  4B) Classical overlapping symmetric designs / biplanes:
      (11,5,2) Paley biplane, (16,6,2) GF(2)^4 biplane, (15,7,3) PG(3,2) planes,
      and (19,5,lambda) cyclic overlapping 5-block pools -> exact HiGHS subfamily + completion.
  4C) PG(2,4)-2pts (n=19) surgical unfreezing: unfreeze 1 triple per 5-line + all 4/3-lines + cross triples.
"""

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
LOG_PATH = "search/designs/logs/approach4_results.json"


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
    return cand_path


def greedy_k5_packing_search(n, trials=3000, seed=64304):
    """Fast randomized greedy + 1-out-2-in local search for large K5-packings on [n]."""
    rng = random.Random(seed)
    all_k5 = list(combinations(range(n), 5))
    # Precompute pair bitmasks? There are C(n,2) <= 171 pairs, use Python int bitmasks!
    pair_idx = {p: i for i, p in enumerate(combinations(range(n), 2))}
    k5_masks = []
    for b in all_k5:
        m = 0
        for p in combinations(b, 2):
            m |= 1 << pair_idx[p]
        k5_masks.append(m)

    best_blocks = []
    best_len = 0
    distinct_best = []
    seen_sigs = set()

    indices = list(range(len(all_k5)))
    for t in range(trials):
        rng.shuffle(indices)
        used = 0
        chosen = []
        for idx in indices:
            mk = k5_masks[idx]
            if (used & mk) == 0:
                used |= mk
                chosen.append(idx)
        # Try 1-out-2-in improvement
        improved = True
        while improved:
            improved = False
            for pos in range(len(chosen)):
                rem_idx = chosen[pos]
                base_used = used ^ k5_masks[rem_idx]
                avail = [i for i in range(len(all_k5)) if (base_used & k5_masks[i]) == 0 and i != rem_idx]
                if len(avail) >= 2:
                    found_pair = None
                    for a_i in range(len(avail)):
                        ma = k5_masks[avail[a_i]]
                        for b_i in range(a_i + 1, len(avail)):
                            if (ma & k5_masks[avail[b_i]]) == 0:
                                found_pair = (avail[a_i], avail[b_i])
                                break
                        if found_pair:
                            break
                    if found_pair:
                        chosen.pop(pos)
                        chosen.extend(found_pair)
                        used = base_used | k5_masks[found_pair[0]] | k5_masks[found_pair[1]]
                        improved = True
                        break
        if len(chosen) > best_len:
            best_len = len(chosen)
            best_blocks = [all_k5[i] for i in chosen]
            distinct_best = [best_blocks]
            # Signature by vertex degree distribution
            deg = sorted(Counter(v for b in best_blocks for v in b).values())
            seen_sigs = {tuple(deg)}
        elif len(chosen) == best_len and len(distinct_best) < 5:
            blks = [all_k5[i] for i in chosen]
            deg = tuple(sorted(Counter(v for b in blks for v in b).values()))
            if deg not in seen_sigs:
                seen_sigs.add(deg)
                distinct_best.append(blks)
    return best_len, distinct_best


def run_approach4a(all_results):
    print("=" * 90)
    print("APPROACH 4A: Deep K5-Packing Search on n=16..19 (checking D(n,5,2)) + Completion")
    print("=" * 90)
    for n, trials in [(16, 1500), (17, 1500), (18, 1200), (19, 1000)]:
        ye = ye_bound(n)
        t0 = time.time()
        best_len, packings = greedy_k5_packing_search(n, trials=trials, seed=64304 + n)
        dt = time.time() - t0
        print(f"  n={n} greedy+swap ({trials} trials, {dt:.1f}s): max K5 blocks = {best_len} ({len(packings)} distinct deg profiles)")
        for pi, blks in enumerate(packings):
            deg_prof = dict(sorted(Counter(Counter(v for b in blks for v in b).values()).items()))
            e_base = blocks_to_edges(blks)
            res = exact_complete(n, e_base, time_limit=30.0, threads=2, max_cand_vars=600)
            print(
                f"    packing #{pi}: {len(blks)}xK5 degs={deg_prof} base={len(e_base)} "
                f"compat={res['n_compat']} -> +{res['added']} = {res['total']}/{ye} ({res['status']}, {res['elapsed']:.1f}s)"
            )
            all_results.append({
                "n": n, "ye": ye, "name": f"deep_k5_p{pi}", "n_k5": len(blks),
                "deg_prof": deg_prof, "total": res["total"], "ub": res["upper_bound"],
                "status": res["status"],
            })
            if res["total"] >= ye:
                maybe_record_witness(n, res["edges"], f"deep K5 packing ({len(blks)} blocks) + completion", f"deepk5_p{pi}")


def run_approach4b(all_results):
    print("\n" + "=" * 90)
    print("APPROACH 4B: Classical Biplanes & Symmetric Overlapping Designs -> Exact Subfamily ILP")
    print("=" * 90)

    # 1) (11, 5, 2) Paley Biplane: QR mod 11 = {1, 3, 4, 5, 9}
    qr11 = [1, 3, 4, 5, 9]
    b_bi11 = [tuple(sorted((x + s) % 11 for x in qr11)) for s in range(11)]
    # Verify |B_i cap B_j| == 2
    for i in range(11):
        for j in range(i + 1, 11):
            assert len(set(b_bi11[i]) & set(b_bi11[j])) == 2
    pool11 = sorted(set(tri for b in b_bi11 for tri in combinations(b, 3)))
    res11 = exact_complete(11, [], candidate_edges=pool11, time_limit=45.0, threads=2)
    res11_c = exact_complete(11, res11["edges"], time_limit=20.0, threads=2)
    print(
        f"  n=11 (11,5,2)-biplane: pool={len(pool11)} -> ILP={res11['total']} "
        f"(UB={res11['upper_bound']}, {res11['status']}, {res11['elapsed']:.1f}s) "
        f"-> full_comp={res11_c['total']}/48 (non_star={not is_star_matching(11, res11_c['edges'])})"
    )
    all_results.append({
        "n": 11, "ye": 48, "name": "biplane_11_5_2", "pool": len(pool11),
        "ilp_total": res11["total"], "total": res11_c["total"],
        "ub": res11["upper_bound"], "status": res11["status"],
        "non_star": not is_star_matching(11, res11_c["edges"]),
    })
    if res11_c["total"] >= 48:
        maybe_record_witness(11, res11_c["edges"], "(11,5,2)-biplane exact avoiding subfamily + completion", "biplane11")

    # Also (11,5,2) with forbid_full_star=True on ALL triples of n=11? No, just on biplane pool!
    # 2) (16, 6, 2) Biplane over GF(2)^4: D = {0, 1, 2, 4, 8, 15}
    d16 = [0, 1, 2, 4, 8, 15]
    b_bi16 = [tuple(sorted(x ^ s for x in d16)) for s in range(16)]
    for i in range(16):
        for j in range(i + 1, 16):
            assert len(set(b_bi16[i]) & set(b_bi16[j])) == 2
    pool16 = sorted(set(tri for b in b_bi16 for tri in combinations(b, 3)))
    res16 = exact_complete(16, [], candidate_edges=pool16, time_limit=60.0, threads=2, max_cand_vars=400)
    res16_c = exact_complete(16, res16["edges"], time_limit=30.0, threads=2, max_cand_vars=500)
    print(
        f"  n=16 (16,6,2)-biplane: pool={len(pool16)} -> ILP={res16['total']} "
        f"(UB={res16['upper_bound']}, {res16['status']}, {res16['elapsed']:.1f}s) "
        f"-> full_comp={res16_c['total']}/110 (non_star={not is_star_matching(16, res16_c['edges'])})"
    )
    all_results.append({
        "n": 16, "ye": 110, "name": "biplane_16_6_2", "pool": len(pool16),
        "ilp_total": res16["total"], "total": res16_c["total"],
        "ub": res16["upper_bound"], "status": res16["status"],
        "non_star": not is_star_matching(16, res16_c["edges"]),
    })
    if res16_c["total"] >= 110:
        maybe_record_witness(16, res16_c["edges"], "(16,6,2)-biplane exact avoiding subfamily + completion", "biplane16")

    # 3) (15, 7, 3) PG(3,2) planes -> take ALL triples in 15 planes? (350 triples, wait: every line of 3 pts
    # is in 3 planes, total distinct triples in planes = 350 -> run HiGHS!)
    planes15 = []
    for a in range(1, 16):
        pl = [v - 1 for v in range(1, 16) if bin(a & v).count("1") % 2 == 0]
        assert len(pl) == 7
        planes15.append(tuple(pl))
    pool15 = sorted(set(tri for b in planes15 for tri in combinations(b, 3)))
    res15 = exact_complete(15, [], candidate_edges=pool15, time_limit=60.0, threads=2, max_cand_vars=400)
    print(
        f"  n=15 (15,7,3)-PG(3,2): pool={len(pool15)} -> ILP={res15['total']}/95 "
        f"(UB={res15['upper_bound']}, {res15['status']}, {res15['elapsed']:.1f}s, "
        f"non_star={not is_star_matching(15, res15['edges'])})"
    )
    all_results.append({
        "n": 15, "ye": 95, "name": "pg32_planes_15_7_3", "pool": len(pool15),
        "total": res15["total"], "ub": res15["upper_bound"], "status": res15["status"],
        "non_star": not is_star_matching(15, res15["edges"]),
    })
    if res15["total"] >= 95:
        maybe_record_witness(15, res15["edges"], "PG(3,2) planes avoiding subfamily", "pg32planes")

    # 4) n=19 cyclic overlapping 5-block pools: S = {0, 1, 3, 7, 12} (19 blocks, 190 triples) and
    #    S = {0, 1, 4, 6, 13} etc.
    for name, base in [
        ("cyc19_5blk_a", [0, 1, 3, 7, 12]),
        ("cyc19_5blk_b", [0, 1, 4, 6, 11]),
        ("cyc19_5blk_c", [0, 1, 2, 5, 11]),
    ]:
        blks = [tuple(sorted((x + s) % 19 for x in base)) for s in range(19)]
        pool19 = sorted(set(tri for b in blks for tri in combinations(b, 3)))
        res19 = exact_complete(19, [], candidate_edges=pool19, time_limit=45.0, threads=2, max_cand_vars=400)
        res19_c = exact_complete(19, res19["edges"], time_limit=20.0, threads=2, max_cand_vars=500)
        print(
            f"  n=19 {name}: pool={len(pool19)} -> ILP={res19['total']} ({res19['status']}) "
            f"-> comp={res19_c['total']}/159 ({res19['elapsed']+res19_c['elapsed']:.1f}s)"
        )
        all_results.append({
            "n": 19, "ye": 159, "name": name, "pool": len(pool19),
            "ilp_total": res19["total"], "total": res19_c["total"], "status": res19["status"],
        })
        if res19_c["total"] >= 159:
            maybe_record_witness(19, res19_c["edges"], f"{name} overlapping 5-blocks + completion", name)


def run_approach4c(all_results):
    print("\n" + "=" * 90)
    print("APPROACH 4C: PG(2,4)-2pts (n=19) Surgical Partial-Block Unfreezing ILP")
    print("=" * 90)
    # In PG(2,4)-2pts (153 edges), keeping whole 5-lines locked completion at 153 due to the Rigidity Lemma.
    # Here we test unfreezing ALL triples containing specific vertices (e.g., 1, 2, or 3 of the 3 infinity points,
    # or 2 affine points), AND keeping only the remaining edges fixed!
    pg = pg2_4()
    n19, blocks19 = puncture_blocks(21, pg["lines"], list(pg["lines"][0])[:2])
    edges153 = blocks_to_edges(blocks19)
    b3 = [b for b in blocks19 if len(b) == 3][0]  # the 3 infinity points

    # Unfreeze all edges touching a subset S of vertices (size 1, 2, 3) -> check if exact ILP can improve 153!
    tests = [
        ("n19_unfreeze_1inf", {b3[0]}),
        ("n19_unfreeze_2inf", {b3[0], b3[1]}),
        ("n19_unfreeze_1aff", {0 if 0 not in b3 else 3}),
    ]
    for name, uverts in tests:
        fixed = [e for e in edges153 if not (uverts & set(e))]
        res = exact_complete(19, fixed, time_limit=60.0, threads=2, max_cand_vars=700)
        print(
            f"  n=19 {name:22s} fixed={len(fixed):3d} compat={res['n_compat']:3d} "
            f"-> +{res['added']:3d} = {res['total']:3d}/159 (UB={res['upper_bound']}, {res['status']}, {res['elapsed']:.1f}s)"
        )
        all_results.append({
            "n": 19, "ye": 159, "name": name, "fixed": len(fixed),
            "n_compat": res["n_compat"], "total": res["total"],
            "ub": res["upper_bound"], "status": res["status"],
        })
        if res["total"] >= 159:
            maybe_record_witness(19, res["edges"], f"PG(2,4)-2pts {name} surgical ILP", name)


def main():
    all_results = []
    run_approach4a(all_results)
    run_approach4b(all_results)
    run_approach4c(all_results)
    os.makedirs(os.path.dirname(LOG_PATH), exist_ok=True)
    with open(LOG_PATH, "w", encoding="utf-8") as f:
        json.dump({"results": all_results}, f, indent=2)


if __name__ == "__main__":
    main()
