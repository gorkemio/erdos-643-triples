"""Approach 1: Punctured PG(2,4), AG(2,5), AG(2,4), PG(2,3) + exact HiGHS completion & drop-and-complete."""

import json
import os
import random
import sys
import time
from collections import Counter
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (
    ag2_4,
    ag2_5,
    blocks_to_edges,
    check_avoiding,
    degree_sequence,
    exact_complete,
    is_star_matching,
    pg2_3,
    pg2_4,
    puncture_blocks,
    save_witness_json,
    verify_with_tool,
    ye_bound,
)

SEEDS_DIR = "search/designs/seeds"
CAND_DIR = "search/designs/candidates"
LOG_PATH = "search/designs/logs/approach1_results.json"


def generate_pg24_deletions(pg):
    """Generate structurally distinct deletion subsets from PG(2,4) for target n=10..19."""
    lines = pg["lines"]
    l0 = list(lines[0])
    # Find another line intersecting l0 at l0[0]
    l1 = next(list(l) for l in lines[1:] if l0[0] in l)
    # Find a point outside l0 U l1
    off_l0 = [p for p in range(21) if p not in l0]
    # Find a third line disjoint from l0[0]
    l2 = next(list(l) for l in lines if l0[0] not in l)
    ho = pg["hyperoval"]  # 6 pts, no 3 collinear
    baer = pg["baer"]  # 7 pts, Fano subplane
    unital = pg["unital"]  # 9 pts, Hermitian unital

    rng = random.Random(64301)
    cases = {n: [] for n in range(10, 20)}

    # n=19 (delete 2): unique up to Aut(PG(2,4))
    cases[19].append(("pg24_del2", l0[:2]))

    # n=18 (delete 3): collinear vs triangle (non-collinear)
    cases[18].append(("pg24_del3_collinear", l0[:3]))
    cases[18].append(("pg24_del3_triangle", ho[:3]))

    # n=17 (delete 4): 4-collinear, 3+1, 4-arc
    cases[17].append(("pg24_del4_collinear", l0[:4]))
    cases[17].append(("pg24_del4_3col_1off", l0[:3] + [off_l0[0]]))
    cases[17].append(("pg24_del4_4arc", ho[:4]))

    # n=16 (delete 5): full line (=AG(2,4)), 4+1, 3+2(meet in del), 3+2(meet in kept), 5-arc
    cases[16].append(("pg24_del5_line_AG24", l0[:]))
    cases[16].append(("pg24_del5_4col_1off", l0[:4] + [off_l0[0]]))
    # 3 on l0, 2 on l1\{l0[0]} -> their line meets l0 at l0[0] (deleted)
    l1_only = [p for p in l1 if p != l0[0]]
    cases[16].append(("pg24_del5_3col_2on_l1", l0[:3] + l1_only[:2]))
    # 3 on l0 (excluding l0[0]), 2 on l1_only -> meets l0 at kept point l0[0]
    cases[16].append(("pg24_del5_3col_2off_meet_kept", l0[1:4] + l1_only[:2]))
    cases[16].append(("pg24_del5_5arc", ho[:5]))

    # n=15 (delete 6): hyperoval, line+1, 4+2, two 3-sets on l0,l1, baer-1
    cases[15].append(("pg24_del6_hyperoval", ho[:]))
    cases[15].append(("pg24_del6_line_plus1", l0 + [off_l0[0]]))
    cases[15].append(("pg24_del6_4col_2on_l1", l0[:4] + l1_only[:2]))
    cases[15].append(("pg24_del6_baer_minus1", baer[:6]))
    # Blocking set of size 6? (In PG(2,4), minimal blocking sets have size 7 = Baer, or 5 = line)
    cases[15].append(("pg24_del6_3plus3", l0[:3] + l1_only[:3]))

    # n=14 (delete 7): Baer subplane, hyperoval+1, line+2, two lines minus 2
    cases[14].append(("pg24_del7_baer", baer[:]))
    non_ho = [p for p in range(21) if p not in ho]
    cases[14].append(("pg24_del7_hyperoval_plus1", ho + [non_ho[0]]))
    cases[14].append(("pg24_del7_line_plus2", l0 + l1_only[:2]))
    cases[14].append(("pg24_del7_line_plus2_noncol", l0 + [off_l0[0], [p for p in off_l0 if p not in l1][0]]))

    # n=13 (delete 8): Baer+1, unital-1, hyperoval+2, line+3, two lines minus 1
    non_baer = [p for p in range(21) if p not in baer]
    cases[13].append(("pg24_del8_baer_plus1", baer + [non_baer[0]]))
    cases[13].append(("pg24_del8_unital_minus1", unital[:8]))
    cases[13].append(("pg24_del8_hyperoval_plus2", ho + non_ho[:2]))
    cases[13].append(("pg24_del8_two_lines_minus1", sorted(set(l0 + l1))[:8]))

    # n=12 (delete 9): unital, two lines, Baer+2, hyperoval+3
    cases[12].append(("pg24_del9_unital", unital[:]))
    cases[12].append(("pg24_del9_two_lines", sorted(set(l0 + l1))))
    cases[12].append(("pg24_del9_baer_plus2", baer + non_baer[:2]))
    cases[12].append(("pg24_del9_hyperoval_plus3", ho + non_ho[:3]))

    # n=11 (delete 10): unital+1, two lines+1, baer+3
    non_unital = [p for p in range(21) if p not in unital]
    two_lines = sorted(set(l0 + l1))
    non_two = [p for p in range(21) if p not in two_lines]
    cases[11].append(("pg24_del10_unital_plus1", unital + [non_unital[0]]))
    cases[11].append(("pg24_del10_two_lines_plus1", two_lines + [non_two[0]]))
    cases[11].append(("pg24_del10_baer_plus3", baer + non_baer[:3]))

    # n=10 (delete 11): unital+2, two lines+2, three lines minus 1
    cases[10].append(("pg24_del11_unital_plus2", unital + non_unital[:2]))
    cases[10].append(("pg24_del11_two_lines_plus2", two_lines + non_two[:2]))
    three_lines = sorted(set(l0 + l1 + list(l2)))[:11]
    cases[10].append(("pg24_del11_three_lines_sub", three_lines))

    # Add 2 random deletions for n=10..15 to catch unexpected block-size distributions
    for n in range(10, 16):
        k = 21 - n
        for r in range(2):
            cases[n].append((f"pg24_del{k}_rand{r}", sorted(rng.sample(range(21), k))))

    return cases


def generate_ag25_deletions(ag):
    """Generate distinct deletions from AG(2,5) (25 pts) for n=10..19."""
    pclasses = ag["parallel_classes"]
    # Class 0: 5 parallel lines of size 5; Class 5: vertical lines
    l0 = list(pclasses[0][0])
    l1 = list(pclasses[0][1])
    l2 = list(pclasses[0][2])
    v0 = list(pclasses[5][0])
    # Conic y = x^2 mod 5 -> 5 points, no 3 collinear!
    pts = ag["points"]
    pt_idx = {p: i for i, p in enumerate(pts)}
    parabola = [pt_idx[(x, (x * x) % 5)] for x in range(5)]
    # 6-arc in AG(2,5): check if a 6th point extends parabola
    arc6 = list(parabola)
    for p in range(25):
        if p in arc6:
            continue
        if all(sum(1 for q in arc6 + [p] if q in line) <= 2 for line in ag["lines"]):
            arc6.append(p)
            break

    cases = {n: [] for n in range(10, 20)}
    # n=19 (del 6): line+1, 6-arc (if len==6), 3x2 grid
    cases[19].append(("ag25_del6_line_plus1", sorted(set(l0 + [l1[0]]))))
    if len(arc6) == 6:
        cases[19].append(("ag25_del6_6arc", sorted(arc6)))
    grid32 = [pt_idx[(x, y)] for x in range(3) for y in range(2)]
    cases[19].append(("ag25_del6_grid3x2", sorted(grid32)))

    # n=18 (del 7): line+2(parallel), line+2(other), 6arc+1
    cases[18].append(("ag25_del7_line_plus2par", sorted(set(l0 + l1[:2]))))
    cases[18].append(("ag25_del7_line_plus2int", sorted(set(l0 + [p for p in v0 if p not in l0][:2]))))

    # n=17 (del 8): line+3, 2x4 grid
    cases[17].append(("ag25_del8_line_plus3par", sorted(set(l0 + l1[:3]))))
    grid42 = [pt_idx[(x, y)] for x in range(4) for y in range(2)]
    cases[17].append(("ag25_del8_grid4x2", sorted(grid42)))

    # n=16 (del 9): 2 intersecting lines (9 pts!), 3x3 grid
    cases[16].append(("ag25_del9_two_int_lines", sorted(set(l0 + v0))))
    grid33 = [pt_idx[(x, y)] for x in range(3) for y in range(3)]
    cases[16].append(("ag25_del9_grid3x3", sorted(grid33)))

    # n=15 (del 10): 2 parallel lines (10 pts!), 2 int lines + 1
    cases[15].append(("ag25_del10_two_par_lines", sorted(set(l0 + l1))))
    cases[15].append(("ag25_del10_two_int_plus1", sorted(set(l0 + v0 + [l1[1]]))))

    # n=14..10: combinations of lines
    cases[14].append(("ag25_del11_two_par_plus1", sorted(set(l0 + l1 + [l2[0]]))))
    cases[13].append(("ag25_del12_two_par_plus2", sorted(set(l0 + l1 + l2[:2]))))
    cases[12].append(("ag25_del13_three_int_lines", sorted(set(l0 + l1 + v0))))  # 5+5+3 = 13 pts!
    cases[11].append(("ag25_del14_three_par_minus1", sorted(set(l0 + l1 + l2[:4]))))
    cases[10].append(("ag25_del15_three_par_lines", sorted(set(l0 + l1 + l2))))
    return cases


def maybe_record_witness(n, edges, method, tag):
    """Save candidate, verify with tools/verify.py, and promote to witnesses/ if beating or non-star YE."""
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
            print(f"  [EXISTS] {w_path} already exists; kept in {cand_path}")
    return {"cand_path": cand_path, "promoted": promoted, "verify_out": out}


def run_experiments():
    pg = pg2_4()
    ag5 = ag2_5()
    p3 = pg2_3()
    a4 = ag2_4()

    pg_cases = generate_pg24_deletions(pg)
    ag_cases = generate_ag25_deletions(ag5)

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
    print("APPROACH 1A: Punctured PG(2,4) & AG(2,5) & PG(2,3) -> Pure Exact Completion")
    print("=" * 90)

    # First, run pure completion on all punctured PG(2,4) and AG(2,5) cases, plus PG(2,3)
    for n in range(19, 9, -1):
        ye = ye_bound(n)
        print(f"\n--- n = {n} (YE({n}) = {ye}) ---")
        case_list = []
        for name, del_pts in pg_cases[n]:
            case_list.append((name, 21, pg["lines"], del_pts))
        for name, del_pts in ag_cases[n]:
            case_list.append((name, 25, ag5["lines"], del_pts))
        if n == 13:
            case_list.append(("pg23_full", 13, p3["lines"], []))
        if n in (12, 11, 10):
            # Punctured PG(2,3)
            k = 13 - n
            case_list.append((f"pg23_del{k}_col", 13, p3["lines"], list(p3["lines"][0])[:k]))
            # Non-collinear deletion in PG(2,3)
            l0 = list(p3["lines"][0])
            off = [v for v in range(13) if v not in l0]
            if k == 1:
                pass
            elif k == 2:
                case_list.append(("pg23_del2_any", 13, p3["lines"], l0[:2]))
            elif k == 3:
                case_list.append(("pg23_del3_tri", 13, p3["lines"], l0[:2] + [off[0]]))

        for name, n_orig, lines, del_pts in case_list:
            n_new, blocks = puncture_blocks(n_orig, lines, del_pts)
            assert n_new == n
            size_counts = dict(sorted(Counter(len(b) for b in blocks).items(), reverse=True))
            base_edges = blocks_to_edges(blocks)
            # Pure exact completion over ALL triples in [n]
            res = exact_complete(n, base_edges, time_limit=20.0, threads=2, max_cand_vars=450)
            rec = {
                "n": n,
                "ye": ye,
                "name": name,
                "mode": "pure_complete",
                "block_sizes": size_counts,
                "base": len(base_edges),
                "n_compat": res["n_compat"],
                "added": res["added"],
                "total": res["total"],
                "ub": res["upper_bound"],
                "status": res["status"],
                "elapsed": round(res["elapsed"], 2),
                "non_star": not is_star_matching(n, res["edges"]),
            }
            all_results.append(rec)
            print(
                f"  {name:30s} blocks={str(size_counts):20s} base={len(base_edges):3d} "
                f"compat={res['n_compat']:3d} -> +{res['added']:2d} = {res['total']:3d} "
                f"(UB={res['upper_bound']}, {res['status']}, {res['elapsed']:.2f}s)"
            )
            update_best(n, res["total"], res["edges"], name + "_pure", rec)
            if res["total"] >= ye:
                maybe_record_witness(n, res["edges"], f"{name} + exact HiGHS completion", name + "_pure")

    print("\n" + "=" * 90)
    print("APPROACH 1B: Drop-and-Complete Hybrid ILP (drop small lines / parallel classes, re-optimize)")
    print("=" * 90)

    # Specifically test dropping size-3 lines, size-4 lines, and partial drops on strongest bases!
    drop_experiments = []

    # 1) PG(2,4) - 2 pts (n=19): 12 lines of size 5, 8 lines of size 4 (2 parallel classes), 1 line of size 3
    n19, blocks19 = puncture_blocks(21, pg["lines"], list(pg["lines"][0])[:2])
    b5_19 = [b for b in blocks19 if len(b) == 5]
    b4_19 = [b for b in blocks19 if len(b) == 4]
    b3_19 = [b for b in blocks19 if len(b) == 3]
    # Group b4_19 into its 2 parallel classes (disjoint 4-sets)
    pc1_19 = [b4_19[0]] + [b for b in b4_19[1:] if not (set(b) & set(b4_19[0]))]
    pc2_19 = [b for b in b4_19 if b not in pc1_19]
    assert len(pc1_19) == 4 and len(pc2_19) == 4

    drop_experiments.extend([
        (19, "pg24_n19_drop_b3", b5_19 + b4_19, 45.0),
        (19, "pg24_n19_drop_b3_pc2", b5_19 + pc1_19, 60.0),
        (19, "pg24_n19_keep_only_12x5", b5_19, 90.0),
        (19, "pg24_n19_keep_11x5_8x4", b5_19[:11] + b4_19, 60.0),
        (19, "pg24_n19_keep_10x5_4x4", b5_19[:10] + pc1_19, 60.0),
        (19, "pg24_n19_keep_9x5_8x4", b5_19[:9] + b4_19, 60.0),
        (19, "pg24_n19_keep_8x5_8x4", b5_19[:8] + b4_19, 60.0),
    ])

    # 2) PG(2,4) - 3 pts (n=18): both triangle (9x5, 9x4, 3x3) and collinear (8x5, 12x4, 1x2)
    _, b18_tri = puncture_blocks(21, pg["lines"], pg["hyperoval"][:3])
    _, b18_col = puncture_blocks(21, pg["lines"], list(pg["lines"][0])[:3])
    drop_experiments.extend([
        (18, "pg24_n18_tri_drop_b3", [b for b in b18_tri if len(b) >= 4], 45.0),
        (18, "pg24_n18_tri_keep_9x5", [b for b in b18_tri if len(b) == 5], 60.0),
        (18, "pg24_n18_col_keep_8x5", [b for b in b18_col if len(b) == 5], 60.0),
        (18, "pg24_n18_tri_keep_9x5_6x4", [b for b in b18_tri if len(b) == 5] + [b for b in b18_tri if len(b) == 4][:6], 60.0),
    ])

    # 3) PG(2,4) - 4 pts (n=17): 4-arc (7x5, 8x4, 6x3) and 3col+1 (6x5, 11x4, 3x3, 1x2)
    _, b17_arc = puncture_blocks(21, pg["lines"], pg["hyperoval"][:4])
    _, b17_31 = puncture_blocks(21, pg["lines"], list(pg["lines"][0])[:3] + [[p for p in range(21) if p not in pg["lines"][0]][0]])
    drop_experiments.extend([
        (17, "pg24_n17_arc_drop_b3", [b for b in b17_arc if len(b) >= 4], 45.0),
        (17, "pg24_n17_arc_keep_7x5", [b for b in b17_arc if len(b) == 5], 60.0),
        (17, "pg24_n17_31_drop_b3", [b for b in b17_31 if len(b) >= 4], 45.0),
        (17, "pg24_n17_31_keep_6x5", [b for b in b17_31 if len(b) == 5], 60.0),
    ])

    # 4) PG(2,4) - 5 pts (n=16): 5-arc (6x5, 5x4, 10x3) and AG(2,4) (5 parallel classes of 4)
    _, b16_arc = puncture_blocks(21, pg["lines"], pg["hyperoval"][:5])
    drop_experiments.extend([
        (16, "pg24_n16_arc_drop_b3", [b for b in b16_arc if len(b) >= 4], 45.0),
        (16, "pg24_n16_arc_keep_6x5", [b for b in b16_arc if len(b) == 5], 60.0),
        (16, "ag24_n16_drop_1pclass", [l for cls in a4["parallel_classes"][:4] for l in cls], 60.0),
        (16, "ag24_n16_drop_2pclass", [l for cls in a4["parallel_classes"][:3] for l in cls], 60.0),
    ])

    # 5) PG(2,4) - 6 pts (n=15): hyperoval (6x5, 15x3) -> drop all size-3 lines!
    _, b15_ho = puncture_blocks(21, pg["lines"], pg["hyperoval"][:])
    drop_experiments.extend([
        (15, "pg24_n15_ho_keep_6x5", [b for b in b15_ho if len(b) == 5], 60.0),
    ])

    # 6) PG(2,4) - 7 pts (n=14): Baer (14x4, 7x2) -> drop 2, 4, 6 blocks of size 4; hyperoval+1 (5x5)
    _, b14_baer = puncture_blocks(21, pg["lines"], pg["baer"][:])
    _, b14_ho1 = puncture_blocks(21, pg["lines"], pg["hyperoval"] + [[p for p in range(21) if p not in pg["hyperoval"]][0]])
    drop_experiments.extend([
        (14, "pg24_n14_baer_keep_10x4", [b for b in b14_baer if len(b) == 4][:10], 45.0),
        (14, "pg24_n14_ho1_keep_5x5", [b for b in b14_ho1 if len(b) == 5], 45.0),
    ])

    # 7) n=13: PG(2,3) drop 1..4 lines; PG(2,4)-8 keep 5-blocks
    drop_experiments.extend([
        (13, "pg23_n13_drop_1line", p3["lines"][:12], 45.0),
        (13, "pg23_n13_drop_3lines", p3["lines"][:10], 45.0),
        (13, "pg23_n13_drop_5lines", p3["lines"][:8], 45.0),
    ])

    for n, name, kept_blocks, tlim in drop_experiments:
        ye = ye_bound(n)
        fixed_edges = blocks_to_edges(kept_blocks)
        res = exact_complete(n, fixed_edges, time_limit=tlim, threads=2, max_cand_vars=700)
        rec = {
            "n": n,
            "ye": ye,
            "name": name,
            "mode": "drop_complete",
            "base": len(fixed_edges),
            "n_compat": res["n_compat"],
            "added": res["added"],
            "total": res["total"],
            "ub": res["upper_bound"],
            "status": res["status"],
            "elapsed": round(res["elapsed"], 2),
            "non_star": not is_star_matching(n, res["edges"]),
        }
        all_results.append(rec)
        print(
            f"  n={n:2d} {name:28s} fixed={len(fixed_edges):3d} compat={res['n_compat']:3d} "
            f"-> +{res['added']:3d} = {res['total']:3d}/{ye:3d} "
            f"(UB={res['upper_bound']}, {res['status']}, {res['elapsed']:.2f}s)"
        )
        update_best(n, res["total"], res["edges"], name, rec)
        if res["total"] >= ye:
            maybe_record_witness(n, res["edges"], f"{name} + exact HiGHS drop-and-complete", name)

    # Save best non-star seeds for @anneal
    print("\n" + "=" * 90)
    print("APPROACH 1 SUMMARY (Best per n, saved to search/designs/seeds/)")
    print("=" * 90)
    summary = {}
    for n in range(10, 20):
        b = best_by_n[n]
        seed_path = os.path.join(SEEDS_DIR, f"seed_n{n}_approach1_{b['total']}.json")
        save_witness_json(seed_path, n, b["edges"], f"approach1 best ({b['name']})")
        ok, _ = verify_with_tool(seed_path)
        assert ok, f"Seed failed verify: {seed_path}"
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
