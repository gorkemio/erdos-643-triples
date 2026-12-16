"""Step 4: Deep perturbation scans (2-for-2 swaps, multi-edge bridging, non-trivial neighbor analysis)
and clean classification of all V=0 gluing classes (exact Lemma 5 vs non-Lemma-5 BB<->AB ov2).
"""

from __future__ import annotations

import json
import random
import sys
import time
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Sequence, Set, Tuple

from core import (
    ROOT,
    RESULTS_DIR,
    WITNESS_DIR,
    FastHypergraph,
    active_support,
    are_isomorphic_support,
    check_avoiding,
    describe_k5_structure,
    eval_stats,
    handle_potential_counterexample,
    normalize_edges,
    save_family_json,
    verify_with_tool,
    vertex_invariant_signature,
)
from step2b_deep_constructions import block_edges_from_spec, make_k5, make_t3k
from step3_perturbation_scan import IsoCatalog


def exact_classify_generalized_v0_gluings(max_n: int = 14) -> List[Dict[str, Any]]:
    """Enumerate all V=0 gluings of {K5, T33, T34} on <= max_n vertices with exact max pairwise overlap."""
    block_sizes = {"K5": 5, "T33": 6, "T34": 7}
    catalog = IsoCatalog()
    records: List[Dict[str, Any]] = []

    def get_shadow_and_d(kind: str, vs: Tuple[int, ...]) -> Tuple[Set[Tuple[int, int]], Set[Tuple[int, int]]]:
        if kind == "K5":
            ps = {tuple(sorted(p)) for p in combinations(vs, 2)}
            return ps, set(ps)
        a_part = vs[:3]
        b_part = vs[3:]
        aa = {tuple(sorted(p)) for p in combinations(a_part, 2)}
        ab = {tuple(sorted((u, v))) for u in a_part for v in b_part}
        bb = {tuple(sorted(p)) for p in combinations(b_part, 2)}
        return aa | ab, aa | bb

    def max_block_overlap(specs: List[Tuple[str, Tuple[int, ...]]]) -> int:
        mx = 0
        for i in range(len(specs)):
            si = set(specs[i][1])
            for j in range(i + 1, len(specs)):
                ov = len(si & set(specs[j][1]))
                if ov > mx:
                    mx = ov
        return mx

    def try_register(specs: List[Tuple[str, Tuple[int, ...]]]) -> bool:
        edges: List[Tuple[int, int, int]] = []
        for kind, vs in specs:
            edges.extend(block_edges_from_spec(kind, vs))
        k, comp = active_support(edges)
        if k > max_n:
            return False
        ok, _ = check_avoiding(k, comp)
        if not ok:
            return False
        ec, sc, dc, vv = eval_stats(k, comp)
        if vv > 0:
            handle_potential_counterexample(k, comp, method="exact_gen_gluing")
        if vv != 0:
            return False
        ov = max_block_overlap(specs)
        kinds_hist = dict(sorted(Counter(kind for kind, _ in specs).items()))
        kinds_str = "+".join(f"{cnt}{knd}" if cnt > 1 else knd for knd, cnt in kinds_hist.items())
        gluing_type = "atom" if len(specs) == 1 else ("lemma5" if ov <= 1 else f"non_lemma5_ov{ov}")
        added, cid = catalog.add(k, comp, origin=f"{gluing_type}:{kinds_str}")
        if added:
            records.append(
                {
                    "id": cid,
                    "active_n": k,
                    "num_blocks": len(specs),
                    "gluing_type": gluing_type,
                    "max_overlap": ov,
                    "kinds": kinds_str,
                    "pure_k5": all(kind == "K5" for kind, _ in specs),
                    "E": ec,
                    "shadow": sc,
                    "D": dc,
                    "V": vv,
                    "blocks": [(kind, list(vs)) for kind, vs in specs],
                    "edges": comp,
                }
            )
        return added

    frontier = []
    for kind, sz in block_sizes.items():
        vs = tuple(range(sz))
        sh, dd = get_shadow_and_d(kind, vs)
        if try_register([(kind, vs)]):
            frontier.append((sz, [(kind, vs)], sh, dd))

    while frontier:
        next_frontier = []
        for cur_n, specs, cur_sh, cur_d in frontier:
            if len(specs) >= 4:
                continue
            for kind, sz in block_sizes.items():
                for s in range(0, min(sz, cur_n) + 1):
                    new_n = cur_n + (sz - s)
                    if new_n > max_n:
                        continue
                    fresh = tuple(range(cur_n, new_n))
                    if kind == "K5":
                        for old_vs in combinations(range(cur_n), s):
                            if any(p in cur_sh or p in cur_d for p in combinations(old_vs, 2)):
                                continue
                            new_vs = old_vs + fresh
                            nsh, nd = get_shadow_and_d(kind, new_vs)
                            new_specs = specs + [(kind, new_vs)]
                            if try_register(new_specs):
                                next_frontier.append((new_n, new_specs, cur_sh | nsh, cur_d | nd))
                    else:
                        if s >= 5:
                            continue
                        for old_vs in combinations(range(cur_n), s):
                            if any(p in cur_sh and p in cur_d for p in combinations(old_vs, 2)):
                                continue
                            for r in range(0, min(3, s) + 1):
                                if s - r > sz - 3:
                                    continue
                                for in_a in combinations(old_vs, r):
                                    in_a_set = set(in_a)
                                    in_b = tuple(v for v in old_vs if v not in in_a_set)
                                    if any(p in cur_sh or p in cur_d for p in combinations(in_a, 2)):
                                        continue
                                    if any(
                                        ((u, v) if u < v else (v, u)) in cur_sh
                                        for u in in_a
                                        for v in in_b
                                    ):
                                        continue
                                    if any(p in cur_d for p in combinations(in_b, 2)):
                                        continue
                                    need_a = 3 - r
                                    new_vs = in_a + fresh[:need_a] + in_b + fresh[need_a:]
                                    nsh, nd = get_shadow_and_d(kind, new_vs)
                                    new_specs = specs + [(kind, new_vs)]
                                    if try_register(new_specs):
                                        next_frontier.append(
                                            (new_n, new_specs, cur_sh | nsh, cur_d | nd)
                                        )
        frontier = next_frontier

    records.sort(key=lambda r: (r["active_n"], r["gluing_type"], -r["E"], r["kinds"]))
    return records


def deep_2for2_and_bridging_scan(
    label: str,
    n: int,
    edges: Sequence[Tuple[int, int, int]],
    catalog: IsoCatalog,
    rng: random.Random,
    exhaustive_2for2: bool = False,
) -> Dict[str, Any]:
    """Deep 2-for-2 swap and multi-edge bridging analysis on a key seed."""
    fh = FastHypergraph(n, edges)
    assert fh.violations == 0
    base_e, base_v = fh.e_count, fh.V

    # Track best STRICTLY DIFFERENT non-empty neighbor
    best_strict_v = -999
    best_strict_e = 0
    best_strict_desc = "none"
    evals = Counter()
    new_v0 = []

    def check_neighbor(desc: str) -> None:
        nonlocal best_strict_v, best_strict_e, best_strict_desc
        if fh.violations != 0 or fh.e_count == 0:
            return
        v = fh.V
        if v > 0:
            handle_potential_counterexample(n, fh.current_edges(), method=f"deep:{label}:{desc}")
        if (v, fh.e_count) > (best_strict_v, best_strict_e):
            best_strict_v = v
            best_strict_e = fh.e_count
            best_strict_desc = desc
        if v == 0:
            added, cid = catalog.add(n, fh.current_edges(), origin=f"deep:{label}:{desc}")
            if added:
                new_v0.append(cid)

    active = sorted(fh.active_edges)

    # 1. Exact 1-add, 1-del, 1-for-1 (record best strictly different neighbor!)
    for e_out in active:
        fh.remove_edge(e_out)
        evals["1-del"] += 1
        check_neighbor("1-del")
        fh.add_edge(e_out)

    for e_in in range(fh.num_all_edges):
        if fh.in_H[e_in]:
            continue
        evals["1-add"] += 1
        if fh.can_add_avoiding(e_in):
            fh.add_edge(e_in)
            check_neighbor("1-add")
            fh.remove_edge(e_in)

    for e_out in active:
        fh.remove_edge(e_out)
        for e_in in range(fh.num_all_edges):
            if fh.in_H[e_in] or e_in == e_out:
                continue
            evals["1-for-1"] += 1
            if fh.can_add_avoiding(e_in):
                fh.add_edge(e_in)
                check_neighbor("1-for-1")
                fh.remove_edge(e_in)
        fh.add_edge(e_out)

    # 2. 2-for-2 swaps (exhaustive on small seeds, targeted top-candidates on larger seeds)
    del_pairs = list(combinations(active, 2))
    if not exhaustive_2for2 and len(del_pairs) > 80:
        del_pairs = rng.sample(del_pairs, 80)

    for e1, e2 in del_pairs:
        fh.remove_edge(e1)
        fh.remove_edge(e2)
        cands = []
        for idx in range(fh.num_all_edges):
            if not fh.in_H[idx] and idx != e1 and idx != e2 and fh.can_add_avoiding(idx):
                cands.append((fh.delta_v_add(idx), idx))
        if not exhaustive_2for2 and len(cands) > 35:
            cands.sort(reverse=True)
            cands = cands[:35]
        cand_ids = [idx for _, idx in cands]
        for i in range(len(cand_ids)):
            a1 = cand_ids[i]
            fh.add_edge(a1)
            v1 = fh.V
            for j in range(i + 1, len(cand_ids)):
                a2 = cand_ids[j]
                evals["2-for-2"] += 1
                dv2 = fh.delta_v_add(a2)
                if v1 + dv2 >= max(0, best_strict_v) or v1 + dv2 > best_strict_v:
                    if fh.can_add_avoiding(a2):
                        fh.add_edge(a2)
                        check_neighbor("2-for-2")
                        fh.remove_edge(a2)
            fh.remove_edge(a1)
        fh.add_edge(e2)
        fh.add_edge(e1)

    # 3. Bridging-edge scan: find edges with >= 2 pairs already in shadow(H) or D(H), test multi-edge additions
    bridge_cands = []
    for idx in range(fh.num_all_edges):
        if fh.in_H[idx]:
            continue
        sh_hits = sum(1 for p, _ in fh.edge_subpairs[idx] if fh.pair_third[p])
        d_hits = sum(1 for p, _ in fh.edge_subpairs[idx] if fh.d_mult[p] > 0)
        if sh_hits >= 2 or d_hits >= 2:
            if fh.can_add_avoiding(idx):
                bridge_cands.append((fh.delta_v_add(idx), sh_hits + d_hits, idx))
    bridge_cands.sort(reverse=True)
    # Test all 3-subsets among top-18 bridging edges
    top_b = [idx for _, _, idx in bridge_cands[:18]]
    for b1, b2, b3 in combinations(top_b, 3):
        evals["3-bridge-add"] += 1
        if not fh.can_add_avoiding(b1):
            continue
        fh.add_edge(b1)
        if fh.can_add_avoiding(b2):
            fh.add_edge(b2)
            if fh.can_add_avoiding(b3):
                fh.add_edge(b3)
                check_neighbor("3-bridge-add")
                fh.remove_edge(b3)
            fh.remove_edge(b2)
        fh.remove_edge(b1)

    return {
        "label": label,
        "n": n,
        "base_E": base_e,
        "base_V": base_v,
        "best_neighbor_V": best_strict_v,
        "best_neighbor_E": best_strict_e,
        "best_neighbor_move": best_strict_desc,
        "bridge_cands": len(bridge_cands),
        "evals": dict(evals),
        "new_v0": new_v0,
    }


def main() -> int:
    t0 = time.time()
    rng = random.Random(20261124)

    print("=== EXACT CLASSIFICATION OF ALL V=0 GLUINGS OF {K5, T33, T34} ON active_n <= 14 ===")
    recs = exact_classify_generalized_v0_gluings(max_n=14)
    by_type = Counter(r["gluing_type"] for r in recs)
    print(f"Total distinct V=0 isomorphism classes on active_n <= 14: {len(recs)}")
    print("Breakdown by gluing type:", dict(by_type))

    print("\nBreakdown by active_n:")
    print(f"{'n':>2s} | {'total':>5s} | {'atom':>4s} | {'lemma5':>6s} | {'non-L5 ov2':>10s} | {'pure_K5':>7s} | {'max |E|':>7s}")
    print("-" * 62)
    for k in range(5, 15):
        sub = [r for r in recs if r["active_n"] == k]
        if not sub:
            print(f"{k:2d} | {0:5d} | {0:4d} | {0:6d} | {0:10d} | {0:7d} | {'-':>7s}")
            continue
        a_cnt = sum(1 for r in sub if r["gluing_type"] == "atom")
        l5_cnt = sum(1 for r in sub if r["gluing_type"] == "lemma5")
        ov_cnt = sum(1 for r in sub if r["gluing_type"].startswith("non_lemma5"))
        pk5 = sum(1 for r in sub if r["pure_k5"])
        mx_e = max(r["E"] for r in sub)
        print(f"{k:2d} | {len(sub):5d} | {a_cnt:4d} | {l5_cnt:6d} | {ov_cnt:10d} | {pk5:7d} | {mx_e:7d}")

    # Build catalog of all 146 classes
    catalog = IsoCatalog()
    for r in recs:
        catalog.add(r["active_n"], r["edges"], origin=f"{r['gluing_type']}:{r['kinds']}")
    init_cnt = len(catalog.entries)

    # Pick key seeds for deep 2-for-2 & bridging scans
    deep_seeds: List[Tuple[str, int, List[Tuple[int, int, int]], bool]] = [
        ("atom_K5_in_n8", 8, make_k5([0, 1, 2, 3, 4]), True),
        ("atom_T33_in_n8", 8, make_t3k([0, 1, 2], [3, 4, 5]), True),
        ("atom_T34_in_n8", 8, make_t3k([0, 1, 2], [3, 4, 5, 6]), True),
        ("near0_T35_n8", 8, make_t3k([0, 1, 2], [3, 4, 5, 6, 7]), False),
        ("near0_T33_plus_B_n8", 8, make_t3k([0, 1, 2], [3, 4, 5]) + [(3, 4, 5)], True),
        ("near0_K5_plus_K3_n8", 8, make_k5([0, 1, 2, 3, 4]) + [(5, 6, 7)], True),
    ]
    # Add representative 2/3/4-block Lemma 5 and ov2 seeds for n = 9..14
    wanted_specs = [
        (9, "lemma5", "2K5"),
        (10, "lemma5", "2K5"),
        (10, "lemma5", "K5+T33"),
        (10, "non_lemma5_ov2", "2T33"),
        (11, "lemma5", "K5+T34"),
        (11, "non_lemma5_ov2", "T33+T34"),
        (12, "lemma5", "3K5"),
        (12, "non_lemma5_ov2", "2T34"),
        (13, "lemma5", "3K5"),
        (13, "non_lemma5_ov2", "K5+2T33"),
        (14, "lemma5", "4K5"),
        (14, "non_lemma5_ov2", "3T33"),
    ]
    for wn, wtype, wkinds in wanted_specs:
        match = next(
            (r for r in recs if r["active_n"] == wn and r["gluing_type"] == wtype and r["kinds"] == wkinds),
            None,
        )
        if match:
            deep_seeds.append((f"{wtype}_{wkinds}_n{wn}", wn, match["edges"], False))

    print(f"\n=== DEEP 2-FOR-2 & BRIDGING SCANS ON {len(deep_seeds)} CORE SEEDS ===")
    deep_reports = []
    for label, n, es, exh in deep_seeds:
        rep = deep_2for2_and_bridging_scan(label, n, es, catalog, rng, exhaustive_2for2=exh)
        deep_reports.append(rep)
        mode_s = "EXH-2for2" if exh else "TGT-2for2"
        print(
            f"  {label:28s} (n={n:2d}, E={rep['base_E']:2d}, V={rep['base_V']:2d}) | {mode_s} | "
            f"best STRICT neighbor: V={rep['best_neighbor_V']:3d} E={rep['best_neighbor_E']:2d} ({rep['best_neighbor_move']}) "
            f"| bridge_cands={rep['bridge_cands']} | evals={sum(rep['evals'].values()):,}"
        )

    new_discovered = catalog.entries[init_cnt:]
    print(f"\nNew V=0 classes discovered in deep 2-for-2/bridging scan: {len(new_discovered)}")
    for ent in new_discovered:
        print(f"  NEW id={ent['id']} active_n={ent['active_n']} E={ent['E']} origin={ent['origin']}")

    # Clean up & organize search/hunt_structured/results/ with a crisp, verified set of representative JSONs!
    # First remove older duplicate files in results/ so verifier checks a clean, non-redundant set.
    for old_f in RESULTS_DIR.glob("*.json"):
        old_f.unlink()

    saved_manifest: List[Dict[str, Any]] = []

    def emit(fname: str, n: int, edges: Sequence[Tuple[int, int, int]], method: str, category: str) -> None:
        p = RESULTS_DIR / fname
        save_family_json(p, n=n, edges=edges, method=method, found_by="construction")
        ok, out = verify_with_tool(p)
        assert ok, f"Verification failed on {p}:\n{out}"
        ec, sc, dc, vv = eval_stats(n, edges)
        saved_manifest.append(
            {
                "file": str(p.relative_to(ROOT)),
                "category": category,
                "n": n,
                "E": ec,
                "shadow": sc,
                "D": dc,
                "V": vv,
                "method": method,
            }
        )

    # 1. All 3 V=0 atoms (exact active_n = 5, 6, 7) AND embedded at n=8 (best non-empty V=0 for n=8)
    for r in recs:
        if r["gluing_type"] == "atom":
            emit(
                f"v0_atom_{r['kinds']}_n{r['active_n']}_e{r['E']}.json",
                r["active_n"],
                r["edges"],
                f"V=0 atom {r['kinds']} (active_n={r['active_n']})",
                "v0_atom",
            )
    # Best non-empty V=0 at n=8 (T34 + 1 isolated vertex, |E|=12) and best full-support at n=8 (T35, |E|=15, V=-1; K5+K3, |E|=11, V=-1)
    t34_rec = next(r for r in recs if r["kinds"] == "T34")
    emit(
        "best_n8_v0_T34_plus_iso_e12.json",
        8,
        t34_rec["edges"],
        "Best non-empty V=0 for n=8: T_{3,4} plus 1 isolated vertex",
        "best_by_n",
    )
    emit(
        "best_n8_fullsupport_T35_e15.json",
        8,
        make_t3k([0, 1, 2], [3, 4, 5, 6, 7]),
        "Best full-support structured family for n=8: T_{3,5} (V=-1)",
        "best_fullsupport_n8",
    )
    emit(
        "best_n8_fullsupport_K5_K3_e11.json",
        8,
        make_k5([0, 1, 2, 3, 4]) + [(5, 6, 7)],
        "Full-support Lemma 5 union for n=8: K_5 + disjoint K_3 (V=-1)",
        "best_fullsupport_n8",
    )

    # 2. All 8 pure-K5 partial S(2,5,n) classes (n=5..14; note n=5 already saved as atom, save n=9..14)
    k5_idx = 0
    for r in recs:
        if r["pure_k5"] and r["active_n"] >= 9:
            k5_idx += 1
            emit(
                f"v0_pureK5_n{r['active_n']}_b{r['num_blocks']}_c{k5_idx}_e{r['E']}.json",
                r["active_n"],
                r["edges"],
                f"Pure K_5 partial S(2,5,{r['active_n']}) with {r['num_blocks']} blocks (exact V=0)",
                "v0_pure_k5",
            )

    # 3. Representative mixed Lemma 5 classes across n = 10..14 (distinct (n, kinds))
    seen_l5 = set()
    for r in recs:
        if r["gluing_type"] == "lemma5" and not r["pure_k5"]:
            key = (r["active_n"], r["kinds"])
            if key not in seen_l5:
                seen_l5.add(key)
                ktag = r["kinds"].replace("+", "_")
                emit(
                    f"v0_lemma5_n{r['active_n']}_{ktag}_e{r['E']}.json",
                    r["active_n"],
                    r["edges"],
                    f"Mixed Lemma 5 V=0 union: {r['kinds']} on {r['active_n']} active vertices",
                    "v0_mixed_lemma5",
                )

    # 4. Representative non-Lemma-5 BB<->AB 2-vertex-overlapping V=0 classes across n = 10..14!
    seen_ov2 = set()
    for r in recs:
        if r["gluing_type"].startswith("non_lemma5"):
            key = (r["active_n"], r["kinds"])
            if key not in seen_ov2:
                seen_ov2.add(key)
                ktag = r["kinds"].replace("+", "_")
                emit(
                    f"v0_nonL5_ov2_n{r['active_n']}_{ktag}_e{r['E']}.json",
                    r["active_n"],
                    r["edges"],
                    f"Non-Lemma-5 BB<->AB 2-vertex-overlap V=0: {r['kinds']} on {r['active_n']} active vertices",
                    "v0_non_lemma5_ov2",
                )

    print(f"\nSaved and verified {len(saved_manifest)} clean representative JSON files in search/hunt_structured/results/!")
    for m in saved_manifest:
        print(f"  {m['file']:62s} | n={m['n']:2d} |E|={m['E']:2d} |sh|={m['shadow']:2d} |D|={m['D']:2d} V={m['V']:2d}")

    out_path = Path(__file__).resolve().parent / "final_analysis.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(
            {
                "elapsed_sec": round(time.time() - t0, 2),
                "total_v0_classes_le14": len(recs),
                "by_gluing_type": dict(by_type),
                "deep_reports": deep_reports,
                "saved_manifest": saved_manifest,
            },
            f,
            indent=2,
        )
    print(f"\nSaved final analysis to {out_path.relative_to(ROOT)} (elapsed {time.time()-t0:.1f}s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
