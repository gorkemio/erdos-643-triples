"""Step 3: Exhaustive and targeted perturbation scan around high-V and V=0 structured families (n = 8..14).

Scans:
1. All non-Lemma-5 BB<->AB 2-vertex-overlapping gluings of {K5, T33, T34} for n <= 14.
2. Exhaustive 1-add, 1-del, 1-for-1 swap, 2-add, 2-del on ALL diverse seeds for n = 8..14:
   - V = 0 families (K5 unions, T33, T34, mixed Lemma 5, BB<->AB overlaps, embedded in n=8..14)
   - Best induced & trimmed PG(2,4) / AG(2,5) subhypergraphs
   - Full star, YE(n), best partial stars
   - Best H1 search families per n
   - Near-0 structured families (K5+K3, K5+K4, T35, T33+triple, K5-e)
3. Targeted 1-del+2-add, 2-del+1-add, 2-for-2 swaps, bridging-edge additions, and
   greedy D-killer deletion trajectories + hill-climbing kicks.
4. Collects and deduplicates (up to exact isomorphism) EVERY non-empty V = 0 family encountered,
   and checks the URGENT V > 0 protocol on every evaluated avoiding family.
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
    vertex_invariant_signature,
)
from step2b_deep_constructions import block_edges_from_spec, make_k5, make_t3k


class IsoCatalog:
    """Deduplicate non-empty V = 0 families by exact support isomorphism."""

    def __init__(self) -> None:
        self.by_sig: Dict[Tuple, List[int]] = defaultdict(list)
        self.entries: List[Dict[str, Any]] = []

    def add(self, n: int, edges: Sequence[Tuple[int, int, int]], origin: str) -> Tuple[bool, int]:
        norm = normalize_edges(edges)
        if not norm:
            return False, -1
        k, comp = active_support(norm)
        sig = vertex_invariant_signature(k, comp)
        for cid in self.by_sig[sig]:
            ent = self.entries[cid]
            if are_isomorphic_support(k, comp, ent["active_n"], ent["edges"]):
                return False, cid
        ok, why = check_avoiding(k, comp)
        assert ok, f"Non-avoiding family passed to IsoCatalog: {why}"
        ec, sc, dc, vv = eval_stats(k, comp)
        assert vv == 0, f"Expected V=0, got {vv}"
        cid = len(self.entries)
        self.entries.append(
            {
                "id": cid,
                "active_n": k,
                "E": ec,
                "shadow": sc,
                "D": dc,
                "V": vv,
                "origin": origin,
                "edges": comp,
                "structure": describe_k5_structure(k, comp),
            }
        )
        self.by_sig[sig].append(cid)
        return True, cid


def enumerate_generalized_v0_gluings(max_n: int = 14) -> List[Dict[str, Any]]:
    """Enumerate V=0 unions of {K5, T33, T34} allowing BOTH <=1 vertex overlaps AND BB<->AB 2-vertex overlaps."""
    block_sizes = {"K5": 5, "T33": 6, "T34": 7}
    catalog = IsoCatalog()
    out_specs: List[Tuple[int, List[Tuple[str, Tuple[int, ...]]]]] = []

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

    def try_register(specs: List[Tuple[str, Tuple[int, ...]]], tag: str) -> bool:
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
            handle_potential_counterexample(k, comp, method=f"gen_gluing_{tag}")
        if vv != 0:
            return False
        added, _ = catalog.add(k, comp, origin=tag)
        if added:
            out_specs.append((k, specs))
        return added

    frontier: List[Tuple[int, List[Tuple[str, Tuple[int, ...]]], Set[Tuple[int, int]], Set[Tuple[int, int]]]] = []
    for kind, sz in block_sizes.items():
        vs = tuple(range(sz))
        sh, dd = get_shadow_and_d(kind, vs)
        if try_register([(kind, vs)], f"single_{kind}"):
            frontier.append((sz, [(kind, vs)], sh, dd))

    while frontier:
        next_frontier = []
        for cur_n, specs, cur_sh, cur_d in frontier:
            if len(specs) >= 4:
                continue
            for kind, sz in block_sizes.items():
                # Only allow adding a block whose shadow is disjoint from cur_sh AND D is disjoint from cur_d!
                # Check overlaps of size s = 0, 1, 2, 3, 4 (capped by cur_n and max_n)
                for s in range(0, min(sz, cur_n) + 1):
                    new_n = cur_n + (sz - s)
                    if new_n > max_n:
                        continue
                    fresh = tuple(range(cur_n, new_n))
                    # For K5: all pairs in new block are in BOTH sh and D, so no pair of old_vs can be in cur_sh | cur_d
                    if kind == "K5":
                        for old_vs in combinations(range(cur_n), s):
                            bad = False
                            for p in combinations(old_vs, 2):
                                if p in cur_sh or p in cur_d:
                                    bad = True
                                    break
                            if bad:
                                continue
                            new_vs = old_vs + fresh
                            nsh, nd = get_shadow_and_d(kind, new_vs)
                            new_specs = specs + [(kind, new_vs)]
                            tag = "+".join(k for k, _ in new_specs)
                            if try_register(new_specs, tag):
                                next_frontier.append((new_n, new_specs, cur_sh | nsh, cur_d | nd))
                    else:
                        # For T33 / T34: assign r of old_vs to A, (s-r) to B
                        # Constraints on old_vs pairs:
                        # - AA pairs: not in cur_sh and not in cur_d
                        # - AB pairs: not in cur_sh (CAN be in cur_d!)
                        # - BB pairs: not in cur_d (CAN be in cur_sh!)
                        # Wait: to keep search fast, prune early!
                        if s >= 5:
                            continue
                        for old_vs in combinations(range(cur_n), s):
                            # Quick check: no pair can be in BOTH cur_sh and cur_d if it's placed anywhere!
                            # Because every pair in T33/T34 is in EITHER sh OR d (or both)!
                            impossible = False
                            for p in combinations(old_vs, 2):
                                if p in cur_sh and p in cur_d:
                                    impossible = True
                                    break
                            if impossible:
                                continue
                            for r in range(0, min(3, s) + 1):
                                if s - r > sz - 3:
                                    continue
                                for in_a in combinations(old_vs, r):
                                    in_a_set = set(in_a)
                                    in_b = tuple(v for v in old_vs if v not in in_a_set)
                                    ok_pairs = True
                                    # AA pairs
                                    for p in combinations(in_a, 2):
                                        if p in cur_sh or p in cur_d:
                                            ok_pairs = False
                                            break
                                    if not ok_pairs:
                                        continue
                                    # AB pairs
                                    for u in in_a:
                                        for v in in_b:
                                            p = (u, v) if u < v else (v, u)
                                            if p in cur_sh:
                                                ok_pairs = False
                                                break
                                        if not ok_pairs:
                                            break
                                    if not ok_pairs:
                                        continue
                                    # BB pairs
                                    for p in combinations(in_b, 2):
                                        if p in cur_d:
                                            ok_pairs = False
                                            break
                                    if not ok_pairs:
                                        continue
                                    need_a = 3 - r
                                    new_vs = in_a + fresh[:need_a] + in_b + fresh[need_a:]
                                    nsh, nd = get_shadow_and_d(kind, new_vs)
                                    assert not (cur_sh & nsh) and not (cur_d & nd)
                                    new_specs = specs + [(kind, new_vs)]
                                    has_ov2 = any(
                                        len(set(new_vs) & set(prev_vs)) >= 2 for _, prev_vs in specs
                                    )
                                    tag = ("ov2_" if has_ov2 else "L5_") + "+".join(
                                        k for k, _ in new_specs
                                    )
                                    if try_register(new_specs, tag):
                                        next_frontier.append(
                                            (new_n, new_specs, cur_sh | nsh, cur_d | nd)
                                        )
        frontier = next_frontier
    return catalog.entries


def collect_seeds(gen_v0: Sequence[Dict[str, Any]]) -> List[Tuple[str, int, List[Tuple[int, int, int]]]]:
    """Build a comprehensive, diverse set of seeds across n = 8..14."""
    seeds: List[Tuple[str, int, List[Tuple[int, int, int]]]] = []

    # 1. Representative V=0 families embedded in n = 8..14
    # Include K5, T33, T34 embedded at n=8 (plus at their exact active_n), plus diverse 2/3/4-block & ov2 classes
    seeds.append(("V0_K5_in_n8", 8, make_k5([0, 1, 2, 3, 4])))
    seeds.append(("V0_T33_in_n8", 8, make_t3k([0, 1, 2], [3, 4, 5])))
    seeds.append(("V0_T34_in_n8", 8, make_t3k([0, 1, 2], [3, 4, 5, 6])))
    seeds.append(("V0_K5_in_n9", 9, make_k5([0, 1, 2, 3, 4])))
    seeds.append(("V0_T34_in_n9", 9, make_t3k([0, 1, 2], [3, 4, 5, 6])))

    # Add representatives from gen_v0 for active_n in 9..14 (all distinct by (active_n, E, origin_prefix))
    seen_bucket: Counter = Counter()
    for ent in gen_v0:
        k = ent["active_n"]
        if k < 9 or k > 14:
            continue
        is_ov2 = ent["origin"].startswith("ov2_")
        bucket = (k, ent["E"], is_ov2)
        if seen_bucket[bucket] < 2:
            seen_bucket[bucket] += 1
            seeds.append((f"V0_{ent['origin']}_n{k}_e{ent['E']}_id{ent['id']}", k, ent["edges"]))
            # Also embed 9-vertex and 10-vertex V=0 seeds into n+1 to allow 1-extra-vertex bridging
            if k in (9, 10) and seen_bucket[bucket] == 1:
                seeds.append((f"V0_{ent['origin']}_n{k}_in_n{k+1}", k + 1, ent["edges"]))

    # 2. Best induced PG(2,4) and AG(2,5) subhypergraphs for n = 8..14
    struct_path = Path(__file__).resolve().parent / "structured_summary.json"
    if struct_path.exists():
        with open(struct_path, encoding="utf-8") as f:
            ss = json.load(f)
        for key, wfile in [("pg24", "t3_n21_construction_210.json"), ("ag25", "t3_n25_construction_300.json")]:
            with open(WITNESS_DIR / wfile, encoding="utf-8") as wf:
                full_edges = normalize_edges(json.load(wf)["edges"])
            for k_str, rec in ss[key]["best_nonempty_induced_by_n"].items():
                k = int(k_str)
                if 8 <= k <= 14:
                    sub = sorted(rec["subset"])
                    mp = {v: i for i, v in enumerate(sub)}
                    sset = set(sub)
                    es = [
                        tuple(sorted((mp[a], mp[b], mp[c])))
                        for a, b, c in full_edges
                        if a in sset and b in sset and c in sset
                    ]
                    seeds.append((f"{key}_ind_n{k}_V{rec['V']}", k, sorted(es)))

    # 3. Full star, YE(n), and best partial stars for n = 8..14
    for n in range(8, 15):
        full_star = [(0, i, j) for i, j in combinations(range(1, n), 2)]
        matching = [(1 + 3 * i, 2 + 3 * i, 3 + 3 * i) for i in range((n - 1) // 3)]
        seeds.append((f"full_star_n{n}", n, full_star))
        seeds.append((f"YE_n{n}", n, sorted(full_star + matching)))
        # Partial star K_{a,b} with a = (n-1)//2, b = (n-1) - a
        a = (n - 1) // 2
        left = list(range(1, 1 + a))
        right = list(range(1 + a, n))
        seeds.append((f"partial_star_K_{len(left)}_{len(right)}_n{n}", n, [(0, u, v) for u in left for v in right]))

    # 4. Near-0 structured families
    seeds.append(("near0_T35_n8", 8, make_t3k([0, 1, 2], [3, 4, 5, 6, 7])))
    seeds.append(("near0_T33_plus_B_n8", 8, make_t3k([0, 1, 2], [3, 4, 5]) + [(3, 4, 5)]))
    seeds.append(("near0_T34_plus_triple_n8", 8, make_t3k([0, 1, 2], [3, 4, 5, 6]) + [(3, 4, 5)]))
    seeds.append(("near0_K5_plus_K4_share1_n8", 8, make_k5([0, 1, 2, 3, 4]) + list(combinations([0, 5, 6, 7], 3))))
    seeds.append(("near0_K5_plus_K3_disj_n8", 8, make_k5([0, 1, 2, 3, 4]) + [(5, 6, 7)]))
    seeds.append(("near0_K5_minus_1e_n8", 8, make_k5([0, 1, 2, 3, 4])[:-1]))
    seeds.append(("near0_T36_n9", 9, make_t3k([0, 1, 2], [3, 4, 5, 6, 7, 8])))

    # 5. Best H1 search families for n = 9..14 (from existing_summary.json)
    exist_path = Path(__file__).resolve().parent / "existing_summary.json"
    if exist_path.exists():
        with open(exist_path, encoding="utf-8") as f:
            recs = json.load(f)
        by_n: Dict[int, List[Dict[str, Any]]] = defaultdict(list)
        for r in recs:
            if r.get("source") == "search_h1" and r.get("avoiding") and 8 <= r["n"] <= 14:
                by_n[r["n"]].append(r)
        for n in sorted(by_n):
            by_n[n].sort(key=lambda r: (-r["V"], -r["E"]))
            top = by_n[n][0]
            with open(ROOT / top["label"], encoding="utf-8") as f:
                es = normalize_edges(json.load(f)["edges"])
            seeds.append((f"H1_best_n{n}_V{top['V']}", n, es))

    return seeds


def scan_seed(
    label: str,
    n: int,
    edges: Sequence[Tuple[int, int, int]],
    v0_catalog: IsoCatalog,
    rng: random.Random,
) -> Dict[str, Any]:
    """Run exhaustive 1-edge/2-edge/swap scans + targeted multi-edge moves on one seed."""
    fh = FastHypergraph(n, edges)
    assert fh.violations == 0, f"Seed {label} is not avoiding!"
    base_e, base_s, base_d, base_v = fh.e_count, fh.shadow_size, fh.d_size, fh.V

    best_v = base_v
    best_e = base_e
    best_move = "seed"
    new_v0_ids: Set[int] = set()
    evals = Counter()

    def check_state(move_desc: str) -> None:
        nonlocal best_v, best_e, best_move
        if fh.violations != 0 or fh.e_count == 0:
            return
        v = fh.V
        if v > 0:
            handle_potential_counterexample(n, fh.current_edges(), method=f"perturb:{label}:{move_desc}")
        if (v, fh.e_count) > (best_v, best_e):
            best_v = v
            best_e = fh.e_count
            best_move = move_desc
        if v == 0:
            added, cid = v0_catalog.add(n, fh.current_edges(), origin=f"perturb:{label}:{move_desc}")
            if added:
                new_v0_ids.add(cid)

    # 1. Exhaustive 1-edge deletions
    active_list = sorted(fh.active_edges)
    for e_idx in active_list:
        evals["1-del"] += 1
        fh.remove_edge(e_idx)
        check_state("1-del")
        fh.add_edge(e_idx)

    # 2. Exhaustive 1-edge additions (and collect all individually valid additions)
    valid_adds: List[Tuple[int, int]] = []  # (dv, idx)
    for idx in range(fh.num_all_edges):
        if fh.in_H[idx]:
            continue
        evals["1-add"] += 1
        if fh.can_add_avoiding(idx):
            dv = fh.delta_v_add(idx)
            valid_adds.append((dv, idx))
            if base_v + dv >= 0 or base_v + dv > best_v:
                fh.add_edge(idx)
                check_state("1-add")
                fh.remove_edge(idx)

    # 3. Exhaustive 1-for-1 swaps (for all e_out in H, all valid e_in not in H)
    # Fast: remove e_out, then check all non-H edges with can_add_avoiding
    for e_out in active_list:
        fh.remove_edge(e_out)
        v_after_rm = fh.V
        for e_in in range(fh.num_all_edges):
            if fh.in_H[e_in] or e_in == e_out:
                continue
            evals["1-for-1"] += 1
            dv = fh.delta_v_add(e_in)
            if v_after_rm + dv >= max(0, best_v) or v_after_rm + dv > best_v:
                if fh.can_add_avoiding(e_in):
                    fh.add_edge(e_in)
                    check_state("1-for-1")
                    fh.remove_edge(e_in)
        fh.add_edge(e_out)

    # 4. Exhaustive 2-edge deletions (when |E| <= 45, else top-40 edges by delta_v_remove)
    del_cands = active_list
    if len(del_cands) > 45:
        scored_del = sorted(((fh.delta_v_remove(i), i) for i in active_list), reverse=True)
        del_cands = [i for _, i in scored_del[:45]]
    for i_pos in range(len(del_cands)):
        e1 = del_cands[i_pos]
        fh.remove_edge(e1)
        for j_pos in range(i_pos + 1, len(del_cands)):
            e2 = del_cands[j_pos]
            evals["2-del"] += 1
            dv2 = fh.delta_v_remove(e2)
            if fh.V + dv2 >= max(0, best_v) or fh.V + dv2 > best_v:
                fh.remove_edge(e2)
                check_state("2-del")
                fh.add_edge(e2)
        fh.add_edge(e1)

    # 5. Exhaustive 2-edge additions (among all individually valid 1-additions!)
    # Note: if H U {e1, e2} is avoiding, both H U {e1} and H U {e2} MUST be avoiding (Lemma 1)!
    # So restricting to pairs from valid_adds is 100% EXHAUSTIVE over all avoiding 2-edge additions!
    valid_add_ids = [idx for _, idx in valid_adds]
    # Exact check: if len(valid_add_ids) <= 220, check ALL pairs; else check all pairs with top-180 by dv
    add_pool = valid_add_ids
    if len(add_pool) > 220:
        valid_adds.sort(reverse=True)
        add_pool = [idx for _, idx in valid_adds[:180]]
    for i_pos in range(len(add_pool)):
        e1 = add_pool[i_pos]
        fh.add_edge(e1)
        v1 = fh.V
        for j_pos in range(i_pos + 1, len(add_pool)):
            e2 = add_pool[j_pos]
            evals["2-add"] += 1
            dv2 = fh.delta_v_add(e2)
            if v1 + dv2 >= max(0, best_v) or v1 + dv2 > best_v:
                if fh.can_add_avoiding(e2):
                    fh.add_edge(e2)
                    check_state("2-add")
                    fh.remove_edge(e2)
        fh.remove_edge(e1)

    # 6. Targeted 1-del + 2-add AND 2-del + 1-add (especially for high-V seeds with base_v >= -4)
    if base_v >= -4 and len(active_list) <= 45:
        # 1-del + 2-add: for each removed edge (up to 25), pick top-60 best valid adds and test all pairs
        sub_del = active_list if len(active_list) <= 25 else rng.sample(active_list, 25)
        for e_out in sub_del:
            fh.remove_edge(e_out)
            cands = []
            for e_in in range(fh.num_all_edges):
                if not fh.in_H[e_in] and e_in != e_out and fh.can_add_avoiding(e_in):
                    cands.append((fh.delta_v_add(e_in), e_in))
            cands.sort(reverse=True)
            top_cands = [idx for _, idx in cands[:50]]
            for p1 in range(len(top_cands)):
                a1 = top_cands[p1]
                fh.add_edge(a1)
                v1 = fh.V
                for p2 in range(p1 + 1, len(top_cands)):
                    a2 = top_cands[p2]
                    evals["1del+2add"] += 1
                    dv2 = fh.delta_v_add(a2)
                    if v1 + dv2 >= max(0, best_v) or v1 + dv2 > best_v:
                        if fh.can_add_avoiding(a2):
                            fh.add_edge(a2)
                            check_state("1del+2add")
                            fh.remove_edge(a2)
                fh.remove_edge(a1)
            fh.add_edge(e_out)

        # 2-del + 1-add (sampled up to 150 pairs of deletions)
        del_pairs = list(combinations(active_list, 2))
        if len(del_pairs) > 150:
            del_pairs = rng.sample(del_pairs, 150)
        for e1, e2 in del_pairs:
            fh.remove_edge(e1)
            fh.remove_edge(e2)
            v_rm = fh.V
            for e_in in range(fh.num_all_edges):
                if fh.in_H[e_in] or e_in == e1 or e_in == e2:
                    continue
                evals["2del+1add"] += 1
                dv = fh.delta_v_add(e_in)
                if v_rm + dv >= max(0, best_v) or v_rm + dv > best_v:
                    if fh.can_add_avoiding(e_in):
                        fh.add_edge(e_in)
                        check_state("2del+1add")
                        fh.remove_edge(e_in)
            fh.add_edge(e2)
            fh.add_edge(e1)

    # 7. Targeted greedy trajectories:
    # 7a. Greedy D-killer deletion trajectory all the way down to 1 edge
    fh_del = FastHypergraph(n, edges)
    while fh_del.e_count > 1:
        best_rm = max(fh_del.active_edges, key=lambda idx: (fh_del.delta_v_remove(idx), rng.random()))
        fh_del.remove_edge(best_rm)
        evals["greedy-del"] += 1
        v = fh_del.V
        if v > 0:
            handle_potential_counterexample(n, fh_del.current_edges(), method=f"greedy_del:{label}")
        if (v, fh_del.e_count) > (best_v, best_e):
            best_v = v
            best_e = fh_del.e_count
            best_move = f"greedy-del(E={fh_del.e_count})"
        if v == 0:
            added, cid = v0_catalog.add(n, fh_del.current_edges(), origin=f"greedy_del:{label}")
            if added:
                new_v0_ids.add(cid)

    # 7b. Greedy bridging / shadow-contained additions (up to 15 steps from seed)
    for trial in range(5):
        fh_add = FastHypergraph(n, edges)
        for step in range(15):
            # Prefer edges with maximum delta_v_add (ties broken by how many pairs already in shadow)
            cands = []
            for idx in range(fh_add.num_all_edges):
                if not fh_add.in_H[idx] and fh_add.can_add_avoiding(idx):
                    dv = fh_add.delta_v_add(idx)
                    sh_hits = sum(1 for p, _ in fh_add.edge_subpairs[idx] if fh_add.pair_third[p])
                    cands.append((dv, sh_hits, rng.random(), idx))
            if not cands:
                break
            cands.sort(reverse=True)
            pick = cands[0][3] if trial == 0 else cands[rng.randrange(min(4, len(cands)))][3]
            fh_add.add_edge(pick)
            evals["greedy-add"] += 1
            v = fh_add.V
            if v > 0:
                handle_potential_counterexample(n, fh_add.current_edges(), method=f"greedy_add:{label}")
            if (v, fh_add.e_count) > (best_v, best_e):
                best_v = v
                best_e = fh_add.e_count
                best_move = f"greedy-add(step={step+1},E={fh_add.e_count})"
            if v == 0:
                added, cid = v0_catalog.add(n, fh_add.current_edges(), origin=f"greedy_add:{label}")
                if added:
                    new_v0_ids.add(cid)

    # 7c. Multi-step ruin-and-rebuild kicks around V=0 seeds (delete 2..4 edges, then greedy steepest V ascent)
    if base_v >= -2 and fh.e_count >= 5:
        for kick in range(12):
            fh_k = FastHypergraph(n, edges)
            rm_cnt = rng.randint(2, min(4, fh_k.e_count - 1))
            for idx in rng.sample(sorted(fh_k.active_edges), rm_cnt):
                fh_k.remove_edge(idx)
            # Steepest ascent using 1-add or 1-del (never dropping to empty)
            for _ in range(25):
                best_act = None
                best_dv = -999
                # Check all valid adds
                for idx in range(fh_k.num_all_edges):
                    if not fh_k.in_H[idx] and fh_k.can_add_avoiding(idx):
                        dv = fh_k.delta_v_add(idx)
                        if dv > best_dv or (dv == best_dv and rng.random() < 0.25):
                            best_dv = dv
                            best_act = ("add", idx)
                # Also check dels if E > 4
                if fh_k.e_count > 4:
                    for idx in fh_k.active_edges:
                        dv = fh_k.delta_v_remove(idx)
                        if dv > best_dv:
                            best_dv = dv
                            best_act = ("del", idx)
                if best_act is None or best_dv < 0:
                    break
                if best_act[0] == "add":
                    fh_k.add_edge(best_act[1])
                else:
                    fh_k.remove_edge(best_act[1])
                evals["kick-ascent"] += 1
                v = fh_k.V
                if v > 0:
                    handle_potential_counterexample(n, fh_k.current_edges(), method=f"kick:{label}")
                if (v, fh_k.e_count) > (best_v, best_e):
                    best_v = v
                    best_e = fh_k.e_count
                    best_move = f"kick-ascent(E={fh_k.e_count})"
                if v == 0:
                    added, cid = v0_catalog.add(n, fh_k.current_edges(), origin=f"kick:{label}")
                    if added:
                        new_v0_ids.add(cid)

    return {
        "label": label,
        "n": n,
        "base_E": base_e,
        "base_V": base_v,
        "best_V": best_v,
        "best_E": best_e,
        "best_move": best_move,
        "valid_1_adds": len(valid_adds),
        "evals": dict(evals),
        "new_v0_discovered": sorted(new_v0_ids),
    }


def main() -> int:
    t0 = time.time()
    rng = random.Random(20261124)

    print("=== PART A: ENUMERATING ALL GENERALIZED V=0 GLUINGS (LEMMA 5 + BB<->AB OV2) ON n <= 14 ===")
    gen_v0 = enumerate_generalized_v0_gluings(max_n=14)
    l5_cnt = sum(1 for e in gen_v0 if not e["origin"].startswith("ov2_"))
    ov2_cnt = sum(1 for e in gen_v0 if e["origin"].startswith("ov2_"))
    print(f"Total distinct V=0 gluing classes on active_n <= 14: {len(gen_v0)} ({l5_cnt} Lemma 5 + {ov2_cnt} non-Lemma-5 BB<->AB ov2!)")
    by_n_all = Counter(e["active_n"] for e in gen_v0)
    by_n_ov2 = Counter(e["active_n"] for e in gen_v0 if e["origin"].startswith("ov2_"))
    print("  All by active_n:", dict(sorted(by_n_all.items())))
    print("  Non-Lemma-5 (ov2) by active_n:", dict(sorted(by_n_ov2.items())))

    # Save representative non-Lemma-5 ov2 V=0 JSONs to results/
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    ov2_saved = 0
    for ent in gen_v0:
        if ent["origin"].startswith("ov2_"):
            # Save all for active_n <= 12 and representatives for 13, 14 (up to 15 total)
            if ent["active_n"] <= 12 or ov2_saved < 18:
                fname = RESULTS_DIR / f"v0_nonL5_ov2_id{ent['id']:03d}_n{ent['active_n']}_e{ent['E']}.json"
                save_family_json(
                    fname,
                    n=ent["active_n"],
                    edges=ent["edges"],
                    method=f"Non-Lemma-5 BB<->AB 2-vertex overlap V=0: {ent['origin']}",
                    found_by="construction",
                )
                ov2_saved += 1
    print(f"Saved {ov2_saved} non-Lemma-5 BB<->AB ov2 V=0 JSON files to search/hunt_structured/results/")

    # Seed the IsoCatalog with ALL gen_v0 classes so perturbation scan detects genuinely NEW V=0 classes!
    v0_catalog = IsoCatalog()
    for ent in gen_v0:
        v0_catalog.add(ent["active_n"], ent["edges"], origin=ent["origin"])
    initial_v0_count = len(v0_catalog.entries)

    print(f"\n=== PART B: PERTURBATION SCANS ACROSS STRUCTURED SEEDS (n = 8..14) ===")
    seeds = collect_seeds(gen_v0)
    print(f"Prepared {len(seeds)} diverse seeds across n = 8..14.")

    scan_reports: List[Dict[str, Any]] = []
    total_evals: Counter = Counter()
    best_by_n: Dict[int, Dict[str, Any]] = {}

    for idx, (label, n, edges) in enumerate(seeds):
        rep = scan_seed(label, n, edges, v0_catalog, rng)
        scan_reports.append(rep)
        for k, v in rep["evals"].items():
            total_evals[k] += v
        cur = best_by_n.get(n)
        if cur is None or (rep["best_V"], rep["best_E"]) > (cur["best_V"], cur["best_E"]):
            best_by_n[n] = rep
        if rep["new_v0_discovered"]:
            print(f"  [NEW V=0!] Seed {label} discovered new V=0 class IDs: {rep['new_v0_discovered']}")
        if (idx + 1) % 15 == 0 or idx + 1 == len(seeds):
            print(f"  Scanned {idx+1}/{len(seeds)} seeds... elapsed {time.time()-t0:.1f}s")

    print("\n=== PERTURBATION SCAN SUMMARY BY n ===")
    print(f"{'n':>2s} | {'seeds':>5s} | {'best V':>6s} | {'best |E|':>8s} | Best seed & move")
    print("-" * 85)
    for n in range(8, 15):
        cnt = sum(1 for r in scan_reports if r["n"] == n)
        b = best_by_n[n]
        print(f"{n:2d} | {cnt:5d} | {b['best_V']:6d} | {b['best_E']:8d} | {b['label']} via {b['best_move']}")

    print("\n=== TOTAL NEIGHBORHOOD EVALUATIONS ===")
    for k, v in sorted(total_evals.items()):
        print(f"  {k:15s}: {v:,}")
    print(f"  TOTAL          : {sum(total_evals.values()):,}")

    # Check if ANY genuinely new V=0 classes were discovered beyond gen_v0!
    new_classes = v0_catalog.entries[initial_v0_count:]
    print(f"\n=== NEW V=0 CLASSES DISCOVERED BY PERTURBATION BEYOND GLUINGS: {len(new_classes)} ===")
    for ent in new_classes:
        print(
            f"  [NEW id={ent['id']}] active_n={ent['active_n']} |E|={ent['E']} |sh|={ent['shadow']} |D|={ent['D']} "
            f"| origin={ent['origin']} | {ent['structure']}"
        )
        fname = RESULTS_DIR / f"v0_discovered_id{ent['id']:03d}_n{ent['active_n']}_e{ent['E']}.json"
        save_family_json(
            fname,
            n=ent["active_n"],
            edges=ent["edges"],
            method=f"Perturbation-discovered V=0: {ent['origin']}",
            found_by="agent",
        )

    out_path = Path(__file__).resolve().parent / "perturbation_summary.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(
            {
                "elapsed_sec": round(time.time() - t0, 2),
                "total_v0_gluing_classes": len(gen_v0),
                "l5_v0_count": l5_cnt,
                "ov2_v0_count": ov2_cnt,
                "new_v0_discovered_count": len(new_classes),
                "total_evals": dict(total_evals),
                "scan_reports": scan_reports,
                "gen_v0_summary": [
                    {k: v for k, v in e.items() if k != "edges"} for e in gen_v0
                ],
                "new_v0_summary": [
                    {k: v for k, v in e.items() if k != "edges"} for e in new_classes
                ],
            },
            f,
            indent=2,
        )
    print(f"\nSaved perturbation summary to {out_path.relative_to(ROOT)} (elapsed {time.time()-t0:.1f}s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
