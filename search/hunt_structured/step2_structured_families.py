"""Step 2: Construct and evaluate V(H) on structured avoiding families for n = 8..14 (and higher n notes).

Covers:
1. Induced subhypergraphs and trimmings of PG(2,4) (n=21) and AG(2,5) (n=25):
   - Unions of lines, ovals/hyperovals, Baer subplane, unital, blocking sets, line complements
   - Greedy vertex deletion/addition, random subsets
   - Empirical check of exact formula V(H[S]) = -4*c4(S) - c3(S)
2. Star + matching (YE(n)), full star, partial stars + matchings, structured link graphs
3. Complete enumeration of partial linear spaces of K_5 blocks (partial S(2,5,n)) for n = 5..14
   (all exact V = 0 equality cases from Lemma 5!) + mixed block unions (K_5 + K_4 / YE(6) / YE(7))
4. Other notable avoiding families: intersecting families (Hilton-Milner, 2-out-of-3, Fano,
   random maximal intersecting), linear 3-graphs (STS(7), STS(9), STS(13)), partial K_5's,
   and 2-vertex-overlapping K_5 maximal avoiding subfamilies.
"""

from __future__ import annotations

import json
import random
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Sequence, Set, Tuple

from core import (
    ROOT,
    RESULTS_DIR,
    WITNESS_DIR,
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


def load_witness(name: str) -> Tuple[int, List[Tuple[int, int, int]]]:
    with open(WITNESS_DIR / name, encoding="utf-8") as f:
        w = json.load(f)
    return int(w["n"]), normalize_edges(w["edges"])


def extract_k5_lines(n: int, edges: Sequence[Tuple[int, int, int]]) -> List[Tuple[int, ...]]:
    """Extract all 5-element lines (K_5 blocks) from a design witness like PG(2,4) or AG(2,5)."""
    eset = set(edges)
    # Build pair -> set of common third vertices (plus endpoints = line)
    pair_to_line: Dict[Tuple[int, int], Tuple[int, ...]] = {}
    lines: Set[Tuple[int, ...]] = set()
    adj_third: Dict[Tuple[int, int], Set[int]] = defaultdict(set)
    for a, b, c in eset:
        adj_third[(a, b)].add(c)
        adj_third[(a, c)].add(b)
        adj_third[(b, c)].add(a)
    for (a, b), thirds in adj_third.items():
        if len(thirds) == 3:
            line = tuple(sorted((a, b, *thirds)))
            if all(t in eset for t in combinations(line, 3)):
                lines.add(line)
    return sorted(lines)


def induced_subhypergraph(
    edges: Sequence[Tuple[int, int, int]], subset: Sequence[int]
) -> Tuple[int, List[Tuple[int, int, int]]]:
    """Relabel induced edges on `subset` to 0..len(subset)-1."""
    s_sorted = sorted(subset)
    mp = {v: i for i, v in enumerate(s_sorted)}
    sset = set(s_sorted)
    out = [
        tuple(sorted((mp[a], mp[b], mp[c])))
        for a, b, c in edges
        if a in sset and b in sset and c in sset
    ]
    return len(s_sorted), sorted(out)


def trimmed_design_subhypergraph(
    lines: Sequence[Tuple[int, ...]],
    subset: Sequence[int],
    keep_sizes: Set[int],
) -> Tuple[int, List[Tuple[int, int, int]]]:
    """Build subhypergraph on `subset` keeping all triples from lines with |L & subset| in keep_sizes."""
    s_sorted = sorted(subset)
    mp = {v: i for i, v in enumerate(s_sorted)}
    sset = set(s_sorted)
    out: List[Tuple[int, int, int]] = []
    for line in lines:
        inter = [v for v in line if v in sset]
        if len(inter) in keep_sizes:
            mapped = [mp[v] for v in inter]
            for tri in combinations(mapped, 3):
                out.append(tuple(sorted(tri)))
    return len(s_sorted), sorted(set(out))


def find_pg24_special_subsets(n_all: int, lines: Sequence[Tuple[int, ...]]) -> Dict[str, List[int]]:
    """Find geometric subsets of PG(2,4): hyperoval (6), Baer subplane (7), unital (9), etc."""
    specials: Dict[str, List[int]] = {}
    line_sets = [set(L) for L in lines]
    # 1. Line (5), 2 lines (9), 3 concurrent lines (13), 3 non-concurrent lines (12), 4 general lines (14)
    L0 = lines[0]
    specials["1_line_5"] = list(L0)
    # Find line intersecting L0 at L0[0]
    p0 = L0[0]
    through_p0 = [L for L in lines if p0 in L]
    specials["2_lines_9"] = sorted(set(through_p0[0]) | set(through_p0[1]))
    specials["3_concurrent_lines_13"] = sorted(set(through_p0[0]) | set(through_p0[1]) | set(through_p0[2]))
    # 3 non-concurrent lines (triangle)
    for L2 in lines:
        if p0 not in L2:
            specials["3_triangle_lines_12"] = sorted(set(through_p0[0]) | set(through_p0[1]) | set(L2))
            # 4 general lines (no 3 concurrent)
            tri_pts = {
                (set(through_p0[0]) & set(through_p0[1])).pop(),
                (set(through_p0[0]) & set(L2)).pop(),
                (set(through_p0[1]) & set(L2)).pop(),
            }
            for L3 in lines:
                if L3 != through_p0[0] and L3 != through_p0[1] and L3 != L2:
                    if not (set(L3) & tri_pts):
                        specials["4_general_lines_14"] = sorted(
                            set(through_p0[0]) | set(through_p0[1]) | set(L2) | set(L3)
                        )
                        break
            break

    # 2. Hyperoval (6-arc: no 3 collinear) via backtracking
    pts = list(range(n_all))
    collinear_triples = {tri for L in lines for tri in combinations(L, 3)}

    def find_arc(target: int, cur: List[int], start: int) -> List[int] | None:
        if len(cur) == target:
            return list(cur)
        for v in range(start, n_all):
            ok = True
            for i in range(len(cur)):
                for j in range(i + 1, len(cur)):
                    if tuple(sorted((cur[i], cur[j], v))) in collinear_triples:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                cur.append(v)
                res = find_arc(target, cur, v + 1)
                if res is not None:
                    return res
                cur.pop()
        return None

    hyperoval = find_arc(6, [], 0)
    if hyperoval:
        specials["hyperoval_6"] = hyperoval

    # 3. Baer subplane PG(2,2) (7 points, 7 lines of intersection size 3, no 4-secants or 5-secants)
    # Start from a 4-arc (quadrangle): its 6 secants determine 3 diagonal points -> 7 points!
    if hyperoval:
        quad = hyperoval[:4]
        secants = []
        for a, b in combinations(quad, 2):
            for L in line_sets:
                if a in L and b in L:
                    secants.append((frozenset((a, b)), L))
                    break
        # Opposite pairs of sides of quadrangle meet at diagonal points
        diag = set()
        for i in range(len(secants)):
            for j in range(i + 1, len(secants)):
                if not (secants[i][0] & secants[j][0]):
                    inter = secants[i][1] & secants[j][1]
                    diag.update(inter)
        baer = sorted(set(quad) | diag)
        if len(baer) == 7:
            specials["baer_subplane_7"] = baer

    # 4. Unital (9 points, every line meets in 1 or 3 points): search via greedy/backtracking or complements
    # In PG(2,4), the complement of 3 non-concurrent lines has 21 - 12 = 9 points! Let's check its secant spectrum.
    if "3_triangle_lines_12" in specials:
        comp_tri = sorted(set(pts) - set(specials["3_triangle_lines_12"]))
        specials["complement_3_triangle_lines_9"] = comp_tri
    if "2_lines_9" in specials:
        specials["complement_2_lines_12"] = sorted(set(pts) - set(specials["2_lines_9"]))
    if "baer_subplane_7" in specials:
        specials["complement_baer_14"] = sorted(set(pts) - set(specials["baer_subplane_7"]))
    if "hyperoval_6" in specials:
        specials["complement_hyperoval_15"] = sorted(set(pts) - set(specials["hyperoval_6"]))

    return specials


def analyze_design_subhypergraphs(
    name: str,
    n_all: int,
    edges: Sequence[Tuple[int, int, int]],
    lines: Sequence[Tuple[int, ...]],
    rng: random.Random,
    extra_specials: Dict[str, List[int]] | None = None,
) -> Dict[str, Any]:
    """Analyze induced and trimmed subhypergraphs of PG(2,4) or AG(2,5)."""
    formula_checks = 0
    best_induced_by_n: Dict[int, Dict[str, Any]] = {}
    best_nonempty_induced_by_n: Dict[int, Dict[str, Any]] = {}
    best_trimmed_by_n: Dict[int, Dict[str, Any]] = {}

    def record_subset(subset: Sequence[int], tag: str) -> None:
        nonlocal formula_checks
        k = len(subset)
        if k < 5:
            return
        # Check induced subhypergraph
        _, sub_edges = induced_subhypergraph(edges, subset)
        e_cnt, s_cnt, d_cnt, v_val = eval_stats(k, sub_edges)
        # Verify exact theoretical formula: V = -4 * c4 - c3
        sset = set(subset)
        c5 = c4 = c3 = 0
        for L in lines:
            sz = sum(1 for v in L if v in sset)
            if sz == 5:
                c5 += 1
            elif sz == 4:
                c4 += 1
            elif sz == 3:
                c3 += 1
        assert v_val == -4 * c4 - c3, (name, tag, k, v_val, c4, c3)
        formula_checks += 1
        if v_val > 0:
            handle_potential_counterexample(k, sub_edges, method=f"{name} induced {tag}")

        entry = {
            "n": k,
            "tag": tag,
            "E": e_cnt,
            "shadow": s_cnt,
            "D": d_cnt,
            "V": v_val,
            "c5": c5,
            "c4": c4,
            "c3": c3,
            "subset": sorted(subset),
        }
        cur = best_induced_by_n.get(k)
        if cur is None or (v_val, e_cnt) > (cur["V"], cur["E"]):
            best_induced_by_n[k] = entry
        if e_cnt > 0:
            cur_ne = best_nonempty_induced_by_n.get(k)
            if cur_ne is None or (v_val, e_cnt) > (cur_ne["V"], cur_ne["E"]):
                best_nonempty_induced_by_n[k] = entry

        # Also evaluate trimmed version keeping ONLY 5-lines (gives V=0 whenever c5 >= 1)
        if c5 >= 1:
            _, trim_edges = trimmed_design_subhypergraph(lines, subset, {5})
            te, ts, td, tv = eval_stats(k, trim_edges)
            assert tv == 0 and te == 10 * c5
            t_entry = {
                "n": k,
                "tag": f"{tag}_only_k5_lines",
                "E": te,
                "shadow": ts,
                "D": td,
                "V": tv,
                "c5": c5,
                "subset": sorted(subset),
            }
            cur_t = best_trimmed_by_n.get(k)
            if cur_t is None or (tv, te) > (cur_t["V"], cur_t["E"]):
                best_trimmed_by_n[k] = t_entry

    # 1. Special geometric subsets and their extensions/shrinkings
    if extra_specials:
        for tag, sub in extra_specials.items():
            record_subset(sub, tag)
            # Extend by adding arbitrary vertices up to size 14
            rem = [v for v in range(n_all) if v not in set(sub)]
            for target_n in range(max(8, len(sub) + 1), min(15, n_all)):
                for trial in range(15):
                    add = rng.sample(rem, target_n - len(sub))
                    record_subset(sub + add, f"{tag}+rand{target_n}")

    # 2. Unions of 1, 2, 3, 4 lines (both intersecting and disjoint/parallel)
    for L1 in lines[:6]:
        record_subset(list(L1), "1_line")
        for L2 in lines:
            u2 = sorted(set(L1) | set(L2))
            if len(u2) in (9, 10):
                record_subset(u2, f"2_lines_{len(u2)}")
                # Pad 2 lines to n = 10..14
                rem = [v for v in range(n_all) if v not in set(u2)]
                for target_n in range(len(u2) + 1, 15):
                    for _ in range(10):
                        record_subset(u2 + rng.sample(rem, target_n - len(u2)), f"2_lines_pad_{target_n}")
                break

    # Check 3-line unions (sampled)
    for _ in range(400):
        chosen = rng.sample(lines, 3)
        u3 = sorted(set().union(*chosen))
        record_subset(u3, f"3_lines_{len(u3)}")

    # 3. Greedy vertex deletion from full plane maximizing V (and maximizing |E|)
    for mode in ("max_V", "max_E"):
        for start_trial in range(25):
            cur = list(range(n_all))
            while len(cur) > 8:
                best_score = None
                best_cands = []
                for v in cur:
                    nxt = [x for x in cur if x != v]
                    sset = set(nxt)
                    c5 = c4 = c3 = 0
                    for L in lines:
                        sz = sum(1 for x in L if x in sset)
                        if sz == 5:
                            c5 += 1
                        elif sz == 4:
                            c4 += 1
                        elif sz == 3:
                            c3 += 1
                    e_cnt = 10 * c5 + 4 * c4 + c3
                    v_val = -4 * c4 - c3
                    score = (v_val, e_cnt) if mode == "max_V" else (e_cnt, v_val)
                    if best_score is None or score > best_score:
                        best_score = score
                        best_cands = [v]
                    elif score == best_score:
                        best_cands.append(v)
                drop = rng.choice(best_cands)
                cur.remove(drop)
                record_subset(cur, f"greedy_del_{mode}")

    # 4. Random subsets for n = 8..14 (and 15..n_all-1)
    for k in range(8, n_all):
        num_samples = 1500 if k <= 14 else 200
        for _ in range(num_samples):
            sub = rng.sample(range(n_all), k)
            record_subset(sub, f"random_{k}")

    return {
        "name": name,
        "formula_checks": formula_checks,
        "best_induced_by_n": best_induced_by_n,
        "best_nonempty_induced_by_n": best_nonempty_induced_by_n,
        "best_trimmed_by_n": best_trimmed_by_n,
    }


def enumerate_all_partial_k5_spaces(max_n: int = 14) -> List[Dict[str, Any]]:
    """Exhaustively enumerate all isomorphism classes of non-empty partial S(2,5,n) for n <= max_n.

    A partial S(2,5,n) is a collection of 5-subsets (blocks) pairwise intersecting in <= 1 vertex.
    Every such family is avoiding (Lemma 5) and achieves V(H) = 0 exactly!
    """
    # Represent a partial linear space on active vertices (no isolated vertices) as a list of 5-tuples.
    # Since each block has size 5 and pairwise intersection <= 1:
    # For max_n = 14, maximum number of blocks is 4 (since 5 blocks need >= 15 vertices).
    classes: List[Tuple[int, List[Tuple[int, ...]], List[Tuple[int, int, int]]]] = []
    seen_sigs: Dict[Tuple, List[Tuple[int, List[Tuple[int, int, int]]]]] = defaultdict(list)

    def register_blocks(blocks: List[Tuple[int, ...]]) -> bool:
        edges: List[Tuple[int, int, int]] = []
        for b in blocks:
            edges.extend(combinations(b, 3))
        k, comp = active_support(edges)
        if k > max_n:
            return False
        sig = vertex_invariant_signature(k, comp)
        for ek, ecomp in seen_sigs[sig]:
            if are_isomorphic_support(k, comp, ek, ecomp):
                return False
        seen_sigs[sig].append((k, comp))
        classes.append((k, [tuple(sorted(b)) for b in blocks], comp))
        return True

    # BFS over number of blocks b = 1, 2, 3, 4
    first_block = (0, 1, 2, 3, 4)
    register_blocks([first_block])
    frontier: List[Tuple[int, List[Tuple[int, ...]]]] = [(5, [first_block])]

    while frontier:
        next_frontier: List[Tuple[int, List[Tuple[int, ...]]]] = []
        for cur_n, blocks in frontier:
            # Try adding one new 5-block that meets each existing block in <= 1 vertex
            # A new block chooses s vertices from 0..cur_n-1 (independent set wrt existing blocks' pairs)
            # and (5 - s) fresh vertices cur_n .. cur_n + (5-s) - 1.
            covered_pairs: Set[Tuple[int, int]] = set()
            for b in blocks:
                for p in combinations(b, 2):
                    covered_pairs.add(p)

            for s in range(0, min(5, cur_n) + 1):
                new_n = cur_n + (5 - s)
                if new_n > max_n:
                    continue
                fresh = tuple(range(cur_n, new_n))
                # Choose s vertices from 0..cur_n-1 with no pair in covered_pairs
                for old_vs in combinations(range(cur_n), s):
                    ok = True
                    for p in combinations(old_vs, 2):
                        if p in covered_pairs:
                            ok = False
                            break
                    if not ok:
                        continue
                    nb = tuple(sorted(old_vs + fresh))
                    new_blocks = blocks + [nb]
                    if register_blocks(new_blocks):
                        next_frontier.append((new_n, new_blocks))
        frontier = next_frontier

    out: List[Dict[str, Any]] = []
    for k, blocks, comp in sorted(classes, key=lambda x: (x[0], len(x[1]))):
        ok, why = check_avoiding(k, comp)
        assert ok, why
        e_cnt, s_cnt, d_cnt, v_val = eval_stats(k, comp)
        assert v_val == 0 and e_cnt == 10 * len(blocks), (k, blocks, e_cnt, s_cnt, d_cnt, v_val)
        out.append(
            {
                "active_n": k,
                "num_blocks": len(blocks),
                "blocks": [list(b) for b in blocks],
                "edges": comp,
                "E": e_cnt,
                "shadow": s_cnt,
                "D": d_cnt,
                "V": v_val,
                "description": describe_k5_structure(k, comp),
            }
        )
    return out


def eval_star_and_partial_stars() -> List[Dict[str, Any]]:
    """Evaluate full stars, YE(n), partial stars + matchings, and structured link graphs."""
    results: List[Dict[str, Any]] = []

    def test_fam(n: int, edges: Sequence[Tuple[int, int, int]], label: str) -> None:
        ok, why = check_avoiding(n, edges)
        if not ok:
            return
        e_cnt, s_cnt, d_cnt, v_val = eval_stats(n, edges)
        if v_val > 0:
            handle_potential_counterexample(n, edges, method=f"star_family {label}")
        results.append(
            {
                "n": n,
                "label": label,
                "E": e_cnt,
                "shadow": s_cnt,
                "D": d_cnt,
                "V": v_val,
            }
        )

    for n in range(8, 15):
        # 1. Full star + k matching edges
        full_star = [(0, i, j) for i, j in combinations(range(1, n), 2)]
        max_m = (n - 1) // 3
        for k in range(max_m + 1):
            matching = [(1 + 3 * i, 2 + 3 * i, 3 + 3 * i) for i in range(k)]
            test_fam(n, full_star + matching, f"full_star+{k}_matching")

        # 2. Partial stars: link graph G on {1..n-1}
        # 2a. Clique K_m in link (m = 3..n-1)
        for m in range(3, n):
            edges = [(0, i, j) for i, j in combinations(range(1, m + 1), 2)]
            test_fam(n, edges, f"partial_star_K{m}")
            # Add matching outside K_m
            rem = list(range(m + 1, n))
            extra = [tuple(rem[3 * i : 3 * i + 3]) for i in range(len(rem) // 3)]
            if extra:
                test_fam(n, edges + extra, f"partial_star_K{m}+disjoint_match")

        # 2b. Complete bipartite link K_{a,b}
        for a in range(1, n - 1):
            for b in range(a, n - a):
                left = list(range(1, 1 + a))
                right = list(range(1 + a, 1 + a + b))
                edges = [(0, u, v) for u in left for v in right]
                test_fam(n, edges, f"partial_star_K_{a}_{b}")

        # 2c. Turan 3-partite, cycle, wheel, disjoint K_4's in link
        # Cycle C_{n-1}
        cyc = [(0, 1 + i, 1 + ((i + 1) % (n - 1))) for i in range(n - 1)]
        test_fam(n, [tuple(sorted(e)) for e in cyc], f"partial_star_C{n-1}")

        # Complete r-partite Turan link graphs (r = 3, 4)
        for r in (3, 4):
            parts = [[] for _ in range(r)]
            for idx, v in enumerate(range(1, n)):
                parts[idx % r].append(v)
            edges = []
            for i in range(r):
                for j in range(i + 1, r):
                    for u in parts[i]:
                        for v in parts[j]:
                            edges.append(tuple(sorted((0, u, v))))
            test_fam(n, edges, f"partial_star_Turan_{r}part")

    return results


def eval_mixed_lemma5_and_other(rng: random.Random) -> List[Dict[str, Any]]:
    """Evaluate mixed Lemma 5 block unions, intersecting families, STS, and other constructions."""
    results: List[Dict[str, Any]] = []

    def ye_edges(verts: Sequence[int]) -> List[Tuple[int, int, int]]:
        v0 = verts[0]
        rest = list(verts[1:])
        star = [tuple(sorted((v0, a, b))) for a, b in combinations(rest, 2)]
        match = [tuple(sorted(rest[3 * i : 3 * i + 3])) for i in range(len(rest) // 3)]
        return star + match

    def k_edges(verts: Sequence[int]) -> List[Tuple[int, int, int]]:
        return [tuple(sorted(c)) for c in combinations(verts, 3)]

    def record(n: int, edges: Sequence[Tuple[int, int, int]], label: str) -> None:
        norm = normalize_edges(edges)
        ok, why = check_avoiding(n, norm)
        if not ok:
            return
        e_cnt, s_cnt, d_cnt, v_val = eval_stats(n, norm)
        if v_val > 0:
            handle_potential_counterexample(n, norm, method=f"other_structured {label}")
        results.append(
            {
                "n": n,
                "label": label,
                "E": e_cnt,
                "shadow": s_cnt,
                "D": d_cnt,
                "V": v_val,
                "structure": describe_k5_structure(n, norm),
            }
        )

    # 1. Mixed Lemma 5 block unions for n = 8..14
    # K_5 + K_4 (1-shared: 8 verts; disjoint: 9 verts)
    record(8, k_edges([0, 1, 2, 3, 4]) + k_edges([0, 5, 6, 7]), "Lemma5_K5+K4_share1")
    record(9, k_edges([0, 1, 2, 3, 4]) + k_edges([5, 6, 7, 8]), "Lemma5_K5+K4_disjoint")
    # K_5 + K_3 (1-shared: 7 verts; disjoint: 8 verts)
    record(8, k_edges([0, 1, 2, 3, 4]) + [(5, 6, 7)], "Lemma5_K5+K3_disjoint")
    record(8, k_edges([0, 1, 2, 3, 4]) + [(0, 5, 6)], "Lemma5_K5+K3_share1")
    # K_5 + YE(6) (1-shared: 10 verts; disjoint: 11 verts)
    record(10, k_edges(range(5)) + ye_edges([0, 5, 6, 7, 8, 9]), "Lemma5_K5+YE6_share1")
    record(11, k_edges(range(5)) + ye_edges(range(5, 11)), "Lemma5_K5+YE6_disjoint")
    # K_5 + YE(7) (1-shared: 11 verts; disjoint: 12 verts)
    record(11, k_edges(range(5)) + ye_edges([0, 5, 6, 7, 8, 9, 10]), "Lemma5_K5+YE7_share1")
    record(12, k_edges(range(5)) + ye_edges(range(5, 12)), "Lemma5_K5+YE7_disjoint")
    # K_5 + K_5 + K_4 (on 12, 13, 14)
    record(12, k_edges([0, 1, 2, 3, 4]) + k_edges([0, 5, 6, 7, 8]) + k_edges([1, 5, 9, 10]), "Lemma5_2K5+K4_n12")
    record(13, k_edges([0, 1, 2, 3, 4]) + k_edges([0, 5, 6, 7, 8]) + k_edges([9, 10, 11, 12]), "Lemma5_2K5+K4_n13")
    # K_5 + K_5 + K_3 (on 11, 12)
    record(11, k_edges([0, 1, 2, 3, 4]) + k_edges([0, 5, 6, 7, 8]) + [(1, 5, 9)], "Lemma5_2K5+K3_n11")
    record(12, k_edges([0, 1, 2, 3, 4]) + k_edges([0, 5, 6, 7, 8]) + [(9, 10, 11)], "Lemma5_2K5+K3_n12")
    # K_4 unions
    record(10, k_edges([0, 1, 2, 3]) + k_edges([0, 4, 5, 6]) + k_edges([0, 7, 8, 9]), "Lemma5_3K4_star_n10")
    record(12, k_edges([0, 1, 2, 3]) + k_edges([4, 5, 6, 7]) + k_edges([8, 9, 10, 11]), "Lemma5_3K4_disjoint_n12")
    # Partial K_5 blocks (K_5 minus 1, 2, 3 edges)
    k5_base = k_edges(range(5))
    for del_k in (1, 2, 3):
        record(8, k5_base[:-del_k], f"partial_K5_minus_{del_k}_edges")

    # 2. Intersecting families (automatically avoiding!) for n = 8..14
    for n in range(8, 15):
        # 2a. Hilton-Milner: {1,2,3} + all {0, x, y} meeting {1,2,3}
        hm = [(1, 2, 3)] + [
            (0, a, b)
            for a, b in combinations(range(1, n), 2)
            if a in (1, 2, 3) or b in (1, 2, 3)
        ]
        record(n, hm, f"Hilton_Milner_n{n}")

        # 2b. 2-out-of-3 majority on {0,1,2}
        maj = [c for c in combinations(range(n), 3) if sum(1 for v in c if v < 3) >= 2]
        record(n, maj, f"Majority_2of3_n{n}")

        # 2c. 2-intersecting star on pair {0,1}
        s2 = [(0, 1, v) for v in range(2, n)]
        record(n, s2, f"Pair_star_n{n}")

        # 2d. Fano plane F_7 (7 lines)
        fano = [
            (0, 1, 2), (0, 3, 4), (0, 5, 6),
            (1, 3, 5), (1, 4, 6), (2, 3, 6), (2, 4, 5),
        ]
        record(n, fano, f"Fano_F7_in_n{n}")
        # Fano + all triples meeting every Fano line? (Actually Fano has tau=3, so maximal intersecting
        # extensions exist by adding triples intersecting all 7 lines - none? Wait: any 3-subset of [7]
        # meets all 7 lines? No, complement of a line is a 4-set, any 3-subset of it misses that line.
        # What about adding a triple containing 7 and 2 vertices? Always misses some Fano line.)

        # 2e. Random greedy maximal intersecting families (200 per n)
        all_tris = list(combinations(range(n), 3))
        best_int = None
        for _ in range(200):
            rng.shuffle(all_tris)
            fam: List[Tuple[int, int, int]] = []
            masks: List[int] = []
            for t in all_tris:
                m = (1 << t[0]) | (1 << t[1]) | (1 << t[2])
                if all((m & pm) != 0 for pm in masks):
                    fam.append(t)
                    masks.append(m)
            e_cnt, s_cnt, d_cnt, v_val = eval_stats(n, fam)
            if v_val > 0:
                handle_potential_counterexample(n, fam, method=f"random_intersecting_n{n}")
            if best_int is None or (v_val, e_cnt) > (best_int[0], best_int[1]):
                best_int = (v_val, e_cnt, fam)
        if best_int is not None:
            record(n, best_int[2], f"best_random_intersecting_n{n}")

    # 3. Steiner Triple Systems (linear 3-graphs: |D|=0, V = -|E|)
    # STS(9) = AG(2,3)
    pts9 = [(x, y) for x in range(3) for y in range(3)]
    idx9 = {p: i for i, p in enumerate(pts9)}
    sts9 = set()
    for i in range(9):
        for j in range(i + 1, 9):
            p1, p2 = pts9[i], pts9[j]
            p3 = ((-p1[0] - p2[0]) % 3, (-p1[1] - p2[1]) % 3)
            sts9.add(tuple(sorted((i, j, idx9[p3]))))
    record(9, sorted(sts9), "STS_9_AG23")

    # STS(13) cyclic difference blocks {0,1,4}, {0,2,7} mod 13
    sts13 = set()
    for base in ((0, 1, 4), (0, 2, 7)):
        for shift in range(13):
            sts13.add(tuple(sorted((x + shift) % 13 for x in base)))
    record(13, sorted(sts13), "STS_13_cyclic")

    # 4. Blow-ups / vertex-duplications of K_5 (keeping maximal avoiding subset)
    # Take K_5 on {0..4}, duplicate vertex 0 -> 5 (all triples with 5 replacing 0 in K_5, i.e., 6 triples)
    # Check maximal avoiding subfamilies of K_5 + clone
    k5_04 = k_edges([0, 1, 2, 3, 4])
    clone_edges = [(a, b, 5) for a, b in combinations([1, 2, 3, 4], 2)]
    # Test adding subsets of clone_edges to K_5 (for n=8)
    best_clone = None
    for r in range(1, len(clone_edges) + 1):
        for sub in combinations(clone_edges, r):
            cand = k5_04 + list(sub)
            ok, _ = check_avoiding(8, cand)
            if ok:
                e_cnt, s_cnt, d_cnt, v_val = eval_stats(8, cand)
                if v_val > 0:
                    handle_potential_counterexample(8, cand, method="K5_vertex_clone")
                if best_clone is None or (v_val, e_cnt) > (best_clone[0], best_clone[1]):
                    best_clone = (v_val, e_cnt, cand)
    if best_clone is not None:
        record(8, best_clone[2], "K5_plus_clone_best_avoiding")

    # 5. Two K_5 blocks overlapping in 2 vertices {0,1,2,3,4} and {0,1,5,6,7} on n=8:
    # Full union has 20 edges (not avoiding); check greedy maximal avoiding subsets!
    two_ov2 = sorted(set(k_edges([0, 1, 2, 3, 4]) + k_edges([0, 1, 5, 6, 7])))
    best_ov2 = None
    for _ in range(300):
        cand = list(two_ov2)
        rng.shuffle(cand)
        fam = []
        for e in cand:
            if check_avoiding(8, fam + [e])[0]:
                fam.append(e)
        e_cnt, s_cnt, d_cnt, v_val = eval_stats(8, fam)
        if v_val > 0:
            handle_potential_counterexample(8, fam, method="two_K5_overlap2_max_avoiding")
        if best_ov2 is None or (v_val, e_cnt) > (best_ov2[0], best_ov2[1]):
            best_ov2 = (v_val, e_cnt, fam)
    if best_ov2 is not None:
        record(8, best_ov2[2], "two_K5_overlap2_best_avoiding_n8")

    return results


def main() -> int:
    rng = random.Random(20261124)

    # 1. PG(2,4) and AG(2,5)
    n21, edges21 = load_witness("t3_n21_construction_210.json")
    lines21 = extract_k5_lines(n21, edges21)
    assert len(lines21) == 21, len(lines21)
    pg_specials = find_pg24_special_subsets(n21, lines21)
    print(f"Extracted {len(lines21)} lines of PG(2,4); geometric specials: {list(pg_specials.keys())}")
    pg_res = analyze_design_subhypergraphs("PG(2,4)", n21, edges21, lines21, rng, pg_specials)

    n25, edges25 = load_witness("t3_n25_construction_300.json")
    lines25 = extract_k5_lines(n25, edges25)
    assert len(lines25) == 30, len(lines25)
    # Build parallel classes of AG(2,5) as specials
    ag_specials: Dict[str, List[int]] = {}
    L0 = lines25[0]
    par_class = [L for L in lines25 if not (set(L) & set(L0)) or L == L0]
    if len(par_class) >= 3:
        ag_specials["2_parallel_lines_10"] = sorted(set(par_class[0]) | set(par_class[1]))
        ag_specials["3_parallel_lines_15"] = sorted(set(par_class[0]) | set(par_class[1]) | set(par_class[2]))
    print(f"Extracted {len(lines25)} lines of AG(2,5); specials: {list(ag_specials.keys())}")
    ag_res = analyze_design_subhypergraphs("AG(2,5)", n25, edges25, lines25, rng, ag_specials)

    print(f"\n=== DESIGN SUBHYPERGRAPHS SUMMARY ===")
    print(f"Formula V(H[S]) = -4*c4(S) - c3(S) verified on {pg_res['formula_checks']} PG(2,4) + {ag_res['formula_checks']} AG(2,5) subsets!")
    for res in (pg_res, ag_res):
        print(f"\n--- {res['name']} best NON-EMPTY induced vs trimmed (n = 8..14, plus higher n) ---")
        print(f"{'n':>2s} | {'ind V':>5s} {'|E|':>4s} {'c5,c4,c3':>9s} {'tag':28s} | {'trim V':>6s} {'trim |E|':>8s}")
        print("-" * 80)
        for k in sorted(set(res["best_nonempty_induced_by_n"]) | set(res["best_trimmed_by_n"])):
            if k < 8:
                continue
            ind = res["best_nonempty_induced_by_n"].get(k)
            trm = res["best_trimmed_by_n"].get(k)
            ind_str = (
                f"{ind['V']:5d} {ind['E']:4d} {ind['c5']:2d},{ind['c4']:2d},{ind['c3']:2d} {ind['tag'][:28]:28s}"
                if ind
                else f"{'-':>5s} {'-':>4s} {'-':>9s} {'-':28s}"
            )
            trm_str = f"{trm['V']:6d} {trm['E']:8d}" if trm else f"{'-':>6s} {'-':>8s}"
            print(f"{k:2d} | {ind_str} | {trm_str}")

    # 2. Partial linear spaces of K_5 blocks (exact enumeration for n <= 14)
    k5_classes = enumerate_all_partial_k5_spaces(max_n=14)
    print(f"\n=== ALL ISOMORPHISM CLASSES OF NON-EMPTY PARTIAL S(2,5,n) FOR n <= 14 ({len(k5_classes)} classes) ===")
    for i, c in enumerate(k5_classes):
        print(
            f"  [{i:2d}] active_n={c['active_n']:2d} blocks={c['num_blocks']} |E|={c['E']:2d} |sh|={c['shadow']:2d} |D|={c['D']:2d} V={c['V']} | {c['description']}"
        )

    # Save each partial S(2,5,n) class as a representative JSON in results/
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    for i, c in enumerate(k5_classes):
        k = c["active_n"]
        b = c["num_blocks"]
        fname = RESULTS_DIR / f"v0_k5space_class{i:02d}_n{k}_b{b}_e{c['E']}.json"
        save_family_json(
            fname,
            n=k,
            edges=c["edges"],
            method=f"partial S(2,5,{k}) with {b} K_5 blocks (exact V=0)",
            found_by="construction",
        )

    # 3. Stars & partial stars
    star_res = eval_star_and_partial_stars()
    print("\n=== BEST STAR / PARTIAL STAR FAMILIES PER n (n = 8..14) ===")
    for n in range(8, 15):
        sub = [r for r in star_res if r["n"] == n]
        sub.sort(key=lambda r: (-r["V"], -r["E"]))
        top3 = ", ".join(f"{r['label']}(V={r['V']},E={r['E']})" for r in sub[:4])
        ye = [r for r in sub if r["label"].startswith(f"full_star+{(n-1)//3}_")][0]
        fs = [r for r in sub if r["label"] == "full_star+0_matching"][0]
        print(f"  n={n:2d} | full_star: V={fs['V']:3d} E={fs['E']:2d} | YE: V={ye['V']:3d} E={ye['E']:2d} | top partial: {top3}")

    # 4. Mixed Lemma 5 & other families
    other_res = eval_mixed_lemma5_and_other(rng)
    print("\n=== MIXED LEMMA 5 & OTHER STRUCTURED FAMILIES (sorted by V desc) ===")
    other_res.sort(key=lambda r: (-r["V"], r["n"], -r["E"]))
    for r in other_res[:35]:
        print(
            f"  n={r['n']:2d} V={r['V']:3d} |E|={r['E']:3d} |sh|={r['shadow']:3d} |D|={r['D']:3d} | {r['label']:32s} | {r['structure']}"
        )

    summary = {
        "pg24": pg_res,
        "ag25": ag_res,
        "k5_partial_linear_spaces": [
            {k: v for k, v in c.items() if k != "edges"} for c in k5_classes
        ],
        "star_families": star_res,
        "other_families": other_res,
    }
    out_path = Path(__file__).resolve().parent / "structured_summary.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved structured family summary to {out_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
