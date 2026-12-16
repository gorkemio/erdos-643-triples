#!/usr/bin/env python3
"""Extract structural invariants of extremal and witness 3-uniform avoiding families.

Computes for each family F on [n]:
  - edge count |E| vs YE(n) = C(n-1, 2) + floor((n-1)/3)
  - sorted degree sequence
  - link graph L(v) invariants for every vertex v (edge count, vertex degrees in L(v),
    connected components, triangle count, matching number / structure classification)
  - automorphism group order |Aut(F)| via partition refinement + backtracking
  - |shadow|, |D|, and Zhang functional V = 2|E| - |shadow| - |D| (cross-checked with tools/verify.py)
  - whether F contains a full star (exists v with deg(v) == C(n-1, 2))
  - whether Lemma 6 applies (n >= 6 and F contains a full star)

Also enumerates all 11-edge avoiding families on n = 6 (5,120 labelled families) and
partitions them into exact S_6 isomorphism classes, verifying the orbit-stabilizer sum.
"""
from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import comb, factorial
from pathlib import Path
from typing import Dict, FrozenSet, Iterable, List, Sequence, Set, Tuple

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
if str(WORKSPACE_ROOT) not in sys.path:
    sys.path.insert(0, str(WORKSPACE_ROOT))

from tools.verify import check, furedi_bound, zhang_stats  # noqa: E402


Edge = Tuple[int, int, int]


def normalize_edges(edges: Iterable[Sequence[int]]) -> List[Edge]:
    """Return sorted list of canonical 3-tuples (a < b < c)."""
    out = sorted(tuple(sorted(int(x) for x in e)) for e in edges)
    return out  # type: ignore[return-value]


def graph_components(vertices: Sequence[int], edges2: Sequence[Tuple[int, int]]) -> List[Tuple[int, int, str]]:
    """Classify connected components of a simple graph on `vertices`.

    Returns sorted list of (num_vertices, num_edges, kind) over all components
    (including isolated vertices as (1, 0, 'K1')).
    """
    adj: Dict[int, List[int]] = {v: [] for v in vertices}
    for u, w in edges2:
        adj[u].append(w)
        adj[w].append(u)
    seen: Set[int] = set()
    comps: List[Tuple[int, int, str]] = []
    for v in vertices:
        if v in seen:
            continue
        stack = [v]
        seen.add(v)
        comp_vs: List[int] = []
        while stack:
            cur = stack.pop()
            comp_vs.append(cur)
            for nxt in adj[cur]:
                if nxt not in seen:
                    seen.add(nxt)
                    stack.append(nxt)
        k = len(comp_vs)
        degs = sorted((len(adj[x]) for x in comp_vs), reverse=True)
        m2 = sum(degs) // 2
        if k == 1:
            kind = "K1"
        elif m2 == comb(k, 2):
            kind = f"K{k}"
        elif m2 == k - 1 and degs[0] == k - 1:
            kind = f"K1,{k-1}"
        elif m2 == k - 1 and degs[0] <= 2:
            kind = f"P{k}"
        elif m2 == k and degs[0] == 2 and degs[-1] == 2:
            kind = f"C{k}"
        elif k >= 4 and m2 == comb(k, 2) - 1:
            kind = f"K{k}-e"
        else:
            kind = f"G({k},{m2};deg={degs})"
        comps.append((k, m2, kind))
    comps.sort(reverse=True)
    return comps


def link_graph_summary(n: int, edges: Sequence[Edge], v: int) -> Dict[str, object]:
    """Analyze the link graph L_F(v) on [n] \\ {v}."""
    other_vs = [u for u in range(n) if u != v]
    link_edges: List[Tuple[int, int]] = []
    adj: Dict[int, Set[int]] = {u: set() for u in other_vs}
    for a, b, c in edges:
        if a == v:
            u, w = b, c
        elif b == v:
            u, w = a, c
        elif c == v:
            u, w = a, b
        else:
            continue
        link_edges.append((u, w))
        adj[u].add(w)
        adj[w].add(u)

    degs = sorted((len(adj[u]) for u in other_vs), reverse=True)
    triangles = 0
    for u, w in link_edges:
        triangles += len(adj[u] & adj[w])
    triangles //= 3

    comps = graph_components(other_vs, link_edges)
    comp_counts = Counter(kind for _, _, kind in comps)
    comp_desc = " + ".join(
        f"{cnt}x{kind}" if cnt > 1 else kind
        for kind, cnt in sorted(comp_counts.items(), key=lambda kv: (-len(kv[0]), kv[0]))
    )
    # Sort components cleanly by vertex size descending
    comps_by_size = Counter((k, m2, kind) for k, m2, kind in comps)
    comp_desc = " + ".join(
        f"{cnt}*{kind}" if cnt > 1 else kind
        for (k, m2, kind), cnt in sorted(comps_by_size.items(), key=lambda item: (-item[0][0], -item[0][1], item[0][2]))
    )

    max_possible = comb(n - 1, 2)
    missing = max_possible - len(link_edges)
    return {
        "vertex": v,
        "degree": len(link_edges),
        "missing_from_complete": missing,
        "link_deg_seq": degs,
        "triangles": triangles,
        "components": comp_desc,
    }


def automorphism_group_order(n: int, edges: Sequence[Edge]) -> int:
    """Compute exact |Aut(F)| of a 3-uniform hypergraph F on [n].

    Uses 1-WL color refinement on the vertex-pair-hyperedge incidence structure
    followed by individualized backtracking with edge/codegree pruning.
    """
    if n <= 1:
        return 1
    edge_set: Set[Edge] = set(edges)
    if not edge_set or len(edge_set) == comb(n, 3):
        return factorial(n)

    # Precompute codegree matrix and neighbor sets per vertex
    codeg = [[0] * n for _ in range(n)]
    vert_edges: List[List[Tuple[int, int]]] = [[] for _ in range(n)]
    deg = [0] * n
    for a, b, c in edge_set:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
        codeg[a][b] += 1
        codeg[b][a] += 1
        codeg[a][c] += 1
        codeg[c][a] += 1
        codeg[b][c] += 1
        codeg[c][b] += 1
        vert_edges[a].append((b, c))
        vert_edges[b].append((a, c))
        vert_edges[c].append((a, b))

    def has_edge(u: int, v: int, w: int) -> bool:
        if u > v:
            u, v = v, u
        if v > w:
            v, w = w, v
        if u > v:
            u, v = v, u
        return (u, v, w) in edge_set

    # Initial vertex signature: degree, sorted codegree multiset, link triangle count
    init_sig = []
    for v in range(n):
        tri = 0
        for u, w in vert_edges[v]:
            if codeg[u][w] > 0:
                tri += codeg[u][w]
        init_sig.append((deg[v], tuple(sorted(codeg[v])), tri))

    def refine(colors: Tuple[int, ...]) -> Tuple[int, ...]:
        cur = colors
        while True:
            sigs = []
            for v in range(n):
                pair_cols = Counter()
                for u, w in vert_edges[v]:
                    cu, cw = cur[u], cur[w]
                    if cu > cw:
                        cu, cw = cw, cu
                    pair_cols[(cu, cw)] += 1
                codeg_cols = Counter((cur[u], codeg[v][u]) for u in range(n) if u != v)
                sigs.append((cur[v], tuple(sorted(pair_cols.items())), tuple(sorted(codeg_cols.items()))))
            palette = {s: idx for idx, s in enumerate(sorted(set(sigs)))}
            nxt = tuple(palette[s] for s in sigs)
            if nxt == cur or len(palette) == n:
                return nxt
            cur = nxt

    palette0 = {s: idx for idx, s in enumerate(sorted(set(init_sig)))}
    base_colors = refine(tuple(palette0[s] for s in init_sig))

    # Check if a partial permutation `perm` (dict src -> dst) is consistent on mapped triples
    def consistent_new(mapped_src: List[int], perm: List[int], u: int, img_u: int) -> bool:
        for v in mapped_src:
            iv = perm[v]
            if codeg[u][v] != codeg[img_u][iv]:
                return False
        k = len(mapped_src)
        for i in range(k):
            v = mapped_src[i]
            iv = perm[v]
            for j in range(i + 1, k):
                w = mapped_src[j]
                iw = perm[w]
                if has_edge(u, v, w) != has_edge(img_u, iv, iw):
                    return False
        return True

    # Compute |Aut(F)| via exact Orbit-Stabilizer chain with verified generators.
    def find_one_iso(src_cols: Tuple[int, ...], dst_cols: Tuple[int, ...],
                     mapped_src: List[int], perm: List[int], used_dst: List[bool]) -> Tuple[int, ...] | None:
        if Counter(src_cols) != Counter(dst_cols):
            return None
        if len(mapped_src) == n:
            cand = tuple(perm)
            mapped_edges = {tuple(sorted((cand[a], cand[b], cand[c]))) for a, b, c in edge_set}
            return cand if mapped_edges == edge_set else None

        src_by_col: Dict[int, List[int]] = defaultdict(list)
        dst_by_col: Dict[int, List[int]] = defaultdict(list)
        for v in range(n):
            if perm[v] == -1:
                src_by_col[src_cols[v]].append(v)
            if not used_dst[v]:
                dst_by_col[dst_cols[v]].append(v)

        for col, svs in src_by_col.items():
            if len(dst_by_col.get(col, ())) != len(svs):
                return None

        newly_mapped: List[int] = []
        ok = True
        for col in sorted(src_by_col):
            svs = src_by_col[col]
            if len(svs) == 1:
                u = svs[0]
                iu = dst_by_col[col][0]
                if not consistent_new(mapped_src, perm, u, iu):
                    ok = False
                    break
                perm[u] = iu
                used_dst[iu] = True
                mapped_src.append(u)
                newly_mapped.append(u)

        res: Tuple[int, ...] | None = None
        if ok:
            if len(mapped_src) == n:
                cand = tuple(perm)
                mapped_edges = {tuple(sorted((cand[a], cand[b], cand[c]))) for a, b, c in edge_set}
                res = cand if mapped_edges == edge_set else None
            else:
                rem_cols = [(len(svs), col) for col, svs in src_by_col.items() if len(svs) > 1]
                rem_cols.sort()
                _, branch_col = rem_cols[0]
                u = src_by_col[branch_col][0]
                max_col = max(src_cols) + 1
                next_src_list = list(src_cols)
                next_src_list[u] = max_col
                ref_src = refine(tuple(next_src_list))

                for iu in dst_by_col[branch_col]:
                    if not consistent_new(mapped_src, perm, u, iu):
                        continue
                    perm[u] = iu
                    used_dst[iu] = True
                    mapped_src.append(u)

                    next_dst_list = list(dst_cols)
                    next_dst_list[iu] = max_col
                    ref_dst = refine(tuple(next_dst_list))

                    res = find_one_iso(ref_src, ref_dst, mapped_src, perm, used_dst)
                    mapped_src.pop()
                    used_dst[iu] = False
                    perm[u] = -1
                    if res is not None:
                        break

        for u in reversed(newly_mapped):
            iu = perm[u]
            used_dst[iu] = False
            perm[u] = -1
            mapped_src.pop()
        return res

    # Stabilizer chain: fix vertices one by one along identity, counting orbit size at each step
    order = 1
    cur_cols = base_colors
    fixed_vs: List[int] = []
    known_gens: List[Tuple[int, ...]] = []

    while True:
        col_groups: Dict[int, List[int]] = defaultdict(list)
        for v in range(n):
            if v not in fixed_vs:
                col_groups[cur_cols[v]].append(v)
        # Force any singleton classes into fixed_vs (identity maps them to themselves)
        progressed_singletons = False
        for col, vs in sorted(col_groups.items()):
            if len(vs) == 1:
                fixed_vs.append(vs[0])
                progressed_singletons = True
        if len(fixed_vs) == n:
            break
        if progressed_singletons:
            continue

        # Pick smallest non-trivial color class
        rem = sorted((len(vs), col, vs) for col, vs in col_groups.items() if len(vs) > 1)
        _, _, candidates = rem[0]
        u = candidates[0]

        #Generators that fix `fixed_vs` pointwise
        stab_gens = [g for g in known_gens if all(g[x] == x for x in fixed_vs)]
        orbit_u: Set[int] = {u}
        queue = [u]
        while queue:
            cur_v = queue.pop()
            for g in stab_gens:
                nxt_v = g[cur_v]
                if nxt_v not in orbit_u:
                    orbit_u.add(nxt_v)
                    queue.append(nxt_v)

        max_col = max(cur_cols) + 1
        src_list = list(cur_cols)
        src_list[u] = max_col
        ref_src = refine(tuple(src_list))

        for iu in candidates[1:]:
            if iu in orbit_u:
                continue
            perm = [-1] * n
            used_dst = [False] * n
            mapped_src: List[int] = []
            feasible = True
            for x in fixed_vs:
                if not consistent_new(mapped_src, perm, x, x):
                    feasible = False
                    break
                perm[x] = x
                used_dst[x] = True
                mapped_src.append(x)
            if not feasible or not consistent_new(mapped_src, perm, u, iu):
                continue
            perm[u] = iu
            used_dst[iu] = True
            mapped_src.append(u)

            dst_list = list(cur_cols)
            dst_list[iu] = max_col
            ref_dst = refine(tuple(dst_list))

            iso = find_one_iso(ref_src, ref_dst, mapped_src, perm, used_dst)
            if iso is not None:
                known_gens.append(iso)
                stab_gens.append(iso)
                # Expand orbit_u with the new generator
                q2 = list(orbit_u)
                while q2:
                    cv = q2.pop()
                    for g in stab_gens:
                        nv = g[cv]
                        if nv not in orbit_u:
                            orbit_u.add(nv)
                            q2.append(nv)

        order *= len(orbit_u)
        fixed_vs.append(u)
        cur_cols = ref_src

    return order


def analyze_family(n: int, raw_edges: Sequence[Sequence[int]], label: str = "") -> Dict[str, object]:
    """Compute all requested structural invariants of a 3-uniform family."""
    ok, m, reason = check(n, 3, [list(e) for e in raw_edges])
    if not ok:
        raise ValueError(f"Invalid avoiding family {label}: {reason}")
    edges = normalize_edges(raw_edges)
    e_cnt, shadow_cnt, d_cnt = zhang_stats(n, edges)
    assert e_cnt == m
    v_zhang = 2 * e_cnt - shadow_cnt - d_cnt
    ye = furedi_bound(n, 3)

    links = [link_graph_summary(n, edges, v) for v in range(n)]
    links_sorted = sorted(links, key=lambda d: (-int(d["degree"]), d["components"]))  # type: ignore[arg-type]
    deg_seq = [int(d["degree"]) for d in links_sorted]

    star_deg = comb(n - 1, 2)
    full_star_vertices = [int(d["vertex"]) for d in links if int(d["degree"]) == star_deg]
    has_full_star = len(full_star_vertices) > 0
    lemma6_applies = (n >= 6) and has_full_star

    # Check non-star edges when full star exists
    non_star_disjoint = None
    if has_full_star:
        hub = full_star_vertices[0]
        non_hub = [set(e) for e in edges if hub not in e]
        non_star_disjoint = all(
            len(non_hub[i] & non_hub[j]) == 0
            for i in range(len(non_hub))
            for j in range(i + 1, len(non_hub))
        )

    aut_size = automorphism_group_order(n, edges)

    # Group link summaries by identical (degree, link_deg_seq, triangles, components)
    grouped_links = []
    by_type: Dict[Tuple[object, ...], List[int]] = defaultdict(list)
    meta_by_type: Dict[Tuple[object, ...], Dict[str, object]] = {}
    for item in links_sorted:
        key = (
            item["degree"],
            tuple(item["link_deg_seq"]),  # type: ignore[arg-type]
            item["triangles"],
            item["components"],
        )
        by_type[key].append(int(item["vertex"]))
        meta_by_type[key] = item
    for key, vs in by_type.items():
        meta = meta_by_type[key]
        grouped_links.append({
            "vertices": vs,
            "count": len(vs),
            "degree": meta["degree"],
            "missing_from_complete": meta["missing_from_complete"],
            "link_deg_seq": meta["link_deg_seq"],
            "triangles": meta["triangles"],
            "components": meta["components"],
        })

    return {
        "label": label,
        "n": n,
        "edges_count": e_cnt,
        "ye": ye,
        "diff_ye": e_cnt - ye,
        "max_pairs_cn2": comb(n, 2),
        "degree_sequence": deg_seq,
        "max_deg": deg_seq[0] if deg_seq else 0,
        "min_deg": deg_seq[-1] if deg_seq else 0,
        "full_star_deg_threshold": star_deg,
        "has_full_star": has_full_star,
        "full_star_vertices": full_star_vertices,
        "lemma6_applies": lemma6_applies,
        "non_star_edges_pairwise_disjoint": non_star_disjoint,
        "aut": aut_size,
        "shadow": shadow_cnt,
        "D": d_cnt,
        "V": v_zhang,
        "link_types": grouped_links,
    }


def canonical_form_small_n(n: int, edges: Sequence[Edge]) -> Tuple[Edge, ...]:
    """Exact lexicographically smallest edge list under all n! vertex permutations (for n <= 7)."""
    perms = list(permutations(range(n)))
    best = None
    for p in perms:
        mapped = tuple(sorted(
            (p[a], p[b], p[c]) if p[a] < p[b] < p[c] else tuple(sorted((p[a], p[b], p[c])))  # type: ignore[misc]
            for a, b, c in edges
        ))
        if best is None or mapped < best:
            best = mapped
    assert best is not None
    return best


def classify_n6_extremal() -> Dict[str, object]:
    """Exhaustively enumerate and classify all 11-edge avoiding families on n = 6."""
    n = 6
    all_triples = list(combinations(range(n), 3))
    # Partition the 20 triples into 10 complementary pairs {T, [6] \ T}
    comp_pairs: List[Tuple[Edge, Edge]] = []
    seen: Set[Edge] = set()
    full = set(range(n))
    for t in all_triples:
        if t in seen:
            continue
        ct = tuple(sorted(full - set(t)))
        seen.add(t)
        seen.add(ct)  # type: ignore[arg-type]
        comp_pairs.append((t, ct))  # type: ignore[arg-type]
    assert len(comp_pairs) == 10

    # Also cross-check against all C(20, 11) = 167,960 11-subsets!
    labelled_from_formula: Set[FrozenSet[Edge]] = set()
    for full_idx in range(10):
        both = [comp_pairs[full_idx][0], comp_pairs[full_idx][1]]
        other_pairs = [comp_pairs[j] for j in range(10) if j != full_idx]
        for mask in range(1 << 9):
            chosen = list(both)
            for bit in range(9):
                chosen.append(other_pairs[bit][(mask >> bit) & 1])
            labelled_from_formula.add(frozenset(chosen))

    assert len(labelled_from_formula) == 10 * (2 ** 9)

    # Exhaustive verification over all C(20, 11) = 167,960 families
    exhaustive_count = 0
    for sub in combinations(all_triples, 11):
        ok, _, _ = check(6, 3, [list(e) for e in sub])
        if ok:
            exhaustive_count += 1
            assert frozenset(sub) in labelled_from_formula
    assert exhaustive_count == len(labelled_from_formula)

    # Partition the 5,120 labelled families into S_6 orbits!
    perms = list(permutations(range(6)))
    unvisited = set(labelled_from_formula)
    classes = []
    orbit_sum = 0
    while unvisited:
        rep_fs = min(unvisited, key=lambda fs: sorted(fs))
        rep_edges = sorted(rep_fs)
        orbit: Set[FrozenSet[Edge]] = set()
        aut_check = 0
        for p in perms:
            mapped = frozenset(tuple(sorted((p[a], p[b], p[c]))) for a, b, c in rep_edges)  # type: ignore[misc]
            if mapped == rep_fs:
                aut_check += 1
            orbit.add(mapped)
        unvisited -= orbit
        assert 720 // aut_check == len(orbit)
        orbit_sum += len(orbit)
        info = analyze_family(6, rep_edges, label=f"n6_class_{len(classes)+1}")
        assert info["aut"] == aut_check
        info["orbit_size"] = len(orbit)
        info["representative_edges"] = [list(e) for e in rep_edges]
        classes.append(info)

    assert orbit_sum == 5120
    # Sort classes by max_deg descending, then degree_sequence descending, then aut descending
    classes.sort(key=lambda c: (c["degree_sequence"], c["aut"]), reverse=True)
    for idx, c in enumerate(classes, 1):
        c["class_id"] = idx
        c["label"] = f"n6_class_{idx:02d}"

    return {
        "n": 6,
        "m": 11,
        "exhaustive_c20_11_checked": comb(20, 11),
        "total_labelled_extremal": len(labelled_from_formula),
        "num_isomorphism_classes": len(classes),
        "orbit_sum_check": orbit_sum,
        "classes": classes,
    }


def main() -> int:
    out_dir = Path(__file__).resolve().parent

    # 1. Elementary complete families for n = 3, 4, 5
    elementary_extremal = []
    for n in (3, 4, 5):
        edges = [list(c) for c in combinations(range(n), 3)]
        elementary_extremal.append(analyze_family(n, edges, label=f"K_{n}^(3)"))

    # 2. Exhaustive classification of n = 6 (m = 11)
    n6_data = classify_n6_extremal()

    # 3. DRAT-certified extremal classifications from structure/extremal_n*.json (n = 7, 8)
    certified_extremal = []
    for path in sorted(out_dir.glob("extremal_n*.json")):
        with open(path, encoding="utf-8") as f:
            doc = json.load(f)
        n = int(doc["n"])
        for idx, cls in enumerate(doc["classes"], 1):
            info = analyze_family(n, cls["edges"], label=f"{path.name}#class{idx}")
            assert info["aut"] == int(cls["aut"]), (info["aut"], cls["aut"])
            assert info["degree_sequence"] == list(cls["degrees"]), (info["degree_sequence"], cls["degrees"])
            info["source_file"] = f"structure/{path.name}"
            certified_extremal.append(info)

    # 4. All witness files in witnesses/
    witness_dir = WORKSPACE_ROOT / "witnesses"
    witness_analyses = []
    for wpath in sorted(witness_dir.glob("*.json")):
        with open(wpath, encoding="utf-8") as f:
            wdoc = json.load(f)
        if wdoc.get("t") != 3:
            continue
        info = analyze_family(int(wdoc["n"]), wdoc["edges"], label=wpath.name)
        info["found_by"] = wdoc.get("found_by", "")
        info["method"] = wdoc.get("method", "")
        witness_analyses.append(info)
    witness_analyses.sort(key=lambda x: (int(x["n"]), -int(x["edges_count"]), str(x["label"])))

    # Cross-check n=7 and n=8 witnesses against unique extremal class
    for target_n, ext_file in ((7, "extremal_n7.json"), (8, "extremal_n8.json")):
        with open(out_dir / ext_file, encoding="utf-8") as f:
            ext_edges = normalize_edges(json.load(f)["classes"][0]["edges"])
        ext_info = analyze_family(target_n, ext_edges, label=ext_file)
        for w in witness_analyses:
            if w["n"] == target_n and w["edges_count"] == ext_info["edges_count"]:
                assert w["degree_sequence"] == ext_info["degree_sequence"]
                assert w["aut"] == ext_info["aut"]
                assert w["shadow"] == ext_info["shadow"]
                assert w["D"] == ext_info["D"]

    summary = {
        "elementary_n3_to_n5": elementary_extremal,
        "n6_exhaustive": n6_data,
        "certified_extremal_n7_n8": certified_extremal,
        "witnesses": witness_analyses,
    }
    out_json = out_dir / "extracted_invariants.json"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"Saved full invariant dump to {out_json.relative_to(WORKSPACE_ROOT)}")
    print("\n=== Elementary Extremal Families (n = 3, 4, 5) ===")
    for item in elementary_extremal:
        print(
            f"n={item['n']} |E|={item['edges_count']} YE={item['ye']} deg={item['degree_sequence']} "
            f"|Aut|={item['aut']} |sh|={item['shadow']} |D|={item['D']} V={item['V']} "
            f"full_star={item['has_full_star']} lemma6={item['lemma6_applies']}"
        )

    print(f"\n=== Exhaustive n = 6 Extremal Families (m = 11): {n6_data['num_isomorphism_classes']} classes, "
          f"{n6_data['total_labelled_extremal']} labelled ===")
    for cls in n6_data["classes"]:
        print(
            f"  #{cls['class_id']:02d}: deg={cls['degree_sequence']} |Aut|={cls['aut']:2d} "
            f"orbit={cls['orbit_size']:3d} |sh|={cls['shadow']} |D|={cls['D']} V={cls['V']:3d} "
            f"full_star={cls['has_full_star']} lemma6={cls['lemma6_applies']}"
        )

    print("\n=== Certified Extremal Families (n = 7, 8) ===")
    for item in certified_extremal:
        print(
            f"{item['label']}: n={item['n']} |E|={item['edges_count']} deg={item['degree_sequence']} "
            f"|Aut|={item['aut']} |sh|={item['shadow']} |D|={item['D']} V={item['V']} "
            f"full_star={item['has_full_star']} lemma6={item['lemma6_applies']}"
        )
        for lt in item["link_types"]:
            print(f"    vertices={lt['vertices']} deg={lt['degree']} L(v)={lt['components']} (tri={lt['triangles']})")

    print("\n=== Witnesses Summary (n = 6..25) ===")
    for w in witness_analyses:
        print(
            f"{w['label']:32s} n={w['n']:2d} |E|={w['edges_count']:3d} (YE={w['ye']:3d}, diff={w['diff_ye']:+3d}) "
            f"max_deg={w['max_deg']:3d}/{w['full_star_deg_threshold']:3d} min_deg={w['min_deg']:2d} "
            f"|Aut|={w['aut']:6d} |sh|={w['shadow']:3d} |D|={w['D']:3d} V={w['V']:4d} "
            f"star={str(w['has_full_star']):5s} L6={str(w['lemma6_applies']):5s}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
