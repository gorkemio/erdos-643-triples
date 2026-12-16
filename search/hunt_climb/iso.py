"""Exact hypergraph isomorphism checker and structural analyzer for 3-uniform hypergraphs."""

from collections import Counter, defaultdict
from itertools import combinations


def normalize_edges(edges):
    """Return sorted list of sorted 3-tuples."""
    return sorted(tuple(sorted(int(v) for v in e)) for e in edges)


def compute_basic_invariants(n, edges):
    """Compute fast isomorphism-invariant signature for 3-uniform hypergraph on [n]."""
    fam = normalize_edges(edges)
    vdeg = [0] * n
    codeg = Counter()
    link = defaultdict(set)
    for e in fam:
        for v in e:
            vdeg[v] += 1
        a, b, c = e
        codeg[(a, b)] += 1
        codeg[(a, c)] += 1
        codeg[(b, c)] += 1
        link[(a, b)].add(c)
        link[(a, c)].add(b)
        link[(b, c)].add(a)

    d_pairs = set()
    for vs in link.values():
        sv = sorted(vs)
        for i in range(len(sv)):
            for j in range(i + 1, len(sv)):
                d_pairs.add((sv[i], sv[j]))
    d_deg = [0] * n
    for x, y in d_pairs:
        d_deg[x] += 1
        d_deg[y] += 1

    support = [v for v in range(n) if vdeg[v] > 0]
    sh_deg = [0] * n
    for x, y in codeg:
        sh_deg[x] += 1
        sh_deg[y] += 1

    vertex_profiles = tuple(sorted((vdeg[v], sh_deg[v], d_deg[v]) for v in support))
    codeg_hist = tuple(sorted(codeg.values()))
    return (
        n,
        len(fam),
        len(codeg),
        len(d_pairs),
        len(support),
        vertex_profiles,
        codeg_hist,
    )


def _refine_colors(k, edges_idx, colors):
    """Iterative 1-WL style vertex color refinement on a 3-uniform hypergraph."""
    for _ in range(k + 2):
        # For each vertex, collect sorted multiset of edge-color-pairs incident to it
        inc = [[] for _ in range(k)]
        for a, b, c in edges_idx:
            ca, cb, cc = colors[a], colors[b], colors[c]
            inc[a].append((cb, cc) if cb <= cc else (cc, cb))
            inc[b].append((ca, cc) if ca <= cc else (cc, ca))
            inc[c].append((ca, cb) if ca <= cb else (cb, ca))
        sigs = [(colors[v], tuple(sorted(inc[v]))) for v in range(k)]
        uniq = sorted(set(sigs))
        new_colors = [uniq.index(s) for s in sigs]
        if new_colors == colors:
            break
        colors = new_colors
    return colors


def _extract_support(edges):
    """Relabel active vertices to 0..k-1 and return (k, set of sorted 3-tuples)."""
    fam = normalize_edges(edges)
    verts = sorted({v for e in fam for v in e})
    idx = {v: i for i, v in enumerate(verts)}
    rel = {tuple(sorted((idx[a], idx[b], idx[c]))) for a, b, c in fam}
    return len(verts), rel


def are_isomorphic(n1, edges1, n2, edges2):
    """Return True iff the two 3-uniform hypergraphs on [n1] and [n2] are isomorphic."""
    if n1 != n2:
        return False
    if compute_basic_invariants(n1, edges1) != compute_basic_invariants(n2, edges2):
        return False

    k1, E1 = _extract_support(edges1)
    k2, E2 = _extract_support(edges2)
    if k1 != k2 or len(E1) != len(E2):
        return False
    if k1 == 0:
        return True

    # Build vertex adjacency structures
    L1 = list(E1)
    L2 = list(E2)
    c1 = _refine_colors(k1, L1, [0] * k1)
    c2 = _refine_colors(k2, L2, [0] * k2)
    if sorted(c1) != sorted(c2):
        return False

    # Build edge incidence per vertex for fast incremental check
    inc1 = [[] for _ in range(k1)]
    for e in L1:
        for v in e:
            inc1[v].append(e)

    # Order vertices of H1 by smallest color class first, then highest degree
    deg1 = [len(inc1[v]) for v in range(k1)]
    class_sz1 = Counter(c1)
    order = sorted(range(k1), key=lambda v: (class_sz1[c1[v]], -deg1[v], v))

    # Candidate lists in H2 per color
    color_to_v2 = defaultdict(list)
    for v2 in range(k2):
        color_to_v2[c2[v2]].append(v2)

    # Precompute for each position pos in order: which edges of H1 become completely mapped at pos
    pos_of = {v: i for i, v in enumerate(order)}
    check_edges_at = [[] for _ in range(k1)]
    for e in L1:
        mx = max(pos_of[v] for v in e)
        check_edges_at[mx].append(e)

    # Check also non-edges: since |E1| == |E2|, mapping every edge of E1 into E2 is sufficient!
    mapping = [-1] * k1
    used2 = [False] * k2

    def backtrack(pos):
        if pos == k1:
            return True
        v1 = order[pos]
        col = c1[v1]
        edges_to_check = check_edges_at[pos]
        for v2 in color_to_v2[col]:
            if used2[v2]:
                continue
            mapping[v1] = v2
            ok = True
            for a, b, c in edges_to_check:
                ma, mb, mc = mapping[a], mapping[b], mapping[c]
                if ma > mb:
                    ma, mb = mb, ma
                if mb > mc:
                    mb, mc = mc, mb
                if ma > mb:
                    ma, mb = mb, ma
                if (ma, mb, mc) not in E2:
                    ok = False
                    break
            if ok:
                used2[v2] = True
                if backtrack(pos + 1):
                    return True
                used2[v2] = False
            mapping[v1] = -1
        return False

    return backtrack(0)


def find_k5_blocks(n, edges):
    """Return list of sorted 5-tuples forming complete K_5 subhypergraphs."""
    fam = set(normalize_edges(edges))
    vdeg = [0] * n
    for e in fam:
        for v in e:
            vdeg[v] += 1
    cands = [v for v in range(n) if vdeg[v] >= 6]
    blocks = []
    for sub in combinations(cands, 5):
        if all(tri in fam for tri in combinations(sub, 3)):
            blocks.append(sub)
    return blocks


def find_h_blocks(n, edges):
    """Find H(k) = C(A,2) x B blocks (|A|=3, |B|=k >= 3, A not in fam, all A^(2) x B in fam)."""
    fam = set(normalize_edges(edges))
    vdeg = [0] * n
    for e in fam:
        for v in e:
            vdeg[v] += 1
    cands = [v for v in range(n) if vdeg[v] >= 6]
    blocks = []
    for A in combinations(cands, 3):
        if A in fam:
            continue
        pa = list(combinations(A, 2))
        B = tuple(
            v for v in range(n)
            if v not in A and all(tuple(sorted(p + (v,))) in fam for p in pa)
        )
        if len(B) >= 3:
            blocks.append((len(B), A, B))
    return blocks


def describe_structure(n, edges):
    """Return a concise combinatorial description of a 3-uniform hypergraph."""
    fam = normalize_edges(edges)
    if not fam:
        return f"empty hypergraph on [{n}]"

    vdeg = [0] * n
    codeg = Counter()
    for a, b, c in fam:
        vdeg[a] += 1
        vdeg[b] += 1
        vdeg[c] += 1
        codeg[(a, b)] += 1
        codeg[(a, c)] += 1
        codeg[(b, c)] += 1

    support = [v for v in range(n) if vdeg[v] > 0]
    iso_cnt = n - len(support)
    blocks = find_k5_blocks(n, fam)
    h_blocks = find_h_blocks(n, fam)

    # Check exact decomposition into K_5 and H(k) blocks
    covered_k5 = set()
    for b in blocks:
        for tri in combinations(b, 3):
            covered_k5.add(tri)

    covered_h = set()
    for k, A, B in h_blocks:
        pa = list(combinations(A, 2))
        for v in B:
            for p in pa:
                covered_h.add(tuple(sorted(p + (v,))))

    # Pure K_5 packing
    if blocks and len(covered_k5) == len(fam) and not h_blocks:
        r = len(blocks)
        inter_edges = []
        for i in range(r):
            for j in range(i + 1, r):
                ov = len(set(blocks[i]) & set(blocks[j]))
                if ov > 0:
                    inter_edges.append((i, j, ov))
        max_ov = max((ov for _, _, ov in inter_edges), default=0)
        vmult = Counter(v for b in blocks for v in b)
        shared_mults = sorted(c for c in vmult.values() if c >= 2)
        if r == 1:
            desc = "single K_5"
        elif not inter_edges:
            desc = f"{r} vertex-disjoint K_5 blocks"
        elif max_ov == 1:
            num_ie = len(inter_edges)
            if r == 2 and num_ie == 1:
                desc = "two K_5 blocks sharing 1 vertex"
            elif r == 3 and num_ie == 1:
                desc = "3 K_5 blocks (two sharing 1 vertex + one disjoint)"
            elif r == 3 and num_ie == 2:
                desc = "3 K_5 blocks in a path (2 shared vertices)"
            elif r == 3 and num_ie == 3:
                if shared_mults == [3]:
                    desc = "3 K_5 blocks in a sunflower/star (1 common vertex)"
                else:
                    desc = "3 K_5 blocks in a triangle (3 pairwise shared vertices)"
            elif r == 4 and num_ie == 6 and shared_mults == [2, 2, 2, 2, 2, 2]:
                desc = "4 K_5 blocks in K_4-intersection (6 pairwise shared vertices)"
            else:
                desc = f"{r} linear K_5 blocks ({num_ie} pairwise 1-vertex intersections, shared mults {shared_mults})"
        else:
            desc = f"{r} K_5 blocks (max overlap {max_ov})"
        if iso_cnt > 0:
            desc += f" + {iso_cnt} isolated"
        else:
            desc += " (full support)"
        return desc

    # Exact union of K_5 and H(k) blocks (e.g., H(3), H(4), K_5+H(3), etc.)
    if (blocks or h_blocks) and len(covered_k5 | covered_h) == len(fam):
        deg_counts = Counter(vdeg[v] for v in support)
        deg_str = ",".join(f"{d}^{c}" for d, c in sorted(deg_counts.items(), reverse=True))
        comp_names = []
        if blocks:
            comp_names.append(f"{len(blocks)}*K_5")
        h_counts = Counter(k for k, _, _ in h_blocks)
        for k in sorted(h_counts.keys(), reverse=True):
            c = h_counts[k]
            comp_names.append(f"{c}*H({k})" if c > 1 else f"H({k})")
        # Compute pairwise vertex overlaps among all blocks
        all_vsets = [set(b) for b in blocks] + [set(A) | set(B) for _, A, B in h_blocks]
        ovs = sorted(
            len(all_vsets[i] & all_vsets[j])
            for i in range(len(all_vsets))
            for j in range(i + 1, len(all_vsets))
            if len(all_vsets[i] & all_vsets[j]) > 0
        )
        ov_str = f"overlaps={ovs}" if ovs else "disjoint"
        iso_str = f" + {iso_cnt} iso" if iso_cnt > 0 else " (full supp)"
        return f"union [{' + '.join(comp_names)}] ({ov_str}){iso_str}; deg=[{deg_str}]"

    # General description
    max_deg = max(vdeg)
    star_deg = (n - 1) * (n - 2) // 2
    deg_counts = Counter(vdeg[v] for v in support)
    deg_str = ",".join(f"{d}^{c}" for d, c in sorted(deg_counts.items(), reverse=True))
    codeg_counts = Counter(codeg.values())
    cd_str = ",".join(f"{d}:{c}" for d, c in sorted(codeg_counts.items(), reverse=True))

    parts = []
    if max_deg == star_deg:
        parts.append(f"full star + {len(fam) - star_deg} edges")
    elif blocks or h_blocks:
        extra = len(fam) - len(covered_k5 | covered_h)
        parts.append(f"{len(blocks)} K_5 + {len(h_blocks)} H(k) + {extra} extra edges")
    else:
        parts.append("block-free avoiding family")
    parts.append(f"supp={len(support)}/{n}")
    parts.append(f"deg=[{deg_str}]")
    parts.append(f"codeg={{{cd_str}}}")
    return "; ".join(parts)


class IsoPool:
    """Deduplicates hypergraphs up to exact isomorphism."""

    def __init__(self):
        # Map basic invariant -> list of (n, edges, metadata_dict)
        self._buckets = defaultdict(list)

    def add(self, n, edges, meta=None):
        """Add family if not isomorphic to an existing one. Returns True if new."""
        fam = normalize_edges(edges)
        inv = compute_basic_invariants(n, fam)
        for existing_n, existing_fam, _ in self._buckets[inv]:
            if are_isomorphic(n, fam, existing_n, existing_fam):
                return False
        self._buckets[inv].append((n, fam, dict(meta or {})))
        return True

    def all_items(self):
        """Return list of (n, edges, meta) sorted by (n, -V, -E)."""
        out = []
        for lst in self._buckets.values():
            out.extend(lst)
        out.sort(key=lambda x: (x[0], -x[2].get("V", -999), -len(x[1])))
        return out

    def count(self):
        return sum(len(lst) for lst in self._buckets.values())
