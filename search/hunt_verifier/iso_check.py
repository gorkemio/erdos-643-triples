"""Independent hypergraph isomorphism and batch verification tool for STEP H2.

Checks pairwise isomorphism of 3-uniform hypergraphs on [n] via WL color
refinement, connected-component decomposition, and backtracking search with
incremental edge-consistency pruning. Does not import tools/verify.py.
"""

from collections import Counter
import sys

from indep_check import check_file


def wl_colors(verts: list[int], edge_set: set[frozenset[int]], rounds: int = 4) -> dict[int, tuple]:
    """Compute Weisfeiler-Leman vertex colors on induced vertex set."""
    colors: dict[int, tuple] = {v: (sum(1 for e in edge_set if v in e),) for v in verts}
    for _ in range(rounds):
        palette = {c: idx for idx, c in enumerate(sorted(set(colors.values())))}
        int_c = {v: palette[colors[v]] for v in verts}
        next_colors: dict[int, tuple] = {}
        for v in verts:
            link_sig = sorted(
                tuple(sorted(int_c[u] for u in e if u != v))
                for e in edge_set
                if v in e
            )
            next_colors[v] = (int_c[v], tuple(link_sig))
        colors = next_colors
    palette = {c: idx for idx, c in enumerate(sorted(set(colors.values())))}
    return {v: (palette[colors[v]], colors[v][0]) for v in verts}


def connected_components(edge_set: set[frozenset[int]]) -> list[tuple[list[int], set[frozenset[int]]]]:
    """Decompose non-isolated vertices and edges into connected components."""
    adj: dict[int, set[int]] = {}
    for e in edge_set:
        for u in e:
            adj.setdefault(u, set()).update(e - {u})
    seen: set[int] = set()
    comps = []
    for start in sorted(adj):
        if start in seen:
            continue
        stack = [start]
        seen.add(start)
        comp_v = []
        while stack:
            u = stack.pop()
            comp_v.append(u)
            for w in adj[u]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        comp_v_set = set(comp_v)
        comp_e = {e for e in edge_set if e <= comp_v_set}
        comps.append((sorted(comp_v), comp_e))
    return comps


def _component_isomorphic(
    v1: list[int], e1: set[frozenset[int]], v2: list[int], e2: set[frozenset[int]]
) -> bool:
    if len(v1) != len(v2) or len(e1) != len(e2):
        return False
    c1 = wl_colors(v1, e1)
    c2 = wl_colors(v2, e2)
    if Counter(c1.values()) != Counter(c2.values()):
        return False

    # Order v1 by smallest color class first, highest degree tie-break.
    class_counts = Counter(c1.values())
    order1 = sorted(v1, key=lambda u: (class_counts[c1[u]], -c1[u][1], c1[u], u))
    candidates = {u: [w for w in v2 if c2[w] == c1[u]] for u in order1}

    # Precompute edges whose highest-index vertex in order1 is at position idx.
    pos1 = {u: idx for idx, u in enumerate(order1)}
    check_at: list[list[tuple[int, int, int]]] = [[] for _ in order1]
    for edge in e1:
        a, b, c = tuple(edge)
        top = max(pos1[a], pos1[b], pos1[c])
        check_at[top].append((a, b, c))

    mapping: dict[int, int] = {}
    used2: set[int] = set()

    def backtrack(idx: int) -> bool:
        if idx == len(order1):
            return True
        u = order1[idx]
        for w in candidates[u]:
            if w in used2:
                continue
            mapping[u] = w
            ok = True
            for a, b, c in check_at[idx]:
                if frozenset((mapping[a], mapping[b], mapping[c])) not in e2:
                    ok = False
                    break
            if ok:
                used2.add(w)
                if backtrack(idx + 1):
                    return True
                used2.remove(w)
            del mapping[u]
        return False

    return backtrack(0)


def are_isomorphic(n1: int, edges1: list, n2: int, edges2: list) -> bool:
    """Return True iff 3-uniform hypergraphs (n1, edges1) and (n2, edges2) are isomorphic."""
    if n1 != n2 or len(edges1) != len(edges2):
        return False
    e1 = {frozenset(e) for e in edges1}
    e2 = {frozenset(e) for e in edges2}
    comps1 = connected_components(e1)
    comps2 = connected_components(e2)
    if len(comps1) != len(comps2):
        return False
    comps1.sort(key=lambda ce: (len(ce[0]), len(ce[1])))
    comps2.sort(key=lambda ce: (len(ce[0]), len(ce[1])))
    for (v1, ce1), (v2, ce2) in zip(comps1, comps2):
        if len(v1) != len(v2) or len(ce1) != len(ce2):
            return False

    used = [False] * len(comps2)

    def match_comp(i: int) -> bool:
        if i == len(comps1):
            return True
        v1, ce1 = comps1[i]
        for j, (v2, ce2) in enumerate(comps2):
            if used[j] or len(v1) != len(v2) or len(ce1) != len(ce2):
                continue
            if _component_isomorphic(v1, ce1, v2, ce2):
                used[j] = True
                if match_comp(i + 1):
                    return True
                used[j] = False
        return False

    return match_comp(0)


def main(argv: list[str]) -> int:
    """Check all passed JSON files and report any isomorphic pairs among them."""
    import json

    records = []
    rc = 0
    for path in argv:
        ok, msg, n, m, s, d, v = check_file(path)
        status = "[ OK ]" if ok else "[FAIL]"
        print(f"{status} {path}: n={n} |E|={m} |shadow|={s} |D|={d} V={v} ({msg})")
        if not ok:
            rc = 1
        else:
            with open(path, "r", encoding="utf-8") as fh:
                data = json.load(fh)
            records.append((path, n, m, s, d, v, data["edges"]))

    dup_count = 0
    for i in range(len(records)):
        p1, n1, m1, s1, d1, v1, e1 = records[i]
        for j in range(i + 1, len(records)):
            p2, n2, m2, s2, d2, v2, e2 = records[j]
            if (n1, m1, s1, d1, v1) == (n2, m2, s2, d2, v2):
                if are_isomorphic(n1, e1, n2, e2):
                    print(f"[ISO ] {p1}  <==>  {p2}")
                    dup_count += 1
    print(f"Checked {len(argv)} files: {len(records)} valid, {dup_count} isomorphic pairs.")
    return rc


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
