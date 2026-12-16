"""Independent checker for avoiding 3-uniform hypergraphs and [Z26] Theorem 1.3 stats.

Implements avoidance strictly from PROBLEM.md section 1 and |E|, |shadow(H)|,
|D(H)|, V(H) = 2|E| - |shadow(H)| - |D(H)| strictly from PROBLEM.md section 8,
without importing tools/verify.py.
"""

from itertools import combinations
import json
import sys


def check_hypergraph(n: int, raw_edges: list) -> tuple[bool, str, int, int, int, int]:
    """Validate avoidance on [n] and return (ok, msg, |E|, |shadow|, |D|, V)."""
    if not isinstance(n, int) or isinstance(n, bool) or n < 0:
        return False, f"invalid n={n!r}", 0, 0, 0, 0
    edges = []
    for e in raw_edges:
        if (
            not isinstance(e, list)
            or len(e) != 3
            or any(isinstance(v, bool) or not isinstance(v, int) or not (0 <= v < n) for v in e)
            or len(set(e)) != 3
        ):
            return False, f"invalid triple {e!r} for n={n}", 0, 0, 0, 0
        edges.append(frozenset(e))
    edge_set = set(edges)
    if len(edge_set) != len(edges):
        return False, "duplicate edges in family", 0, 0, 0, 0

    # PROBLEM.md section 1: at most one disjoint edge pair per 6-vertex union.
    seen_unions = set()
    for a, b in combinations(edges, 2):
        if a.isdisjoint(b):
            u = a | b
            if u in seen_unions:
                return False, f"forbidden configuration on {sorted(u)}", len(edge_set), 0, 0, 0
            seen_unions.add(u)

    # PROBLEM.md section 8: shadow(H), D(H), V(H) = 2|E| - |shadow| - |D|.
    shadow = {frozenset(p) for e in edge_set for p in combinations(e, 2)}
    links: dict[frozenset[int], list[int]] = {}
    for e in edge_set:
        for ab in combinations(e, 2):
            pair_ab = frozenset(ab)
            (v,) = e - pair_ab
            links.setdefault(pair_ab, []).append(v)
    d_pairs = {
        frozenset((x, y))
        for pair_ab, verts in links.items()
        for x, y in combinations(verts, 2)
        if x != y and frozenset((x, y)).isdisjoint(pair_ab)
    }
    m, s, d = len(edge_set), len(shadow), len(d_pairs)
    return True, "OK", m, s, d, 2 * m - s - d


def check_file(path: str) -> tuple[bool, str, int, int, int, int, int]:
    """Load JSON hypergraph from path and run check_hypergraph."""
    with open(path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    if "t" in data and data["t"] != 3:
        return False, f"expected t=3, got t={data['t']!r}", data.get("n", -1), 0, 0, 0, 0
    if "n" not in data or "edges" not in data or not isinstance(data["edges"], list):
        return False, "missing 'n' or 'edges' list", -1, 0, 0, 0, 0
    ok, msg, m, s, d, v = check_hypergraph(data["n"], data["edges"])
    return ok, msg, data["n"], m, s, d, v


def main(argv: list[str]) -> int:
    if not argv:
        print("Usage: indep_check.py <json_file> [<json_file> ...]", file=sys.stderr)
        return 2
    rc = 0
    for path in argv:
        ok, msg, n, m, s, d, v = check_file(path)
        status = "[ OK ]" if ok else "[FAIL]"
        print(f"{status} {path}: n={n} |E|={m} |shadow|={s} |D|={d} V={v} ({msg})")
        if not ok:
            rc = 1
    return rc


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
