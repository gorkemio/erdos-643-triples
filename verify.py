#!/usr/bin/env python3
"""Erdos #643 -- independent witness verifier (the single source of truth of this project).

No dependencies beyond the Python standard library. The agent must NOT modify this file.

Usage:
  python3 verify.py WITNESS.json [...]     verify witness files
  python3 verify.py --construct N T        print the star+matching family as JSON
  python3 verify.py --stats WITNESS.json   also print |shadow| and |D| (see zhang_stats)
  python3 verify.py --selftest             run the built-in tests

Witness file format:
  {"n": 9, "t": 3, "edges": [[0,1,2], [0,1,3], ...],
   "found_by": "agent|kit|construction", "method": "...", "date": "YYYY-MM-DD"}

Checks: n >= 1, t >= 1; every edge is a list of t distinct integers in [0, n); the edges are
pairwise distinct; and no two different pairs of disjoint edges have the same union
(forbidden: A, B, C, D in the family with A&B = C&D = {} , A|B = C|D, {A,B} != {C,D}).

Messages are English by default; the kit wrappers set KIT643_LANG=tr for Turkish output.
"""
import json
import os
import sys
from itertools import combinations
from math import comb


def L(tr, en):
    """Operator-facing text: English by default, Turkish when KIT643_LANG=tr."""
    return tr if os.environ.get("KIT643_LANG", "en").lower().startswith("tr") else en


def furedi_bound(n, t):
    """Star + matching lower bound: C(n-1, t-1) + floor((n-1)/t)."""
    return comb(n - 1, t - 1) + (n - 1) // t


def construct(n, t):
    """All t-sets containing vertex 0, plus floor((n-1)/t) pairwise disjoint t-sets avoiding 0."""
    star = [list(c) for c in combinations(range(n), t) if 0 in c]
    k = (n - 1) // t
    matching = [list(range(1 + i * t, 1 + (i + 1) * t)) for i in range(k)]
    return sorted(star + matching)


def check(n, t, edges):
    """Return (True, edge_count, None) for a valid avoiding family, else (False, None, reason)."""
    if not (isinstance(n, int) and isinstance(t, int) and n >= 1 and t >= 1):
        return False, None, L("n ve t pozitif tam sayı olmalı", "n and t must be positive integers")
    if not isinstance(edges, list):
        return False, None, L("'edges' bir liste değil", "'edges' is not a list")
    sets = []
    seen = set()
    for e in edges:
        if not isinstance(e, list) or len(e) != t:
            return False, None, L("kenar %r %d elemanlı bir liste değil", "edge %r is not a list of %d elements") % (e, t)
        if any((not isinstance(x, int)) or isinstance(x, bool) or x < 0 or x >= n for x in e):
            return False, None, L("kenar %r [0,%d) dışında eleman içeriyor",
                                  "edge %r has an element outside [0,%d)") % (e, n)
        fs = frozenset(e)
        if len(fs) != t:
            return False, None, L("kenar %r tekrar eden eleman içeriyor", "edge %r repeats an element") % (e,)
        if fs in seen:
            return False, None, L("kenar %s iki kez yazılmış", "edge %s is listed twice") % (sorted(fs),)
        seen.add(fs)
        sets.append(fs)
    unions = {}
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            a, b = sets[i], sets[j]
            if a & b:
                continue
            u = a | b
            if u in unions:
                c, d = unions[u]
                return False, None, L(
                    "YASAK YAPI: %s+%s ve %s+%s aynı birleşimi veriyor: %s",
                    "FORBIDDEN CONFIGURATION: %s+%s and %s+%s have the same union: %s") % (
                        sorted(a), sorted(b), sorted(c), sorted(d), sorted(u))
            unions[u] = (a, b)
    return True, len(sets), None


def zhang_stats(n, edges):
    """Return (|E|, |shadow|, |D|) of a 3-uniform family.

    shadow = pairs of vertices contained in some edge.
    D      = unordered pairs {x, y} for which there is a pair {a, b}, disjoint from {x, y},
             such that {x, a, b} and {y, a, b} are both edges.
    These are the quantities of the inequality 2|E| <= |shadow| + |D| (arXiv:2610.34038,
    Theorem 1.3), which this project audits for small n."""
    fam = set(tuple(sorted(int(v) for v in e)) for e in edges)
    shadow = set()
    link = {}
    for e in fam:
        for p in combinations(e, 2):
            shadow.add(p)
        for v in e:
            rest = tuple(x for x in e if x != v)
            link.setdefault(rest, set()).add(v)
    dset = set()
    for vs in link.values():
        for p in combinations(sorted(vs), 2):
            dset.add(p)
    return len(fam), len(shadow), len(dset)


def verify_file(path, stats=False):
    try:
        with open(path, encoding="utf-8") as f:
            w = json.load(f)
    except (OSError, ValueError) as e:
        print(L("[HATA] %s: okunamadı (%s)", "[ERROR] %s: cannot be read (%s)") % (path, e))
        return False
    if not isinstance(w, dict) or w.get("edges") is None:
        print(L("[HATA] %s: 'edges' alanı yok", "[ERROR] %s: no 'edges' field") % path)
        return False
    n, t, edges = w.get("n"), w.get("t"), w.get("edges")
    ok, m, why = check(n, t, edges)
    if not ok:
        print(L("[RED ] %s: %s", "[FAIL] %s: %s") % (path, why))
        return False
    fb = furedi_bound(n, t)
    rel = "=" if m == fb else (">" if m > fb else "<")
    note = L("  <-- YILDIZ+EŞLEME YAPISINI AŞIYOR!", "  <-- BEATS STAR+MATCHING!") if m > fb else ""
    print(L("[ OK ] %s: n=%d t=%d kenar=%d  (yıldız+eşleme %d, kenar %s sınır)%s",
            "[ OK ] %s: n=%d t=%d edges=%d  (star+matching %d, edges %s bound)%s") % (path, n, t, m, fb, rel, note))
    if stats and t == 3:
        e, s, d = zhang_stats(n, edges)
        print("       |E|=%d  |shadow|=%d  |D|=%d  2|E|-|shadow|-|D|=%d" % (e, s, d, 2 * e - s - d))
    return True


def selftest():
    # 1) Elementary values: for n < 2t every family is avoiding.
    for t in (2, 3, 4):
        for n in range(t, 2 * t):
            ok, m, _ = check(n, t, [list(c) for c in combinations(range(n), t)])
            assert ok and m == comb(n, t), (n, t)
    # 2) The star+matching family is valid for all n, t and has the size given by the formula.
    for t in (2, 3, 4):
        for n in range(t, 16):
            e = construct(n, t)
            ok, m, why = check(n, t, e)
            assert ok, (n, t, why)
            assert m == furedi_bound(n, t), (n, t, m)
    # 3) Formula values for t = 3, n = 6..8.
    assert [furedi_bound(n, 3) for n in (6, 7, 8)] == [11, 17, 23]
    # 4) The forbidden configuration is caught: {0,1,2}+{3,4,5} and {0,1,3}+{2,4,5}.
    ok, _, why = check(6, 3, [[0, 1, 2], [3, 4, 5], [0, 1, 3], [2, 4, 5]])
    assert not ok and "[0, 1, 2, 3, 4, 5]" in why
    # 5) t = 2: a 4-cycle is forbidden, a path is not.
    assert not check(4, 2, [[0, 1], [2, 3], [0, 2], [1, 3]])[0]
    assert check(4, 2, [[0, 1], [1, 2], [2, 3]])[0]
    # 6) n = 6, t = 3 by exhaustive search: g_3(6) = 11 (every 12-subset of the 20 triples is
    #    rejected, some 11-subset is accepted). C(20,12) = 125970 families, a few seconds.
    trip = [list(c) for c in combinations(range(6), 3)]
    assert all(not check(6, 3, list(F))[0] for F in combinations(trip, 12))
    assert check(6, 3, construct(6, 3))[0] and len(construct(6, 3)) == 11
    # 7) Malformed input is rejected.
    assert not check(5, 3, [[0, 1, 1]])[0]
    assert not check(5, 3, [[0, 1, 5]])[0]
    assert not check(5, 3, [[0, 1, 2], [2, 1, 0]])[0]
    assert not check(5, 3, [[0, 1]])[0]
    assert not check(5, 3, [[0, 1, True]])[0]
    assert not check(5, 3, "abc")[0]
    # 8) zhang_stats on hand-computed examples.
    assert zhang_stats(5, [list(c) for c in combinations(range(5), 3)]) == (10, 10, 10)
    assert zhang_stats(6, [[0, 1, 2], [3, 4, 5]]) == (2, 6, 0)
    assert zhang_stats(4, [[0, 1, 2], [0, 1, 3]]) == (2, 5, 1)
    star6 = [list(c) for c in combinations(range(6), 3) if 0 in c]
    assert zhang_stats(6, star6) == (10, 15, 10)
    print(L("selftest: TÜM TESTLER GEÇTİ", "selftest: ALL TESTS PASSED"))


def main(argv):
    if len(argv) >= 2 and argv[1] == "--selftest":
        selftest()
        return 0
    if len(argv) == 4 and argv[1] == "--construct":
        n, t = int(argv[2]), int(argv[3])
        out = {"n": n, "t": t, "edges": construct(n, t), "found_by": "construction",
               "method": "star + floor((n-1)/t) disjoint edges (Furedi 1984)"}
        print(json.dumps(out))
        return 0
    stats = "--stats" in argv
    files = [a for a in argv[1:] if a != "--stats"]
    if not files:
        print(__doc__)
        return 2
    results = [verify_file(p, stats) for p in files]
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
