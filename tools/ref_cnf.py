#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""ref_cnf.py -- reference CNF generator for Erdos #643 (line B, SAT/DRAT). The agent must NOT modify it.

The CNF encodes the question
    "is there an avoiding family on [n] with (exactly / at least) m edges?"

Encoding (identical to PROBLEM.md, sections 1 and 5):
  * One variable x_e per t-set e (numbered 1..C(n,t) in lexicographic order).
  * BASE: for every two different partitions {A,B} != {C,D} of the same 2t-set,
        (-x_A  -x_B  -x_C  -x_D)            <- the definition itself; no auxiliary variables
  * COUNTER: o[k] <-> (at least k of the given variables are true). Sequential counter with
    both implication directions (a full equivalence).
  * EXACT: the number of edges is exactly m.           (a subfamily of an avoiding family avoids)
  * SORT:  deg(0) >= deg(1) >= ... >= deg(n-1).        (relabelling of the vertices)
  * G_k:   |F[S]| <= g(k) for every k-subset S.        (Lemma 2; g(k) must be CERTIFIED)
        The case k = n-1 is written with the degree counters: deg(v) >= m - g(n-1).

Usage:
  python3 ref_cnf.py N M --out f.cnf [--plain] [--g 6:11,7:17]
  python3 ref_cnf.py --selftest
"""
from __future__ import annotations

import itertools
import json
import sys
from math import comb


class Cnf(object):
    def __init__(self):
        self.nv = 0
        self.clauses = []
        self._true = None

    def new(self):
        self.nv += 1
        return self.nv

    def add(self, *lits):
        self.clauses.append(tuple(lits))

    def true(self):
        """A variable that is true in every model (forced by a unit clause)."""
        if self._true is None:
            self._true = self.new()
            self.add(self._true)
        return self._true


def counter(cnf, xs, kmax):
    """o[k] <-> (at least k of xs are true), k = 0..kmax.

    With s(i,j) = "at least j of the first i variables are true":
        s(i,j) <-> s(i-1,j)  or  (x_i and s(i-1,j-1))
    s(i,0) = true, s(0,j>=1) = false. Four clauses give both directions."""
    tr = cnf.true()
    fa = -tr
    prev = [tr] + [fa] * kmax
    for i, x in enumerate(xs, 1):
        cur = [tr]
        for j in range(1, kmax + 1):
            if j > i:
                cur.append(fa)
                continue
            a, b = prev[j], prev[j - 1]
            s = cnf.new()
            cnf.add(-s, a, x)       # s -> a or x
            cnf.add(-s, a, b)       # s -> a or b
            cnf.add(-a, s)          # a -> s
            cnf.add(-x, -b, s)      # x and b -> s
            cur.append(s)
        prev = cur
    return prev


def partitions(S, t):
    """The partitions of the 2t-set S into two t-sets (each exactly once)."""
    out = []
    for rest in itertools.combinations(S[1:], t - 1):
        a = (S[0],) + rest
        b = tuple(x for x in S if x not in a)
        out.append((a, b))
    return out


def build(n, m, t=3, exact=True, sort=True, G=None, cardinality=True):
    """Build the CNF. Returns (cnf, edges, E, info) where E maps an edge tuple to its variable."""
    G = dict(G or {})
    cnf = Cnf()
    edges = list(itertools.combinations(range(n), t))
    E = dict((e, cnf.new()) for e in edges)
    for S in itertools.combinations(range(n), 2 * t):
        parts = [(E[a], E[b]) for a, b in partitions(S, t)]
        for (a, b), (c, d) in itertools.combinations(parts, 2):
            cnf.add(-a, -b, -c, -d)
    info = {"n": n, "m": m, "t": t, "exact": bool(exact), "sort": bool(sort),
            "G": dict((str(k), v) for k, v in sorted(G.items())),
            "base_clauses": len(cnf.clauses), "edge_vars": len(edges)}
    if cardinality:
        tot = counter(cnf, [E[e] for e in edges], min(len(edges), m + 1 if exact else m))
        if m > len(edges):
            cnf.add(cnf.true())
            cnf.add(-cnf.true())            # impossible request: equivalent to the empty clause
        else:
            if m >= 1:
                cnf.add(tot[m])
            if exact and m + 1 <= len(edges):
                cnf.add(-tot[m + 1])
    dmax = comb(n - 1, t - 1)
    degc = None
    if sort or (n - 1) in G:
        degc = [counter(cnf, [E[e] for e in edges if v in e], dmax) for v in range(n)]
    if sort:
        for v in range(n - 1):
            for k in range(1, dmax + 1):
                cnf.add(-degc[v + 1][k], degc[v][k])
    for k, gk in sorted(G.items()):
        if k == n - 1:
            d = m - gk
            if d > dmax:
                cnf.add(cnf.true())
                cnf.add(-cnf.true())
            elif d >= 1:
                for v in range(n):
                    cnf.add(degc[v][d])
        elif 2 * t <= k <= n - 2:
            for S in itertools.combinations(range(n), k):
                inside = [E[e] for e in itertools.combinations(S, t)]
                if gk + 1 <= len(inside):
                    c = counter(cnf, inside, gk + 1)
                    cnf.add(-c[gk + 1])
    info["vars"] = cnf.nv
    info["clauses"] = len(cnf.clauses)
    return cnf, edges, E, info


def write_dimacs(cnf, path, extra_units=(), extra_clauses=()):
    with open(path, "w") as f:
        f.write("p cnf %d %d\n" % (cnf.nv, len(cnf.clauses) + len(extra_units) + len(extra_clauses)))
        for c in cnf.clauses:
            f.write(" ".join(map(str, c)) + " 0\n")
        for u in extra_units:
            f.write("%d 0\n" % u)
        for c in extra_clauses:
            f.write(" ".join(map(str, c)) + " 0\n")


def orbit_images(n, family):
    """All distinct images of `family` under the n! relabellings of the vertices.
    Returns a set of frozensets of sorted edge tuples; its size is n! / |Aut(family)|."""
    fam = [tuple(e) for e in family]
    images = set()
    for p in itertools.permutations(range(n)):
        images.add(frozenset(tuple(sorted(p[v] for v in e)) for e in fam))
    return images


def blocking_clauses(E, images):
    """One clause per image: "not all edges of this image are chosen". Together with the
    cardinality constraint "exactly |family| edges" this excludes exactly the listed images."""
    return [tuple(sorted(-E[e] for e in img)) for img in images]


def decode(model_lits, edges):
    """Extract the edge list from a solver model (a list of signed integers)."""
    pos = set(l for l in model_lits if l > 0)
    return [list(e) for i, e in enumerate(edges, 1) if i in pos]


# ---------------------------------------------------------------- solver-free self-test
def unit_propagate(clauses, assign):
    """Unit propagation. assign: {variable: bool}. Returns (conflict_found, assign)."""
    assign = dict(assign)
    changed = True
    while changed:
        changed = False
        for c in clauses:
            unassigned = None
            n_un = 0
            sat = False
            for l in c:
                v = assign.get(abs(l))
                if v is None:
                    n_un += 1
                    unassigned = l
                elif v == (l > 0):
                    sat = True
                    break
            if sat:
                continue
            if n_un == 0:
                return True, assign
            if n_un == 1:
                assign[abs(unassigned)] = unassigned > 0
                changed = True
    return False, assign


def all_satisfied(clauses, assign):
    for c in clauses:
        if not any(assign.get(abs(l)) == (l > 0) for l in c):
            return False
    return True


def selftest(verbose=True):
    import os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import verify
    import kitlib

    # 1) Counter: for every input, unit propagation forces o[k] to exactly [sum >= k].
    for N in range(1, 7):
        for kmax in range(1, N + 1):
            for bits in itertools.product([False, True], repeat=N):
                cnf = Cnf()
                xs = [cnf.new() for _ in range(N)]
                o = counter(cnf, xs, kmax)
                conflict, a = unit_propagate(cnf.clauses, dict(zip(xs, bits)))
                assert not conflict
                for k in range(1, kmax + 1):
                    lit = o[k]
                    val = a.get(abs(lit))
                    assert val is not None
                    assert (val == (lit > 0)) == (sum(bits) >= k), (N, kmax, bits, k)
                assert all_satisfied(cnf.clauses, a)
    # 2) Base clauses: with the edge variables fixed, "all clauses satisfied" <=> verify says "avoiding".
    fams = kitlib.random_families()
    n_ok = n_bad = 0
    cache = {}
    for n, fam in fams:
        if n not in cache:
            cache[n] = build(n, 0, cardinality=False, sort=False)
        cnf, edges, E, _ = cache[n]
        chosen = set(tuple(e) for e in fam)
        a = dict((E[e], e in chosen) for e in edges)
        got = all_satisfied(cnf.clauses, a)
        want = verify.check(n, 3, fam)[0]
        assert got == want, (n, fam, got, want)
        n_ok += want
        n_bad += (not want)
    assert n_ok >= 40 and n_bad >= 40, (n_ok, n_bad)
    # 3) The strengthenings do not cut off known solutions: the star+matching family (relabelled
    #    by degree) extends to a model of the CNF under EXACT + SORT + G_k.
    gtest = {6: 11, 7: 17, 8: 23}
    for n in (6, 7, 8, 9, 10):
        fam = kitlib.relabel_sorted(n, verify.construct(n, 3))
        G = dict((k, v) for k, v in gtest.items() if k < n)
        cnf, edges, E, _ = build(n, len(fam), exact=True, sort=True, G=G)
        chosen = set(tuple(e) for e in fam)
        conflict, a = unit_propagate(cnf.clauses, dict((E[e], e in chosen) for e in edges))
        assert not conflict, n
        assert all_satisfied(cnf.clauses, a), n
        # asking for one more edge (with the same family) must give a conflict
        cnf2, edges2, E2, _ = build(n, len(fam) + 1, exact=True, sort=True, G=G)
        conflict2, _ = unit_propagate(cnf2.clauses, dict((E2[e], e in chosen) for e in edges2))
        assert conflict2, n
    # 4) decode, orbit images, blocking clauses
    cnf, edges, E, _ = build(6, 2, sort=False)
    assert decode([1, -2, 3], edges[:3]) == [list(edges[0]), list(edges[2])]
    fam7 = verify.construct(7, 3)
    imgs = orbit_images(7, fam7)
    assert len(imgs) == 5040 // 72 and frozenset(tuple(e) for e in fam7) in imgs   # |Aut| = 72
    cnf7, edges7, E7, _ = build(7, 17, exact=True, sort=False)
    blocks = blocking_clauses(E7, imgs)
    chosen = set(tuple(e) for e in fam7)
    a7 = dict((E7[e], e in chosen) for e in edges7)
    assert sum(1 for c in blocks if not any(a7[abs(l)] == (l > 0) for l in c)) == 1
    if verbose:
        print(verify.L("ref_cnf selftest: TÜM TESTLER GEÇTİ (%d kaçınan, %d kaçınmayan aile)",
                       "ref_cnf selftest: ALL TESTS PASSED (%d avoiding, %d non-avoiding families)") % (n_ok, n_bad))
    return True


def main(argv):
    import argparse
    if "--selftest" in argv:
        selftest()
        return 0
    ap = argparse.ArgumentParser(description="Erdos #643 reference CNF generator")
    ap.add_argument("n", type=int)
    ap.add_argument("m", type=int)
    ap.add_argument("--out", required=True)
    ap.add_argument("--plain", action="store_true",
                    help="BASE + 'at least m' only (no EXACT, SORT or G_k)")
    ap.add_argument("--g", default="", help="G_k bounds, e.g. 6:11,7:17")
    a = ap.parse_args(argv[1:])
    G = dict((int(k), int(v)) for k, v in (p.split(":") for p in a.g.split(",") if p))
    if a.plain:
        cnf, edges, E, info = build(a.n, a.m, exact=False, sort=False, G={})
    else:
        cnf, edges, E, info = build(a.n, a.m, exact=True, sort=True, G=G)
    write_dimacs(cnf, a.out)
    with open(a.out + ".info.json", "w") as f:
        json.dump(info, f, indent=1, sort_keys=True)
    print(json.dumps(info, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
