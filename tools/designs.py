# -*- coding: utf-8 -*-
"""designs.py -- block-design constructions for Erdos #643 (t = 3). The agent must NOT modify it.

PROBLEM.md, Lemma 5: if the blocks of a set system pairwise share at most one point and every
block carries an avoiding family, then the union of these families is avoiding. Taking ALL
triples inside every block of size <= 5 (allowed because g(k) = C(k,3) for k <= 5) gives:

  PG(2,4)  (21 points, 21 lines of size 5)          -> 210 triples = C(21,2)
  AG(2,5)  (25 points, 30 lines of size 5)          -> 300 triples = C(25,2)
  the same planes with one point deleted            -> 180 (n = 20) and 264 (n = 24)

All four beat star+matching (196, 284, 177, 260). The n = 21 and n = 25 cases are Furedi's 1984
example (Steiner systems S(2,5,n)). Nothing here is trusted: every family produced by this file
is checked by verify.check before it is stored as a witness.

  python designs.py            write the witnesses into ws643/witnesses/
  python designs.py --selftest check the constructions without writing anything
"""
from __future__ import annotations

import os
import sys
from itertools import combinations

TOOLS = os.path.dirname(os.path.abspath(__file__))
if TOOLS not in sys.path:
    sys.path.insert(0, TOOLS)
import verify  # noqa: E402


def pg24_lines():
    """Lines of the projective plane of order 4 from the perfect difference set {0,1,4,14,16} mod 21."""
    base = (0, 1, 4, 14, 16)
    return [sorted((d + s) % 21 for d in base) for s in range(21)]


def ag25_lines():
    """Lines of the affine plane of order 5; the point (x, y) is numbered 5*x + y."""
    lines = []
    for slope in range(5):
        for c in range(5):
            lines.append([5 * x + ((slope * x + c) % 5) for x in range(5)])
    for c in range(5):
        lines.append([5 * c + y for y in range(5)])
    return lines


def truncate(blocks, n):
    """Delete the points >= n from every block (blocks still pairwise share at most one point)."""
    return [[x for x in b if x < n] for b in blocks]


def pairwise_at_most_one(blocks):
    seen = set()
    for b in blocks:
        for p in combinations(sorted(b), 2):
            if p in seen:
                return False
            seen.add(p)
    return True


def triples_in_blocks(blocks):
    """All triples contained in some block (use only when every block has at most 5 points)."""
    assert all(len(b) <= 5 for b in blocks)
    fam = set()
    for b in blocks:
        for tr in combinations(sorted(b), 3):
            fam.add(tr)
    return [list(e) for e in sorted(fam)]


def all_constructions():
    """Return [(n, edges, method)] for the four design-based witnesses."""
    pg, ag = pg24_lines(), ag25_lines()
    out = []
    for n, blocks, name in ((21, pg, "PG(2,4): all triples inside the 21 lines (Furedi 1984, S(2,5,21))"),
                            (20, truncate(pg, 20), "PG(2,4) minus one point: all triples inside the truncated lines"),
                            (25, ag, "AG(2,5): all triples inside the 30 lines (Furedi 1984, S(2,5,25))"),
                            (24, truncate(ag, 24), "AG(2,5) minus one point: all triples inside the truncated lines")):
        assert pairwise_at_most_one(blocks), name
        out.append((n, triples_in_blocks(blocks), name))
    return out


EXPECTED = {20: 180, 21: 210, 24: 264, 25: 300}


def selftest():
    for n, edges, name in all_constructions():
        ok, m, why = verify.check(n, 3, edges)
        assert ok, (n, why)
        assert m == EXPECTED[n], (n, m)
        assert m > verify.furedi_bound(n, 3), n
    print(verify.L("designs: TÜM TESTLER GEÇTİ", "designs: ALL TESTS PASSED"))


def main(argv):
    if "--selftest" in argv:
        selftest()
        return 0
    import kitlib
    for n, edges, name in all_constructions():
        fn, m = kitlib.save_witness(n, edges, "construction", name)
        print("n=%d: %d  (star+matching %d)  -> witnesses/%s" % (n, m, verify.furedi_bound(n, 3), fn))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
