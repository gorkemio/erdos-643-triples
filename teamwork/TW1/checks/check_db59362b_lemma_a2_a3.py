"""Exhaustive sanity check for Lemma A2, Lemma A3, and Theorem A lower bound on X_v."""
import random
from itertools import combinations


def check_lemma_a2_a3_exhaustive() -> None:
    pts = list(range(6))
    pairs = list(combinations(pts, 2))
    triples = list(combinations(pts, 3))
    pair_to_triples = []
    for p in pairs:
        ps = set(p)
        pair_to_triples.append([i for i, t in enumerate(triples) if ps.issubset(t)])

    for k in range(0, 9):
        max_c2 = -1
        max_w = -1
        for m_edges in combinations(range(15), k):
            deg = [0] * 6
            counts = [0] * 20
            for pi in m_edges:
                u, v = pairs[pi]
                deg[u] += 1
                deg[v] += 1
                for ti in pair_to_triples[pi]:
                    counts[ti] += 1

            c2 = sum(d * (d - 1) // 2 for d in deg)
            if k >= 3:
                assert c2 <= 3 * k - 4, f"Lemma A2 failed at k={k}: {c2} > {3*k-4}"
            max_c2 = max(max_c2, c2)

            # Worst-case family B of size k + 3 is top (k + 3) counts
            w = sum(sorted(counts, reverse=True)[: k + 3])
            assert w <= 3 * k + 2, f"Lemma A3 failed at k={k}: {w} > {3*k+2}"
            max_w = max(max_w, w)

            # Also check intermediate bounds (*), (**), (***) for k >= 3
            if k >= 3:
                t2 = sum(1 for c in counts if c == 2)
                t3 = sum(1 for c in counts if c == 3)
                assert t2 + 3 * t3 == c2
                assert w <= (k + 3) + c2 - t3
                assert w <= 2 * (k + 3) + t3
                assert 2 * w <= 3 * k + 9 + c2

        a2_rhs = f"{3*k-4:2d}" if k >= 3 else "N/A"
        print(
            f"[PASS] k={k}: max sum C(d_i,2) = {max_c2:2d} (<= {a2_rhs}), "
            f"max W = {max_w:2d} <= {3*k+2:2d}, min X_v = {3*(k+3)-max_w:2d} >= 7"
        )


def check_18_edge_contradiction_samples() -> None:
    """Test random 18-edge families on n=7 and verify max-degree vertex always has X_v >= 7."""
    triples = list(combinations(range(7), 3))
    rng = random.Random(123)
    min_xv_found = 999
    for _ in range(5000):
        edges = set(rng.sample(triples, 18))
        degs = [sum(1 for e in edges if v in e) for v in range(7)]
        v_max = max(range(7), key=lambda v: degs[v])
        assert degs[v_max] >= 8
        fv = [e for e in edges if v_max not in e]
        lv = {tuple(x for x in e if x != v_max) for e in edges if v_max in e}
        xv = 0
        for a in fv:
            rem = [x for x in range(7) if x != v_max and x not in a]
            for p in combinations(rem, 2):
                if p in lv:
                    xv += 1
        assert xv >= 7, f"Contradiction failed: X_v={xv}"
        min_xv_found = min(min_xv_found, xv)
    print(f"[PASS] 5000 random 18-edge families on n=7: min X_{{v_max}} = {min_xv_found} >= 7")


if __name__ == "__main__":
    check_lemma_a2_a3_exhaustive()
    check_18_edge_contradiction_samples()
