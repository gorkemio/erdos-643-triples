"""Numerical sanity checks for the quadratic-bound proof of g_3(7) <= 17.

Tests all lemmas used in the pen-and-paper proof:
- n=6 sanity check: g_3(6) = 11 via exact partition-pair bound and star+matching witness.
- Lemma A: e(F) <= 7 for avoiding families on n=7 (tested on star+matching and random maximal avoiding families).
- Lemma B: Exact pairwise kernel identity over all 35 x 35 pairs of 3-subsets of [7],
  and exact algebraic identities on random families F of all sizes 0..35.
- Lemma C: Exact sum-of-squares identity and lower bound on 10 * e(F) for random families of all sizes 0..35.
- Lemma D: Exhaustive check over all integer degree sequences >= 7 summing to 54 that sum(deg^2) <= 438,
  and verification that 10*e(F) >= 120 > 70 at |F| = 18.
- Theorem A check on witnesses: star+matching for n=7 has 17 edges, avoiding, e(F) = 7.
"""

import itertools
import random


def is_avoiding(n: int, edges: list[tuple[int, int, int]]) -> bool:
    """Check avoiding condition by definition: each 6-subset has <= 1 disjoint pair."""
    edge_set = set(edges)
    seen_unions: set[frozenset[int]] = set()
    edge_list = sorted(edge_set)
    for i, a in enumerate(edge_list):
        sa = set(a)
        for b in edge_list[i + 1 :]:
            sb = set(b)
            if sa.isdisjoint(sb):
                u = frozenset(sa | sb)
                if u in seen_unions:
                    return False
                seen_unions.add(u)
    return True


def count_disjoint_pairs(edges: list[tuple[int, int, int]]) -> int:
    """Count unordered pairs {A, B} in edges with A cap B = empty."""
    edge_list = list(edges)
    cnt = 0
    for i, a in enumerate(edge_list):
        sa = set(a)
        for b in edge_list[i + 1 :]:
            if sa.isdisjoint(b):
                cnt += 1
    return cnt


def star_plus_matching(n: int) -> list[tuple[int, int, int]]:
    """Construct star at 0 plus disjoint triples on {1, ..., n-1}."""
    edges = [(0, i, j) for i, j in itertools.combinations(range(1, n), 2)]
    for k in range(1, n - 2, 3):
        edges.append((k, k + 1, k + 2))
    return edges


def test_n6_baseline() -> None:
    """Verify g_3(6) = 11 construction and complementary-pair bound on n=6."""
    all_triples = list(itertools.combinations(range(6), 3))
    assert len(all_triples) == 20
    pairs = []
    seen = set()
    for e in all_triples:
        comp = tuple(sorted(set(range(6)) - set(e)))
        if e not in seen:
            seen.add(e)
            seen.add(comp)
            pairs.append((e, comp))
    assert len(pairs) == 10
    w6 = star_plus_matching(6)
    assert len(w6) == 11
    assert is_avoiding(6, w6)
    print("[PASS] n=6 baseline: 10 complementary pairs, YE(6)=11 avoiding.")


def test_lemma_b_kernel_and_identities() -> None:
    """Verify Lemma B pointwise kernel identity over all 35x35 pairs and on families."""
    triples = list(itertools.combinations(range(7), 3))
    assert len(triples) == 35

    # Pointwise kernel check across all 35 x 35 pairs
    for a in triples:
        sa = set(a)
        for b in triples:
            sb = set(b)
            k = len(sa & sb)
            c2 = k * (k - 1) // 2
            lhs = 5 * c2 - 4 * k + 3
            disj = 1 if k == 0 else 0
            eq = 1 if a == b else 0
            rhs = 5 * disj + 5 * eq + k - 2
            assert lhs == rhs, f"Kernel mismatch for {a}, {b}: {lhs} != {rhs}"

    # Family-level check on sizes 0..35
    rng = random.Random(42)
    for size in range(36):
        for _ in range(10 if 0 < size < 35 else 1):
            fam = rng.sample(triples, size)
            deg = [sum(1 for e in fam if v in e) for v in range(7)]
            codeg = {
                (u, v): sum(1 for e in fam if u in e and v in e)
                for u, v in itertools.combinations(range(7), 2)
            }
            e_f = count_disjoint_pairs(fam)
            sum_deg2 = sum(d * d for d in deg)
            sum_codeg2 = sum(c * c for c in codeg.values())

            lhs = 10 * e_f + 5 * size + sum_deg2 - 2 * size * size
            rhs = 5 * sum_codeg2 - 4 * sum_deg2 + 3 * size * size
            assert lhs == rhs, f"Lemma B mismatch at size={size}: {lhs} != {rhs}"

            # Check Lemma C sum-of-squares identity
            sos = sum(
                (5 * codeg[(u, v)] - 2 * (deg[u] + deg[v]) + size) ** 2
                for u, v in itertools.combinations(range(7), 2)
            )
            assert 5 * rhs == sos, f"Lemma C SOS mismatch at size={size}: {5 * rhs} != {sos}"
            assert sos >= 0
            assert 10 * e_f >= 2 * size * size - 5 * size - sum_deg2

    print("[PASS] Lemma B & Lemma C: 35x35 kernel and 342 random families across sizes 0..35 exact.")


def test_lemma_a_and_extremal_n7() -> None:
    """Verify Lemma A (e(F) <= 7) on YE(7) and greedy maximal avoiding families on n=7."""
    w7 = star_plus_matching(7)
    assert len(w7) == 17
    assert is_avoiding(7, w7)
    assert count_disjoint_pairs(w7) == 7

    triples = list(itertools.combinations(range(7), 3))
    rng = random.Random(123)
    max_e = 0
    max_len = 0
    for _ in range(50):
        order = triples[:]
        rng.shuffle(order)
        fam: list[tuple[int, int, int]] = []
        for e in order:
            cand = fam + [e]
            if is_avoiding(7, cand):
                fam = cand
        ef = count_disjoint_pairs(fam)
        assert ef <= 7, f"Avoiding family violated e(F) <= 7: {ef}"
        max_e = max(max_e, ef)
        max_len = max(max_len, len(fam))

    print(f"[PASS] Lemma A on n=7: YE(7) has 17 edges and e(F)=7; 50 greedy families had max |F|={max_len}, max e(F)={max_e} <= 7.")


def test_lemma_d_and_contradiction_at_18() -> None:
    """Exhaustively check all integer degree sequences >= 7 summing to 54."""
    # Excesses x_v = deg(v) - 7 >= 0 summing to 5
    max_sum_deg2 = 0
    count_seq = 0
    for comb in itertools.combinations_with_replacement(range(7), 5):
        xs = [0] * 7
        for idx in comb:
            xs[idx] += 1
        degs = [7 + x for x in xs]
        assert sum(degs) == 54
        assert min(degs) >= 7
        s2 = sum(d * d for d in degs)
        max_sum_deg2 = max(max_sum_deg2, s2)
        count_seq += 1

    assert max_sum_deg2 == 438, f"Expected max sum_deg2 = 438, got {max_sum_deg2}"
    min_10_ef = 2 * 18 * 18 - 5 * 18 - max_sum_deg2
    assert min_10_ef == 120
    assert min_10_ef > 70  # 10 * 7 = 70
    print(f"[PASS] Lemma D & Theorem A: checked all {count_seq} degree patterns; max sum(deg^2)={max_sum_deg2}, min 10*e(F) >= {min_10_ef} > 70.")


if __name__ == "__main__":
    test_n6_baseline()
    test_lemma_b_kernel_and_identities()
    test_lemma_a_and_extremal_n7()
    test_lemma_d_and_contradiction_at_18()
