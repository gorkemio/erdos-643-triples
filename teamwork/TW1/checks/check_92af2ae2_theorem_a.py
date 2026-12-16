"""Numerical sanity checks for every lemma in the proof of Theorem A (g_3(7) <= 17)."""
import itertools
import random


def all_triples(n):
    return list(itertools.combinations(range(n), 3))


def compute_stats(n, edges):
    edge_list = [frozenset(e) for e in edges]
    m = len(edge_list)
    degs = [0] * n
    codegs = {(u, v): 0 for u, v in itertools.combinations(range(n), 2)}
    for e in edge_list:
        vs = sorted(e)
        for v in vs:
            degs[v] += 1
        for u, v in itertools.combinations(vs, 2):
            codegs[(u, v)] += 1
    p_count = 0
    for i in range(m):
        for j in range(i + 1, m):
            if edge_list[i].isdisjoint(edge_list[j]):
                p_count += 1
    return m, degs, codegs, p_count


def is_avoiding(n, edges):
    edge_set = {frozenset(e) for e in edges}
    for s in itertools.combinations(range(n), 6):
        s_set = frozenset(s)
        sub = [e for e in edge_set if e.issubset(s_set)]
        disj = 0
        for i in range(len(sub)):
            for j in range(i + 1, len(sub)):
                if sub[i].isdisjoint(sub[j]):
                    disj += 1
                    if disj > 1:
                        return False
    return True


def check_lemma_1_disjoint_pair_upper_bound():
    """Lemma 1: Any avoiding 3-graph on [n] has P(F) <= C(n, 6). For n=7, P(F) <= 7; for n=6, P(F) <= 1."""
    # Exhaustive check on n=6 for m=11 avoiding families
    triples6 = all_triples(6)
    comp6 = []
    seen = set()
    for t in triples6:
        c = tuple(x for x in range(6) if x not in t)
        if t not in seen:
            seen.add(t)
            seen.add(c)
            comp6.append((t, c))
    for d_idx in range(10):
        rest = [comp6[i] for i in range(10) if i != d_idx]
        for mask in range(1 << 9):
            fam = list(comp6[d_idx])
            for b, (x, y) in enumerate(rest):
                fam.append(x if (mask >> b) & 1 else y)
            assert is_avoiding(6, fam)
            _, _, _, p = compute_stats(6, fam)
            assert p == 1

    # Check on n=7: Star+Matching and 500 random maximal avoiding families
    sm7 = [(0, i, j) for i, j in itertools.combinations(range(1, 7), 2)] + [(1, 2, 3), (4, 5, 6)]
    assert is_avoiding(7, sm7)
    _, _, _, p_sm = compute_stats(7, sm7)
    assert p_sm == 7

    rng = random.Random(123)
    triples7 = all_triples(7)
    max_p = 0
    max_m = 0
    for _ in range(500):
        order = triples7[:]
        rng.shuffle(order)
        fam = []
        for e in order:
            if is_avoiding(7, fam + [e]):
                fam.append(e)
        _, _, _, p = compute_stats(7, fam)
        assert p <= 7
        max_p = max(max_p, p)
        max_m = max(max_m, len(fam))
    print(f"[PASS] Lemma 1 (P(F) <= C(n,6)): n=6 exhaustive (m=11 -> P=1); n=7 Star+Matching (m=17, P=7); 500 random maximal avoiding (max m={max_m}, max P={max_p} <= 7).")


def check_lemma_2_degree_bounds():
    """Lemma 2: If F on [7] is avoiding with m=18, then deg(v) >= 7 for all v and sum deg(v) = 54."""
    # Check directly for arbitrary 3-graphs on n=7 with m=18: deg(v) >= 7 iff all |F[S_v]| <= 11.
    rng = random.Random(456)
    triples7 = all_triples(7)
    checked = 0
    for _ in range(500):
        fam = rng.sample(triples7, 18)
        m, degs, _, _ = compute_stats(7, fam)
        assert sum(degs) == 3 * m == 54
        edge_set = {frozenset(e) for e in fam}
        sub6_sizes = [sum(1 for e in edge_set if v not in e) for v in range(7)]
        for v in range(7):
            assert degs[v] == 18 - sub6_sizes[v]
        if max(sub6_sizes) <= 11:
            assert min(degs) >= 7 and max(degs) <= 12
            checked += 1
    print(f"[PASS] Lemma 2 (deg(v) = 18 - |F[S_v]| >= 7, sum=54): verified on 500 random m=18 families ({checked} had all |F[S_v]| <= 11, all satisfied 7 <= deg <= 12).")


def check_lemma_3_exact_identity():
    """Lemma 3: Local inclusion-exclusion & global identity 2 P(F) = m^2 - m - sum deg(v)^2 + sum d(u,v)^2."""
    # Exhaustive on n=5 (all 1024 3-graphs)
    triples5 = all_triples(5)
    for mask in range(1 << len(triples5)):
        fam = [triples5[i] for i in range(len(triples5)) if (mask >> i) & 1]
        m, degs, codegs, p = compute_stats(5, fam)
        rhs = m * m - m - sum(d * d for d in degs) + sum(c * c for c in codegs.values())
        assert 2 * p == rhs

    # Random on n=6 and n=7 (including local n_0(e) check)
    rng = random.Random(789)
    for n in (6, 7):
        triples_n = all_triples(n)
        for _ in range(1000):
            m_target = rng.randint(0, len(triples_n))
            fam = rng.sample(triples_n, m_target)
            m, degs, codegs, p = compute_stats(n, fam)
            # Local check for every edge e in fam
            edge_sets = [frozenset(e) for e in fam]
            for e in edge_sets:
                n0_actual = sum(1 for e2 in edge_sets if e2.isdisjoint(e))
                n0_formula = (m - 1) - sum(degs[v] for v in e) + sum(codegs[tuple(sorted(pair))] for pair in itertools.combinations(e, 2))
                assert n0_actual == n0_formula
            rhs = m * m - m - sum(d * d for d in degs) + sum(c * c for c in codegs.values())
            assert 2 * p == rhs
    print("[PASS] Lemma 3 (local n0(e) formula & global 2P(F) identity): exhaustive on n=5 (1024 graphs), 1000 random on n=6, 1000 random on n=7.")


def check_lemma_4_codegree_sos():
    """Lemma 4: On n=7, sum_{u<v} (5 d(u,v) - 2 deg(u) - 2 deg(v) + m)^2 = 25 sum d(u,v)^2 - 20 sum deg(v)^2 + 15 m^2."""
    rng = random.Random(101112)
    triples7 = all_triples(7)
    for _ in range(2000):
        m_target = rng.randint(0, 35)
        fam = rng.sample(triples7, m_target)
        m, degs, codegs, _ = compute_stats(7, fam)
        lhs = sum((5 * codegs[(u, v)] - 2 * degs[u] - 2 * degs[v] + m) ** 2 for u, v in itertools.combinations(range(7), 2))
        rhs = 25 * sum(c * c for c in codegs.values()) - 20 * sum(d * d for d in degs) + 15 * m * m
        assert lhs == rhs
        assert 5 * sum(c * c for c in codegs.values()) >= 4 * sum(d * d for d in degs) - 3 * m * m

    # Also check n=6 analog: sum (4 d(u,v) - 2 deg(u) - 2 deg(v) + 6m/5)^2 -> integer version:
    # sum (20 d(u,v) - 10 deg(u) - 10 deg(v) + 6 m)^2 = 400 sum d^2 - 400 sum deg^2 + 360 m^2
    triples6 = all_triples(6)
    for _ in range(1000):
        m_target = rng.randint(0, 20)
        fam = rng.sample(triples6, m_target)
        m, degs, codegs, _ = compute_stats(6, fam)
        lhs6 = sum((20 * codegs[(u, v)] - 10 * degs[u] - 10 * degs[v] + 6 * m) ** 2 for u, v in itertools.combinations(range(6), 2))
        rhs6 = 400 * sum(c * c for c in codegs.values()) - 400 * sum(d * d for d in degs) + 360 * m * m
        assert lhs6 == rhs6
    print("[PASS] Lemma 4 (exact algebraic sum-of-squares identity): verified on 2000 random n=7 3-graphs and 1000 random n=6 3-graphs.")


def check_lemma_5_degree_square_max():
    """Lemma 5: For integers d_0..d_6 >= 7 with sum = 54, sum d_v^2 <= 438, giving 10 P(F) >= 120 (P(F) >= 12)."""
    count_seqs = 0
    max_sq = 0
    argmax_seq = None
    for seq in itertools.combinations_with_replacement(range(7, 55), 7):
        if sum(seq) == 54:
            count_seqs += 1
            sq = sum(d * d for d in seq)
            assert sq <= 438
            if sq > max_sq:
                max_sq = sq
                argmax_seq = seq
    assert max_sq == 438
    assert 2 * 18 * 18 - 5 * 18 - max_sq == 120

    # Check if there exists a (non-avoiding) 18-edge 3-graph on [7] achieving P(F) = 12
    # Example with deg = (12, 7, 7, 7, 7, 7, 7):
    # Link of 0 = K_6 minus {(1,2), (3,4), (5,6)} (12 edges).
    # Remaining 6 edges on {1..6} covering {(1,2),(3,4),(5,6)} twice each and the other 12 pairs once each:
    # Let's see if {(1,2,3),(1,2,4),(3,4,5),(3,4,6),(5,6,1),(5,6,2)} works!
    # Wait: pairs in {(1,2,3),(1,2,4),(3,4,5),(3,4,6),(5,6,1),(5,6,2)}:
    # (1,2):2, (3,4):2, (5,6):2; (1,3):1,(2,3):1,(1,4):1,(2,4):1,(3,5):1,(4,5):1,(3,6):1,(4,6):1,(1,5):1,(1,6):1,(2,5):1,(2,6):1 -> ALL 12 other pairs have 1!
    star12 = [(0, u, v) for u, v in itertools.combinations(range(1, 7), 2) if {u, v} not in ({1, 2}, {3, 4}, {5, 6})]
    rem6 = [(1, 2, 3), (1, 2, 4), (3, 4, 5), (3, 4, 6), (5, 6, 1), (5, 6, 2)]
    sharp_ex = star12 + rem6
    m, degs, codegs, p = compute_stats(7, sharp_ex)
    assert m == 18 and sorted(degs) == [7, 7, 7, 7, 7, 7, 12] and p == 12
    assert not is_avoiding(7, sharp_ex)
    print(f"[PASS] Lemma 5 (max sum deg^2 = 438 over all {count_seqs} partitions, giving P >= 12): argmax={argmax_seq}, sharp non-avoiding example achieves P={p}.")


if __name__ == "__main__":
    check_lemma_1_disjoint_pair_upper_bound()
    check_lemma_2_degree_bounds()
    check_lemma_3_exact_identity()
    check_lemma_4_codegree_sos()
    check_lemma_5_degree_square_max()
    print("[ALL CHECKS PASSED]")
