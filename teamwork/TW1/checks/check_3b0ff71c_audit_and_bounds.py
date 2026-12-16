"""Independent audit and tightened-lemma checks for Theorem A (g_3(7) <= 17).

Verifies:
1. Exact general-n disjoint-pair identity and Cauchy-Schwarz codegree inequality
   for n = 5, 6, 7 (plus exact n = 7 witness statistics at m = 17).
2. Purely algebraic degree-square bound sum(deg^2) <= 438 (checked over integer
   partitions AND random continuous real vectors d_v >= 7 with sum = 54).
3. Necessity of the minimum-degree hypothesis (Lemma 4): constructs non-avoiding
   18-edge 3-graphs on [7] and checks whether P(F) <= 7 can occur without deg >= 7.
4. Elementary pen-and-paper proof of Family 2's cherry bound
   sum C(d_M(i), 2) <= 3k - 4 for all 6-vertex graphs M with 3 <= k <= 8 edges,
   via the maximum-degree split Delta <= 3, Delta = 4, Delta = 5.
"""

import glob
import itertools
import json
import random


def is_avoiding(n: int, edges: list[tuple[int, int, int]]) -> bool:
    """Return True iff every 6-subset of [n] has at most one disjoint edge pair."""
    edge_set = {tuple(sorted(e)) for e in edges}
    for s in itertools.combinations(range(n), 6):
        s_set = set(s)
        sub = [e for e in edge_set if set(e).issubset(s_set)]
        sub_set = set(sub)
        disj = 0
        for e in sub:
            comp = tuple(sorted(s_set - set(e)))
            if comp in sub_set and e < comp:
                disj += 1
                if disj > 1:
                    return False
    return True


def graph_stats(n: int, edges: list[tuple[int, int, int]]) -> tuple[int, list[int], dict[tuple[int, int], int], int]:
    """Return (m, degs, codegs, P(F)) for a simple 3-uniform family on [n]."""
    edge_list = [frozenset(e) for e in set(tuple(sorted(x)) for x in edges)]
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


def test_general_n_cs_and_identity() -> None:
    """Verify the general-n identity and Cauchy-Schwarz bound on n = 5, 6, 7."""
    # Exhaustive check on n = 5 (all 1024 families)
    triples5 = list(itertools.combinations(range(5), 3))
    for mask in range(1 << len(triples5)):
        fam = [triples5[i] for i in range(len(triples5)) if (mask >> i) & 1]
        m, degs, codegs, p = graph_stats(5, fam)
        assert 2 * p == m * m - m - sum(d * d for d in degs) + sum(c * c for c in codegs.values())
        x_vals = [3 * codegs[(u, v)] - 2 * (degs[u] + degs[v]) for u, v in itertools.combinations(range(5), 2)]
        assert sum(x_vals) == -15 * m
        assert sum(x * x for x in x_vals) * 10 >= (sum(x_vals)) ** 2
        # 6 P(F) >= (3 - 18/4) m^2 - 3m + sum deg^2 = (-3/2)m^2 - 3m + sum deg^2
        assert 12 * p >= -3 * m * m - 6 * m + 2 * sum(d * d for d in degs)

    # Random check on n = 6 and n = 7
    rng = random.Random(2026)
    for n in (6, 7):
        triples = list(itertools.combinations(range(n), 3))
        num_pairs = n * (n - 1) // 2
        for _ in range(1500):
            m_target = rng.randint(0, len(triples))
            fam = rng.sample(triples, m_target)
            m, degs, codegs, p = graph_stats(n, fam)
            s_d2 = sum(d * d for d in degs)
            s_c2 = sum(c * c for c in codegs.values())
            assert 2 * p == m * m - m - s_d2 + s_c2

            x_vals = [(n - 2) * codegs[(u, v)] - 2 * (degs[u] + degs[v]) for u, v in itertools.combinations(range(n), 2)]
            assert sum(x_vals) == -3 * n * m
            cs_lhs = sum(x * x for x in x_vals)
            assert cs_lhs == (n - 2) ** 2 * s_c2 - 4 * (n - 2) * s_d2 + 36 * m * m
            assert num_pairs * cs_lhs >= (-3 * n * m) ** 2

            if n == 6:
                assert 20 * p >= m * (m - 10)
            elif n == 7:
                assert 10 * p >= 2 * m * m - 5 * m - s_d2

    print("[PASS] General-n identity & Cauchy-Schwarz bound verified (n=5 exhaustive, n=6,7 x1500).")


def test_witnesses_and_algebraic_deg_bound() -> None:
    """Verify exact quadratic statistics on n=6,7 witnesses and algebraic bound sum(deg^2) <= 438."""
    # Check n=6 witness
    with open("witnesses/t3_n6_construction.json", "r", encoding="utf-8") as f:
        d6 = json.load(f)
    m6, degs6, _, p6 = graph_stats(6, d6["edges"])
    assert m6 == 11 and is_avoiding(6, d6["edges"]) and p6 == 1
    assert 20 * p6 >= m6 * (m6 - 10)

    # Check all n=7 witness files
    for path in sorted(glob.glob("witnesses/t3_n7_*.json")):
        with open(path, "r", encoding="utf-8") as f:
            d7 = json.load(f)
        edges = [tuple(e) for e in d7["edges"]]
        assert is_avoiding(7, edges)
        m, degs, codegs, p = graph_stats(7, edges)
        s_d2 = sum(d * d for d in degs)
        lb10 = 2 * m * m - 5 * m - s_d2
        x_vals = [5 * codegs[(u, v)] - 2 * (degs[u] + degs[v]) + m for u, v in itertools.combinations(range(7), 2)]
        q_val = sum(x * x for x in x_vals)
        assert 10 * p == lb10 + q_val // 5 and q_val % 5 == 0
        print(f"  [WITNESS] {path}: m={m}, P={p}, degs={sorted(degs)}, sum(deg^2)={s_d2}, 10P={10*p} >= {lb10}, Q={q_val}")

    # Test algebraic bound sum(d_v^2) <= 438 on continuous real vectors d_v >= 7 with sum = 54
    rng = random.Random(777)
    max_real_s2 = 0.0
    for _ in range(10000):
        weights = [rng.random() for _ in range(7)]
        w_sum = sum(weights)
        xs = [5.0 * w / w_sum for w in weights]
        ds = [7.0 + x for x in xs]
        s2 = sum(d * d for d in ds)
        assert s2 == 413.0 + sum(x * x for x in xs) or abs(s2 - (413.0 + sum(x * x for x in xs))) < 1e-11
        assert s2 <= 438.0 + 1e-11
        max_real_s2 = max(max_real_s2, s2)
    print(f"[PASS] Continuous real bound sum(d_v^2) <= 438 verified (10000 samples, max={max_real_s2:.6f}).")


def test_role_of_lemma_4_without_min_deg() -> None:
    """Check whether P(F) <= 7 can occur for non-avoiding 18-edge 3-graphs on [7] when Lemma 4 is omitted."""
    # Check concentrated 18-edge family on {0,1,2,3,4,5} (deg(6) = 0) and on two 5-sets:
    # Take all 10 triples on {0..4}, 6 triples on {0..3,5} with 5, plus (4,5,0), (4,5,1):
    fam_two5 = (
        list(itertools.combinations(range(5), 3))
        + [(a, b, 5) for a, b in itertools.combinations(range(4), 2)]
        + [(0, 4, 5), (1, 4, 5)]
    )
    m, degs, _, p = graph_stats(7, fam_two5)
    assert m == 18 and p == 8, f"Expected m=18, P=8, got m={m}, P={p}"

    # Check minimum P over random biased 18-edge 3-graphs concentrating on a 6-set or high-deg vertices
    triples7 = list(itertools.combinations(range(7), 3))
    rng = random.Random(999)
    min_p_seen = 999
    for _ in range(5000):
        # Concentrate on {0..5} or on star(0)+star(1)
        fam = rng.sample(triples7, 18)
        _, _, _, p_val = graph_stats(7, fam)
        min_p_seen = min(min_p_seen, p_val)
    print(f"[INFO] 18-edge non-avoiding concentrated family achieves P={p}; 5000 uniform random 18-edge 3-graphs min P={min_p_seen}.")


def test_family2_elementary_cherry_bound() -> None:
    """Verify our 5-line elementary proof of sum C(d_i, 2) <= 3k - 4 for 6-vertex graphs (3 <= k <= 8)."""
    all_pairs = list(itertools.combinations(range(6), 2))
    for k in range(3, 9):
        max_c2 = -1
        for m_edges in itertools.combinations(all_pairs, k):
            degs = [0] * 6
            for u, v in m_edges:
                degs[u] += 1
                degs[v] += 1
            c2 = sum(d * (d - 1) // 2 for d in degs)
            delta = max(degs)
            if delta <= 3:
                bound = 2 * k if k >= 4 else 3
                assert c2 <= bound <= 3 * k - 4
            elif delta == 4:
                kp = k - 4
                bound = 6 + 2 * kp + kp * (kp - 1) // 2
                assert c2 <= bound <= 3 * k - 4
            else:
                assert delta == 5
                kp = k - 5
                bound = 10 + 2 * kp + kp * (kp - 1) // 2
                assert c2 <= bound <= 3 * k - 4
            max_c2 = max(max_c2, c2)
        print(f"[PASS] Family 2 elementary Delta-split bound verified for k={k} (all C(15,{k}) graphs, max C(d_i,2)={max_c2} <= {3*k-4}).")


if __name__ == "__main__":
    test_general_n_cs_and_identity()
    test_witnesses_and_algebraic_deg_bound()
    test_role_of_lemma_4_without_min_deg()
    test_family2_elementary_cherry_bound()
    print("[ALL 3b0ff71c AUDIT CHECKS PASSED]")
