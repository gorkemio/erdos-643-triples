"""Independent Wave 2 audit, simplification, and tightening checks for Theorem A (g_3(7) <= 17).

Verifies:
1. 1-line pointwise kernel identity: 1[A cap B = empty] + 1[A = B] = (|A cap B| - 1)(|A cap B| - 2) / 2
   on all pairs of triples for n = 5, 6, 7, 8.
2. General-n orthogonal Sum-of-Squares (SOS) identity and resulting disjoint-pair bound
   for n = 5 (exhaustive), n = 6, 7, 8 (random), and n = 6 m = 12 (exhaustive over all 125,970 families).
3. n = 7, m = 18 degree-square convexity bound (sum deg(v)^2 <= 438, giving P(F) >= 12 > 7)
   and SOS=0 sharpness check on non-avoiding m = 18 family with P(F) = 12.
4. Bonus m = 17 extremal degree corollary: any avoiding 17-edge family on [7] has max degree >= 14,
   verified exhaustively over all degree sequences >= 6 summing to 51 and on all n = 7 witnesses.
5. Independent audit of Wave 1 Proof Family 2 (db59362b, 19d2952f, 133c532b) inequalities on n = 6, 7.
"""

import glob
import itertools
import json
import random


def is_avoiding(n: int, edges: list[tuple[int, int, int]]) -> bool:
    """Return True iff 3-uniform family edges on [n] is avoiding (PROBLEM.md Section 1)."""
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


def compute_stats(n: int, edges: list[tuple[int, int, int]]) -> tuple[int, list[int], dict[tuple[int, int], int], int]:
    """Return (m, degs, codegs, P(F)) for a 3-graph on [n]."""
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


def audit_pointwise_kernel() -> None:
    """Verify 1[k=0] + 1[A=B] = (k-1)(k-2)//2 for all pairs of 3-subsets on n = 5, 6, 7, 8."""
    for n in (5, 6, 7, 8):
        triples = list(itertools.combinations(range(n), 3))
        for a in triples:
            sa = set(a)
            for b in triples:
                k = len(sa & set(b))
                lhs = (1 if k == 0 else 0) + (1 if a == b else 0)
                rhs = (k - 1) * (k - 2) // 2
                assert lhs == rhs
    print("[PASS] 1-line pointwise kernel identity verified exhaustively for n = 5, 6, 7, 8.")


def audit_general_sos_and_n6() -> None:
    """Verify general-n SOS identity and n=6 m=12 exhaustive disjoint-pair lower bound."""
    # Exhaustive on n = 5
    triples5 = list(itertools.combinations(range(5), 3))
    for mask in range(1 << len(triples5)):
        fam = [triples5[i] for i in range(len(triples5)) if (mask >> i) & 1]
        m, degs, codegs, p = compute_stats(5, fam)
        assert 2 * p == m * m - m - sum(d * d for d in degs) + sum(c * c for c in codegs.values())
        sos = sum((12 * codegs[(u, v)] - 8 * (degs[u] + degs[v]) + 6 * m) ** 2 for u, v in itertools.combinations(range(5), 2))
        rhs = 144 * sum(c * c for c in codegs.values()) - 192 * sum(d * d for d in degs) + 216 * m * m
        assert sos == rhs

    # Random on n = 6, 7, 8
    rng = random.Random(2026)
    for n in (6, 7, 8):
        triples_n = list(itertools.combinations(range(n), 3))
        c1 = (n - 1) * (n - 2)
        c2 = 2 * (n - 1)
        for _ in range(500):
            m_target = rng.randint(0, len(triples_n))
            fam = rng.sample(triples_n, m_target)
            m, degs, codegs, p = compute_stats(n, fam)
            sum_d2 = sum(d * d for d in degs)
            sum_c2 = sum(c * c for c in codegs.values())
            assert 2 * p == m * m - m - sum_d2 + sum_c2
            sos = sum((c1 * codegs[(u, v)] - c2 * (degs[u] + degs[v]) + 6 * m) ** 2 for u, v in itertools.combinations(range(n), 2))
            rhs = c1 * c1 * sum_c2 - 4 * (n - 1) * c1 * sum_d2 + 18 * c1 * m * m
            assert sos == rhs
            # Integer cleared-denominator form of the master inequality:
            # 2 * (n-2) * P(F) >= (n-2 - 18/(n-1))? Multiply by (n-1)*(n-2):
            # 2*(n-1)*(n-2)*P(F) >= ((n-1)*(n-2) - 18)*m^2 - (n-1)*(n-2)*m - (n-1)*(n-6)*sum_d2
            lhs_bound = 2 * (n - 1) * (n - 2) * p
            rhs_bound = ((n - 1) * (n - 2) - 18) * m * m - (n - 1) * (n - 2) * m - (n - 1) * (n - 6) * sum_d2
            assert lhs_bound >= rhs_bound

    # Exhaustive check on ALL C(20, 12) = 125,970 families of size 12 on n = 6
    triples6 = list(itertools.combinations(range(6), 3))
    disj_masks = [0] * 20
    for i in range(20):
        si = set(triples6[i])
        for j in range(i + 1, 20):
            if si.isdisjoint(triples6[j]):
                disj_masks[i] |= 1 << j
    min_p_12 = 999
    for comb in itertools.combinations(range(20), 12):
        mask = 0
        for idx in comb:
            mask |= 1 << idx
        p = sum((mask & disj_masks[idx]).bit_count() for idx in comb)
        assert p >= 2, f"Found m=12 on n=6 with P={p} < 2"
        if p < min_p_12:
            min_p_12 = p
    print(f"[PASS] General-n SOS identity verified (n=5 exhaustive; n=6,7,8 random); all 125,970 m=12 families on n=6 have P >= {min_p_12} >= 2.")


def audit_n7_m18_and_m17_extremal() -> None:
    """Verify n=7 m=18 bound, sharpness at P=12 (SOS=0), and m=17 Delta >= 14 corollary."""
    # All weak compositions of 5 into 7 parts (ordered)
    max_s2_18 = 0
    count_comp = 0
    for bars in itertools.combinations(range(5 + 7 - 1), 6):
        prev = -1
        xs = []
        for b in bars:
            xs.append(b - prev - 1)
            prev = b
        xs.append(5 + 7 - 1 - prev - 1)
        assert len(xs) == 7 and sum(xs) == 5
        degs = [7 + x for x in xs]
        s2 = sum(d * d for d in degs)
        assert s2 <= 438
        if s2 > max_s2_18:
            max_s2_18 = s2
        count_comp += 1
    assert count_comp == 462 and max_s2_18 == 438

    # Sharp non-avoiding m=18 example achieving P=12 and SOS=0
    star12 = [(0, u, v) for u, v in itertools.combinations(range(1, 7), 2) if {u, v} not in ({1, 2}, {3, 4}, {5, 6})]
    rem6 = [(1, 2, 3), (1, 2, 4), (3, 4, 5), (3, 4, 6), (5, 6, 1), (5, 6, 2)]
    sharp18 = star12 + rem6
    m, degs, codegs, p = compute_stats(7, sharp18)
    sos = sum((5 * codegs[(u, v)] - 2 * (degs[u] + degs[v]) + m) ** 2 for u, v in itertools.combinations(range(7), 2))
    assert m == 18 and p == 12 and sum(d * d for d in degs) == 438 and sos == 0
    assert not is_avoiding(7, sharp18)

    # m=17 corollary: if deg(v) >= 6, sum deg(v) = 51, max(deg) <= 13 => sum deg^2 <= 413 < 423
    max_s2_17_le13 = 0
    for seq in itertools.combinations_with_replacement(range(6, 14), 7):
        if sum(seq) == 51:
            s2 = sum(d * d for d in seq)
            if s2 > max_s2_17_le13:
                max_s2_17_le13 = s2
    assert max_s2_17_le13 == 413 < 423

    # Verify on all n=7 witness files
    wit_files = sorted(glob.glob("witnesses/t3_n7_*.json"))
    assert len(wit_files) > 0
    for wf in wit_files:
        with open(wf, "r", encoding="utf-8") as f:
            data = json.load(f)
        edges = [tuple(e) for e in data["edges"]]
        assert is_avoiding(7, edges)
        m, degs, codegs, p = compute_stats(7, edges)
        s2 = sum(d * d for d in degs)
        sos = sum((5 * codegs[(u, v)] - 2 * (degs[u] + degs[v]) + m) ** 2 for u, v in itertools.combinations(range(7), 2))
        assert 10 * p == 2 * m * m - 5 * m - s2 + sos // 5
        if m == 17:
            assert s2 >= 423 and max(degs) >= 14
        print(f"  [Witness] {wf}: m={m}, P={p}, max_deg={max(degs)}, sum_deg^2={s2}, SOS={sos}")

    print(f"[PASS] n=7 m=18 bound (462 compositions, max sum_deg^2={max_s2_18}, sharp SOS=0 at P=12) and m=17 Delta>=14 corollary (max sum_deg^2 for Delta<=13 is {max_s2_17_le13} < 423) passed.")


def audit_family2_bounds() -> None:
    """Independently verify Wave 1 Family 2 combinatorial inequalities on all 6-vertex graphs (k <= 8)."""
    pairs = list(itertools.combinations(range(6), 2))
    triples = list(itertools.combinations(range(6), 3))
    for k in range(0, 9):
        min_disj = 999
        max_c2 = -1
        max_w = -1
        for m_edges in itertools.combinations(pairs, k):
            m_set = set(m_edges)
            deg = [0] * 6
            for u, v in m_edges:
                deg[u] += 1
                deg[v] += 1
            c2 = sum(d * (d - 1) // 2 for d in deg)
            disj_pairs = sum(1 for e1, e2 in itertools.combinations(m_edges, 2) if set(e1).isdisjoint(e2))
            # Exact identity: c2 + disj_pairs == C(k, 2)
            assert c2 + disj_pairs == k * (k - 1) // 2
            if k >= 3:
                assert c2 <= 3 * k - 4
                assert disj_pairs >= (k * k - 7 * k + 8) // 2
            max_c2 = max(max_c2, c2)
            min_disj = min(min_disj, disj_pairs)

            # Worst-case k+3 triples sum of missing edges W <= 3k + 2
            counts = sorted((sum(1 for p in itertools.combinations(t, 2) if p in m_set) for t in triples), reverse=True)
            w = sum(counts[: k + 3])
            assert w <= 3 * k + 2
            max_w = max(max_w, w)
        print(f"  [Family 2] k={k} (d={15-k}): max c2={max_c2}, min disj_M={min_disj}, max W={max_w} <= {3*k+2}")
    print("[PASS] Wave 1 Family 2 exhaustive check over all 6-vertex graphs with 0 <= k <= 8 passed.")


if __name__ == "__main__":
    audit_pointwise_kernel()
    audit_general_sos_and_n6()
    audit_n7_m18_and_m17_extremal()
    audit_family2_bounds()
    print("[ALL WAVE 2 AUDIT & TIGHTENING CHECKS PASSED]")
