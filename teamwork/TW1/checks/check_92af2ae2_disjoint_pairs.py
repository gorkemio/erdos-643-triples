"""Sanity check for the disjoint-pair lower/upper bound proof of g_3(7) <= 17."""
import itertools
import random


def stats_3graph(n, edges):
    """Compute P(F), degrees, and codegrees for a 3-graph on [n]."""
    edge_list = [frozenset(e) for e in edges]
    m = len(edge_list)
    # Count disjoint pairs P(F)
    p_count = 0
    for i in range(m):
        for j in range(i + 1, m):
            if edge_list[i].isdisjoint(edge_list[j]):
                p_count += 1
    degs = [0] * n
    codegs = {}
    for u, v in itertools.combinations(range(n), 2):
        codegs[(u, v)] = 0
    for e in edge_list:
        vs = sorted(e)
        for v in vs:
            degs[v] += 1
        for u, v in itertools.combinations(vs, 2):
            codegs[(u, v)] += 1
    return p_count, degs, codegs


def is_avoiding(n, edges):
    """Check avoiding property directly via 6-subsets."""
    edge_set = {frozenset(e) for e in edges}
    for s in itertools.combinations(range(n), 6):
        s_set = frozenset(s)
        disjoint_pairs = 0
        sub_edges = [e for e in edge_set if e.issubset(s_set)]
        for i in range(len(sub_edges)):
            for j in range(i + 1, len(sub_edges)):
                if sub_edges[i].isdisjoint(sub_edges[j]):
                    disjoint_pairs += 1
                    if disjoint_pairs > 1:
                        return False
    return True


def check_identity_and_inequality():
    triples7 = list(itertools.combinations(range(7), 3))
    rng = random.Random(42)

    # 1. Check exact identity and orthogonal inequality on 2000 random 3-graphs on n=7
    min_p_18_deg7 = None
    tested_18_deg7 = 0
    for trial in range(2000):
        m = rng.choice([10, 15, 17, 18, 19, 25])
        edges = rng.sample(triples7, m)
        p, degs, codegs = stats_3graph(7, edges)

        sum_deg2 = sum(d * d for d in degs)
        sum_codeg2 = sum(c * c for c in codegs.values())
        lhs = 2 * p
        rhs = m * m - m - sum_deg2 + sum_codeg2
        assert lhs == rhs, f"Identity failed: {lhs} != {rhs}"

        w_total = 6 * m
        rhs_orth = (4 / 5) * sum_deg2 - (w_total * w_total) / 60.0
        assert sum_codeg2 + 1e-9 >= rhs_orth, f"Orthogonal bound failed: {sum_codeg2} < {rhs_orth}"

        if m == 18 and min(degs) >= 7:
            tested_18_deg7 += 1
            if min_p_18_deg7 is None or p < min_p_18_deg7:
                min_p_18_deg7 = p
            assert p >= 12, f"Found m=18, deg>=7 with P={p} < 12!"

    print(f"[OK] Identity & orthogonal codegree bound passed on 2000 random n=7 3-graphs.")
    print(f"     Random m=18, min_deg>=7 samples tested: {tested_18_deg7}, min P observed: {min_p_18_deg7}")

    # 2. Exhaustively check max sum(deg^2) for d_i >= 7, sum(d_i) = 54
    max_sum_deg2 = 0
    max_seq = None
    for seq in itertools.combinations_with_replacement(range(7, 16), 7):
        if sum(seq) == 54:
            s2 = sum(d * d for d in seq)
            if s2 > max_sum_deg2:
                max_sum_deg2 = s2
                max_seq = seq
    assert max_sum_deg2 == 438, f"Expected 438, got {max_sum_deg2}"
    bound_2p = 18 * 18 - 18 - (6 * 18) ** 2 / 60.0 - max_sum_deg2 / 5.0
    assert abs(bound_2p - 24.0) < 1e-9, f"Expected 24.0, got {bound_2p}"
    print(f"[OK] Exhaustive check on degree sequences (d_v >= 7, sum = 54): max sum(d_v^2) = {max_sum_deg2} at {max_seq}, giving 2P >= {bound_2p:.1f} (P >= 12).")

    # 3. Check Star+Matching on n=7 (m=17)
    sm7 = [(0, i, j) for i, j in itertools.combinations(range(1, 7), 2)] + [(1, 2, 3), (4, 5, 6)]
    assert is_avoiding(7, sm7)
    p_sm, degs_sm, codegs_sm = stats_3graph(7, sm7)
    assert p_sm == 7
    print(f"[OK] Star+Matching on n=7: m={len(sm7)}, avoiding=True, P={p_sm}, degs={degs_sm}")

    # 4. Check random avoiding families on n=7 have P <= 7
    max_p_avoiding = 0
    for _ in range(500):
        shuffled = triples7[:]
        rng.shuffle(shuffled)
        fam = []
        for e in shuffled:
            if is_avoiding(7, fam + [e]):
                fam.append(e)
        p_fam, _, _ = stats_3graph(7, fam)
        assert p_fam <= 7, f"Avoiding family had P={p_fam} > 7!"
        max_p_avoiding = max(max_p_avoiding, p_fam)
    print(f"[OK] 500 maximal greedy avoiding families on n=7 all satisfy P <= 7 (max observed: {max_p_avoiding}).")

    # 5. Check n=6 identity (with factor 4 instead of 5, W^2/40 instead of W^2/60) on all 5120 m=11 avoiding families
    triples6 = list(itertools.combinations(range(6), 3))
    comp_pairs6 = []
    seen = set()
    for t in triples6:
        c = tuple(x for x in range(6) if x not in t)
        if t not in seen:
            seen.add(t)
            seen.add(c)
            comp_pairs6.append((t, c))
    for double_idx in range(10):
        other = [comp_pairs6[i] for i in range(10) if i != double_idx]
        for mask in range(1 << 9):
            fam = list(comp_pairs6[double_idx])
            for bit, (a, b) in enumerate(other):
                fam.append(a if (mask >> bit) & 1 else b)
            p6, degs6, codegs6 = stats_3graph(6, fam)
            assert p6 == 1
            s_d2 = sum(d * d for d in degs6)
            s_c2 = sum(c * c for c in codegs6.values())
            assert 2 * p6 == 11 * 11 - 11 - s_d2 + s_c2
            w6 = 6 * 11
            assert s_c2 + 1e-9 >= (4 / 4) * s_d2 - (w6 * w6) / 40.0
    print(f"[OK] n=6 exhaustive check on all 5120 avoiding m=11 families passed.")


if __name__ == "__main__":
    check_identity_and_inequality()
