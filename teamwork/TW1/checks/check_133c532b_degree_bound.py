"""Sanity check for the degree upper bound lemma on n=7 (max degree <= 9 when |F|=18)."""

from itertools import combinations


def is_avoiding(n, edges):
    """Return True iff 3-uniform family edges on [n] is avoiding."""
    edge_set = set(edges)
    for s in combinations(range(n), 6):
        s_set = set(s)
        pair_count = 0
        # Iterate over 10 complementary partitions of 6-set s by fixing smallest element in A.
        a0 = s[0]
        rest = s[1:]
        for p in combinations(rest, 2):
            a = tuple(sorted((a0,) + p))
            b = tuple(sorted(s_set - set(a)))
            if a in edge_set and b in edge_set:
                pair_count += 1
                if pair_count > 1:
                    return False
    return True


def count_disjoint_pairs_in_6set(s, edge_set):
    """Count complementary pairs {A, B} in 6-set s with both A, B in edge_set."""
    s_set = set(s)
    a0 = s[0]
    rest = s[1:]
    cnt = 0
    for p in combinations(rest, 2):
        a = tuple(sorted((a0,) + p))
        b = tuple(sorted(s_set - set(a)))
        if a in edge_set and b in edge_set:
            cnt += 1
    return cnt


def test_identity_on_witnesses():
    """Verify the exact counting identity on n=7 avoiding families (up to 17 edges)."""
    # Star + matching on n=7 (17 edges)
    star_matching = [tuple(sorted((0, a, b))) for a, b in combinations(range(1, 7), 2)]
    star_matching += [(1, 2, 3), (4, 5, 6)]
    assert len(star_matching) == 17
    assert is_avoiding(7, star_matching)

    edge_set = set(star_matching)
    p = {v: count_disjoint_pairs_in_6set([x for x in range(7) if x != v], edge_set) for v in range(7)}

    for u in range(7):
        v_set = [x for x in range(7) if x != u]
        h_edges = [e for e in star_matching if u not in e]
        link_u = {tuple(sorted(x for x in e if x != u)) for e in star_matching if u in e}
        m_edges = [e for e in combinations(v_set, 2) if e not in link_u]
        h_bar = [tuple(sorted(set(v_set) - set(t))) for t in h_edges]

        lhs = sum(sum(1 for t in h_bar if set(e).issubset(t)) for e in m_edges)
        rhs = 3 * len(h_edges) - sum(p[v] for v in v_set)
        assert lhs == rhs, f"Mismatch at u={u}: {lhs} != {rhs}"

        # Also check upper bound: |H| + intersecting pairs in M
        inter_pairs = sum(1 for e1, e2 in combinations(m_edges, 2) if set(e1) & set(e2))
        assert lhs <= len(h_edges) + inter_pairs
    print("[OK] Identity and upper bound verified on n=7 star+matching (17 edges).")


def test_no_degree_ge_10_for_18_edges():
    """Exhaustively check on 6-vertex (H, M) that for |F|=18, deg(u) >= 10 is impossible."""
    v = list(range(6))
    all_pairs = list(combinations(v, 2))
    all_triples = list(combinations(v, 3))

    for d in range(10, 16):
        h_size = 18 - d
        m_size = 15 - d
        # By our lemma: 3*h_size - 6 <= sum_{T in H_bar} c(T) <= h_size + i(M) - num_triangles_in_M
        max_possible_sum = -1
        for m_edges in combinations(all_pairs, m_size):
            m_set = set(m_edges)
            # For fixed M, the maximum sum over ANY h_size triples T is sum of top h_size values of c(T)
            c_vals = sorted(
                (sum(1 for e in combinations(t, 2) if e in m_set) for t in all_triples),
                reverse=True,
            )
            best_for_m = sum(c_vals[:h_size])
            if best_for_m > max_possible_sum:
                max_possible_sum = best_for_m
        req = 3 * h_size - 6
        assert max_possible_sum < req, f"d={d}: max_possible_sum={max_possible_sum} >= req={req}"
        print(f"[OK] d={d}: max sum_{'{T}'} c(T) = {max_possible_sum} < {req} = 3|H|-6")


if __name__ == "__main__":
    test_identity_on_witnesses()
    test_no_degree_ge_10_for_18_edges()
