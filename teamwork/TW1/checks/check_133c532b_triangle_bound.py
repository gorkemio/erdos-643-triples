"""Sanity check for the triangle/P3 bounds on 6-vertex graphs M with m <= 7 edges."""

from itertools import combinations


def graph_stats(m_edges):
    """Return (a0, a1, a2, a3) where a_i = #{T in C([6],3) : |E(M[T])| = 3 - i},
    wait: let's define g(T) = 3 - |E(M[T])| = |E(G[T])| where G = complement(M).
    Then a_i = #{T : g(T) = i}.
    """
    m_set = set(m_edges)
    counts = [0, 0, 0, 0]
    g_vals = []
    for t in combinations(range(6), 3):
        c_m = sum(1 for e in combinations(t, 2) if e in m_set)
        g = 3 - c_m
        counts[g] += 1
        g_vals.append(g)
    g_vals.sort()
    return counts, g_vals


def has_k4(m_edges):
    m_set = set(m_edges)
    for quad in combinations(range(6), 4):
        if all(e in m_set for e in combinations(quad, 2)):
            return True
    return False


def main():
    all_pairs = list(combinations(range(6), 2))
    for m in range(8):
        h = m + 3
        min_g_sum = 999
        max_a0 = -1
        max_a0_no_k4 = -1
        for m_edges in combinations(all_pairs, m):
            counts, g_vals = graph_stats(m_edges)
            a0, a1, a2, a3 = counts
            g_sum = sum(g_vals[:h])
            if g_sum < min_g_sum:
                min_g_sum = g_sum
            if a0 > max_a0:
                max_a0 = a0
            k4 = has_k4(m_edges)
            if not k4 and a0 > max_a0_no_k4:
                max_a0_no_k4 = a0

            # Verify our analytical case bounds!
            if m <= 3:
                if a0 == 1:
                    assert a1 == 0
                assert g_sum >= 8
            else:
                if a0 <= m - 4:
                    assert h - a0 >= 7
                else:
                    # Must have 2*h - 2*a0 - a1 >= 7
                    if m == 4:
                        assert a0 == 1 and a1 <= 2
                    elif m == 5:
                        assert a0 == 2 and a1 == 2
                    elif m == 6:
                        assert k4 and a0 == 4 and a1 == 0
                    elif m == 7:
                        assert k4 and a0 == 4 and a1 <= 3
                    assert 2 * h - 2 * a0 - a1 >= 9, f"m={m}, a0={a0}, a1={a1}"

            assert g_sum >= 8, f"m={m}, g_sum={g_sum}, m_edges={m_edges}"

        print(
            f"[OK] m={m} (d={15-m}, h={h}): min sum g(T) = {min_g_sum} >= 8 > 6, "
            f"max_t(M)={max_a0}, max_t_K4free={max_a0_no_k4}"
        )


if __name__ == "__main__":
    main()
