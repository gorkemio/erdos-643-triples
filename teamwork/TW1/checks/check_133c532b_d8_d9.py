"""Sanity check for d=9 and d=8 in the link-complement / H-bar double counting."""

from itertools import combinations


def check_d_range(d_min=7, d_max=10):
    v = list(range(6))
    all_pairs = list(combinations(v, 2))
    all_triples = list(combinations(v, 3))

    for d in range(d_min, d_max + 1):
        h_size = 18 - d
        m_size = 15 - d
        max_sum = -1
        best_m = None
        for m_edges in combinations(all_pairs, m_size):
            m_set = set(m_edges)
            c_vals = sorted(
                (sum(1 for e in combinations(t, 2) if e in m_set) for t in all_triples),
                reverse=True,
            )
            s = sum(c_vals[:h_size])
            if s > max_sum:
                max_sum = s
                best_m = m_edges
        req = 3 * h_size - 6
        assert max_sum < req, f"d={d}: max_sum={max_sum} >= req={req}"
        assert max_sum <= 3 * m_size + 2, f"d={d}: max_sum={max_sum} > 3*|M|+2={3*m_size+2}"
        print(f"[OK] d={d} (|H|={h_size}, |M|={m_size}): max sum c(T) = {max_sum} < {req} = 3|H|-6, best_M={best_m}")


if __name__ == "__main__":
    check_d_range(7, 10)
