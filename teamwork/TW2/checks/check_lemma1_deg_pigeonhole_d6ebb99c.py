"""Numerical sanity check for Lemma 1 (n=7, |F|=17 degree pigeonhole)."""

from itertools import combinations
import random


def main() -> None:
    n = 7
    m = 17
    max_star_deg = 15  # C(6, 2)

    # 1. Exhaustive check over all non-increasing degree sequences in [0..15]^7 summing to 51
    min_max_deg = max_star_deg + 1
    tuples_checked = 0

    def count_tuples(idx: int, remaining: int, upper: int, first_val: int) -> None:
        nonlocal tuples_checked, min_max_deg
        if idx == n - 1:
            if 0 <= remaining <= upper:
                tuples_checked += 1
                min_max_deg = min(min_max_deg, first_val)
            return
        low = max(0, remaining - upper * (n - 1 - idx))
        high = min(upper, remaining)
        for val in range(low, high + 1):
            count_tuples(idx + 1, remaining - val, val, val if idx == 0 else first_val)

    count_tuples(0, 3 * m, max_star_deg, 0)
    assert tuples_checked > 0
    assert min_max_deg >= 8, f"Expected max_deg >= 8, got {min_max_deg}"

    # 2. Check the star + matching family of size 17 on [7]
    all_triples = list(combinations(range(n), 3))
    star_matching = [t for t in all_triples if 0 in t] + [(1, 2, 3), (4, 5, 6)]
    assert len(star_matching) == m
    degs = [sum(1 for t in star_matching if v in t) for v in range(n)]
    assert sum(degs) == 51
    assert max(degs) == 15 >= 8
    assert min(degs) == 6

    # 3. Sample 500 random 17-edge 3-uniform families on [7]
    rng = random.Random(64301)
    observed_min_max = 15
    for _ in range(500):
        fam = rng.sample(all_triples, m)
        d = [sum(1 for t in fam if v in t) for v in range(n)]
        assert sum(d) == 51
        assert max(d) >= 8
        observed_min_max = min(observed_min_max, max(d))

    print(
        f"[OK] Lemma 1 check passed on n=7: "
        f"{tuples_checked} non-increasing degree sequences summing to 51 all have max_deg >= {min_max_deg}; "
        f"star+matching degs={degs}; "
        f"500 random 17-edge families have sum(deg)=51 and min(max_deg)={observed_min_max} >= 8"
    )


if __name__ == "__main__":
    main()
