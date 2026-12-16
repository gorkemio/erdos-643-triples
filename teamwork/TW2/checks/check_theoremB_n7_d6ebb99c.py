"""Numerical sanity check for Theorem B completion on n=7 (full star + Lemma 6)."""

from itertools import combinations


def is_avoiding(n: int, family: set[tuple[int, int, int]]) -> bool:
    """Check avoidingness directly via PROBLEM.md Section 1 local 6-subset rule."""
    for s in combinations(range(n), 6):
        s_set = set(s)
        full_pairs = 0
        first = s[0]
        rest = s[1:]
        for pair_rest in combinations(rest, 2):
            a = tuple(sorted((first, pair_rest[0], pair_rest[1])))
            b = tuple(sorted(s_set - set(a)))
            if a in family and b in family:
                full_pairs += 1
                if full_pairs > 1:
                    return False
    return True


def main() -> None:
    n = 7
    all_triples = list(combinations(range(n), 3))
    star_0 = {t for t in all_triples if 0 in t}
    non_star_0 = [t for t in all_triples if 0 not in t]
    assert len(star_0) == 15
    assert len(non_star_0) == 20

    disjoint_avoiding = 0
    intersecting_nonavoiding = 0
    total_pairs = 0

    for t1, t2 in combinations(non_star_0, 2):
        total_pairs += 1
        fam = star_0 | {t1, t2}
        assert len(fam) == 17
        ok = is_avoiding(n, fam)
        disjoint = set(t1).isdisjoint(set(t2))
        if disjoint:
            assert ok, f"Disjoint pair {t1}, {t2} with full star should be avoiding"
            disjoint_avoiding += 1
            degs = sorted(sum(1 for t in fam if v in t) for v in range(n))
            assert degs == [6, 6, 6, 6, 6, 6, 15]
        else:
            assert not ok, f"Intersecting pair {t1}, {t2} with full star should NOT be avoiding"
            intersecting_nonavoiding += 1

    assert total_pairs == 190
    assert disjoint_avoiding == 10
    assert intersecting_nonavoiding == 180

    # Also verify no 3 pairwise disjoint triples exist in [7]\{0}, confirming |F| <= 17 when deg(v)=15
    max_matching_in_6 = max(
        len(sub)
        for k in range(1, 4)
        for sub in combinations(non_star_0, k)
        if all(set(sub[i]).isdisjoint(set(sub[j])) for i in range(len(sub)) for j in range(i + 1, len(sub)))
    )
    assert max_matching_in_6 == 2

    print(
        f"[OK] Theorem B completion check passed on n=7: "
        f"checked all {total_pairs} pairs of non-star triples with full star at v=0; "
        f"disjoint & avoiding={disjoint_avoiding}, intersecting & non-avoiding={intersecting_nonavoiding} (0 intersecting & avoiding); "
        f"max pairwise disjoint triples in [7]\\{{0}}={max_matching_in_6}; all 10 avoiding families have sorted degrees [6,6,6,6,6,6,15]"
    )


if __name__ == "__main__":
    main()
