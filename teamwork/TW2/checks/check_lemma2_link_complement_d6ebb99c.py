"""Numerical sanity check for Lemma 2 (link-complement conflict & local degree bounds on n=7)."""

from itertools import combinations
import random


def is_avoiding(n: int, family: set[tuple[int, int, int]]) -> bool:
    """Check avoidingness directly via PROBLEM.md Section 1 local 6-subset rule."""
    for s in combinations(range(n), 6):
        s_set = set(s)
        full_pairs = 0
        # 10 complementary partitions of a 6-set: fix the smallest element s[0] in A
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


def verify_lemma2_at_vertex(n: int, family: set[tuple[int, int, int]], v: int) -> int:
    """Verify (2a), (2b), (2c) of Lemma 2 at vertex v (when |family| == 17). Returns active edges."""
    assert len(family) == 17
    sv = [x for x in range(n) if x != v]
    sv_set = set(sv)
    link_v = {tuple(sorted(x for x in t if x != v)) for t in family if v in t}
    all_pairs_sv = {tuple(sorted(p)) for p in combinations(sv, 2)}
    m_v = all_pairs_sv - link_v
    k = 15 - len(link_v)
    assert len(m_v) == k

    h_v = [t for t in family if v not in t]
    h_vc = [tuple(sorted(sv_set - set(t))) for t in h_v]
    assert len(h_vc) == k + 2

    # (2a): c(w) <= 1 for every w in S_v
    c_map = {}
    for w in sv:
        cnt = 0
        for b in h_vc:
            if w in b:
                opp = tuple(sorted(x for x in b if x != w))
                if opp not in m_v:
                    cnt += 1
        assert cnt <= 1, f"c({w}) = {cnt} > 1"
        c_map[w] = cnt

    # (2b): sum_{B in H_v^c} (3 - e_M(B)) = sum_{w} c(w) <= 6, and sum_{e in M_v} deg_{H_v^c}(e) >= 3k
    lhs = 0
    for b in h_vc:
        e_b = sum(1 for p in combinations(b, 2) if p in m_v)
        lhs += 3 - e_b
    assert lhs == sum(c_map.values()) <= 6

    deg_h = {}
    for e in m_v:
        deg_h[e] = sum(1 for b in h_vc if set(e).issubset(b))
    assert sum(deg_h.values()) >= 3 * k

    # (2c): for each e={a,b} in M_v with r = deg_{H_v^c}(e) >= 1,
    # deg_{M_v}(a) >= r, deg_{M_v}(b) >= r, k >= 2r - 1, and >= 2r - 1 edges incident to {a, b}.
    deg_m = {u: sum(1 for e in m_v if u in e) for u in sv}
    active = 0
    for e, r in deg_h.items():
        if r >= 1:
            active += 1
            a, b = e
            assert deg_m[a] >= r
            assert deg_m[b] >= r
            assert k >= 2 * r - 1
            incident = sum(1 for f in m_v if a in f or b in f)
            assert incident >= 2 * r - 1
    return active


def main() -> None:
    n = 7
    all_triples = list(combinations(range(n), 3))

    # 1. Test on star + matching family (|F| = 17)
    star_matching = {t for t in all_triples if 0 in t} | {(1, 2, 3), (4, 5, 6)}
    assert is_avoiding(n, star_matching)
    total_active = 0
    for v in range(n):
        total_active += verify_lemma2_at_vertex(n, star_matching, v)

    # 2. Sample 400 random maximal avoiding families on [7]; test Lemma 2 on all size-17 ones
    #    and test the general c(w) <= 1 property on all maximal avoiding families.
    rng = random.Random(64302)
    size17_count = 0
    max_fam_checked = 0
    for _ in range(400):
        order = all_triples[:]
        rng.shuffle(order)
        fam: set[tuple[int, int, int]] = set()
        for t in order:
            fam.add(t)
            if not is_avoiding(n, fam):
                fam.remove(t)
        max_fam_checked += 1
        if len(fam) == 17:
            size17_count += 1
            for v in range(n):
                total_active += verify_lemma2_at_vertex(n, fam, v)
        else:
            # Verify c(w) <= 1 still holds for any avoiding family
            for v in range(n):
                sv = [x for x in range(n) if x != v]
                sv_set = set(sv)
                link_v = {tuple(sorted(x for x in t if x != v)) for t in fam if v in t}
                m_v = {tuple(sorted(p)) for p in combinations(sv, 2)} - link_v
                h_vc = [tuple(sorted(sv_set - set(t))) for t in fam if v not in t]
                for w in sv:
                    cnt = sum(
                        1
                        for b in h_vc
                        if w in b and tuple(sorted(x for x in b if x != w)) not in m_v
                    )
                    assert cnt <= 1

    # 3. Negative check: a non-avoiding 17-edge family (star + two intersecting triples) fails c(w) <= 1
    non_avoiding = {t for t in all_triples if 0 in t} | {(1, 2, 3), (1, 2, 4)}
    assert not is_avoiding(n, non_avoiding)
    c_fail = False
    try:
        verify_lemma2_at_vertex(n, non_avoiding, 0)
    except AssertionError:
        c_fail = True
    assert c_fail, "Expected non-avoiding family to fail Lemma 2"

    print(
        f"[OK] Lemma 2 check passed on n=7: "
        f"star+matching verified on all 7 vertices; "
        f"{max_fam_checked} random maximal avoiding families checked ({size17_count} with |F|=17), "
        f"total active edges verified={total_active}; non-avoiding counterexample properly failed"
    )


if __name__ == "__main__":
    main()
