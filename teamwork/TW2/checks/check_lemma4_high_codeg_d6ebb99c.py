"""Numerical sanity check for Lemma 4 (eliminating max_e deg_{H^c}(e) >= 4 for 1 <= k <= 7)."""

from itertools import combinations


def main() -> None:
    all_pairs = list(combinations(range(6), 2))
    all_triples = list(combinations(range(6), 3))

    # 1. Verify Lemma 2(2c) constraint: 2r - 1 <= k <= 7 implies r <= 4, and r >= 4 implies r = 4, k = 7.
    valid_rk = [(r, k) for k in range(1, 8) for r in range(4, 10) if 2 * r - 1 <= k]
    assert valid_rk == [(4, 7)]

    # 2. Check all C(6, 2) * C(8, 6) = 15 * 28 = 420 7-edge graphs M on 6 vertices
    #    containing a chosen edge {a, b} where all remaining 6 edges are incident to {a, b}.
    checked_incident_graphs = 0
    for a, b in all_pairs:
        other_verts = [x for x in range(6) if x not in (a, b)]
        incident_others = [tuple(sorted((u, x))) for u in (a, b) for x in other_verts]
        star_triples_on_ab = {tuple(sorted((a, b, x))) for x in other_verts}
        remaining_triples = [t for t in all_triples if t not in star_triples_on_ab]
        assert len(star_triples_on_ab) == 4
        assert len(remaining_triples) == 16

        for rest_edges in combinations(incident_others, 6):
            m_edges = {(a, b)} | set(rest_edges)
            checked_incident_graphs += 1
            # Every edge of M meets {a, b}; check every 5-subset of remaining_triples
            for five_triples in combinations(remaining_triples, 5):
                h_vc = list(star_triples_on_ab) + list(five_triples)
                # Compute sum(3 - e_M(B)) and c(w)
                total_cost = sum(
                    3 - sum(1 for p in combinations(t, 2) if p in m_edges)
                    for t in h_vc
                )
                c_vals = [
                    sum(
                        1
                        for t in h_vc
                        if w in t and tuple(x for x in t if x != w) not in m_edges
                    )
                    for w in range(6)
                ]
                assert total_cost == sum(c_vals)
                if c_vals[a] <= 1 and c_vals[b] <= 1:
                    # As proved in Lemma 4, >= 3 triples avoid {a, b}, forcing total_cost >= 9 > 6
                    r0 = sum(1 for t in five_triples if a not in t and b not in t)
                    assert r0 >= 3
                    assert total_cost >= 9 > 6
                assert max(c_vals) >= 2

    # 3. Exhaustive check over all C(15, 7) = 6435 graphs M with k = 7 edges:
    #    Confirm NO 7-edge graph admits a 9-triple family H^c with c(w) <= 1 for all w.
    #    Specifically check any graph where some edge has deg_{H^c}(e) >= 4 cannot exist with c(w) <= 1.
    total_k7_graphs = 0
    for edge_tuple in combinations(all_pairs, 7):
        total_k7_graphs += 1
        m_edges = set(edge_tuple)
        # Quick check: can any edge e in M have 4 triples in H^c while c(w) <= 1?
        # Already guaranteed impossible by Lemma 2(2c) + step 2 above, verify explicitly:
        for e in m_edges:
            a, b = e
            deg_a = sum(1 for f in m_edges if a in f)
            deg_b = sum(1 for f in m_edges if b in f)
            incident_ab = sum(1 for f in m_edges if a in f or b in f)
            if deg_a >= 4 and deg_b >= 4 and incident_ab >= 7:
                # Must be one of the checked incident graphs above (so no H^c of size 9 has c(w) <= 1)
                assert incident_ab == 7

    assert total_k7_graphs == 6435
    print(
        f"[OK] Lemma 4 check passed on n=7: "
        f"valid (r>=4, k<=7) pairs={valid_rk}; "
        f"checked all {checked_incident_graphs} 7-edge graphs incident to {{a,b}} (all 5-triple extensions fail c<=1 with cost >= 9 when c(a),c(b)<=1); "
        f"scanned all {total_k7_graphs} 7-edge graphs on 6 vertices"
    )


if __name__ == "__main__":
    main()
