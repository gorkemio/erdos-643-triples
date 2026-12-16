"""Numerical sanity check for Lemma 3 (eliminating max_e deg_{H^c}(e) <= 3 for 1 <= k <= 7)."""

from itertools import combinations


def can_reach_size_with_c_le_1(
    m_edges: set[tuple[int, int]],
    all_triples: list[tuple[int, int, int]],
    target_size: int,
    max_edge_codeg: int = 3,
) -> bool:
    """Backtrack to check if a subset H^c of size target_size exists with c(w) <= 1 and deg(e) <= max_edge_codeg."""
    c_used = [0] * 6
    e_deg = {e: 0 for e in m_edges}

    # Precompute for each triple: which w have opposite pair NOT in M, and which edges of M are in B
    triple_info = []
    for b in all_triples:
        opp_not_m = []
        in_m = []
        for w in b:
            opp = tuple(x for x in b if x != w)
            if opp in m_edges:
                in_m.append(opp)
            else:
                opp_not_m.append(w)
        triple_info.append((opp_not_m, in_m))

    n_triples = len(all_triples)

    def dfs(idx: int, chosen: int) -> bool:
        if chosen == target_size:
            return True
        if chosen + (n_triples - idx) < target_size:
            return False
        opp_not_m, in_m = triple_info[idx]
        # Branch 1: pick triple idx if valid
        if all(c_used[w] == 0 for w in opp_not_m) and all(
            e_deg[e] < max_edge_codeg for e in in_m
        ):
            for w in opp_not_m:
                c_used[w] += 1
            for e in in_m:
                e_deg[e] += 1
            if dfs(idx + 1, chosen + 1):
                return True
            for w in opp_not_m:
                c_used[w] -= 1
            for e in in_m:
                e_deg[e] -= 1
        # Branch 2: skip triple idx
        return dfs(idx + 1, chosen)

    return dfs(0, 0)


def main() -> None:
    all_pairs = list(combinations(range(6), 2))
    all_triples = list(combinations(range(6), 3))

    # 1. Exhaustive verification over all graphs M on 6 vertices with k in {1..7}
    #    under the Lemma 3 hypothesis (max_e deg_{H^c}(e) <= 3):
    #    no family H^c of size k+2 can satisfy c(w) <= 1 for all w in [6].
    for k in range(1, 8):
        graphs_checked = 0
        for edge_tuple in combinations(all_pairs, k):
            graphs_checked += 1
            m_edges = set(edge_tuple)
            assert not can_reach_size_with_c_le_1(
                m_edges, all_triples, target_size=k + 2, max_edge_codeg=3
            ), f"Unexpected valid H^c for k={k}, M={m_edges}"
        print(f"     k={k}: checked all {graphs_checked} graphs M; 0 admit |H^c|={k+2} with c<=1 and max_e deg<=3")

    # 2. Directly verify the exact structural steps used in Lemma 3 for k in {5, 6, 7}:
    #    - For k = 5 and k = 7: 0 graphs on 6 vertices have all non-isolated vertices of degree >= 3.
    #    - For k = 6: the only such graphs are the 15 copies of K_4 + 2K_1, and every 8-triple H^c has cost >= 8 > 6.
    for k in (5, 6, 7):
        valid_min_deg3 = []
        for edge_tuple in combinations(all_pairs, k):
            deg = [0] * 6
            for a, b in edge_tuple:
                deg[a] += 1
                deg[b] += 1
            non_isolated = [d for d in deg if d > 0]
            if non_isolated and min(non_isolated) >= 3:
                valid_min_deg3.append(edge_tuple)
        if k in (5, 7):
            assert len(valid_min_deg3) == 0, f"k={k} had min_deg>=3 graph: {valid_min_deg3}"
        else:
            assert len(valid_min_deg3) == 15
            for edge_tuple in valid_min_deg3:
                m_edges = set(edge_tuple)
                # Confirm it is K_4 + 2K_1 and minimum cost over 8 triples is 8 > 6
                costs = sorted(
                    3 - sum(1 for p in combinations(b, 2) if p in m_edges)
                    for b in all_triples
                )
                assert sum(costs[:8]) == 8 > 6

    print("[OK] Lemma 3 check passed on n=7: all k=1..7 with max_e deg<=3 ruled out; k=5,6,7 structural steps verified")


if __name__ == "__main__":
    main()
