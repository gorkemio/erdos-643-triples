"""Independent audit, tightened Theorem A proof checks, general-n SOS, m=17 uniqueness, and Family 2 C2 bound."""

import itertools
import json
import random
from pathlib import Path


def is_avoiding(n: int, edges: set[tuple[int, int, int]]) -> bool:
    """Check avoiding property directly from PROBLEM.md Section 1."""
    for s in itertools.combinations(range(n), 6):
        s_set = set(s)
        a0 = s[0]
        rest = s[1:]
        cnt = 0
        for p in itertools.combinations(rest, 2):
            a = tuple(sorted((a0,) + p))
            b = tuple(sorted(s_set - set(a)))
            if a in edges and b in edges:
                cnt += 1
                if cnt > 1:
                    return False
    return True


def stats_3graph(n: int, edges: list[tuple[int, int, int]]):
    """Return m, P(F), degrees, and pair codegrees."""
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
    return m, p_count, degs, codegs


def check_general_n_sos_identity() -> None:
    """Verify the N_k double-counting and general-n orthogonal SOS identity for n=4..8."""
    rng = random.Random(2026)
    for n in (4, 5, 6, 7, 8):
        triples = list(itertools.combinations(range(n), 3))
        for _ in range(300):
            m_target = rng.randint(0, len(triples))
            fam = rng.sample(triples, m_target)
            m, p_count, degs, codegs = stats_3graph(n, fam)

            # Check N_0, N_1, N_2, N_3 intersection-size counts
            n_k = [0, 0, 0, 0]
            fsets = [frozenset(e) for e in fam]
            for e in fsets:
                for f in fsets:
                    n_k[len(e & f)] += 1
            assert n_k[0] == 2 * p_count
            assert n_k[3] == m
            assert sum(n_k) == m * m
            sum_deg2 = sum(d * d for d in degs)
            sum_codeg2 = sum(c * c for c in codegs.values())
            assert sum_deg2 == n_k[1] + 2 * n_k[2] + 3 * n_k[3]
            assert sum_codeg2 == n_k[2] + 3 * n_k[3]
            assert 2 * p_count == m * m - m - sum_deg2 + sum_codeg2

            # Check general-n exact SOS identity
            lhs = sum(
                ((n - 1) * (n - 2) * codegs[(u, v)] - 2 * (n - 1) * (degs[u] + degs[v]) + 6 * m) ** 2
                for u, v in itertools.combinations(range(n), 2)
            )
            rhs = (
                (n - 1) ** 2 * (n - 2) ** 2 * sum_codeg2
                - 4 * (n - 1) ** 2 * (n - 2) * sum_deg2
                + 18 * (n - 1) * (n - 2) * m * m
            )
            assert lhs == rhs, f"n={n}: {lhs} != {rhs}"

            # Resulting exact integer bound on 2*(n-1)*(n-2)*P(F)
            bound_lhs = 2 * (n - 1) * (n - 2) * p_count
            bound_rhs = (
                ((n - 1) * (n - 2) - 18) * m * m
                - (n - 1) * (n - 2) * m
                - (n - 1) * (n - 6) * sum_deg2
            )
            assert bound_lhs >= bound_rhs

    # Check n=6 at m=12 gives 40 P(F) >= 48 => P(F) >= 2 > 1
    assert ((5 * 4 - 18) * 144 - 20 * 12) == 48
    # Check n=7 at m=18 with deg >= 7: sum x_v = 5 => sum deg^2 <= 413 + 25 = 438 => 10 P(F) >= 120
    assert 2 * 18 * 18 - 5 * 18 - (413 + 25) == 120
    print("[PASS] General-n N_k counts & exact SOS identity verified for n=4..8 (1500 random 3-graphs); n=6 (m=12 -> P>=2) and n=7 (m=18 -> P>=12) checked.")


def check_m17_structural_corollary_on_n7() -> None:
    """Verify m=17 degree lower bound (max deg >= 14) and exhaustively test deg(0)=14 + pigeonhole counts."""
    # 1. Check elementary algebraic inequality for 0 <= x_v <= 7 summing to 9:
    # sum x_v(7 - x_v) >= 6 => sum x_v^2 <= 57 < 63 (actual max over integers is 53)
    max_sum_x2_le7 = 0
    for seq in itertools.combinations_with_replacement(range(8), 7):
        if sum(seq) == 9:
            sx2 = sum(x * x for x in seq)
            assert sx2 <= 57 < 63
            max_sum_x2_le7 = max(max_sum_x2_le7, sx2)
    assert max_sum_x2_le7 == 53

    # 2. Check witnesses on n=7
    root = Path(__file__).resolve().parents[3]
    for name in ("t3_n7_construction.json", "t3_n7_A_17.json", "t3_n7_B_17.json"):
        data = json.loads((root / "witnesses" / name).read_text(encoding="utf-8"))
        edges = [tuple(sorted(e)) for e in data["edges"]]
        assert is_avoiding(7, set(edges))
        m, p_count, degs, _ = stats_3graph(7, edges)
        assert m == 17 and p_count == 7 and sorted(degs) == [6, 6, 6, 6, 6, 6, 15]

    # 3. Exhaustively test ALL 3-graphs on [7] with deg(0) = 14 (missing (0,1,2)) and |F[S_0]| = 3,
    #    and verify the pigeonhole argument over S_1, S_2, S_3, S_4, S_5, S_6.
    star14 = [(0, u, v) for u, v in itertools.combinations(range(1, 7), 2) if (u, v) != (1, 2)]
    triples6 = list(itertools.combinations(range(1, 7), 3))
    avoiding_17_deg14 = 0
    for h_edges in itertools.combinations(triples6, 3):
        fam = set(star14) | set(h_edges)
        avoiding_flag = is_avoiding(7, fam)
        if avoiding_flag:
            avoiding_17_deg14 += 1

        # Verify pigeonhole lemma when each of 1, 2 is missed by at most one edge in h_edges
        miss1 = sum(1 for a in h_edges if 1 not in a)
        miss2 = sum(1 for a in h_edges if 2 not in a)
        if miss1 <= 1 and miss2 <= 1:
            c_vals = [len(set(a) & {1, 2}) for a in h_edges]
            assert sum(c_vals) >= 4
            # Count misses on {3,4,5,6} for edges with c_i >= 1
            miss_by_w = {w: 0 for w in (3, 4, 5, 6)}
            for a, ci in zip(h_edges, c_vals):
                if ci >= 1:
                    for w in (3, 4, 5, 6):
                        if w not in a:
                            miss_by_w[w] += 1
            assert max(miss_by_w.values()) >= 2
            assert not avoiding_flag
    assert avoiding_17_deg14 == 0
    print("[PASS] m=17 on n=7: max sum x_v^2=53<=57<63 for max deg<=13; deg(0)=14 yields 0 avoiding families (all 1140 triples) and pigeonhole witness >=2 in S_w confirmed.")


def check_family2_c2_bound_and_complement_identity() -> None:
    """Verify C_2(M) <= 3k-4 for 3<=k<=8, C_2(M)<=15 for k=7, and complement identity for k=8."""
    all_pairs = list(itertools.combinations(range(6), 2))
    all_pair_set = set(all_pairs)

    for k in range(3, 9):
        max_c2 = -1
        for m_edges in itertools.combinations(all_pairs, k):
            degs = [0] * 6
            for u, v in m_edges:
                degs[u] += 1
                degs[v] += 1
            c2 = sum(d * (d - 1) // 2 for d in degs)
            assert c2 <= 3 * k - 4, f"k={k}: c2={c2} > {3*k-4}"
            max_c2 = max(max_c2, c2)

            if k == 7:
                assert c2 <= 15, f"k=7: c2={c2} > 15"
            if k == 8:
                comp_edges = all_pair_set - set(m_edges)
                c_degs = [0] * 6
                for u, v in comp_edges:
                    c_degs[u] += 1
                    c_degs[v] += 1
                c2_comp = sum(d * (d - 1) // 2 for d in c_degs)
                assert c2 == 4 + c2_comp, f"Complement identity failed: {c2} != 4 + {c2_comp}"
                assert c2 <= 19
        print(f"[PASS] Family 2 C_2(M) audit at k={k}: max C_2 = {max_c2} <= {3*k-4}")


if __name__ == "__main__":
    check_general_n_sos_identity()
    check_m17_structural_corollary_on_n7()
    check_family2_c2_bound_and_complement_identity()
    print("[ALL AUDIT CHECKS PASSED]")
