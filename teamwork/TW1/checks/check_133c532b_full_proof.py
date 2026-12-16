"""Comprehensive sanity check for every lemma in the proof of g_3(7) <= 17."""

import json
import random
from itertools import combinations
from pathlib import Path


def is_avoiding(n, edge_set):
    """Check if 3-uniform hypergraph edge_set on [n] is avoiding."""
    for s in combinations(range(n), 6):
        s_set = set(s)
        a0 = s[0]
        rest = s[1:]
        cnt = 0
        for p in combinations(rest, 2):
            a = tuple(sorted((a0,) + p))
            b = tuple(sorted(s_set - set(a)))
            if a in edge_set and b in edge_set:
                cnt += 1
                if cnt > 1:
                    return False
    return True


def count_pairs_in_6set(s, edge_set):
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


def verify_lemma_1_identity_on_n7():
    """Verify the double-counting identity on n=7 witness files and random avoiding families."""
    root = Path(__file__).resolve().parents[3]
    witness_files = [
        root / "witnesses" / "t3_n7_construction.json",
        root / "witnesses" / "t3_n7_A_17.json",
        root / "witnesses" / "t3_n7_B_17.json",
    ]

    families = []
    for wf in witness_files:
        data = json.loads(wf.read_text(encoding="utf-8"))
        edges = {tuple(sorted(e)) for e in data["edges"]}
        assert data["n"] == 7 and data["t"] == 3
        assert is_avoiding(7, edges), f"Witness {wf.name} not avoiding!"
        families.append((wf.name, edges))

    # Also verify n=6 witness achieves g_3(6) = 11
    wf6 = root / "witnesses" / "t3_n6_construction.json"
    data6 = json.loads(wf6.read_text(encoding="utf-8"))
    edges6 = {tuple(sorted(e)) for e in data6["edges"]}
    assert data6["n"] == 6 and len(edges6) == 11 and is_avoiding(6, edges6)
    assert count_pairs_in_6set(range(6), edges6) <= 1

    # Generate 100 random maximal-greedy avoiding families on n=7
    rng = random.Random(643)
    all_triples_7 = list(combinations(range(7), 3))
    for idx in range(100):
        order = all_triples_7[:]
        rng.shuffle(order)
        fam = set()
        for e in order:
            fam.add(e)
            if not is_avoiding(7, fam):
                fam.remove(e)
        assert len(fam) <= 17, f"Counterexample found?! len={len(fam)}"
        families.append((f"rand_{idx}", fam))

    for name, edge_set in families:
        p = {
            v: count_pairs_in_6set([x for x in range(7) if x != v], edge_set)
            for v in range(7)
        }
        assert all(val in (0, 1) for val in p.values()), f"{name}: p(v) > 1"

        deg_sum = sum(sum(1 for e in edge_set if u in e) for u in range(7))
        assert deg_sum == 3 * len(edge_set)

        for u in range(7):
            v_list = [x for x in range(7) if x != u]
            v_set = set(v_list)
            g_edges = {tuple(sorted(x for x in e if x != u)) for e in edge_set if u in e}
            h_edges = {e for e in edge_set if u not in e}
            h_bar = {tuple(sorted(v_set - set(b))) for b in h_edges}

            lhs = sum(sum(1 for e in combinations(t, 2) if e in g_edges) for t in h_bar)
            rhs = sum(p[v] for v in v_list)
            assert lhs == rhs, f"{name} u={u}: {lhs} != {rhs}"
            assert lhs <= 6

    print(f"[OK] Lemma 1 identity verified on {len(families)} avoiding families on n=7 (and n=6 witness).")


def has_k4(m_set):
    for quad in combinations(range(6), 4):
        if all(e in m_set for e in combinations(quad, 2)):
            return True
    return False


def is_k4_minus_e(m_set):
    if len(m_set) != 5:
        return False
    for quad in combinations(range(6), 4):
        in_quad = sum(1 for e in combinations(quad, 2) if e in m_set)
        if in_quad == 5:
            return True
    return False


def is_k4(m_set):
    return len(m_set) == 6 and has_k4(m_set)


def verify_lemmas_2_3_4_on_6vertex_graphs():
    """Exhaustively check Lemmas 2, 3 (Triangle Sublemma), and 4 over all 6-vertex graphs with m <= 7."""
    all_pairs = list(combinations(range(6), 2))
    all_triples = list(combinations(range(6), 3))
    checked_graphs = 0

    for m in range(8):
        h = m + 3
        min_sum = 999
        for m_edges in combinations(all_pairs, m):
            checked_graphs += 1
            m_set = set(m_edges)
            g_vals = []
            t_m = 0
            a1_m = 0
            for t in all_triples:
                c_m = sum(1 for e in combinations(t, 2) if e in m_set)
                g = 3 - c_m
                g_vals.append(g)
                if g == 0:
                    t_m += 1
                elif g == 1:
                    a1_m += 1
                # Lemma 2 pointwise bounds
                assert g >= 1 - (1 if g == 0 else 0)
                assert g >= 2 - 2 * (1 if g == 0 else 0) - (1 if g == 1 else 0)

            g_vals.sort()
            worst_h_sum = sum(g_vals[:h])
            if worst_h_sum < min_sum:
                min_sum = worst_h_sum

            # Lemma 2 global bounds
            assert worst_h_sum >= h - t_m
            assert worst_h_sum >= 2 * h - 2 * t_m - a1_m

            # Lemma 3 (Triangle Sublemma)
            if m <= 4:
                assert t_m <= 1
                if m == 1:
                    assert t_m == 0 and a1_m == 0
                elif m == 2:
                    assert t_m == 0 and a1_m <= 1
                elif m == 3:
                    if t_m == 1:
                        assert a1_m == 0
                    else:
                        assert a1_m <= 3
                elif m == 4 and t_m == 1:
                    assert a1_m <= 2
            elif m == 5:
                assert t_m <= 2
                if t_m == 2:
                    assert is_k4_minus_e(m_set) and a1_m == 2
            elif m == 6:
                if not is_k4(m_set):
                    assert t_m <= 2
                else:
                    assert t_m == 4 and a1_m == 0
            elif m == 7:
                if not has_k4(m_set):
                    assert t_m <= 3
                else:
                    assert t_m == 4 and a1_m <= 3

            # Lemma 4: contradiction bound (> 6)
            if m == 0:
                assert worst_h_sum == 9 > 6
            elif m in (1, 2, 3):
                assert 2 * h - 2 * t_m - a1_m >= 8 > 6
            else:
                if t_m <= m - 4:
                    assert h - t_m >= 7 > 6
                else:
                    assert 2 * h - 2 * t_m - a1_m >= 9 > 6

            assert worst_h_sum >= 8 > 6

        print(f"[OK] m={m}, h={h}: Lemma 2, 3, 4 verified on all C(15,{m}) graphs; min sum g(T) = {min_sum} >= 8 > 6.")

    print(f"[OK] Total 6-vertex graphs checked: {checked_graphs}")


if __name__ == "__main__":
    verify_lemma_1_identity_on_n7()
    verify_lemmas_2_3_4_on_6vertex_graphs()
