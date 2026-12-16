"""Sanity checks for all lemmas in the pen-and-paper proof of Theorem A (g_3(7) <= 17)."""
import itertools
import json
from pathlib import Path


def is_avoiding(n, edges):
    """Verify that a 3-uniform family on [n] is avoiding (PROBLEM.md Section 1)."""
    edge_set = {tuple(sorted(e)) for e in edges}
    verts = list(range(n))
    for S in itertools.combinations(verts, 6):
        S_set = set(S)
        sub_edges = [e for e in edge_set if set(e).issubset(S_set)]
        sub_set = set(sub_edges)
        disjoint_pairs = 0
        for e in sub_edges:
            comp = tuple(sorted(S_set - set(e)))
            if comp in sub_set and e < comp:
                disjoint_pairs += 1
                if disjoint_pairs > 1:
                    return False
    return True


def check_lemma_a1():
    """Test Lemma A1 inequalities on n=7 avoiding families (m <= 17) and check degree bounds."""
    witness_paths = [
        Path("witnesses/t3_n7_construction.json"),
        Path("witnesses/t3_n7_A_17.json"),
        Path("witnesses/t3_n7_B_17.json"),
        Path("witnesses/t3_n6_construction.json"),
    ]
    checked = 0
    for wp in witness_paths:
        if not wp.exists():
            continue
        data = json.loads(wp.read_text())
        n = data["n"]
        edges = [tuple(sorted(e)) for e in data["edges"]]
        assert is_avoiding(n, edges), f"{wp} is not avoiding!"
        m = len(edges)
        degs = [sum(1 for e in edges if v in e) for v in range(n)]
        g_prev = 10 if n == 6 else 11  # g_3(5)=10, g_3(6)=11
        for v in range(n):
            del_size = sum(1 for e in edges if v not in e)
            assert del_size <= g_prev, f"Deletion size {del_size} > {g_prev}"
            assert degs[v] == m - del_size >= m - g_prev
        assert min(degs) <= (3 * m) // n
        checked += 1
        print(f"[Lemma A1 check] {wp}: n={n}, m={m}, degs={degs}, min_deg={min(degs)} <= {(3*m)//n}, all degs >= {m - g_prev}")
    assert checked > 0


def check_lemma_a2():
    """Test Lemma A2: for any avoiding F on [7] and any v in [7], sum_{T in H} |E(G[S\\T])| <= 6."""
    witness_paths = [
        Path("witnesses/t3_n7_construction.json"),
        Path("witnesses/t3_n7_A_17.json"),
        Path("witnesses/t3_n7_B_17.json"),
    ]
    # Also test subfamilies (size 15, 16) obtained by deleting edges (Lemma 1)
    families = []
    for wp in witness_paths:
        if wp.exists():
            data = json.loads(wp.read_text())
            edges = [tuple(sorted(e)) for e in data["edges"]]
            families.append((wp.name, edges))
            families.append((wp.name + "[:-1]", edges[:-1]))
            families.append((wp.name + "[1:]", edges[1:]))

    max_lhs = -1
    for name, edges in families:
        assert is_avoiding(7, edges)
        for v in range(7):
            S = [u for u in range(7) if u != v]
            S_set = set(S)
            H = [e for e in edges if v not in e]
            G_edges = {tuple(sorted(x for x in e if x != v)) for e in edges if v in e}
            # Check per-w bound <= 1 and total sum <= 6
            per_w_counts = []
            for w in S:
                Uw = S_set - {w}
                cnt = 0
                for e in G_edges:
                    if set(e).issubset(Uw):
                        T = tuple(sorted(Uw - set(e)))
                        if T in H:
                            cnt += 1
                assert cnt <= 1, f"Failed per-w bound on {name}, v={v}, w={w}: cnt={cnt}"
                per_w_counts.append(cnt)
            lhs = sum(sum(1 for e in G_edges if set(e).issubset(S_set - set(T))) for T in H)
            assert lhs == sum(per_w_counts), f"Identity mismatch: {lhs} vs {sum(per_w_counts)}"
            assert lhs <= 6, f"Failed sum bound on {name}, v={v}: lhs={lhs}"
            if lhs > max_lhs:
                max_lhs = lhs
    print(f"[Lemma A2 check] Tested {len(families)*7} (family, vertex) pairs on n=7: max LHS = {max_lhs} <= 6 (all passed)")


def check_lemma_a3_and_a4():
    """Exhaustively test Lemma A3 and Lemma A4 over all C(15,7) = 6435 7-edge graphs on 6 vertices."""
    S = list(range(6))
    all_pairs = list(itertools.combinations(S, 2))
    all_triples = list(itertools.combinations(S, 3))

    max_cherry_sum = -1
    max_9_largest_sum = -1
    min_11_smallest_sum = 999
    num_graphs = 0

    for G_edges in itertools.combinations(all_pairs, 7):
        num_graphs += 1
        degs = [0] * 6
        G_set = set(G_edges)
        for u, v in G_edges:
            degs[u] += 1
            degs[v] += 1
        cherry_sum = sum(d * (d - 1) // 2 for d in degs)
        assert cherry_sum <= 15, f"Lemma A3 failed for {G_edges}: cherry_sum={cherry_sum}"
        if cherry_sum > max_cherry_sum:
            max_cherry_sum = cherry_sum

        weights = []
        for R in all_triples:
            a, b, c = R
            w = int((a, b) in G_set) + int((a, c) in G_set) + int((b, c) in G_set)
            weights.append(w)
        assert sum(weights) == 28
        n3 = weights.count(3)
        n2 = weights.count(2)
        assert 3 * n3 + n2 == cherry_sum

        weights.sort()
        sum11 = sum(weights[:11])
        sum9 = sum(weights[11:])
        assert sum11 + sum9 == 28
        assert sum9 <= 21, f"Lemma A4 failed: sum9={sum9} for {G_edges}"
        assert sum11 >= 7, f"Lemma A4 failed: sum11={sum11} for {G_edges}"
        if sum9 > max_9_largest_sum:
            max_9_largest_sum = sum9
        if sum11 < min_11_smallest_sum:
            min_11_smallest_sum = sum11

    print(
        f"[Lemma A3 & A4 check] Exhaustively checked all {num_graphs} 7-edge graphs on 6 vertices: "
        f"max sum C(d_u,2) = {max_cherry_sum} <= 15; "
        f"max 9-triple weight sum = {max_9_largest_sum} <= 21; "
        f"min 11-triple weight sum = {min_11_smallest_sum} >= 7"
    )


if __name__ == "__main__":
    check_lemma_a1()
    check_lemma_a2()
    check_lemma_a3_and_a4()
    print("ALL CHECKS PASSED")
