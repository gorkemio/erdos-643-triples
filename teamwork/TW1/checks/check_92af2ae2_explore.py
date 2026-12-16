"""Exploratory sanity checks for Erdos #643 on n=6 and n=7."""
import itertools

def all_triples(n):
    return list(itertools.combinations(range(n), 3))

def check_kneser_min_edges_n7():
    # Check minimum number of disjoint pairs in an 18-edge 3-graph on [7]
    # Also check with degree >= 7 (i.e. |F[S_v]| <= 11 for all v).
    # Note: 35 choose 18 is ~4.5e9, too big to brute force all 18-subsets,
    # so let's instead check if we can construct one by greedy/SAT or analyze 6-subsets.
    # Actually let's check n=6 first exhaustively! (20 choose 11 = 167960, fast!)
    triples6 = all_triples(6)
    idx6 = {t: i for i, t in enumerate(triples6)}
    comp_pairs6 = []
    seen = set()
    for t in triples6:
        c = tuple(x for x in range(6) if x not in t)
        if t not in seen:
            seen.add(t)
            seen.add(c)
            comp_pairs6.append((idx6[t], idx6[c]))

    # Classify all avoiding 11-edge families on n=6 by degree sequence and structure
    avoiding_11 = []
    # An 11-edge avoiding family on [6] picks 1 pair (2 edges) and 1 from each of the 9 other pairs
    deg_seqs_11 = set()
    min_deg_11 = 100
    max_deg_11 = 0
    for double_idx in range(10):
        other_pairs = [comp_pairs6[i] for i in range(10) if i != double_idx]
        for choices in range(1 << 9):
            edges = list(comp_pairs6[double_idx])
            for bit, (a, b) in enumerate(other_pairs):
                edges.append(a if (choices >> bit) & 1 else b)
            degs = [0] * 6
            for ei in edges:
                for v in triples6[ei]:
                    degs[v] += 1
            deg_seqs_11.add(tuple(sorted(degs)))
            min_deg_11 = min(min_deg_11, min(degs))
            max_deg_11 = max(max_deg_11, max(degs))

    print(f"n=6, m=11 avoiding families: {10 * 512} total labeled")
    print(f"Distinct sorted degree sequences for m=11 on n=6: {sorted(deg_seqs_11)}")
    print(f"Min degree in m=11 on n=6: {min_deg_11}, Max degree: {max_deg_11}")

    # Also check disjoint pairs for m=10 on n=6
    deg_seqs_10_nodouble = set()
    for choices in range(1 << 10):
        edges = [comp_pairs6[i][0] if (choices >> i) & 1 else comp_pairs6[i][1] for i in range(10)]
        degs = [0] * 6
        for ei in edges:
            for v in triples6[ei]:
                degs[v] += 1
        deg_seqs_10_nodouble.add(tuple(sorted(degs)))
    print(f"Distinct sorted degree sequences for m=10 (0 disjoint pairs) on n=6: {sorted(deg_seqs_10_nodouble)}")

if __name__ == "__main__":
    check_kneser_min_edges_n7()
