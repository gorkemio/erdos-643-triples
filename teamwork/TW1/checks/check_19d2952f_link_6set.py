"""Check link graph vs 6-subset deletion bounds for n=6 and n=7."""
import itertools

S = list(range(6))
all_triples = list(itertools.combinations(S, 3))
all_pairs = list(itertools.combinations(S, 2))

# Check minimum possible sum of disj_H(e) over 7 edges G when |H| = 11 (avoiding)
# Wait: an avoiding H of size 11 on 6 vertices picks 1 complementary pair (both in H)
# and 1 from each of the other 9 complementary pairs.
# Let's represent complementary pairs:
comp_pairs = []
seen = set()
for t in all_triples:
    if t not in seen:
        tc = tuple(x for x in S if x not in t)
        seen.add(t)
        seen.add(tc)
        comp_pairs.append((t, tc))

print(f"Number of complementary pairs on 6 vertices: {len(comp_pairs)}")

# For any avoiding H of size 11, let's check the minimum over all 7-edge graphs G
# of sum_{e in G} disj_H(e).
# Wait: disj_H(e) only depends on H! For a fixed H, the minimum sum over 7 edges
# is just the sum of the 7 smallest values of disj_H(e) over all 15 pairs e!
min_sum7 = 999
count_sum7_le6 = 0
example_le6 = None

for both_idx in range(10):
    for mask in range(1 << 9):
        H = set()
        bit = 0
        for i in range(10):
            t1, t2 = comp_pairs[i]
            if i == both_idx:
                H.add(t1)
                H.add(t2)
            else:
                if (mask >> bit) & 1:
                    H.add(t1)
                else:
                    H.add(t2)
                bit += 1
        disj_vals = []
        for e in all_pairs:
            es = set(e)
            d = sum(1 for t in H if es.isdisjoint(t))
            disj_vals.append((d, e))
        disj_vals.sort()
        sum7 = sum(d for d, _ in disj_vals[:7])
        if sum7 < min_sum7:
            min_sum7 = sum7
        if sum7 <= 6:
            count_sum7_le6 += 1
            if example_le6 is None:
                example_le6 = (sorted(H), disj_vals)

print(f"Min sum of 7 smallest disj_H(e) over all 5120 H of size 11: {min_sum7}")
print(f"Count of H with sum7 <= 6: {count_sum7_le6}")
if example_le6:
    H0, dv0 = example_le6
    print("Example H with sum7 <= 6:")
    print("  disj_H values (sorted):", [(d, e) for d, e in dv0])
    # Check if the 7 smallest edges (or any 7 edges) satisfy the per-w <= 1 condition!
    G_cand = [e for _, e in dv0[:7]]
    # Check per-w condition for ALL subsets of 7 edges with sum <= 6?
    # Better: for this H0, check max |G| satisfying per-w <= 1!
    # Wait: let's test all 7-edge graphs G whose sum <= 6 on H0
    valid7 = 0
    for e_idxs in itertools.combinations(range(15), 7):
        if sum(dv0[i][0] for i in e_idxs) > 6:
            continue
        G = {dv0[i][1] for i in e_idxs}
        ok = True
        for w in S:
            Uw = set(S) - {w}
            cnt = 0
            for e in G:
                if set(e).issubset(Uw):
                    T = tuple(sorted(Uw - set(e)))
                    if T in H0:
                        cnt += 1
            if cnt > 1:
                ok = False
                break
        if ok:
            valid7 += 1
    print(f"  Valid 7-edge G on example H0: {valid7}")
