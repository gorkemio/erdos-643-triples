"""Inspect disj_H(e) distributions for 11-edge families on 6 vertices."""
import itertools

S = list(range(6))
all_triples = list(itertools.combinations(S, 3))
all_pairs = list(itertools.combinations(S, 2))

# First: check ALL C(20, 11) = 167960 families of size 11 (not just avoiding)
min_sum7_any = 999
count_any_le6 = 0
pair_disj_masks = []
for e in all_pairs:
    es = set(e)
    mask = 0
    for idx, t in enumerate(all_triples):
        if es.isdisjoint(t):
            mask |= (1 << idx)
    pair_disj_masks.append(mask)

#Wait: instead of brute forcing 167960 in pure python slowly, let's do it fast with bitmasks
#Actually 167960 * 15 bit_counts takes ~1 second in Python!
for comb in itertools.combinations(range(20), 11):
    h_mask = 0
    for i in comb:
        h_mask |= (1 << i)
    vals = sorted((h_mask & pm).bit_count() for pm in pair_disj_masks)
    s7 = sum(vals[:7])
    if s7 < min_sum7_any:
        min_sum7_any = s7
    if s7 <= 6:
        count_any_le6 += 1
        if count_any_le6 <= 3:
            print("Non-avoiding example with sum7 <= 6:", s7, vals)

print(f"Over ALL C(20,11)=167960 families of size 11: min sum7 = {min_sum7_any}, count <= 6: {count_any_le6}")

# Now for avoiding H of size 11, print sorted disj_H spectra that achieve sum7 = 7
comp_pairs = []
seen = set()
for t in all_triples:
    if t not in seen:
        tc = tuple(x for x in S if x not in t)
        seen.add(t)
        seen.add(tc)
        comp_pairs.append((t, tc))

spectra_7 = set()
all_spectra = set()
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
        vals = tuple(sorted(sum(1 for t in H if set(e).isdisjoint(t)) for e in all_pairs))
        all_spectra.add(vals)
        if sum(vals[:7]) == 7:
            spectra_7.add(vals)

print(f"Distinct sorted disj_H spectra for avoiding H of size 11: {len(all_spectra)}")
for sp in sorted(spectra_7):
    print(f"  sum7=7 spectrum: {sp} (sum7={sum(sp[:7])})")
