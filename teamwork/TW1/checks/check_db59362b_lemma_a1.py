"""Sanity check for Lemma A1: vertex-link cross-disjoint bound on n=6 and n=7.

On n=6: tests exhaustively over all 2^20 families (filtering avoiding ones) that X_v <= 1.
On n=7: tests all n=7 witness files and random maximal avoiding families that X_v <= 6.
"""
import glob
import json
import random
from itertools import combinations


def x_v_value(n: int, edges: set[tuple[int, int, int]], v: int) -> int:
    """Count pairs (A, p) with A in F[S_v], p in L(v), A cap p = empty."""
    fv = [e for e in edges if v not in e]
    lv = {tuple(x for x in e if x != v) for e in edges if v in e}
    count = 0
    for a in fv:
        rem = [x for x in range(n) if x != v and x not in a]
        for p in combinations(rem, 2):
            if p in lv:
                count += 1
    return count


def check_n6_exhaustive() -> None:
    triples = list(combinations(range(6), 3))
    t_idx = {t: i for i, t in enumerate(triples)}
    comp_masks = []
    seen = set()
    for i, t in enumerate(triples):
        if i in seen:
            continue
        c = tuple(x for x in range(6) if x not in t)
        j = t_idx[c]
        seen.add(i)
        seen.add(j)
        comp_masks.append((1 << i) | (1 << j))

    max_x = 0
    avoiding_count = 0
    for mask in range(1 << 20):
        both = 0
        for cm in comp_masks:
            if (mask & cm) == cm:
                both += 1
                if both > 1:
                    break
        if both <= 1:
            avoiding_count += 1
            edges = {triples[i] for i in range(20) if (mask >> i) & 1}
            for v in range(6):
                xv = x_v_value(6, edges, v)
                if xv > 1:
                    raise AssertionError(f"n=6 violation: v={v}, X_v={xv}")
                if xv > max_x:
                    max_x = xv
    print(f"[PASS] n=6 exhaustive: {avoiding_count} avoiding families checked, max X_v = {max_x} <= 1")


def is_avoiding_n7(edges: set[tuple[int, int, int]]) -> bool:
    for v in range(7):
        sub = [e for e in edges if v not in e]
        dp = 0
        for i in range(len(sub)):
            s = set(sub[i])
            for j in range(i + 1, len(sub)):
                if s.isdisjoint(sub[j]):
                    dp += 1
                    if dp > 1:
                        return False
    return True


def check_n7_witnesses_and_random() -> None:
    max_x_wit = 0
    wit_files = sorted(glob.glob("witnesses/t3_n7_*.json"))
    for path in wit_files:
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
        edges = {tuple(sorted(e)) for e in data["edges"]}
        assert is_avoiding_n7(edges), f"Witness not avoiding: {path}"
        for v in range(7):
            xv = x_v_value(7, edges, v)
            assert xv <= 6, f"Witness {path} violated X_v <= 6 at v={v}: {xv}"
            max_x_wit = max(max_x_wit, xv)
    print(f"[PASS] n=7 witnesses ({len(wit_files)} files): max X_v = {max_x_wit} <= 6")

    # Also test 2000 greedy maximal avoiding families on n=7
    rng = random.Random(42)
    triples = list(combinations(range(7), 3))
    # Precompute 6-subset partition pairs
    six_pairs: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for u in range(7):
        sub = [t for t in triples if u not in t]
        sub_set = set(sub)
        for i, a in enumerate(sub):
            b = tuple(x for x in range(7) if x != u and x not in a)
            if a < b and b in sub_set:
                pass
    # Fast incremental check using per-S_u count of full pairs
    t_to_i = {t: i for i, t in enumerate(triples)}
    # For each edge index, list of (u, partner_idx)
    edge_partners = [[] for _ in range(35)]
    for u in range(7):
        for t in triples:
            if u not in t:
                comp = tuple(x for x in range(7) if x != u and x not in t)
                edge_partners[t_to_i[t]].append((u, t_to_i[comp]))

    max_x_rand = 0
    for _ in range(2000):
        order = list(range(35))
        rng.shuffle(order)
        chosen = [False] * 35
        dp_u = [0] * 7
        for ei in order:
            ok = True
            for u, pi in edge_partners[ei]:
                if chosen[pi] and dp_u[u] >= 1:
                    ok = False
                    break
            if ok:
                chosen[ei] = True
                for u, pi in edge_partners[ei]:
                    if chosen[pi]:
                        dp_u[u] += 1
        edges = {triples[i] for i in range(35) if chosen[i]}
        for v in range(7):
            xv = x_v_value(7, edges, v)
            assert xv <= 6, f"Random family violated X_v <= 6 at v={v}: {xv}"
            max_x_rand = max(max_x_rand, xv)
    print(f"[PASS] n=7 random maximal avoiding (2000 trials): max X_v = {max_x_rand} <= 6")


if __name__ == "__main__":
    check_n6_exhaustive()
    check_n7_witnesses_and_random()
