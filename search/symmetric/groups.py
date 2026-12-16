"""Rich catalog of permutation groups G <= S_n for n = 6..19.

Covers:
1. Cyclic and dihedral groups with 0..4 fixed points (and actions on fixed points).
2. Multi-cycle small cyclic/dihedral/Klein groups (Z_2..Z_9 acting on multiple cycles).
3. Direct products (transitive and intransitive) and elementary abelian groups.
4. Affine/Frobenius groups AGL(1, q), AGammaL(1, q) and subgroups for prime & prime-power q.
5. Projective linear groups PSL(2, q), PGL(2, q) on q+1 points (+ fixed points),
   plus sporadic/combinatorial actions (S_5/A_5 on 10 pairs & 12 points, S_6/A_6 on 15 pairs,
   PSL(2, 11) on 11 points).
6. Stabilizer subgroups of PGammaL(3, 4) acting on PG(2, 4) minus D for n = 19, 18, 17, 16, 15, 14, 12,
   plus subgroups extracted from these geometric stabilizers.
7. Subgroups of AGL(2, 5) acting on subsets of AG(2, 5) (n = 15..19).
"""

from __future__ import annotations

import math
from itertools import combinations, product
from typing import Dict, List, Sequence, Set, Tuple

from orbit_ilp import compose, generate_group, invert, verify_permutation


# ---------------------------------------------------------------------------
# Basic permutation builders
# ---------------------------------------------------------------------------

def cycle_perm(n: int, cycle: Sequence[int]) -> Tuple[int, ...]:
    """Return permutation of 0..n-1 cycling elements of `cycle` and fixing others."""
    p = list(range(n))
    k = len(cycle)
    for i in range(k):
        p[cycle[i]] = cycle[(i + 1) % k]
    return tuple(p)


def multi_cycle_perm(n: int, cycles: Sequence[Sequence[int]]) -> Tuple[int, ...]:
    """Return permutation applying disjoint cycles simultaneously."""
    p = list(range(n))
    for cyc in cycles:
        k = len(cyc)
        for i in range(k):
            p[cyc[i]] = cyc[(i + 1) % k]
    return tuple(p)


def dihedral_gens(n: int, start: int, length: int) -> List[Tuple[int, ...]]:
    """Return [rotation, reflection] generating D_{length} on [start, start+length)."""
    rot = cycle_perm(n, list(range(start, start + length)))
    ref = list(range(n))
    for i in range(length):
        ref[start + i] = start + ((-i) % length)
    return [rot, tuple(ref)]


def swap_perm(n: int, a: int, b: int) -> Tuple[int, ...]:
    p = list(range(n))
    p[a], p[b] = p[b], p[a]
    return tuple(p)


def extend_gens(gens: Sequence[Sequence[int]], m: int, n: int) -> List[Tuple[int, ...]]:
    """Extend permutations on 0..m-1 to 0..n-1 by fixing m..n-1."""
    tail = tuple(range(m, n))
    return [tuple(g) + tail for g in gens]


def primitive_root(p: int) -> int:
    """Return smallest primitive root modulo prime p."""
    for g in range(2, p):
        seen = set()
        cur = 1
        for _ in range(p - 1):
            cur = (cur * g) % p
            seen.add(cur)
        if len(seen) == p - 1:
            return g
    raise ValueError(f"No primitive root for {p}")


def divisors(m: int) -> List[int]:
    return [d for d in range(1, m + 1) if m % d == 0]


# ---------------------------------------------------------------------------
# Finite fields GF(4), GF(8), GF(9), GF(16)
# ---------------------------------------------------------------------------

class FiniteField:
    """Small finite field GF(p^k) represented as integers 0..q-1."""

    def __init__(self, p: int, poly: Sequence[int]) -> None:
        # poly = [c0, c1, ..., c_{k-1}] representing x^k = c0 + c1*x + ... + c_{k-1}*x^{k-1} mod p
        self.p = p
        self.k = len(poly)
        self.q = p ** self.k
        self.poly = list(poly)

        # Decode int <-> polynomial coefficients
        self.to_vec: List[Tuple[int, ...]] = []
        self.from_vec: Dict[Tuple[int, ...], int] = {}
        for x in range(self.q):
            v = []
            tmp = x
            for _ in range(self.k):
                v.append(tmp % p)
                tmp //= p
            tv = tuple(v)
            self.to_vec.append(tv)
            self.from_vec[tv] = x

        self.add_tbl = [[0] * self.q for _ in range(self.q)]
        self.mul_tbl = [[0] * self.q for _ in range(self.q)]
        self.neg_tbl = [0] * self.q
        self.inv_tbl = [0] * self.q
        self.frob_tbl = [0] * self.q

        for a in range(self.q):
            va = self.to_vec[a]
            self.neg_tbl[a] = self.from_vec[tuple((-c) % p for c in va)]
            for b in range(self.q):
                vb = self.to_vec[b]
                self.add_tbl[a][b] = self.from_vec[tuple((va[i] + vb[i]) % p for i in range(self.k))]
                # Polynomial multiplication reduced by x^k = poly
                prod = [0] * (2 * self.k - 1)
                for i in range(self.k):
                    for j in range(self.k):
                        prod[i + j] = (prod[i + j] + va[i] * vb[j]) % p
                for deg in range(2 * self.k - 2, self.k - 1, -1):
                    coeff = prod[deg]
                    if coeff:
                        shift = deg - self.k
                        for i in range(self.k):
                            prod[shift + i] = (prod[shift + i] + coeff * self.poly[i]) % p
                        prod[deg] = 0
                self.mul_tbl[a][b] = self.from_vec[tuple(prod[: self.k])]

        for a in range(1, self.q):
            for b in range(1, self.q):
                if self.mul_tbl[a][b] == 1:
                    self.inv_tbl[a] = b
                    break
            # Frobenius a -> a^p
            cur = 1
            for _ in range(p):
                cur = self.mul_tbl[cur][a]
            self.frob_tbl[a] = cur

        # Find a generator of multiplicative group GF(q)*
        self.gen = 1
        for g in range(1, self.q):
            cur = 1
            seen = set()
            for _ in range(self.q - 1):
                cur = self.mul_tbl[cur][g]
                seen.add(cur)
            if len(seen) == self.q - 1:
                self.gen = g
                break

    def add(self, a: int, b: int) -> int:
        return self.add_tbl[a][b]

    def mul(self, a: int, b: int) -> int:
        return self.mul_tbl[a][b]

    def inv(self, a: int) -> int:
        return self.inv_tbl[a]

    def pow(self, a: int, e: int) -> int:
        res = 1
        base = a
        while e > 0:
            if e & 1:
                res = self.mul_tbl[res][base]
            base = self.mul_tbl[base][base]
            e >>= 1
        return res


GF4 = FiniteField(2, [1, 1])      # x^2 = x + 1
GF8 = FiniteField(2, [1, 1, 0])   # x^3 = x + 1
GF9 = FiniteField(3, [1, 1])      # x^2 = x + 1 (irreducible over F_3: 0->2, 1->1, 2->1)
GF16 = FiniteField(2, [1, 1, 0, 0])  # x^4 = x + 1


# ---------------------------------------------------------------------------
# PSL(2, q) / PGL(2, q) on PG(1, q) = q + 1 points
# ---------------------------------------------------------------------------

def psl_pgl_prime_gens(p: int) -> Tuple[List[Tuple[int, ...]], List[Tuple[int, ...]]]:
    """Return generators for PSL(2, p) and PGL(2, p) on p + 1 points (0..p-1, p=inf)."""
    inf = p
    # x -> x + 1
    trans = tuple([(x + 1) % p for x in range(p)] + [inf])
    # x -> -1/x
    inv_map = [0] * (p + 1)
    inv_map[0] = inf
    inv_map[inf] = 0
    for x in range(1, p):
        inv_map[x] = (-pow(x, p - 2, p)) % p
    inv_p = tuple(inv_map)
    # x -> g*x (generates PGL with trans & inv) and x -> g^2*x (in PSL)
    g = primitive_root(p)
    scale_g = tuple([(g * x) % p for x in range(p)] + [inf])
    scale_g2 = tuple([(g * g * x) % p for x in range(p)] + [inf])
    return [trans, inv_p, scale_g2], [trans, inv_p, scale_g]


def psl_pgl_field_gens(ff: FiniteField) -> Tuple[List[Tuple[int, ...]], List[Tuple[int, ...]], Tuple[int, ...]]:
    """Return generators for PSL(2, q), PGL(2, q), and Frobenius on q + 1 points."""
    q = ff.q
    inf = q
    # Translations x -> x + c for basis elements
    trans_gens = []
    for i in range(ff.k):
        c = ff.p ** i
        trans_gens.append(tuple([ff.add(x, c) for x in range(q)] + [inf]))
    # Inversion x -> -1/x
    inv_map = [0] * (q + 1)
    inv_map[0] = inf
    inv_map[inf] = 0
    for x in range(1, q):
        inv_map[x] = ff.neg_tbl[ff.inv(x)]
    inv_p = tuple(inv_map)
    # Scaling by g and g^2
    g = ff.gen
    g2 = ff.mul(g, g)
    scale_g = tuple([ff.mul(g, x) for x in range(q)] + [inf])
    scale_g2 = tuple([ff.mul(g2, x) for x in range(q)] + [inf])
    frob = tuple([ff.frob_tbl[x] for x in range(q)] + [inf])
    return trans_gens + [inv_p, scale_g2], trans_gens + [inv_p, scale_g], frob


def agl1_field_groups(ff: FiniteField) -> List[Tuple[str, List[Tuple[int, ...]]]]:
    """Return AGL(1, q) and subgroups Z_p^k : Z_d (plus Frobenius) on q points."""
    q = ff.q
    trans = []
    for i in range(ff.k):
        c = ff.p ** i
        trans.append(tuple(ff.add(x, c) for x in range(q)))
    frob = tuple(ff.frob_tbl[x] for x in range(q))
    res: List[Tuple[str, List[Tuple[int, ...]]]] = []
    res.append((f"ElemAb_{q}", trans))
    for d in divisors(q - 1):
        if d == 1:
            continue
        mult = ff.pow(ff.gen, (q - 1) // d)
        sc = tuple(ff.mul(mult, x) for x in range(q))
        res.append((f"AGL1_{q}_d{d}", trans + [sc]))
        if ff.k > 1:
            res.append((f"AGammaL1_{q}_d{d}", trans + [sc, frob]))
    if ff.k > 1:
        res.append((f"ElemAb_{q}_frob", trans + [frob]))
    return res


# ---------------------------------------------------------------------------
# PG(2, 4) and PGammaL(3, 4) stabilizer groups
# ---------------------------------------------------------------------------

def _pg24_points() -> Tuple[List[Tuple[int, int, int]], Dict[Tuple[int, int, int], int]]:
    """Construct the 21 projective points of PG(2, 4) in canonical form (first nonzero = 1)."""
    pts: List[Tuple[int, int, int]] = []
    pt_map: Dict[Tuple[int, int, int], int] = {}
    for x in range(4):
        for y in range(4):
            for z in range(4):
                if x == 0 and y == 0 and z == 0:
                    continue
                first = x if x else (y if y else z)
                inv_f = GF4.inv(first)
                canon = (GF4.mul(x, inv_f), GF4.mul(y, inv_f), GF4.mul(z, inv_f))
                if canon not in pt_map:
                    pt_map[canon] = len(pts)
                    pts.append(canon)
    assert len(pts) == 21
    return pts, pt_map


def _pg24_normalize(vec: Tuple[int, int, int]) -> Tuple[int, int, int]:
    x, y, z = vec
    first = x if x else (y if y else z)
    inv_f = GF4.inv(first)
    return (GF4.mul(x, inv_f), GF4.mul(y, inv_f), GF4.mul(z, inv_f))


def _mat3_mul_vec(mat: Tuple[Tuple[int, int, int], ...], v: Tuple[int, int, int]) -> Tuple[int, int, int]:
    res = []
    for row in mat:
        s = 0
        for a, b in zip(row, v):
            s = GF4.add(s, GF4.mul(a, b))
        res.append(s)
    return (res[0], res[1], res[2])


def _mat3_perm_pg24(
    mat: Tuple[Tuple[int, int, int], ...],
    pts: List[Tuple[int, int, int]],
    pt_map: Dict[Tuple[int, int, int], int],
    apply_frob: bool = False,
) -> Tuple[int, ...]:
    perm = []
    for v in pts:
        if apply_frob:
            v = (GF4.frob_tbl[v[0]], GF4.frob_tbl[v[1]], GF4.frob_tbl[v[2]])
        w = _pg24_normalize(_mat3_mul_vec(mat, v))
        perm.append(pt_map[w])
    return tuple(perm)


def _restrict_gens_to_complement(
    gens21: Sequence[Tuple[int, ...]],
    deleted: Set[int],
) -> List[Tuple[int, ...]]:
    """Restrict permutations on 21 points that stabilize `deleted` to the remaining points."""
    kept = [i for i in range(21) if i not in deleted]
    remap = {old: new for new, old in enumerate(kept)}
    n = len(kept)
    out = []
    for g in gens21:
        # Verify g preserves deleted setwise
        for d in deleted:
            if g[d] not in deleted:
                raise ValueError("Generator does not preserve deleted set")
        out.append(tuple(remap[g[old]] for old in kept))
    return out


def extract_subgroups(
    base_name: str,
    gens: Sequence[Tuple[int, ...]],
    n: int,
    max_group_size: int = 800,
    max_subgroups: int = 24,
) -> List[Tuple[str, List[Tuple[int, ...]]]]:
    """Extract informative subgroups of <gens> (cyclic, dihedral-like, point stabilizers)."""
    elems = generate_group(gens, n, max_size=max_group_size)
    ident = tuple(range(n))
    results: List[Tuple[str, List[Tuple[int, ...]]]] = [(base_name, list(gens))]
    if len(elems) <= 2:
        return results

    # 1. Cyclic subgroups of distinct orders (pick one per order and cycle-type signature)
    seen_sigs: Set[Tuple[int, Tuple[int, ...]]] = set()
    by_order: Dict[int, List[Tuple[int, ...]]] = {}
    for g in elems:
        if g == ident:
            continue
        # Compute order and cycle lengths
        visited = [False] * n
        cyc_lens = []
        for i in range(n):
            if not visited[i]:
                cur = i
                ln = 0
                while not visited[cur]:
                    visited[cur] = True
                    cur = g[cur]
                    ln += 1
                cyc_lens.append(ln)
        cyc_lens.sort()
        order = 1
        for ln in cyc_lens:
            order = math.lcm(order, ln)
        sig = (order, tuple(cyc_lens))
        if sig not in seen_sigs:
            seen_sigs.add(sig)
            by_order.setdefault(order, []).append(g)

    added = 0
    for order in sorted(by_order.keys()):
        if order < 2:
            continue
        for idx, g in enumerate(by_order[order][:2]):
            results.append((f"{base_name}_C{order}_{idx}", [g]))
            added += 1
            if added >= max_subgroups // 2:
                break
        if added >= max_subgroups // 2:
            break

    # 2. Point stabilizers for each vertex orbit
    v_visited = [False] * n
    for v in range(n):
        if v_visited[v]:
            continue
        stab = [g for g in elems if g[v] == v]
        for g in elems:
            v_visited[g[v]] = True
        if 2 <= len(stab) < len(elems):
            # Take compact generating set
            stab_gens = _compact_gens(stab, n)
            results.append((f"{base_name}_stab_v{v}_ord{len(stab)}", stab_gens))

    # 3. Pairs of elements of small order generating medium subgroups
    small_els = []
    for order in sorted(by_order.keys()):
        if 2 <= order <= 9:
            small_els.extend(by_order[order][:2])
    pair_orders_seen: Set[int] = {len(elems)}
    for i in range(len(small_els)):
        for j in range(i + 1, len(small_els)):
            sub = generate_group([small_els[i], small_els[j]], n, max_size=min(200, len(elems)))
            ord_sub = len(sub)
            if 4 <= ord_sub < len(elems) and ord_sub not in pair_orders_seen:
                pair_orders_seen.add(ord_sub)
                results.append((f"{base_name}_sub_ord{ord_sub}", [small_els[i], small_els[j]]))
                if len(results) >= max_subgroups:
                    return results

    return results


def _compact_gens(elems: Sequence[Tuple[int, ...]], n: int) -> List[Tuple[int, ...]]:
    """Find a small generating subset of a finite group `elems`."""
    ident = tuple(range(n))
    target = len(elems)
    if target <= 1:
        return []
    gens: List[Tuple[int, ...]] = []
    cur_set = {ident}
    for g in elems:
        if g not in cur_set:
            gens.append(g)
            cur_set = set(generate_group(gens, n, max_size=target))
            if len(cur_set) >= target:
                break
    return gens


def pg24_stabilizer_groups(n: int) -> List[Tuple[str, List[Tuple[int, ...]]]]:
    """Return PGammaL(3, 4) stabilizer groups (and subgroups) acting on PG(2, 4) \\ D of size n."""
    if n not in (12, 14, 15, 16, 17, 18, 19):
        return []
    pts, pt_map = _pg24_points()
    frob21 = _mat3_perm_pg24(((1, 0, 0), (0, 1, 0), (0, 0, 1)), pts, pt_map, apply_frob=True)
    I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    res: List[Tuple[str, List[Tuple[int, ...]]]] = []

    def mp(mat: Tuple[Tuple[int, int, int], ...]) -> Tuple[int, ...]:
        return _mat3_perm_pg24(mat, pts, pt_map, apply_frob=False)

    if n == 19:
        # Delete 2 points: [1:0:0], [0:1:0]
        deleted = {pt_map[(1, 0, 0)], pt_map[(0, 1, 0)]}
        g_diag_a = mp(((2, 0, 0), (0, 1, 0), (0, 0, 1)))
        g_diag_b = mp(((1, 0, 0), (0, 2, 0), (0, 0, 1)))
        g_tx1 = mp(((1, 0, 1), (0, 1, 0), (0, 0, 1)))
        g_tx2 = mp(((1, 0, 2), (0, 1, 0), (0, 0, 1)))
        g_ty1 = mp(((1, 0, 0), (0, 1, 1), (0, 0, 1)))
        g_ty2 = mp(((1, 0, 0), (0, 1, 2), (0, 0, 1)))
        g_swap = mp(((0, 1, 0), (1, 0, 0), (0, 0, 1)))
        # Pointwise stab (order 144), setwise stab (288), + frob (576), plus translation/diagonal subgroups
        base_pw = _restrict_gens_to_complement([g_diag_a, g_diag_b, g_tx1, g_tx2, g_ty1, g_ty2], deleted)
        base_sw = _restrict_gens_to_complement([g_diag_a, g_diag_b, g_tx1, g_tx2, g_ty1, g_ty2, g_swap], deleted)
        base_fr = _restrict_gens_to_complement([g_diag_a, g_diag_b, g_tx1, g_tx2, g_ty1, g_ty2, g_swap, frob21], deleted)
        trans_only = _restrict_gens_to_complement([g_tx1, g_tx2, g_ty1, g_ty2], deleted)
        diag_only = _restrict_gens_to_complement([g_diag_a, g_diag_b], deleted)
        diag_swap = _restrict_gens_to_complement([g_diag_a, g_diag_b, g_swap], deleted)
        res.append(("PG24_del2_trans16", trans_only))
        res.append(("PG24_del2_diag9", diag_only))
        res.append(("PG24_del2_diag_swap18", diag_swap))
        res.extend(extract_subgroups("PG24_del2_pw", base_pw, 19, max_group_size=200, max_subgroups=16))
        res.append(("PG24_del2_sw288", base_sw))
        res.append(("PG24_del2_sw_frob576", base_fr))

    elif n == 18:
        # Type A: Delete 3 collinear points on z=0: [1:0:0], [0:1:0], [1:1:0]
        del_col = {pt_map[(1, 0, 0)], pt_map[(0, 1, 0)], pt_map[(1, 1, 0)]}
        # S_3 on those 3 points: swap x<->y, and [1:0]->[0:1]->[1:1]->[1:0] via ((0,1),(1,1))
        g_s2 = mp(((0, 1, 0), (1, 0, 0), (0, 0, 1)))
        g_s3 = mp(((0, 1, 0), (1, 1, 0), (0, 0, 1)))
        g_scale = mp(((2, 0, 0), (0, 2, 0), (0, 0, 1)))
        g_tx1 = mp(((1, 0, 1), (0, 1, 0), (0, 0, 1)))
        g_tx2 = mp(((1, 0, 2), (0, 1, 0), (0, 0, 1)))
        g_ty1 = mp(((1, 0, 0), (0, 1, 1), (0, 0, 1)))
        g_ty2 = mp(((1, 0, 0), (0, 1, 2), (0, 0, 1)))
        col_lin = _restrict_gens_to_complement([g_s2, g_s3, g_scale], del_col)
        col_all = _restrict_gens_to_complement([g_s2, g_s3, g_scale, g_tx1, g_tx2, g_ty1, g_ty2], del_col)
        col_frob = _restrict_gens_to_complement([g_s2, g_s3, g_scale, g_tx1, g_tx2, g_ty1, g_ty2, frob21], del_col)
        res.extend(extract_subgroups("PG24_del3col_lin18", col_lin, 18, max_group_size=100, max_subgroups=10))
        res.extend(extract_subgroups("PG24_del3col_288", col_all, 18, max_group_size=300, max_subgroups=12))
        res.append(("PG24_del3col_frob576", col_frob))

        # Type B: Delete 3 non-collinear points (triangle): [1:0:0], [0:1:0], [0:0:1]
        del_tri = {pt_map[(1, 0, 0)], pt_map[(0, 1, 0)], pt_map[(0, 0, 1)]}
        g_da = mp(((2, 0, 0), (0, 1, 0), (0, 0, 1)))
        g_db = mp(((1, 0, 0), (0, 2, 0), (0, 0, 1)))
        g_p3 = mp(((0, 1, 0), (0, 0, 1), (1, 0, 0)))
        g_p2 = mp(((0, 1, 0), (1, 0, 0), (0, 0, 1)))
        tri_54 = _restrict_gens_to_complement([g_da, g_db, g_p3, g_p2], del_tri)
        tri_108 = _restrict_gens_to_complement([g_da, g_db, g_p3, g_p2, frob21], del_tri)
        res.extend(extract_subgroups("PG24_del3tri_54", tri_54, 18, max_group_size=100, max_subgroups=16))
        res.append(("PG24_del3tri_frob108", tri_108))

    elif n == 17:
        # Type A: Delete 4-arc (frame): [1:0:0], [0:1:0], [0:0:1], [1:1:1]
        del_arc = {pt_map[(1, 0, 0)], pt_map[(0, 1, 0)], pt_map[(0, 0, 1)], pt_map[(1, 1, 1)]}
        # S_4 on frame: permute first 3 coordinates + swap [1:0:0] <-> [1:1:1] via ((1,1,1),(0,1,0),(0,0,1))?
        # Check M = ((1,0,0),(1,1,0),(1,0,1)) over F_4:
        # M*(1,0,0)=(1,1,1), M*(0,1,0)=(0,1,0), M*(0,0,1)=(0,0,1), M*(1,1,1)=(1,0,0)! Involution!
        g_f_swap = mp(((1, 0, 0), (1, 1, 0), (1, 0, 1)))
        g_f_p3 = mp(((0, 1, 0), (0, 0, 1), (1, 0, 0)))
        g_f_p2 = mp(((0, 1, 0), (1, 0, 0), (0, 0, 1)))
        arc_24 = _restrict_gens_to_complement([g_f_swap, g_f_p3, g_f_p2], del_arc)
        arc_48 = _restrict_gens_to_complement([g_f_swap, g_f_p3, g_f_p2, frob21], del_arc)
        res.extend(extract_subgroups("PG24_del4arc_S4", arc_24, 17, max_group_size=60, max_subgroups=14))
        res.append(("PG24_del4arc_frob48", arc_48))

        # Type B: Delete 4 collinear points on z=0 (all except [1:0:0])
        del_4col = {pt_map[(0, 1, 0)], pt_map[(1, 1, 0)], pt_map[(1, 2, 0)], pt_map[(1, 3, 0)]}
        # Matrices fixing [1:0:0] and z=0: upper triangular ((a, b, u), (0, c, v), (0, 0, 1))
        g_c1 = mp(((2, 0, 0), (0, 1, 0), (0, 0, 1)))
        g_c2 = mp(((1, 0, 0), (0, 2, 0), (0, 0, 1)))
        g_sh1 = mp(((1, 1, 0), (0, 1, 0), (0, 0, 1)))
        g_sh2 = mp(((1, 2, 0), (0, 1, 0), (0, 0, 1)))
        g_tx1 = mp(((1, 0, 1), (0, 1, 0), (0, 0, 1)))
        g_ty1 = mp(((1, 0, 0), (0, 1, 1), (0, 0, 1)))
        c4_lin = _restrict_gens_to_complement([g_c1, g_c2, g_sh1, g_sh2], del_4col)
        c4_all = _restrict_gens_to_complement([g_c1, g_c2, g_sh1, g_sh2, g_tx1, g_ty1], del_4col)
        res.extend(extract_subgroups("PG24_del4col_lin36", c4_lin, 17, max_group_size=100, max_subgroups=10))
        res.append(("PG24_del4col_576", c4_all))

        # Type C: Delete 3 collinear + 1 off
        del_31 = {pt_map[(1, 0, 0)], pt_map[(0, 1, 0)], pt_map[(1, 1, 0)], pt_map[(0, 0, 1)]}
        g_s2 = mp(((0, 1, 0), (1, 0, 0), (0, 0, 1)))
        g_s3 = mp(((0, 1, 0), (1, 1, 0), (0, 0, 1)))
        g_sc = mp(((2, 0, 0), (0, 2, 0), (0, 0, 1)))
        g31_18 = _restrict_gens_to_complement([g_s2, g_s3, g_sc], del_31)
        g31_36 = _restrict_gens_to_complement([g_s2, g_s3, g_sc, frob21], del_31)
        res.extend(extract_subgroups("PG24_del3plus1_18", g31_18, 17, max_group_size=60, max_subgroups=10))
        res.append(("PG24_del3plus1_frob36", g31_36))

    elif n == 16:
        # Type A: Delete line z=0 -> AG(2, 4), stabilizer AGL(2, 4) & subgroups
        del_line = {i for i, p in enumerate(pts) if p[2] == 0}
        assert len(del_line) == 5
        g_tx1 = mp(((1, 0, 1), (0, 1, 0), (0, 0, 1)))
        g_tx2 = mp(((1, 0, 2), (0, 1, 0), (0, 0, 1)))
        g_ty1 = mp(((1, 0, 0), (0, 1, 1), (0, 0, 1)))
        g_ty2 = mp(((1, 0, 0), (0, 1, 2), (0, 0, 1)))
        g_gl1 = mp(((2, 0, 0), (0, 1, 0), (0, 0, 1)))
        g_gl2 = mp(((1, 1, 0), (0, 1, 0), (0, 0, 1)))
        g_gl3 = mp(((0, 1, 0), (1, 0, 0), (0, 0, 1)))
        g_sl5 = mp(((0, 1, 0), (1, 2, 0), (0, 0, 1)))  # char poly t^2 + 2t + 1, order 5 in SL(2,4)
        g_sc = mp(((2, 0, 0), (0, 2, 0), (0, 0, 1)))

        t_gens = [g_tx1, g_tx2, g_ty1, g_ty2]
        res.append(("AG24_trans16", _restrict_gens_to_complement(t_gens, del_line)))
        res.append(("AG24_trans_sc48", _restrict_gens_to_complement(t_gens + [g_sc], del_line)))
        res.append(("AG24_trans_C5_80", _restrict_gens_to_complement(t_gens + [g_sl5], del_line)))
        res.append(("AG24_trans_C15_240", _restrict_gens_to_complement(t_gens + [g_sl5, g_sc], del_line)))
        res.append(("AG24_trans_shear32", _restrict_gens_to_complement(t_gens + [g_gl2], del_line)))
        res.append(("AG24_trans_swap32", _restrict_gens_to_complement(t_gens + [g_gl3], del_line)))
        res.append(("AG24_trans_frob32", _restrict_gens_to_complement(t_gens + [frob21], del_line)))
        res.append(("AG24_ASL24_960", _restrict_gens_to_complement(t_gens + [g_gl2, g_gl3, g_sl5], del_line)))
        res.append(("AG24_AGL24_2880", _restrict_gens_to_complement(t_gens + [g_gl1, g_gl2, g_gl3], del_line)))
        res.append(("AG24_GL24_180", _restrict_gens_to_complement([g_gl1, g_gl2, g_gl3], del_line)))
        res.extend(extract_subgroups("AG24_SL24_60", _restrict_gens_to_complement([g_gl2, g_gl3, g_sl5], del_line), 16, max_group_size=100, max_subgroups=12))

        # Type B: Delete 5-arc: [1:0:0], [0:1:0], [0:0:1], [1:1:1], [1:2:3]
        del_5arc = {pt_map[(1, 0, 0)], pt_map[(0, 1, 0)], pt_map[(0, 0, 1)], pt_map[(1, 1, 1)], pt_map[(1, 2, 3)]}
        # Find A_5 generators preserving del_5arc:
        # Cycle of order 3 on (x,y,z) scaled: [1:0:0]->[0:1:0]->[0:0:1]->[1:0:0] sends [1:2:3] -> [3:1:2] = [1:2:3]!!
        # Wait: 3^-1 = 2, (3*2, 1*2, 2*2) = (1, 2, 3)!! YES!
        g_5a_3 = mp(((0, 0, 1), (1, 0, 0), (0, 1, 0)))
        # Order 2 or 5 element preserving the 5-arc:
        # Let's check M = ((0, 1, 0), (1, 0, 0), (0, 0, 1)) + frob: frob([1:2:3]) = [1:3:2], swap -> [3:1:2] = [1:2:3]!
        g_5a_swapfrob = _mat3_perm_pg24(((0, 1, 0), (1, 0, 0), (0, 0, 1)), pts, pt_map, apply_frob=True)
        # Also M2 sending [1:0:0]<->[1:1:1], [0:1:0]<->[1:2:3], fixing [0:0:1]:
        # Let's check M2 = ((1, 1, 0), (1, 2, 0), (1, 3, 1)):
        # M2*(1,0,0)=(1,1,1); M2*(0,1,0)=(1,2,3); M2*(0,0,1)=(0,0,1);
        # M2*(1,1,1)=(0,3,3)? No: 1+1=0, 1+2=3, 1+3+1=3 -> [0:1:1] not in arc.
        # Exact involution swapping (1,0,0)<->(1,1,1) and (0,1,0)<->(0,0,1) while fixing (1,2,3):
        # Need col1 = a*(1,1,1), col2 = b*(0,0,1), col3 = c*(0,1,0) so col1+col2+col3 = d*(1,0,0) => b=c=a!
        # Check M = ((1,0,0),(1,0,1),(1,1,0)):
        # M*(1,0,0)=(1,1,1); M*(0,1,0)=(0,0,1); M*(0,0,1)=(0,1,0); M*(1,1,1)=(1,0,0);
        # M*(1,2,3)=(1, 1+3, 1+2) = (1, 2, 3)!! BINGO!
        g_5a_2 = mp(((1, 0, 0), (1, 0, 1), (1, 1, 0)))
        # Now check order of <g_5a_3, g_5a_2>: it fixes [1:2:3]? Wait, g_5a_3 fixes [1:2:3] and g_5a_2 fixes [1:2:3], that's A_4!
        # Let's also swap [1:0:0]<->[1:2:3] and [0:1:0]<->[0:0:1] fixing [1:1:1]:
        # col1 = a*(1,2,3), col2 = b*(0,0,1), col3 = c*(0,1,0); M*(1,1,1)=(a, 2a+c, 3a+b) = (a,a,a) => c=3a, b=2a!
        # Check M3 = ((1,0,0),(2,0,3),(3,2,0)):
        # M3*(1,0,0)=(1,2,3); M3*(0,1,0)=(0,0,2)=[0:0:1]; M3*(0,0,1)=(0,3,0)=[0:1:0];
        # M3*(1,1,1)=(1,1,1); M3*(1,2,3)=(1, 2+3*3, 3+2*2)=(1, 2+2, 3+3)=(1,0,0)!! BINGO!!
        g_5a_2b = mp(((1, 0, 0), (2, 0, 3), (3, 2, 0)))
        a5_gens = _restrict_gens_to_complement([g_5a_3, g_5a_2, g_5a_2b], del_5arc)
        s5_gens = _restrict_gens_to_complement([g_5a_3, g_5a_2, g_5a_2b, g_5a_swapfrob], del_5arc)
        res.extend(extract_subgroups("PG24_del5arc_A5", a5_gens, 16, max_group_size=120, max_subgroups=14))
        res.append(("PG24_del5arc_S5_120", s5_gens))

    elif n == 15:
        # Type A: Delete hyperoval (6 points) -> A_6 / S_6 on 15 points (already includes pairs of 6!)
        del_ho = {
            pt_map[(1, 0, 0)], pt_map[(0, 1, 0)], pt_map[(0, 0, 1)],
            pt_map[(1, 1, 1)], pt_map[(1, 2, 3)], pt_map[(1, 3, 2)],
        }
        g_ho_3 = mp(((0, 0, 1), (1, 0, 0), (0, 1, 0)))
        g_ho_2 = mp(((1, 0, 0), (1, 0, 1), (1, 1, 0)))
        g_ho_2b = mp(((1, 0, 0), (2, 0, 3), (3, 2, 0)))
        g_ho_2c = mp(((1, 0, 0), (3, 0, 2), (2, 3, 0)))  # swaps (1,0,0)<->(1,3,2)
        ho_a6 = _restrict_gens_to_complement([g_ho_3, g_ho_2, g_ho_2b, g_ho_2c], del_ho)
        ho_s6 = _restrict_gens_to_complement([g_ho_3, g_ho_2, g_ho_2b, g_ho_2c, frob21], del_ho)
        res.extend(extract_subgroups("PG24_delHyperoval_A6", ho_a6, 15, max_group_size=400, max_subgroups=18))
        res.append(("PG24_delHyperoval_S6_720", ho_s6))

        # Type B: Delete line z=0 + origin [0:0:1] -> GL(2, 4) on 15 nonzero vectors
        del_l1 = {i for i, p in enumerate(pts) if p[2] == 0} | {pt_map[(0, 0, 1)]}
        g_gl1 = mp(((2, 0, 0), (0, 1, 0), (0, 0, 1)))
        g_gl2 = mp(((1, 1, 0), (0, 1, 0), (0, 0, 1)))
        g_gl3 = mp(((0, 1, 0), (1, 0, 0), (0, 0, 1)))
        gl24 = _restrict_gens_to_complement([g_gl1, g_gl2, g_gl3], del_l1)
        gl24_frob = _restrict_gens_to_complement([g_gl1, g_gl2, g_gl3, frob21], del_l1)
        res.extend(extract_subgroups("PG24_GL24_180", gl24, 15, max_group_size=200, max_subgroups=14))
        res.append(("PG24_GammaL24_360", gl24_frob))

    elif n == 14:
        # Delete Baer subplane PG(2, 2) (7 points with coords in {0, 1}) -> GL(3, 2) on 14 points!
        del_baer = {i for i, p in enumerate(pts) if all(c in (0, 1) for c in p)}
        assert len(del_baer) == 7
        g_b1 = mp(((1, 1, 0), (0, 1, 0), (0, 0, 1)))
        g_b2 = mp(((0, 1, 0), (0, 0, 1), (1, 0, 0)))
        g_b3 = mp(((0, 1, 0), (1, 0, 0), (0, 0, 1)))
        baer_168 = _restrict_gens_to_complement([g_b1, g_b2, g_b3], del_baer)
        baer_336 = _restrict_gens_to_complement([g_b1, g_b2, g_b3, frob21], del_baer)
        res.extend(extract_subgroups("PG24_delBaer_GL32", baer_168, 14, max_group_size=200, max_subgroups=18))
        res.append(("PG24_delBaer_frob336", baer_336))

    elif n == 12:
        # Delete unital {x^3 + y^3 + z^3 = 0} (9 points with exactly 2 nonzero coords) -> PGU(3, 2) on 12 points!
        del_unital = {i for i, p in enumerate(pts) if sum(1 for c in p if c != 0) == 2}
        assert len(del_unital) == 9
        # Unitary matrices over F_4 preserve x^3+y^3+z^3 = x*x^2 + y*y^2 + z*z^2
        # Monomial unitary matrices: permutations + diag(a, b, 1) (order 54)
        # Plus unitary reflection / Householder: H = I + u*u^T (Hermitian) where u=(1,1,1):
        # u^H u = 1+1+1 = 1 in F_4, so M = I + u*u^H = ((0,1,1),(1,0,1),(1,1,0))?
        # Check M*(1,1,0) = (1,1,0)! M*(1,0,0) = (0,1,1) -> wait (0,1,1) has 2 nonzeros! Not unitary!
        # Wait: in F_4, (I + u u^H)^H (I + u u^H) = I + 2 u u^H + (u^H u) u u^H = I + (u^H u) u u^H (char 2)!
        # So for M = I + u u^H to be unitary, we need u^H u = 0! E.g. u = (1, 1, 0) -> M = ((0,1,0),(1,0,0),(0,0,1)) (swap).
        # What about M = ((1, 1, 1), (1, 2, 3), (1, 3, 2)) (DFT over F_4!)?
        # Check M^H M: row0.row0^2 = 1+1+1=1; row0.row1^2 = 1+3+2=0; row1.row1^2 = 1+2*3+3*2 = 1+1+1=1!
        # Check image of (1,1,0): (0, 3, 2) -> 2 nonzeros! Image of (1,2,0): (3, 1+3, 1+1) = (3, 2, 0) -> 2 nonzeros!
        # YES!! DFT matrix over F_4 is unitary!!
        g_u_da = mp(((2, 0, 0), (0, 1, 0), (0, 0, 1)))
        g_u_db = mp(((1, 0, 0), (0, 2, 0), (0, 0, 1)))
        g_u_p3 = mp(((0, 1, 0), (0, 0, 1), (1, 0, 0)))
        g_u_p2 = mp(((0, 1, 0), (1, 0, 0), (0, 0, 1)))
        g_u_dft = mp(((1, 1, 1), (1, 2, 3), (1, 3, 2)))
        u_216 = _restrict_gens_to_complement([g_u_da, g_u_db, g_u_p3, g_u_p2, g_u_dft], del_unital)
        u_432 = _restrict_gens_to_complement([g_u_da, g_u_db, g_u_p3, g_u_p2, g_u_dft, frob21], del_unital)
        res.extend(extract_subgroups("PG24_delUnital_PGU32", u_216, 12, max_group_size=250, max_subgroups=18))
        res.append(("PG24_delUnital_frob432", u_432))

    return res


# ---------------------------------------------------------------------------
# Combinatorial / sporadic actions (Petersen, icosahedron, PSL(2,11) on 11)
# ---------------------------------------------------------------------------

def symmetric_on_pairs_gens(m: int) -> Tuple[List[Tuple[int, ...]], List[Tuple[int, ...]]]:
    """Return generators for A_m and S_m acting on C(m, 2) pairs."""
    pairs = list(combinations(range(m), 2))
    p_idx = {p: i for i, p in enumerate(pairs)}

    def lift(perm_m: Sequence[int]) -> Tuple[int, ...]:
        out = []
        for a, b in pairs:
            na, nb = perm_m[a], perm_m[b]
            if na > nb:
                na, nb = nb, na
            out.append(p_idx[(na, nb)])
        return tuple(out)

    # S_m generators: (0 1) and (0 1 ... m-1)
    s_swap = list(range(m))
    s_swap[0], s_swap[1] = 1, 0
    s_cyc = [(i + 1) % m for i in range(m)]
    # A_m generators: (0 1 2) and (0 1 ... m-1) if m odd else (1 2 ... m-1)
    a_3 = list(range(m))
    a_3[0], a_3[1], a_3[2] = 1, 2, 0
    if m % 2 == 1:
        a_big = s_cyc
    else:
        a_big = [0] + [1 + (i % (m - 1)) for i in range(1, m)]
    return [lift(a_3), lift(a_big)], [lift(s_swap), lift(s_cyc)]


def psl2_11_on_11_gens() -> List[Tuple[int, ...]]:
    """Return generators of PSL(2, 11) (order 660) acting 2-transitively on 11 points.

    Uses the standard action on the 11-point biplane (difference set {1,3,4,5,9} mod 11).
    """
    # x -> x + 1 mod 11
    g1 = tuple((x + 1) % 11 for x in range(11))
    # x -> 3*x mod 11 (order 5, preserves QR mod 11)
    g2 = tuple((3 * x) % 11 for x in range(11))
    # Involution in PSL(2, 11) on 11 points (from standard Mathieu M_11 / biplane automorphism):
    # Check it preserves the 11 blocks B_k = {k + d mod 11 : d in {1,3,4,5,9}}!
    # Known involution fixing 0, 1, 9 (Wait: in biplane, an involution fixes 3 points and swaps 4 pairs):
    # Let's find one directly by checking permutations that preserve the 11 blocks (fast, exact!).
    qr = {1, 3, 4, 5, 9}
    blocks = {frozenset((k + d) % 11 for d in qr) for k in range(11)}
    # A biplane automorphism fixing 0 must map {1,3,4,5,9} (block B_0) to a block, or map B_0 to B_0
    # Actually we can just construct the action of PSL(2,11) on the 11 cosets of A_5 <= PSL(2,11)!
    # Even faster: find an order-2 permutation of 0..10 preserving `blocks` that isn't in <g1, g2>
    # Wait: the map x -> -x does NOT preserve QR mod 11 (since -1 is NQR mod 11).
    # Let's construct PSL(2,11) on 12 points and find the 11 cosets of an A_5 subgroup!
    psl12, _ = psl_pgl_prime_gens(11)
    G = generate_group(psl12, 12, max_size=700)
    assert len(G) == 660
    # Find an element of order 5 and an element of order 2 generating A_5 (order 60)
    ord5 = []
    ord2 = []
    ident = tuple(range(12))
    for g in G:
        g2p = compose(g, g)
        if g != ident and g2p == ident:
            ord2.append(g)
        else:
            g4 = compose(g2p, g2p)
            if g != ident and compose(g4, g) == ident:
                ord5.append(g)
    a5_set = None
    h5 = ord5[0]
    for h2 in ord2:
        sub = generate_group([h5, h2], 12, max_size=65)
        if len(sub) == 60:
            a5_set = set(sub)
            break
    assert a5_set is not None
    # Build right cosets of H = a5_set in G
    cosets: List[frozenset] = []
    coset_of: Dict[Tuple[int, ...], int] = {}
    for g in G:
        if g in coset_of:
            continue
        cid = len(cosets)
        cset = frozenset(compose(h, g) for h in a5_set)
        cosets.append(cset)
        for x in cset:
            coset_of[x] = cid
    assert len(cosets) == 11
    reps = [next(iter(c)) for c in cosets]
    # Action of g on coset H*r -> H*(r*g)
    gens11 = []
    for gen in psl12:
        p11 = tuple(coset_of[compose(r, gen)] for r in reps)
        gens11.append(p11)
    return gens11


def icosahedron_a5_on_12_gens() -> List[Tuple[int, ...]]:
    """Return generators of A_5 (order 60) and A_5 x Z_2 (order 120) on 12 vertices of icosahedron."""
    # Vertices: 0 (north), 1..5 (upper ring), 6..10 (lower ring), 11 (south)
    # 5-fold rotation:
    rot5 = (0, 2, 3, 4, 5, 1, 7, 8, 9, 10, 6, 11)
    # 2-fold rotation swapping 0<->11, 1<->6, etc. (orientation-preserving):
    # Standard icosahedron adjacency:
    # 0 adj 1,2,3,4,5; 11 adj 6,7,8,9,10;
    # upper i (1..5) adj lower i+5 and ((i)%5)+6
    # Antipodal involution (central inversion): 0<->11, 1<->8, 2<->9, 3<->10, 4<->6, 5<->7?
    # Let's check: edge {1, 2} adj to 6 (if 6 adj 1,2), Wait: let lower 6 be between 1 and 2, 7 between 2 and 3, ..., 10 between 5 and 1.
    # Then antipode of 0 is 11; antipode of 1 is 8 (between 3 and 4); 2<->9, 3<->10, 4<->6, 5<->7!
    # Check 3-fold rotation around face (0, 1, 2):
    # 0->1->2->0; neighbors of (0,1,2): 3->6->5->3; 4->10->7->4; 8->9->11->8!
    rot3 = (1, 2, 0, 6, 10, 3, 5, 4, 9, 11, 7, 8)
    antip = (11, 8, 9, 10, 6, 7, 4, 5, 1, 2, 3, 0)
    return [rot5, rot3, antip]


# ---------------------------------------------------------------------------
# Master catalog generator for a given n
# ---------------------------------------------------------------------------

def build_group_catalog(n: int, include_small_cyclic: bool = True) -> List[Tuple[str, List[Tuple[int, ...]]]]:
    """Build a comprehensive list of (name, generators) for groups G <= S_n."""
    catalog: List[Tuple[str, List[Tuple[int, ...]]]] = []

    def add(name: str, gens: Sequence[Sequence[int]]) -> None:
        clean = [verify_permutation(g, n) for g in gens]
        catalog.append((name, clean))

    # 1. Cyclic & Dihedral with f = 0..4 fixed points (and nontrivial actions on fixed points)
    for f in range(0, min(5, n - 2)):
        m = n - f
        rot = cycle_perm(n, list(range(m)))
        d_gens = dihedral_gens(n, 0, m)
        suffix = "" if f == 0 else f"_fix{f}"
        add(f"Z_{m}{suffix}", [rot])
        if m >= 3:
            add(f"D_{m}{suffix}", d_gens)
        # Actions on the fixed points (swap 2, cycle 3, cycle/V4 on 4)
        if f == 2:
            sw = swap_perm(n, m, m + 1)
            add(f"Z_{m}_x_Z2", [rot, sw])
            add(f"Z_{m}_diag_Z2", [compose(rot, sw)])
            if m >= 3:
                add(f"D_{m}_x_Z2", d_gens + [sw])
                add(f"D_{m}_diag_Z2", [d_gens[0], compose(d_gens[1], sw)])
        elif f == 3:
            c3 = cycle_perm(n, [m, m + 1, m + 2])
            sw = swap_perm(n, m, m + 1)
            add(f"Z_{m}_x_Z3", [rot, c3])
            add(f"Z_{m}_diag_Z3", [compose(rot, c3)])
            add(f"Z_{m}_x_S3", [rot, c3, sw])
            if m >= 3:
                add(f"D_{m}_x_Z3", d_gens + [c3])
                add(f"D_{m}_x_S3", d_gens + [c3, sw])
        elif f == 4:
            c4 = cycle_perm(n, [m, m + 1, m + 2, m + 3])
            v1 = multi_cycle_perm(n, [[m, m + 1], [m + 2, m + 3]])
            v2 = multi_cycle_perm(n, [[m, m + 2], [m + 1, m + 3]])
            add(f"Z_{m}_x_Z4", [rot, c4])
            add(f"Z_{m}_x_V4", [rot, v1, v2])

    # 2. Multi-cycle small cyclic & dihedral groups Z_k (k = 2..9) acting as c cycles of length k + fixed
    if include_small_cyclic:
        for k in range(2, min(10, n // 2 + 1)):
            max_c = n // k
            for c in range(2, max_c + 1):
                cycles = [list(range(i * k, (i + 1) * k)) for i in range(c)]
                g_diag = multi_cycle_perm(n, cycles)
                rem = n - c * k
                add(f"Z{k}_c{c}_f{rem}", [g_diag])
                # Dihedral diagonal on c cycles of length k (for k >= 3)
                if k >= 3:
                    ref = list(range(n))
                    for cyc in cycles:
                        for j in range(k):
                            ref[cyc[j]] = cyc[(-j) % k]
                    add(f"D{k}_c{c}_f{rem}", [g_diag, tuple(ref)])
                # Cycle-permuting wreath action (permuting the c blocks cyclically)
                if c >= 2:
                    blk_shift = list(range(n))
                    for bi in range(c):
                        nbi = (bi + 1) % c
                        for j in range(k):
                            blk_shift[bi * k + j] = nbi * k + j
                    add(f"Z{k}_c{c}_shift_f{rem}", [g_diag, tuple(blk_shift)])
                    if c == 2:
                        # Independent Z_k x Z_k on 2 blocks
                        g_b0 = cycle_perm(n, cycles[0])
                        g_b1 = cycle_perm(n, cycles[1])
                        add(f"Z{k}xZ{k}_intrans_f{rem}", [g_b0, g_b1])
                        add(f"Z{k}wrZ2_f{rem}", [g_b0, g_b1, tuple(blk_shift)])

        # Also unequal 2-orbit cycle actions Z_a + Z_b (diagonal and independent)
        for a in range(3, n - 2):
            for b in range(2, min(a, n - a + 1)):
                if a + b > n:
                    continue
                rem = n - a - b
                if rem > 2:
                    continue
                ga = cycle_perm(n, list(range(a)))
                gb = cycle_perm(n, list(range(a, a + b)))
                add(f"Z{a}_plus_Z{b}_diag_f{rem}", [compose(ga, gb)])
                if a <= 10 and b <= 10:
                    add(f"Z{a}_x_Z{b}_intrans_f{rem}", [ga, gb])

    # 3. Transitive direct products Z_a x Z_b (on a*b points) + f fixed points (f = 0..3)
    for f in range(0, 4):
        m = n - f
        if m < 6:
            continue
        suffix = "" if f == 0 else f"_fix{f}"
        for a in range(2, int(math.isqrt(m)) + 1):
            if m % a != 0:
                continue
            b = m // a
            if a == 1 or b == 1:
                continue
            # Grid (i, j) -> i*b + j for i in 0..a-1, j in 0..b-1
            g_row = list(range(n))
            g_col = list(range(n))
            r_row = list(range(n))
            r_col = list(range(n))
            for i in range(a):
                for j in range(b):
                    g_row[i * b + j] = ((i + 1) % a) * b + j
                    g_col[i * b + j] = i * b + ((j + 1) % b)
                    r_row[i * b + j] = ((-i) % a) * b + j
                    r_col[i * b + j] = i * b + ((-j) % b)
            add(f"Z{a}xZ{b}{suffix}", [tuple(g_row), tuple(g_col)])
            if b >= 3:
                add(f"Z{a}xD{b}{suffix}", [tuple(g_row), tuple(g_col), tuple(r_col)])
            if a >= 3:
                add(f"D{a}xZ{b}{suffix}", [tuple(g_row), tuple(r_row), tuple(g_col)])
            if a >= 3 and b >= 3:
                add(f"D{a}xD{b}{suffix}", [tuple(g_row), tuple(r_row), tuple(g_col), tuple(r_col)])
            if a == b:
                # Diagonal transpose (i, j) -> (j, i)
                tr = list(range(n))
                for i in range(a):
                    for j in range(b):
                        tr[i * b + j] = j * b + i
                add(f"Z{a}xZ{b}_tr{suffix}", [tuple(g_row), tuple(g_col), tuple(tr)])

    # 4. Elementary abelian & 3-factor products (Z_2^3, Z_2^2 x Z_3, Z_2^4, Z_3^2, Z_2 x Z_2 x Z_4)
    # Z_2^3 on 8 pts + fixed
    if n >= 8:
        g23 = []
        for bit in range(3):
            p = list(range(n))
            for x in range(8):
                p[x] = x ^ (1 << bit)
            g23.append(tuple(p))
        add(f"Z2_3_fix{n - 8}", g23)
    # Z_2^2 x Z_3 on 12 pts + fixed
    if n >= 12:
        g223 = []
        for bit in range(2):
            p = list(range(n))
            for x in range(4):
                for y in range(3):
                    p[x * 3 + y] = (x ^ (1 << bit)) * 3 + y
            g223.append(tuple(p))
        p3 = list(range(n))
        for x in range(4):
            for y in range(3):
                p3[x * 3 + y] = x * 3 + ((y + 1) % 3)
        g223.append(tuple(p3))
        add(f"Z2_2xZ3_fix{n - 12}", g223)
    # Z_2^4 on 16 pts + fixed
    if n >= 16:
        g24 = []
        for bit in range(4):
            p = list(range(n))
            for x in range(16):
                p[x] = x ^ (1 << bit)
            g24.append(tuple(p))
        add(f"Z2_4_fix{n - 16}", g24)
        # Z_2^2 x Z_4 on 16 pts
        g224 = []
        for bit in range(2):
            p = list(range(n))
            for x in range(4):
                for y in range(4):
                    p[x * 4 + y] = (x ^ (1 << bit)) * 4 + y
            g224.append(tuple(p))
        p4 = list(range(n))
        for x in range(4):
            for y in range(4):
                p4[x * 4 + y] = x * 4 + ((y + 1) % 4)
        g224.append(tuple(p4))
        add(f"Z2_2xZ4_fix{n - 16}", g224)
    # Z_2 x Z_3^2 on 18 pts + fixed
    if n >= 18:
        g233 = []
        p2 = list(range(n))
        p3a = list(range(n))
        p3b = list(range(n))
        for a in range(2):
            for b in range(3):
                for c in range(3):
                    idx = a * 9 + b * 3 + c
                    p2[idx] = (1 - a) * 9 + b * 3 + c
                    p3a[idx] = a * 9 + ((b + 1) % 3) * 3 + c
                    p3b[idx] = a * 9 + b * 3 + ((c + 1) % 3)
        add(f"Z2xZ3_2_fix{n - 18}", [tuple(p2), tuple(p3a), tuple(p3b)])

    # 5. Affine / Frobenius groups Z_p : Z_d for prime p <= n (with 0..3 fixed points)
    for p in (5, 7, 11, 13, 17, 19):
        if p > n or n - p > 3:
            continue
        f = n - p
        suffix = "" if f == 0 else f"_fix{f}"
        g = primitive_root(p)
        trans = tuple([(x + 1) % p for x in range(p)] + list(range(p, n)))
        for d in divisors(p - 1):
            if d == 1:
                continue
            mult = pow(g, (p - 1) // d, p)
            sc = tuple([(mult * x) % p for x in range(p)] + list(range(p, n)))
            add(f"Frob_Z{p}_d{d}{suffix}", [trans, sc])
            # Also with swap on 2 fixed points if f == 2
            if f == 2 and d % 2 == 0:
                sw = swap_perm(n, p, p + 1)
                add(f"Frob_Z{p}_d{d}_diagSwap", [trans, compose(sc, sw)])

    # Prime-power affine groups: GF(8), GF(9), GF(16) (+ 0..3 fixed points)
    for ff in (GF8, GF9, GF16):
        q = ff.q
        if q <= n and n - q <= 3:
            f = n - q
            suffix = "" if f == 0 else f"_fix{f}"
            for name, gens_q in agl1_field_groups(ff):
                add(f"{name}{suffix}", extend_gens(gens_q, q, n))

    # 6. Projective linear groups PSL(2, q), PGL(2, q) on q+1 points (+ 0..2 fixed points)
    for p in (7, 11, 13, 17):
        m = p + 1
        if m <= n and n - m <= 2:
            f = n - m
            suffix = "" if f == 0 else f"_fix{f}"
            psl, pgl = psl_pgl_prime_gens(p)
            add(f"PSL2_{p}{suffix}", extend_gens(psl, m, n))
            add(f"PGL2_{p}{suffix}", extend_gens(pgl, m, n))

    for ff in (GF8, GF9, GF16):
        m = ff.q + 1
        if m <= n and n - m <= 2:
            f = n - m
            suffix = "" if f == 0 else f"_fix{f}"
            psl, pgl, frob = psl_pgl_field_gens(ff)
            add(f"PSL2_{ff.q}{suffix}", extend_gens(psl, m, n))
            add(f"PGL2_{ff.q}{suffix}", extend_gens(pgl, m, n))
            add(f"PGammaL2_{ff.q}{suffix}", extend_gens(pgl + [frob], m, n))

    # 7. Combinatorial / sporadic actions
    # A_5, S_5 on C(5, 2) = 10 pairs (+ 0..2 fixed)
    if 10 <= n <= 12:
        f = n - 10
        suffix = "" if f == 0 else f"_fix{f}"
        a5_10, s5_10 = symmetric_on_pairs_gens(5)
        add(f"A5_on10{suffix}", extend_gens(a5_10, 10, n))
        add(f"S5_on10{suffix}", extend_gens(s5_10, 10, n))
        # Also extract subgroups of A_5 on 10 pairs for n=10
        if n == 10:
            for sname, sgens in extract_subgroups("A5_on10", a5_10, 10, max_group_size=120, max_subgroups=10):
                add(sname, sgens)

    # PSL(2, 11) on 11 points (+ 0..1 fixed)
    if n in (11, 12):
        f = n - 11
        suffix = "" if f == 0 else f"_fix{f}"
        p11 = psl2_11_on_11_gens()
        add(f"PSL2_11_on11{suffix}", extend_gens(p11, 11, n))

    # A_5 / Icosahedron on 12 points (+ 0..2 fixed)
    if 12 <= n <= 14:
        f = n - 12
        suffix = "" if f == 0 else f"_fix{f}"
        ico = icosahedron_a5_on_12_gens()
        add(f"Icos_A5{suffix}", extend_gens(ico[:2], 12, n))
        add(f"Icos_A5xZ2{suffix}", extend_gens(ico, 12, n))
        if n == 12:
            for sname, sgens in extract_subgroups("Icos_A5xZ2", ico, 12, max_group_size=130, max_subgroups=10):
                add(sname, sgens)

    # A_6, S_6 on C(6, 2) = 15 pairs (+ 0..2 fixed)
    if 15 <= n <= 17:
        f = n - 15
        suffix = "" if f == 0 else f"_fix{f}"
        a6_15, s6_15 = symmetric_on_pairs_gens(6)
        add(f"A6_on15{suffix}", extend_gens(a6_15, 15, n))
        add(f"S6_on15{suffix}", extend_gens(s6_15, 15, n))

    # 8. PGammaL(3, 4) stabilizer groups on PG(2, 4) \ D for n = 12, 14, 15, 16, 17, 18, 19
    for name, gens_pg in pg24_stabilizer_groups(n):
        add(name, gens_pg)

    # 9. AG(2, 5) subset symmetries for n = 15..19 (e.g. 3 or 4 parallel lines of 5 pts in Z_5 x Z_5)
    if n == 15:
        # 3 parallel lines of 5 pts: (Z_5 : Z_4) acting on each line, and S_3 permuting 3 lines
        g_t = multi_cycle_perm(15, [[0, 1, 2, 3, 4], [5, 6, 7, 8, 9], [10, 11, 12, 13, 14]])
        g_m = tuple([(2 * (x % 5)) % 5 + 5 * (x // 5) for x in range(15)])
        g_l3 = tuple([(x + 5) % 15 for x in range(15)])
        g_l2 = tuple([(x % 5) + 5 * ({0: 1, 1: 0, 2: 2}[x // 5]) for x in range(15)])
        add("AG25_3lines_F20xZ3", [g_t, g_m, g_l3])
        add("AG25_3lines_F20xS3", [g_t, g_m, g_l3, g_l2])
        # Shear (x, y) -> (x + y, y) on 3 lines y in {0, 1, 2}
        g_sh = tuple([((x % 5) + (x // 5)) % 5 + 5 * (x // 5) for x in range(15)])
        add("AG25_3lines_shear", [g_t, g_sh])
        add("AG25_3lines_shear_m4", [g_t, g_sh, g_m])

    return catalog
