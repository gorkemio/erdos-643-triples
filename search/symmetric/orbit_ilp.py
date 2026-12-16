"""Exact orbit-union 0-1 ILP solver for Erdos #643 (t = 3) avoiding families.

Given a permutation group G <= S_n (specified by generators on 0..n-1), this module
computes the triple orbits O_0, ..., O_{k-1} of G on C([n], 3) and formulates an
exact 0-1 ILP (via HiGHS) maximizing |F| over all G-invariant avoiding families F.

All HiGHS instances explicitly set threads=2 (matching workspace thread limits and
keeping the HiGHS global scheduler thread count consistent).
"""

from __future__ import annotations

import time
from itertools import combinations
from math import comb
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import highspy


def ye_bound(n: int) -> int:
    """Return the star+matching baseline YE(n) = C(n-1, 2) + floor((n-1)/3)."""
    return comb(n - 1, 2) + (n - 1) // 3


def verify_permutation(perm: Sequence[int], n: int) -> Tuple[int, ...]:
    """Validate that perm is a bijection on 0..n-1 and return it as a tuple."""
    if len(perm) != n or set(perm) != set(range(n)):
        raise ValueError(f"Invalid permutation for n={n}: {perm}")
    return tuple(perm)


def compose(p: Tuple[int, ...], q: Tuple[int, ...]) -> Tuple[int, ...]:
    """Return permutation composition (p o q)(x) = p[q[x]]."""
    return tuple(p[q[i]] for i in range(len(p)))


def invert(p: Tuple[int, ...]) -> Tuple[int, ...]:
    """Return the inverse permutation of p."""
    inv = [0] * len(p)
    for i, v in enumerate(p):
        inv[v] = i
    return tuple(inv)


def generate_group(gens: Sequence[Sequence[int]], n: int, max_size: int = 50000) -> List[Tuple[int, ...]]:
    """Generate all elements of <gens> <= S_n by BFS, up to max_size."""
    ident = tuple(range(n))
    clean_gens = [verify_permutation(g, n) for g in gens]
    clean_gens = [g for g in clean_gens if g != ident]
    if not clean_gens:
        return [ident]
    seen = {ident}
    queue = [ident]
    idx = 0
    while idx < len(queue):
        cur = queue[idx]
        idx += 1
        for g in clean_gens:
            nxt = compose(g, cur)
            if nxt not in seen:
                seen.add(nxt)
                queue.append(nxt)
                if len(seen) >= max_size:
                    return queue
    return queue


class TripleSpace:
    """Precomputed triple indexing and 6-set partition lookup for a given n."""

    def __init__(self, n: int) -> None:
        self.n = n
        self.triples: List[Tuple[int, int, int]] = list(combinations(range(n), 3))
        self.num_triples: int = len(self.triples)
        self.masks: List[int] = [(1 << a) | (1 << b) | (1 << c) for a, b, c in self.triples]
        self.mask_to_idx: Dict[int, int] = {m: i for i, m in enumerate(self.masks)}
        self.vertex_triples: List[List[int]] = [[] for _ in range(n)]
        for i, (a, b, c) in enumerate(self.triples):
            self.vertex_triples[a].append(i)
            self.vertex_triples[b].append(i)
            self.vertex_triples[c].append(i)

    def partitions_of_6mask(self, mask6: int) -> List[Tuple[int, int]]:
        """Return the 10 unordered pairs (idxA, idxB) of triple indices partitioning mask6."""
        verts = []
        m = mask6
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        v0, v1, v2, v3, v4, v5 = verts
        m0 = 1 << v0
        rest = (1 << v1, 1 << v2, 1 << v3, 1 << v4, 1 << v5)
        m2i = self.mask_to_idx
        res = []
        for i in range(5):
            mi = m0 | rest[i]
            for j in range(i + 1, 5):
                ma = mi | rest[j]
                mb = mask6 ^ ma
                res.append((m2i[ma], m2i[mb]))
        return res

    def compute_orbits(
        self, gens: Sequence[Sequence[int]]
    ) -> Tuple[List[int], List[List[int]], List[List[int]]]:
        """Compute triple orbits and vertex orbits under <gens>.

        Returns:
            triple_orb: list of length num_triples mapping triple idx -> orbit idx
            orbits: list of orbits, each a sorted list of triple indices
            vertex_orbits: list of vertex orbits, each a sorted list of vertex indices
        """
        n = self.n
        clean_gens = []
        seen_g = set()
        ident = tuple(range(n))
        for g in gens:
            gt = verify_permutation(g, n)
            if gt != ident and gt not in seen_g:
                seen_g.add(gt)
                clean_gens.append(gt)

        # Vertex orbits
        v_orb = [-1] * n
        vertex_orbits: List[List[int]] = []
        for v in range(n):
            if v_orb[v] != -1:
                continue
            oid = len(vertex_orbits)
            comp = [v]
            v_orb[v] = oid
            qi = 0
            while qi < len(comp):
                u = comp[qi]
                qi += 1
                for g in clean_gens:
                    w = g[u]
                    if v_orb[w] == -1:
                        v_orb[w] = oid
                        comp.append(w)
            comp.sort()
            vertex_orbits.append(comp)

        if not clean_gens:
            triple_orb = list(range(self.num_triples))
            orbits = [[i] for i in range(self.num_triples)]
            return triple_orb, orbits, vertex_orbits

        # Precompute generator action on triples
        m2i = self.mask_to_idx
        triples = self.triples
        gen_triple_maps: List[List[int]] = []
        for g in clean_gens:
            g_bits = [1 << g[v] for v in range(n)]
            tmap = [m2i[g_bits[a] | g_bits[b] | g_bits[c]] for a, b, c in triples]
            gen_triple_maps.append(tmap)

        triple_orb = [-1] * self.num_triples
        orbits: List[List[int]] = []
        for t in range(self.num_triples):
            if triple_orb[t] != -1:
                continue
            oid = len(orbits)
            comp = [t]
            triple_orb[t] = oid
            qi = 0
            while qi < len(comp):
                u = comp[qi]
                qi += 1
                for tmap in gen_triple_maps:
                    w = tmap[u]
                    if triple_orb[w] == -1:
                        triple_orb[w] = oid
                        comp.append(w)
            comp.sort()
            orbits.append(comp)

        return triple_orb, orbits, vertex_orbits


_SPACE_CACHE: Dict[int, TripleSpace] = {}


def get_space(n: int) -> TripleSpace:
    """Return cached TripleSpace for n."""
    if n not in _SPACE_CACHE:
        _SPACE_CACHE[n] = TripleSpace(n)
    return _SPACE_CACHE[n]


def orbit_partition_key(orbits: Sequence[Sequence[int]]) -> Tuple[Tuple[int, ...], ...]:
    """Canonical hashable key representing a partition of triples into orbits."""
    return tuple(sorted(tuple(o) for o in orbits))


def extract_orbit_conflicts(
    space: TripleSpace,
    triple_orb: List[int],
    orbits: List[List[int]],
) -> Tuple[List[int], Set[Tuple[int, int]], Set[Tuple[int, int, int]], Set[Tuple[int, int, int, int]], List[Tuple[Tuple[int, int], ...]]]:
    """Compute alive orbits and exact conflict constraints among them.

    Returns:
        alive_orbits: sorted list of original orbit indices that are not self-conflicting
        bad2: set of forbidden pairs (i, j) with i < j (indexed into alive_orbits)
        bad3: set of minimal forbidden triples (i, j, k) with i < j < k
        bad4: set of minimal forbidden 4-tuples from 2-pair signatures
        multi_sigs: deduplicated list of signatures with >= 3 pairs (each pair (u, v), u <= v)
    """
    num_orbs = len(orbits)
    masks = space.masks
    parts_fn = space.partitions_of_6mask

    # Step 1: Eliminate self-conflicting orbits using a single representative per orbit.
    is_alive = [True] * num_orbs
    for oid in range(num_orbs):
        orb = orbits[oid]
        if len(orb) < 4:
            continue
        rep_idx = orb[0]
        rep_mask = masks[rep_idx]
        for b_idx in orb[1:]:
            b_mask = masks[b_idx]
            if rep_mask & b_mask:
                continue
            s_mask = rep_mask | b_mask
            cnt = 0
            for t1, t2 in parts_fn(s_mask):
                if triple_orb[t1] == oid and triple_orb[t2] == oid:
                    cnt += 1
                    if cnt >= 2:
                        is_alive[oid] = False
                        break
            if not is_alive[oid]:
                break

    alive_orbits = [oid for oid in range(num_orbs) if is_alive[oid]]
    old_to_new = [-1] * num_orbs
    for new_id, old_id in enumerate(alive_orbits):
        old_to_new[old_id] = new_id
    num_alive = len(alive_orbits)

    # Map triple -> new alive orbit id (-1 if dead)
    t_new_orb = [old_to_new[triple_orb[t]] for t in range(space.num_triples)]

    # Step 2: Collect unique 6-set signatures by iterating over (rep_i, b) with new_orb(b) >= i.
    # For any forbidden 4-tuple (A, B, C, D) on S, letting i = min orbit index among the 4,
    # applying g in G to send that triple to rep_i yields a 6-set S' = rep_i | b' with orb(b') >= i.
    alive_triples_ge: List[List[int]] = []
    # Build suffix lists of triples with orbit >= i
    triples_by_new = [orbits[old_id] for old_id in alive_orbits]

    seen_s: Set[int] = set()
    bad2: Set[Tuple[int, int]] = set()
    raw_sigs: Set[Tuple[Tuple[int, int], ...]] = set()

    for i in range(num_alive):
        rep_idx = triples_by_new[i][0]
        rep_mask = masks[rep_idx]
        for j in range(i, num_alive):
            for b_idx in triples_by_new[j]:
                b_mask = masks[b_idx]
                if rep_mask & b_mask:
                    continue
                s_mask = rep_mask | b_mask
                if s_mask in seen_s:
                    continue
                seen_s.add(s_mask)

                # Inspect all 10 partitions of s_mask
                pair_counts: Dict[Tuple[int, int], int] = {}
                total_alive_pairs = 0
                for t1, t2 in parts_fn(s_mask):
                    o1 = t_new_orb[t1]
                    if o1 < 0:
                        continue
                    o2 = t_new_orb[t2]
                    if o2 < 0:
                        continue
                    p = (o1, o2) if o1 <= o2 else (o2, o1)
                    pair_counts[p] = pair_counts.get(p, 0) + 1
                    total_alive_pairs += 1

                if total_alive_pairs < 2:
                    continue

                # Any pair appearing >= 2 times on the same 6-set is immediately forbidden
                distinct_pairs = []
                for p, cnt in pair_counts.items():
                    if cnt >= 2:
                        # p[0] != p[1] because self-conflicting orbits were already removed
                        bad2.add(p)
                    else:
                        distinct_pairs.append(p)

                if len(distinct_pairs) >= 2:
                    distinct_pairs.sort()
                    raw_sigs.add(tuple(distinct_pairs))

    # Step 3: Extract bad2 / bad3 from raw_sigs and simplify signatures.
    bad3: Set[Tuple[int, int, int]] = set()
    bad4: Set[Tuple[int, int, int, int]] = set()
    multi_sigs_set: Set[Tuple[Tuple[int, int], ...]] = set()

    # First pass: collect any implicit bad2 from pairs like (a, a) and (a, b) or (a, a) and (b, b)
    for sig in raw_sigs:
        k = len(sig)
        for idx1 in range(k):
            a, b = sig[idx1]
            for idx2 in range(idx1 + 1, k):
                c, d = sig[idx2]
                u = {a, b, c, d}
                lu = len(u)
                if lu == 2:
                    x, y = sorted(u)
                    bad2.add((x, y))
                elif lu == 3:
                    x, y, z = sorted(u)
                    bad3.add((x, y, z))

    # Filter bad3 by removing supersets of bad2
    bad3 = {
        (a, b, c)
        for (a, b, c) in bad3
        if (a, b) not in bad2 and (a, c) not in bad2 and (b, c) not in bad2
    }

    # Filter raw_sigs: drop any pair already forbidden by bad2
    for sig in raw_sigs:
        filt = tuple(p for p in sig if p not in bad2)
        if len(filt) < 2:
            continue
        if len(filt) == 2:
            a, b = filt[0]
            c, d = filt[1]
            u = sorted({a, b, c, d})
            if len(u) == 4:
                x, y, z, w = u
                # Skip if already subsumed by bad2 or bad3
                if (
                    (x, y) not in bad2
                    and (x, z) not in bad2
                    and (x, w) not in bad2
                    and (y, z) not in bad2
                    and (y, w) not in bad2
                    and (z, w) not in bad2
                    and (x, y, z) not in bad3
                    and (x, y, w) not in bad3
                    and (x, z, w) not in bad3
                    and (y, z, w) not in bad3
                ):
                    bad4.add((x, y, z, w))
        else:
            multi_sigs_set.add(filt)

    return alive_orbits, bad2, bad3, bad4, sorted(multi_sigs_set)


def solve_orbit_ilp(
    n: int,
    gens: Sequence[Sequence[int]],
    time_limit: float = 30.0,
    forbid_full_star: bool = False,
    min_edges: Optional[int] = None,
    threads: int = 2,
    verbose: bool = False,
    fixed_orbits_on: Optional[Sequence[int]] = None,
    fixed_orbits_off: Optional[Sequence[int]] = None,
    hamming_center: Optional[Sequence[int]] = None,
    hamming_radius: Optional[int] = None,
) -> Dict:
    """Solve the exact orbit-union ILP for group <gens> on [n].

    Args:
        n: number of vertices
        gens: group generators (permutations of 0..n-1)
        time_limit: HiGHS time limit in seconds
        forbid_full_star: if True, add deg(v) <= C(n-1, 2) - 1 for every vertex v
        min_edges: optional lower bound sum |O_i| x_i >= min_edges
        threads: HiGHS thread count (keep fixed at 2)
        verbose: print HiGHS log if True
        fixed_orbits_on: optional original orbit indices forced to 1
        fixed_orbits_off: optional original orbit indices forced to 0
        hamming_center: optional 0/1 vector over original orbits for local branching
        hamming_radius: max number of orbit flips from hamming_center

    Returns:
        dict with status, edges, edge_count, upper_bound, num_orbits, num_alive,
        elapsed, degree_sequence, max_degree, is_full_star, selected_orbits, etc.
    """
    t0 = time.perf_counter()
    space = get_space(n)
    triple_orb, orbits, vertex_orbits = space.compute_orbits(gens)
    alive_orbits, bad2, bad3, bad4, multi_sigs = extract_orbit_conflicts(space, triple_orb, orbits)

    num_orbs = len(orbits)
    num_alive = len(alive_orbits)
    old_to_new = {old_id: new_id for new_id, old_id in enumerate(alive_orbits)}

    t_build = time.perf_counter()

    if num_alive == 0:
        return {
            "n": n,
            "status": "OPTIMAL",
            "edge_count": 0,
            "upper_bound": 0.0,
            "edges": [],
            "num_orbits": num_orbs,
            "num_alive": 0,
            "num_vars": 0,
            "num_rows": 0,
            "build_sec": t_build - t0,
            "solve_sec": 0.0,
            "elapsed": time.perf_counter() - t0,
            "degree_sequence": [0] * n,
            "max_degree": 0,
            "is_full_star": False,
            "selected_orbits": [],
        }

    h = highspy.Highs()
    h.setOptionValue("threads", int(threads))
    h.setOptionValue("output_flag", bool(verbose))
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 1e-6)
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)

    inf = highspy.kHighsInf

    # Binary variables x_0 .. x_{num_alive - 1}
    weights = [float(len(orbits[old_id])) for old_id in alive_orbits]
    lbs = [0.0] * num_alive
    ubs = [1.0] * num_alive

    if fixed_orbits_on:
        for old_id in fixed_orbits_on:
            if old_id not in old_to_new:
                # Forced a dead orbit -> immediately infeasible
                return {
                    "n": n,
                    "status": "INFEASIBLE",
                    "edge_count": 0,
                    "upper_bound": 0.0,
                    "edges": [],
                    "num_orbits": num_orbs,
                    "num_alive": num_alive,
                    "num_vars": num_alive,
                    "num_rows": 0,
                    "build_sec": t_build - t0,
                    "solve_sec": 0.0,
                    "elapsed": time.perf_counter() - t0,
                    "degree_sequence": [0] * n,
                    "max_degree": 0,
                    "is_full_star": False,
                    "selected_orbits": [],
                }
            lbs[old_to_new[old_id]] = 1.0

    if fixed_orbits_off:
        for old_id in fixed_orbits_off:
            if old_id in old_to_new:
                ubs[old_to_new[old_id]] = 0.0

    # Auxiliary continuous pair variables p_{u,v} for u < v occurring in multi_sigs
    pair_to_var: Dict[Tuple[int, int], int] = {}
    for sig in multi_sigs:
        for u, v in sig:
            if u < v and (u, v) not in pair_to_var:
                pair_to_var[(u, v)] = num_alive + len(pair_to_var)

    num_pair_vars = len(pair_to_var)
    num_vars = num_alive + num_pair_vars

    all_costs = weights + [0.0] * num_pair_vars
    all_lbs = lbs + [0.0] * num_pair_vars
    all_ubs = ubs + [1.0] * num_pair_vars
    h.addVars(num_vars, all_lbs, all_ubs)
    h.changeColsCost(num_vars, list(range(num_vars)), all_costs)
    h.changeColsIntegrality(
        num_alive,
        list(range(num_alive)),
        [highspy.HighsVarType.kInteger] * num_alive,
    )

    # Assemble sparse rows in CSR format for fast batch addition
    row_lower: List[float] = []
    row_upper: List[float] = []
    starts: List[int] = [0]
    indices: List[int] = []
    values: List[float] = []

    def add_row(cols: Sequence[int], vals: Sequence[float], lo: float, hi: float) -> None:
        row_lower.append(lo)
        row_upper.append(hi)
        indices.extend(cols)
        values.extend(vals)
        starts.append(len(indices))

    # Pair linearization: x_u + x_v - p_{u,v} <= 1
    for (u, v), pvar in pair_to_var.items():
        add_row((u, v, pvar), (1.0, 1.0, -1.0), -inf, 1.0)

    # Size-2 conflicts: x_u + x_v <= 1
    for u, v in bad2:
        add_row((u, v), (1.0, 1.0), -inf, 1.0)

    # Size-3 conflicts: x_a + x_b + x_c <= 2
    for a, b, c in bad3:
        add_row((a, b, c), (1.0, 1.0, 1.0), -inf, 2.0)

    # Size-4 conflicts from 2-pair signatures: x_a + x_b + x_c + x_d <= 3
    for a, b, c, d in bad4:
        add_row((a, b, c, d), (1.0, 1.0, 1.0, 1.0), -inf, 3.0)

    # Multi-pair signatures: sum_{(u,v) in sig} p_{u,v} <= 1 (with p_{u,u} = x_u)
    for sig in multi_sigs:
        # Handle potential duplicate var only if impossible (sig has distinct pairs)
        cols = []
        vals = []
        for u, v in sig:
            cols.append(u if u == v else pair_to_var[(u, v)])
            vals.append(1.0)
        add_row(cols, vals, -inf, 1.0)

    # Optional no-full-star constraints: one per vertex orbit representative v
    max_star_deg = comb(n - 1, 2)
    if forbid_full_star:
        for vorb in vertex_orbits:
            v = vorb[0]
            counts: Dict[int, int] = {}
            for tidx in space.vertex_triples[v]:
                old_o = triple_orb[tidx]
                if old_o in old_to_new:
                    nid = old_to_new[old_o]
                    counts[nid] = counts.get(nid, 0) + 1
            if counts:
                cols = sorted(counts.keys())
                vals = [float(counts[c]) for c in cols]
                add_row(cols, vals, -inf, float(max_star_deg - 1))

    # Optional lower bound on total edges
    if min_edges is not None:
        add_row(list(range(num_alive)), weights, float(min_edges), inf)

    # Optional local branching around hamming_center
    if hamming_center is not None and hamming_radius is not None:
        cols = []
        vals = []
        rhs = float(hamming_radius)
        for nid, old_id in enumerate(alive_orbits):
            if hamming_center[old_id] == 1:
                # contribution (1 - x_nid) -> -x_nid, shift rhs by -1
                cols.append(nid)
                vals.append(-1.0)
                rhs -= 1.0
            else:
                cols.append(nid)
                vals.append(1.0)
        add_row(cols, vals, -inf, rhs)

    num_rows = len(row_lower)
    if num_rows > 0:
        h.addRows(num_rows, row_lower, row_upper, len(indices), starts[:-1], indices, values)

    t_model = time.perf_counter()
    h.run()
    t_solve = time.perf_counter()

    model_status = h.getModelStatus()
    status_str = h.modelStatusToString(model_status)
    info = h.getInfo()

    edges: List[List[int]] = []
    selected_orbits: List[int] = []
    deg = [0] * n
    edge_count = 0

    has_sol = info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible
    if has_sol:
        sol = h.getSolution().col_value
        for nid in range(num_alive):
            if sol[nid] > 0.5:
                old_id = alive_orbits[nid]
                selected_orbits.append(old_id)
                for tidx in orbits[old_id]:
                    a, b, c = space.triples[tidx]
                    edges.append([a, b, c])
                    deg[a] += 1
                    deg[b] += 1
                    deg[c] += 1
        edges.sort()
        edge_count = len(edges)

    upper_bound = float(info.mip_dual_bound) if hasattr(info, "mip_dual_bound") else float("nan")
    deg_seq = sorted(deg, reverse=True)
    max_deg = deg_seq[0] if deg_seq else 0

    return {
        "n": n,
        "status": status_str,
        "edge_count": edge_count,
        "upper_bound": upper_bound,
        "edges": edges,
        "num_orbits": num_orbs,
        "num_alive": num_alive,
        "num_vars": num_vars,
        "num_rows": num_rows,
        "num_bad2": len(bad2),
        "num_bad3": len(bad3),
        "num_bad4": len(bad4),
        "num_multi_sigs": len(multi_sigs),
        "build_sec": round(t_model - t0, 4),
        "solve_sec": round(t_solve - t_model, 4),
        "elapsed": round(t_solve - t0, 4),
        "degree_sequence": deg_seq,
        "max_degree": max_deg,
        "is_full_star": max_deg == max_star_deg,
        "selected_orbits": selected_orbits,
    }


def solve_fixed_subset_ilp(
    n: int,
    base_edges: Sequence[Sequence[int]],
    free_triples: Sequence[int],
    time_limit: float = 15.0,
    forbid_full_star: bool = False,
    threads: int = 2,
    verbose: bool = False,
) -> Dict:
    """Asymmetric 2-step symmetry breaking: fix edges outside free_triples, optimize free_triples.

    Keeps all edges in base_edges whose triple index is NOT in free_triples fixed to 1,
    all non-edges outside free_triples fixed to 0, and solves the exact asymmetric 0-1 ILP
    over binary variables for triples in free_triples.
    """
    t0 = time.perf_counter()
    space = get_space(n)
    m2i = space.mask_to_idx
    masks = space.masks
    parts_fn = space.partitions_of_6mask

    free_set = set(free_triples)
    base_idx = {m2i[(1 << e[0]) | (1 << e[1]) | (1 << e[2])] for e in base_edges}
    fixed_on = sorted(base_idx - free_set)
    fixed_on_set = set(fixed_on)
    free_list = sorted(free_set)
    free_to_var = {tidx: i for i, tidx in enumerate(free_list)}
    num_free = len(free_list)

    # First check fixed-fixed pairs to know which 6-sets already have a fixed pair!
    fixed_pair_6sets: Set[int] = set()
    for i in range(len(fixed_on)):
        ma = masks[fixed_on[i]]
        for j in range(i + 1, len(fixed_on)):
            mb = masks[fixed_on[j]]
            if not (ma & mb):
                fixed_pair_6sets.add(ma | mb)

    # Identify all 6-sets touched by at least one free triple paired with a fixed_on or free triple
    alive_free = [True] * num_free
    seen_s: Set[int] = set()
    bad2: Set[Tuple[int, int]] = set()
    bad3: Set[Tuple[int, int, int]] = set()
    bad4: Set[Tuple[int, int, int, int]] = set()
    multi_sigs_set: Set[Tuple[Tuple[int, int], ...]] = set()

    # Check (free, fixed_on) and (free, free) pairs
    for vi, tidx in enumerate(free_list):
        if not alive_free[vi]:
            continue
        ma = masks[tidx]
        # Pair with fixed_on
        for fidx in fixed_on:
            mb = masks[fidx]
            if ma & mb:
                continue
            s_mask = ma | mb
            if s_mask in fixed_pair_6sets:
                # Adding tidx would create a second disjoint pair on s_mask!
                alive_free[vi] = False
                break
            seen_s.add(s_mask)
        if not alive_free[vi]:
            continue
        # Pair with other free triples
        for vj in range(vi + 1, num_free):
            mb = masks[free_list[vj]]
            if ma & mb:
                continue
            s_mask = ma | mb
            if s_mask in fixed_pair_6sets:
                # Cannot select both vi and vj
                bad2.add((vi, vj))
            else:
                seen_s.add(s_mask)

    # Inspect every touched 6-set that does NOT already have a fixed-fixed pair
    for s_mask in seen_s:
        if s_mask in fixed_pair_6sets:
            continue
        # Collect pairs of type (free, fixed_on) -> single var (v,), and (free, free) -> (u, v)
        single_vars: List[int] = []
        free_pairs: List[Tuple[int, int]] = []
        for t1, t2 in parts_fn(s_mask):
            f1 = t1 in fixed_on_set
            f2 = t2 in fixed_on_set
            if f1 and f2:
                # Should have been in fixed_pair_6sets
                continue
            v1 = free_to_var.get(t1, -1)
            v2 = free_to_var.get(t2, -1)
            if v1 >= 0 and not alive_free[v1]:
                v1 = -1
            if v2 >= 0 and not alive_free[v2]:
                v2 = -1
            if f1 and v2 >= 0:
                single_vars.append(v2)
            elif f2 and v1 >= 0:
                single_vars.append(v1)
            elif v1 >= 0 and v2 >= 0:
                p = (v1, v2) if v1 < v2 else (v2, v1)
                if p not in bad2:
                    free_pairs.append(p)

        total_items = len(single_vars) + len(free_pairs)
        if total_items < 2:
            continue

        # Represent single var v as (v, v) so we reuse the exact same encoding!
        sig_list = [(v, v) for v in sorted(set(single_vars))] + sorted(free_pairs)
        if len(sig_list) < 2:
            continue

        # Any pair of single vars -> bad2; single var + free pair -> bad3
        for idx1 in range(len(sig_list)):
            a, b = sig_list[idx1]
            for idx2 in range(idx1 + 1, len(sig_list)):
                c, d = sig_list[idx2]
                u = {a, b, c, d}
                if len(u) == 2:
                    x, y = sorted(u)
                    bad2.add((x, y))
                elif len(u) == 3:
                    x, y, z = sorted(u)
                    bad3.add((x, y, z))

        if len(sig_list) == 2:
            a, b = sig_list[0]
            c, d = sig_list[1]
            u = sorted({a, b, c, d})
            if len(u) == 4:
                bad4.add(tuple(u))  # type: ignore[arg-type]
        else:
            multi_sigs_set.add(tuple(sig_list))

    # Build HiGHS model over alive free variables
    alive_idx = [vi for vi in range(num_free) if alive_free[vi]]
    old_to_new = {vi: i for i, vi in enumerate(alive_idx)}
    na = len(alive_idx)

    # Remap constraints
    r_bad2 = {
        (min(old_to_new[u], old_to_new[v]), max(old_to_new[u], old_to_new[v]))
        for u, v in bad2
        if u in old_to_new and v in old_to_new
    }
    r_bad3 = set()
    for a, b, c in bad3:
        if a in old_to_new and b in old_to_new and c in old_to_new:
            x, y, z = sorted((old_to_new[a], old_to_new[b], old_to_new[c]))
            if (x, y) not in r_bad2 and (x, z) not in r_bad2 and (y, z) not in r_bad2:
                r_bad3.add((x, y, z))
    r_bad4 = set()
    for a, b, c, d in bad4:
        if a in old_to_new and b in old_to_new and c in old_to_new and d in old_to_new:
            x, y, z, w = sorted((old_to_new[a], old_to_new[b], old_to_new[c], old_to_new[d]))
            if (
                (x, y) not in r_bad2
                and (x, z) not in r_bad2
                and (x, w) not in r_bad2
                and (y, z) not in r_bad2
                and (y, w) not in r_bad2
                and (z, w) not in r_bad2
                and (x, y, z) not in r_bad3
                and (x, y, w) not in r_bad3
                and (x, z, w) not in r_bad3
                and (y, z, w) not in r_bad3
            ):
                r_bad4.add((x, y, z, w))

    r_multi: List[Tuple[Tuple[int, int], ...]] = []
    seen_rm = set()
    for sig in multi_sigs_set:
        filt = []
        for u, v in sig:
            if u not in old_to_new or v not in old_to_new:
                continue
            nu, nv = old_to_new[u], old_to_new[v]
            p = (nu, nv) if nu <= nv else (nv, nu)
            if p[0] < p[1] and p in r_bad2:
                continue
            filt.append(p)
        if len(filt) >= 3:
            tf = tuple(sorted(set(filt)))
            if len(tf) >= 3 and tf not in seen_rm:
                seen_rm.add(tf)
                r_multi.append(tf)
        elif len(filt) == 2:
            a, b = filt[0]
            c, d = filt[1]
            u = sorted({a, b, c, d})
            if len(u) == 4:
                r_bad4.add(tuple(u))  # type: ignore[arg-type]

    h = highspy.Highs()
    h.setOptionValue("threads", int(threads))
    h.setOptionValue("output_flag", bool(verbose))
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 1e-6)
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    inf = highspy.kHighsInf

    pair_to_var: Dict[Tuple[int, int], int] = {}
    for sig in r_multi:
        for u, v in sig:
            if u < v and (u, v) not in pair_to_var:
                pair_to_var[(u, v)] = na + len(pair_to_var)

    nvars = na + len(pair_to_var)
    if na > 0:
        h.addVars(nvars, [0.0] * nvars, [1.0] * nvars)
        h.changeColsCost(nvars, list(range(nvars)), [1.0] * na + [0.0] * len(pair_to_var))
        h.changeColsIntegrality(na, list(range(na)), [highspy.HighsVarType.kInteger] * na)

        row_lower: List[float] = []
        row_upper: List[float] = []
        starts: List[int] = [0]
        indices: List[int] = []
        values: List[float] = []

        def add_row(cols: Sequence[int], vals: Sequence[float], lo: float, hi: float) -> None:
            row_lower.append(lo)
            row_upper.append(hi)
            indices.extend(cols)
            values.extend(vals)
            starts.append(len(indices))

        for (u, v), pvar in pair_to_var.items():
            add_row((u, v, pvar), (1.0, 1.0, -1.0), -inf, 1.0)
        for u, v in r_bad2:
            add_row((u, v), (1.0, 1.0), -inf, 1.0)
        for a, b, c in r_bad3:
            add_row((a, b, c), (1.0, 1.0, 1.0), -inf, 2.0)
        for a, b, c, d in r_bad4:
            add_row((a, b, c, d), (1.0, 1.0, 1.0, 1.0), -inf, 3.0)
        for sig in r_multi:
            cols = [u if u == v else pair_to_var[(u, v)] for u, v in sig]
            add_row(cols, [1.0] * len(cols), -inf, 1.0)

        max_star_deg = comb(n - 1, 2)
        if forbid_full_star:
            fixed_deg = [0] * n
            for fidx in fixed_on:
                for v in space.triples[fidx]:
                    fixed_deg[v] += 1
            for v in range(n):
                cols = []
                for nid, vi in enumerate(alive_idx):
                    if v in space.triples[free_list[vi]]:
                        cols.append(nid)
                rem = max_star_deg - 1 - fixed_deg[v]
                if cols:
                    add_row(cols, [1.0] * len(cols), -inf, float(rem))
                elif rem < 0:
                    # Already a full star in fixed_on
                    return {
                        "n": n,
                        "status": "INFEASIBLE",
                        "edge_count": 0,
                        "edges": [],
                        "elapsed": round(time.perf_counter() - t0, 4),
                    }

        if row_lower:
            h.addRows(len(row_lower), row_lower, row_upper, len(indices), starts[:-1], indices, values)

        h.run()
        status_str = h.modelStatusToString(h.getModelStatus())
        info = h.getInfo()
        has_sol = info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible
        chosen_free = []
        if has_sol:
            sol = h.getSolution().col_value
            for nid in range(na):
                if sol[nid] > 0.5:
                    chosen_free.append(free_list[alive_idx[nid]])
    else:
        status_str = "Optimal"
        has_sol = True
        chosen_free = []

    edges = [list(space.triples[i]) for i in fixed_on] + [list(space.triples[i]) for i in chosen_free]
    edges.sort()
    deg = [0] * n
    for a, b, c in edges:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
    deg_seq = sorted(deg, reverse=True)
    max_deg = deg_seq[0] if deg_seq else 0

    return {
        "n": n,
        "status": status_str,
        "edge_count": len(edges) if has_sol else 0,
        "edges": edges if has_sol else [],
        "num_fixed": len(fixed_on),
        "num_free_alive": na,
        "elapsed": round(time.perf_counter() - t0, 4),
        "degree_sequence": deg_seq,
        "max_degree": max_deg,
        "is_full_star": max_deg == comb(n - 1, 2),
    }
