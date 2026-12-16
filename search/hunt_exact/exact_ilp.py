"""Exact HiGHS 0-1 ILP models and isomorphism utilities for STEP H2 (n <= 9).

Studies the inequality of [Z26] Theorem 1.3:
    V(H) = 2|E(H)| - |shadow(H)| - |D(H)| <= 0
for avoiding 3-uniform hypergraphs H on [n] = {0, ..., n - 1}.

All avoidance, shadow, and D(H) definitions follow PROBLEM.md sections 1 and 8.
No inequality or bound derived from [HMY26] or [Z26] is ever added to any model.
Only certified exact g_3(k) bounds from ledger/LOGBOOK.md (Lemma 2 / G_k) and
exact elementary combinatorial identities or explicit query constraints (such as
non-emptiness, full support, or exact no-good cuts) are used.
"""
from __future__ import annotations

from collections import Counter
from itertools import combinations, permutations
import json
import os
import time
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import highspy
import numpy as np

Triple = Tuple[int, int, int]
Pair = Tuple[int, int]

# Certified exact g_3(k) values from PROBLEM.md section 2 and ledger/LOGBOOK.md.
CERTIFIED_G: Dict[int, int] = {
    3: 1,
    4: 4,
    5: 10,
    6: 11,
    7: 17,
    8: 23,
    9: 30,
}

_INT_TOL = 1e-5
_OPT_GAP_TOL = 1e-6


def _check_highs(status: highspy.HighsStatus, action: str) -> None:
    if status == highspy.HighsStatus.kError:
        raise RuntimeError(f"HiGHS returned kError during {action}")


def enumerate_triples(n: int) -> List[Triple]:
    """Return all 3-subsets of [n] in lexicographical order."""
    if n < 3:
        return []
    return list(combinations(range(n), 3))


def enumerate_pairs(n: int) -> List[Pair]:
    """Return all 2-subsets of [n] in lexicographical order."""
    if n < 2:
        return []
    return list(combinations(range(n), 2))


def is_avoiding(n: int, edges: Iterable[Iterable[int]]) -> bool:
    """Return True iff the 3-uniform family `edges` on [n] is avoiding."""
    triples: List[Triple] = []
    seen: Set[Triple] = set()
    for e in edges:
        t = tuple(sorted(int(v) for v in e))
        if len(t) != 3 or len(set(t)) != 3 or t[0] < 0 or t[2] >= n:
            return False
        if t in seen:
            return False
        seen.add(t)
        triples.append(t)  # type: ignore[arg-type]

    unions: Dict[Tuple[int, ...], Tuple[Triple, Triple]] = {}
    m = len(triples)
    for i in range(m):
        a = triples[i]
        a_set = set(a)
        for j in range(i + 1, m):
            b = triples[j]
            if a_set.isdisjoint(b):
                u = tuple(sorted(a + b))
                if u in unions:
                    return False
                unions[u] = (a, b)
    return True


def compute_stats(edges: Iterable[Iterable[int]]) -> Tuple[int, int, int, int]:
    """Return exact (|E|, |shadow(H)|, |D(H)|, V(H)) for a 3-uniform family."""
    fam: Set[Triple] = {tuple(sorted(int(v) for v in e)) for e in edges}  # type: ignore[misc]
    shadow: Set[Pair] = set()
    link: Dict[Pair, List[int]] = {}
    for u, v, w in fam:
        shadow.add((u, v))
        shadow.add((u, w))
        shadow.add((v, w))
        link.setdefault((v, w), []).append(u)
        link.setdefault((u, w), []).append(v)
        link.setdefault((u, v), []).append(w)
    d_set: Set[Pair] = set()
    for verts in link.values():
        if len(verts) >= 2:
            verts_sorted = sorted(verts)
            for p in combinations(verts_sorted, 2):
                d_set.add(p)
    e_cnt = len(fam)
    s_cnt = len(shadow)
    d_cnt = len(d_set)
    return e_cnt, s_cnt, d_cnt, 2 * e_cnt - s_cnt - d_cnt


def canonical_form(n: int, edges: Iterable[Iterable[int]]) -> Tuple[Triple, ...]:
    """Compute the exact lexicographically smallest relabeling of `edges` on [n].

    Uses exact isomorphism-invariant vertex partitioning (vertex degree,
    sorted multiset of incident pair co-degrees, and 1-step neighbor degree
    signatures) to prune permutations while guaranteeing exactness across all
    valid bijections on [n].
    """
    fam: Set[Triple] = {tuple(sorted(int(v) for v in e)) for e in edges}  # type: ignore[misc]
    if not fam:
        return ()

    # Vertex degrees and pair co-degrees.
    deg = [0] * n
    pair_deg: Dict[Pair, int] = {}
    inc_pairs: List[List[Pair]] = [[] for _ in range(n)]
    for u, v, w in fam:
        deg[u] += 1
        deg[v] += 1
        deg[w] += 1
        for p in ((u, v), (u, w), (v, w)):
            pair_deg[p] = pair_deg.get(p, 0) + 1
    for (u, v), c in pair_deg.items():
        inc_pairs[u].append((v, c))
        inc_pairs[v].append((u, c))

    # Build an exact isomorphism-invariant color for each vertex.
    # Round 1: degree + sorted incident pair co-degrees.
    color1 = [
        (deg[v], tuple(sorted(c for _, c in inc_pairs[v])))
        for v in range(n)
    ]
    # Round 2: refine by sorted neighbor (color1, co-degree) pairs.
    color2 = [
        (
            color1[v],
            tuple(sorted((color1[u], c) for u, c in inc_pairs[v])),
        )
        for v in range(n)
    ]

    # Sort color classes in descending order of color2 so active vertices map
    # to small labels {0, ..., k-1} and isolated vertices map to {k, ..., n-1}.
    unique_colors = sorted(set(color2), reverse=True)
    groups: List[List[int]] = [
        [v for v in range(n) if color2[v] == col]
        for col in unique_colors
    ]

    # For small n <= 9, if the product of group factorials is moderate, enumerate
    # all permutations preserving the ordered color partition.
    # Note: fixing the order of color classes (descending color2) is a canonical
    # tie-breaker: two hypergraphs are isomorphic iff their ordered color2
    # sequences are identical and their canonical forms under class-preserving
    # permutations coincide!
    # Wait: isolated vertices (deg == 0) always form the last group and any
    # permutation of isolated vertices fixes the edge set identically, so we
    # only permute non-isolated groups!
    active_groups: List[List[int]] = []
    iso_group: List[int] = []
    for g in groups:
        if deg[g[0]] == 0:
            iso_group.extend(g)
        else:
            active_groups.append(g)

    def _gen_perms(group_idx: int, prefix: List[int]) -> Iterable[List[int]]:
        if group_idx == len(active_groups):
            yield prefix + iso_group
            return
        for perm in permutations(active_groups[group_idx]):
            yield from _gen_perms(group_idx + 1, prefix + list(perm))

    best: Optional[Tuple[Triple, ...]] = None
    fam_list = list(fam)
    for order in _gen_perms(0, []):
        # order[new_label] = old_vertex -> inv[old_vertex] = new_label
        inv = [0] * n
        for new_v, old_v in enumerate(order):
            inv[old_v] = new_v
        relabeled = tuple(
            sorted(
                tuple(sorted((inv[u], inv[v], inv[w])))
                for u, v, w in fam_list
            )
        )
        if best is None or relabeled < best:
            best = relabeled  # type: ignore[assignment]
    assert best is not None
    return best


def all_labeled_copies(
    n: int,
    edges: Iterable[Iterable[int]],
    *,
    sort_only: bool = False,
) -> List[Tuple[Triple, ...]]:
    """Return all distinct labeled copies of `edges` on [n] (optionally SORT-compliant).

    When `sort_only=True`, returns only relabelings satisfying
    deg(0) >= deg(1) >= ... >= deg(n - 1).
    """
    fam: List[Triple] = sorted({tuple(sorted(int(v) for v in e)) for e in edges})  # type: ignore[misc]
    if not fam:
        return [()]

    deg = [0] * n
    for u, v, w in fam:
        deg[u] += 1
        deg[v] += 1
        deg[w] += 1

    copies: Set[Tuple[Triple, ...]] = set()
    if sort_only:
        # Only permutations mapping vertices of equal degree into their fixed
        # degree-sorted slots can satisfy deg(0) >= ... >= deg(n-1).
        deg_groups: Dict[int, List[int]] = {}
        for v in range(n):
            deg_groups.setdefault(deg[v], []).append(v)
        ordered_groups = [deg_groups[d] for d in sorted(deg_groups, reverse=True)]

        def _gen_sort(idx: int, prefix: List[int]) -> Iterable[List[int]]:
            if idx == len(ordered_groups):
                yield prefix
                return
            g = ordered_groups[idx]
            if deg[g[0]] == 0:
                # Permuting isolated vertices does not change the labeled edge set.
                yield from _gen_sort(idx + 1, prefix + g)
            else:
                for p in permutations(g):
                    yield from _gen_sort(idx + 1, prefix + list(p))

        for order in _gen_sort(0, []):
            inv = [0] * n
            for new_v, old_v in enumerate(order):
                inv[old_v] = new_v
            relabeled = tuple(
                sorted(
                    tuple(sorted((inv[u], inv[v], inv[w])))
                    for u, v, w in fam
                )
            )
            copies.add(relabeled)  # type: ignore[arg-type]
    else:
        # Full orbit under S_n: choose ordered active vertices into [n].
        active = [v for v in range(n) if deg[v] > 0]
        k = len(active)
        for target_subset in combinations(range(n), k):
            for target_perm in permutations(target_subset):
                mapping = {active[i]: target_perm[i] for i in range(k)}
                relabeled = tuple(
                    sorted(
                        tuple(sorted((mapping[u], mapping[v], mapping[w])))
                        for u, v, w in fam
                    )
                )
                copies.add(relabeled)  # type: ignore[arg-type]
    return sorted(copies)


def describe_structure(n: int, edges: Sequence[Triple]) -> Dict[str, object]:
    """Compute human-readable combinatorial invariants for a 3-uniform family."""
    e_cnt, s_cnt, d_cnt, v_val = compute_stats(edges)
    deg = [0] * n
    pair_deg: Dict[Pair, int] = {}
    adj: Dict[int, Set[int]] = {v: set() for v in range(n)}
    for u, v, w in edges:
        deg[u] += 1
        deg[v] += 1
        deg[w] += 1
        for a, b in ((u, v), (u, w), (v, w)):
            pair_deg[(a, b)] = pair_deg.get((a, b), 0) + 1
            adj[a].add(b)
            adj[b].add(a)

    active_verts = [v for v in range(n) if deg[v] > 0]
    isolated_count = n - len(active_verts)

    # Connected components of the 2-section (shadow graph) on active vertices.
    visited: Set[int] = set()
    components: List[List[int]] = []
    for v in active_verts:
        if v not in visited:
            comp: List[int] = []
            stack = [v]
            visited.add(v)
            while stack:
                cur = stack.pop()
                comp.append(cur)
                for nxt in adj[cur]:
                    if nxt not in visited:
                        visited.add(nxt)
                        stack.append(nxt)
            components.append(sorted(comp))

    # Find maximal K_5 cliques contained in edges.
    edge_set = set(edges)
    k5_blocks: List[Tuple[int, ...]] = []
    for sub in combinations(active_verts, 5):
        if all(t in edge_set for t in combinations(sub, 3)):
            k5_blocks.append(sub)
    k5_edges: Set[Triple] = set()
    for b in k5_blocks:
        for t in combinations(b, 3):
            k5_edges.add(t)  # type: ignore[arg-type]
    is_k5_union = (len(k5_blocks) > 0 and k5_edges == edge_set)

    # Check if every pair in D(H) is in shadow(H) or outside.
    shadow_set = set(pair_deg.keys())
    link: Dict[Pair, List[int]] = {}
    for u, v, w in edges:
        link.setdefault((v, w), []).append(u)
        link.setdefault((u, w), []).append(v)
        link.setdefault((u, v), []).append(w)
    d_set: Set[Pair] = set()
    for vs in link.values():
        for p in combinations(sorted(vs), 2):
            d_set.add(p)

    # Identify structure label.
    if e_cnt == 0:
        label = f"empty on n={n}"
    elif is_k5_union:
        if len(k5_blocks) == 1:
            label = f"K_5 + {isolated_count} isolated" if isolated_count > 0 else "K_5"
        else:
            inter_sizes = [
                len(set(a) & set(b)) for a, b in combinations(k5_blocks, 2)
            ]
            label = (
                f"union of {len(k5_blocks)} K_5 blocks "
                f"(pairwise intersections {sorted(inter_sizes)}) + {isolated_count} isolated"
            )
    elif e_cnt == 1:
        label = f"single edge K_3 + {isolated_count} isolated"
    else:
        max_d = max(deg)
        star_deg = (n - 1) * (n - 2) // 2
        if max_d == star_deg:
            extra = e_cnt - star_deg
            label = f"full star + {extra} matching edges"
        else:
            label = (
                f"support={len(active_verts)}/{n}, comps={[len(c) for c in components]}, "
                f"deg_seq={sorted(deg, reverse=True)}, k5_blocks={len(k5_blocks)}"
            )

    return {
        "n": n,
        "edges_count": e_cnt,
        "shadow_count": s_cnt,
        "d_count": d_cnt,
        "v_value": v_val,
        "support_size": len(active_verts),
        "isolated_count": isolated_count,
        "degree_sequence": sorted(deg, reverse=True),
        "codegree_hist": dict(sorted(Counter(pair_deg.values()).items())),
        "component_sizes": sorted([len(c) for c in components], reverse=True),
        "k5_block_count": len(k5_blocks),
        "is_k5_union": is_k5_union,
        "d_minus_shadow": len(d_set - shadow_set),
        "shadow_minus_d": len(shadow_set - d_set),
        "label": label,
    }


def _create_solver(threads: int = 2, time_limit_s: float = 240.0) -> highspy.Highs:
    solver = highspy.Highs()
    solver.setOptionValue("output_flag", False)
    solver.setOptionValue("log_to_console", False)
    solver.setOptionValue("threads", int(threads))
    solver.setOptionValue("mip_rel_gap", 0.0)
    solver.setOptionValue("mip_abs_gap", 0.0)
    if time_limit_s is not None:
        solver.setOptionValue("time_limit", float(time_limit_s))
    highspy.Highs.resetGlobalScheduler(True)
    return solver


def build_base_model(
    solver: highspy.Highs,
    n: int,
    *,
    objective_mode: str,
    known_g: Optional[Dict[int, int]] = None,
    min_edges: Optional[int] = None,
    max_edges: Optional[int] = None,
    min_v: Optional[int] = None,
    full_support: bool = False,
    use_sort: bool = False,
    d_convex_cuts: bool = False,
    forbidden_families: Sequence[Set[Triple]] = (),
) -> Tuple[List[Triple], int, int]:
    """Build exact 0-1 ILP for avoiding 3-uniform hypergraphs with shadow and D(H).

    objective_mode:
        - "max_v": maximize 2|E| - |shadow| - |D|
        - "max_edges": maximize |E|
        - "feasibility": zero objective

    Notes on exactness:
        - s_p, d_p in {0, 1} have lower-bound linking constraints
          s_p >= x_e (for p subset e) and d_p >= x_{x,a,b} + x_{y,a,b} - 1.
        - When maximizing V(H) = 2|E| - |shadow| - |D|, minimizing s_p, d_p
          forces exact equality at optimality.
        - When enforcing 2*sum x_e - sum s_p - sum d_p >= min_v, feasibility
          over (s_p, d_p) for a fixed binary x holds iff the true exact V(H)
          satisfies V(H) >= min_v, because the minimum feasible values of s_p
          and d_p are the exact indicators of shadow(H) and D(H).
        - Optional `d_convex_cuts` adds ONLY the elementary algebraic identity
          sum_{{x,y} subset [n]\\{a,b}} d_{x,y} >= r * c_{a,b} - r*(r+1)/2
          for r = 1, 2 (since C(m, 2) >= r*m - r*(r+1)/2 for every integer m >= 0,
          purely from the definition of D(H), independent of avoidance or [Z26]).

    Returns:
        (all_edges, base_s_col, base_d_col)
    """
    all_edges = enumerate_triples(n)
    num_e = len(all_edges)
    edge_index: Dict[Triple, int] = {e: idx for idx, e in enumerate(all_edges)}

    # 6-subset partitions for avoidance.
    partitions: List[Tuple[int, int]] = []
    num_six = 0
    if n >= 6:
        for six_set in combinations(range(n), 6):
            num_six += 1
            first = six_set[0]
            rest = six_set[1:]
            for pair in combinations(rest, 2):
                ta = (first, pair[0], pair[1])
                tb = tuple(v for v in six_set if v not in ta)
                partitions.append((edge_index[ta], edge_index[tb]))  # type: ignore[index]
    num_y = len(partitions)

    pairs = enumerate_pairs(n)
    num_p = len(pairs)
    pair_index: Dict[Pair, int] = {p: idx for idx, p in enumerate(pairs)}

    base_y = num_e
    base_s = num_e + num_y
    base_d = base_s + num_p
    num_cols = base_d + num_p

    costs = np.zeros(num_cols, dtype=np.float64)
    if objective_mode == "max_v":
        costs[:num_e] = 2.0
        costs[base_s:base_d] = -1.0
        costs[base_d:num_cols] = -1.0
    elif objective_mode == "max_edges":
        costs[:num_e] = 1.0
    elif objective_mode == "feasibility":
        pass
    else:
        raise ValueError(f"Unknown objective_mode: {objective_mode!r}")

    col_lower = np.zeros(num_cols, dtype=np.float64)
    col_upper = np.ones(num_cols, dtype=np.float64)
    empty_i32 = np.empty(0, dtype=np.int32)
    empty_f64 = np.empty(0, dtype=np.float64)

    _check_highs(
        solver.addCols(
            num_cols, costs, col_lower, col_upper,
            0, empty_i32, empty_i32, empty_f64,
        ),
        "addCols",
    )
    _check_highs(solver.changeObjectiveSense(highspy.ObjSense.kMaximize), "sense")

    integrality = (
        [highspy.HighsVarType.kInteger] * num_e
        + [highspy.HighsVarType.kContinuous] * num_y
        + [highspy.HighsVarType.kInteger] * (2 * num_p)
    )
    _check_highs(
        solver.changeColsIntegrality(
            num_cols, np.arange(num_cols, dtype=np.int32), integrality
        ),
        "integrality",
    )

    inf = highspy.kHighsInf
    row_lower: List[float] = []
    row_upper: List[float] = []
    row_starts: List[int] = []
    row_indices: List[int] = []
    row_values: List[float] = []

    def append_row(lb: float, ub: float, terms: Iterable[Tuple[int, float]]) -> None:
        row_starts.append(len(row_indices))
        row_lower.append(lb)
        row_upper.append(ub)
        for col, coeff in terms:
            row_indices.append(col)
            row_values.append(coeff)

    # 1. Avoidance definition constraints.
    for p_idx, (ia, ib) in enumerate(partitions):
        append_row(-inf, 1.0, ((ia, 1.0), (ib, 1.0), (base_y + p_idx, -1.0)))
    for s_idx in range(num_six):
        y0 = base_y + 10 * s_idx
        append_row(-inf, 1.0, ((y0 + k, 1.0) for k in range(10)))

    # 2. Shadow linking: x_e - s_p <= 0.
    for e_idx, (u, v, w) in enumerate(all_edges):
        for p in ((u, v), (u, w), (v, w)):
            append_row(-inf, 0.0, ((e_idx, 1.0), (base_s + pair_index[p], -1.0)))

    # 3. D-set linking: x_{x,a,b} + x_{y,a,b} - d_{x,y} <= 1.
    if n >= 4:
        for a, b in pairs:
            rest = [v for v in range(n) if v != a and v != b]
            for x, y in combinations(rest, 2):
                ex = edge_index[tuple(sorted((x, a, b)))]  # type: ignore[index]
                ey = edge_index[tuple(sorted((y, a, b)))]  # type: ignore[index]
                dc = base_d + pair_index[(x, y)]
                append_row(-inf, 1.0, ((ex, 1.0), (ey, 1.0), (dc, -1.0)))
            if d_convex_cuts and len(rest) >= 3:
                # Elementary identity from definition of D(H):
                # If m triples {x, a, b} (x in rest) are selected, at least C(m, 2)
                # pairs {x, y} subset rest lie in D(H). For every integer m >= 0
                # and integer r >= 1, C(m, 2) >= r*m - r*(r+1)/2.
                edge_cols = [edge_index[tuple(sorted((x, a, b)))] for x in rest]  # type: ignore[index]
                d_cols = [base_d + pair_index[(x, y)] for x, y in combinations(rest, 2)]
                for r in (1, 2):
                    rhs = float(r * (r + 1) // 2)
                    terms = [(ec, float(r)) for ec in edge_cols] + [(dc, -1.0) for dc in d_cols]
                    append_row(-inf, rhs, terms)

    # 4. Certified G_k bounds (Lemma 2).
    if known_g:
        for k in sorted(known_g):
            if 6 <= k <= n:
                bound = float(known_g[k])
                for sub in combinations(range(n), k):
                    cols = [edge_index[t] for t in combinations(sub, 3)]
                    append_row(-inf, bound, ((c, 1.0) for c in cols))

    # 5. Edge cardinality bounds.
    if min_edges is not None or max_edges is not None:
        lb = float(min_edges) if min_edges is not None else -inf
        ub = float(max_edges) if max_edges is not None else inf
        append_row(lb, ub, ((c, 1.0) for c in range(num_e)))

    # 6. Lower bound on V(H) = 2|E| - |shadow| - |D| >= min_v.
    if min_v is not None:
        terms = (
            [(c, 2.0) for c in range(num_e)]
            + [(base_s + i, -1.0) for i in range(num_p)]
            + [(base_d + i, -1.0) for i in range(num_p)]
        )
        append_row(float(min_v), inf, terms)

    # 7. Full support: every vertex has degree >= 1.
    if full_support:
        for v in range(n):
            inc = [idx for idx, t in enumerate(all_edges) if v in t]
            append_row(1.0, inf, ((c, 1.0) for c in inc))

    # 8. Optional SORT: deg(0) >= deg(1) >= ... >= deg(n - 1).
    if use_sort:
        inc_by_v = [
            [idx for idx, t in enumerate(all_edges) if v in t]
            for v in range(n)
        ]
        for v in range(n - 1):
            set_a = set(inc_by_v[v])
            set_b = set(inc_by_v[v + 1])
            only_a = sorted(set_a - set_b)
            only_b = sorted(set_b - set_a)
            terms = [(c, 1.0) for c in only_a] + [(c, -1.0) for c in only_b]
            append_row(0.0, inf, terms)

    # 9. Exact no-good cuts forbidding specific labeled families.
    for forb in forbidden_families:
        terms = [
            (idx, 1.0 if e in forb else -1.0)
            for idx, e in enumerate(all_edges)
        ]
        append_row(-inf, float(len(forb) - 1), terms)

    if row_lower:
        _check_highs(
            solver.addRows(
                len(row_lower),
                np.asarray(row_lower, dtype=np.float64),
                np.asarray(row_upper, dtype=np.float64),
                len(row_indices),
                np.asarray(row_starts, dtype=np.int32),
                np.asarray(row_indices, dtype=np.int32),
                np.asarray(row_values, dtype=np.float64),
            ),
            "addRows",
        )

    return all_edges, base_s, base_d


def add_nogood_cut(
    solver: highspy.Highs,
    all_edges: Sequence[Triple],
    forbidden: Set[Triple],
) -> None:
    """Append an exact no-good cut forbidding the exact binary edge vector `forbidden`."""
    num_e = len(all_edges)
    indices = np.arange(num_e, dtype=np.int32)
    values = np.asarray(
        [1.0 if e in forbidden else -1.0 for e in all_edges],
        dtype=np.float64,
    )
    _check_highs(
        solver.addRow(
            -highspy.kHighsInf,
            float(len(forbidden) - 1),
            num_e,
            indices,
            values,
        ),
        "addRow(nogood)",
    )


def extract_solution_edges(
    solver: highspy.Highs,
    all_edges: Sequence[Triple],
) -> Optional[List[Triple]]:
    """Extract binary edge family from a solved HiGHS model, verifying integrality."""
    sol = solver.getSolution()
    if sol is None or len(sol.col_value) < len(all_edges):
        return None
    chosen: List[Triple] = []
    for idx, triple in enumerate(all_edges):
        val = float(sol.col_value[idx])
        if abs(val - 1.0) <= _INT_TOL:
            chosen.append(triple)
        elif abs(val) > _INT_TOL:
            return None
    return chosen


def solve_once(
    n: int,
    *,
    objective_mode: str,
    known_g: Optional[Dict[int, int]] = None,
    min_edges: Optional[int] = None,
    max_edges: Optional[int] = None,
    min_v: Optional[int] = None,
    full_support: bool = False,
    use_sort: bool = False,
    d_convex_cuts: bool = False,
    forbidden_families: Sequence[Set[Triple]] = (),
    threads: int = 2,
    time_limit_s: float = 240.0,
) -> Dict[str, object]:
    """Build and solve a single exact HiGHS ILP query and return a structured result."""
    t0 = time.perf_counter()
    solver = _create_solver(threads=threads, time_limit_s=time_limit_s)
    all_edges, _, _ = build_base_model(
        solver,
        n,
        objective_mode=objective_mode,
        known_g=known_g,
        min_edges=min_edges,
        max_edges=max_edges,
        min_v=min_v,
        full_support=full_support,
        use_sort=use_sort,
        d_convex_cuts=d_convex_cuts,
        forbidden_families=forbidden_families,
    )
    run_status = solver.run()
    elapsed = time.perf_counter() - t0
    if run_status == highspy.HighsStatus.kError:
        return {"status": "ERROR", "seconds": elapsed}

    model_status = solver.getModelStatus()
    info = solver.getInfo()
    nodes = int(info.mip_node_count)

    if model_status == highspy.HighsModelStatus.kInfeasible:
        return {
            "status": "INFEASIBLE",
            "objective": None,
            "dual_bound": None,
            "edges": None,
            "nodes": nodes,
            "seconds": elapsed,
        }

    if model_status == highspy.HighsModelStatus.kOptimal:
        edges = extract_solution_edges(solver, all_edges)
        assert edges is not None, "Non-integral solution at kOptimal"
        assert is_avoiding(n, edges), "Extracted solution is NOT avoiding!"
        e_cnt, s_cnt, d_cnt, v_val = compute_stats(edges)
        obj_val = float(info.objective_function_value)
        dual_bound = float(info.mip_dual_bound)
        if objective_mode == "max_v":
            expected_obj = v_val
        elif objective_mode == "max_edges":
            expected_obj = e_cnt
        else:
            expected_obj = 0
        if abs(obj_val - expected_obj) > _INT_TOL:
            raise RuntimeError(
                f"Objective mismatch: HiGHS={obj_val} vs exact={expected_obj}"
            )
        if abs(dual_bound - expected_obj) >= _OPT_GAP_TOL:
            raise RuntimeError(
                f"Dual bound mismatch at kOptimal: dual={dual_bound} vs obj={expected_obj}"
            )
        if min_v is not None and v_val < min_v:
            raise RuntimeError(f"min_v violated: got V={v_val} < {min_v}")
        return {
            "status": "OPTIMAL",
            "objective": int(expected_obj),
            "dual_bound": dual_bound,
            "edges": edges,
            "stats": {"E": e_cnt, "shadow": s_cnt, "D": d_cnt, "V": v_val},
            "nodes": nodes,
            "seconds": elapsed,
        }

    if model_status == highspy.HighsModelStatus.kTimeLimit:
        edges = None
        stats = None
        if info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible:
            cand = extract_solution_edges(solver, all_edges)
            if cand is not None and is_avoiding(n, cand):
                e_cnt, s_cnt, d_cnt, v_val = compute_stats(cand)
                if (
                    (min_edges is None or e_cnt >= min_edges)
                    and (max_edges is None or e_cnt <= max_edges)
                    and (min_v is None or v_val >= min_v)
                ):
                    edges = cand
                    stats = {"E": e_cnt, "shadow": s_cnt, "D": d_cnt, "V": v_val}
        return {
            "status": "TIME_LIMIT",
            "objective": (
                None if stats is None else (
                    stats["V"] if objective_mode == "max_v" else stats["E"]
                )
            ),
            "dual_bound": float(info.mip_dual_bound),
            "edges": edges,
            "stats": stats,
            "nodes": nodes,
            "seconds": elapsed,
        }

    return {
        "status": f"OTHER({model_status})",
        "nodes": nodes,
        "seconds": elapsed,
    }


def save_family_json(
    path: str,
    n: int,
    edges: Sequence[Triple],
    method: str,
    date: str = "2026-11-24",
    extra: Optional[Dict[str, object]] = None,
) -> None:
    """Save a 3-uniform family in standard witness JSON format."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    payload: Dict[str, object] = {
        "n": int(n),
        "t": 3,
        "edges": [list(e) for e in sorted(edges)],
        "found_by": "agent",
        "method": method,
        "date": date,
    }
    if extra:
        payload.update(extra)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
        f.write("\n")
