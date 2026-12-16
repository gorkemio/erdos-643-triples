"""HiGHS 0-1 ILP model builder for the Erdos #643 (t = 3) inequality audit.

Extends the avoiding-family definition model in `lineA_ilp.model` with binary
shadow indicators s_p and D-set indicators d_p for every vertex pair p in C([n], 2),
maximizing 2|E(H)| - w_shadow * |shadow(H)| - w_d * |D(H)| as defined in
PROBLEM.md section 8 and docs/API_Z.md.
"""
from __future__ import annotations

from itertools import combinations
import os
import sys
from typing import Dict, Iterable, List, Optional, Set, Tuple

import highspy
import numpy as np

try:
    from lineA_ilp.model import Triple, build_model, validate_known_g
except ImportError:  # pragma: no cover - fallback when loaded directly by path
    _WS_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if _WS_ROOT not in sys.path:
        sys.path.insert(0, _WS_ROOT)
    from lineA_ilp.model import Triple, build_model, validate_known_g

Pair = Tuple[int, int]


def _check_highs_status(status: highspy.HighsStatus, action: str) -> None:
    """Raise RuntimeError if a HiGHS API call returned HighsStatus.kError."""
    if status == highspy.HighsStatus.kError:
        raise RuntimeError(f"HiGHS returned kError during {action}")


def validate_weight(value: int, name: str) -> int:
    """Validate that an audit objective weight is a non-negative integer.

    Args:
        value: Candidate weight value.
        name: Parameter name used in error messages.

    Returns:
        The validated non-negative integer weight.

    Raises:
        TypeError: If `value` is not an int (or is a bool).
        ValueError: If `value` is negative.
    """
    if not isinstance(value, int) or isinstance(value, bool):
        raise TypeError(f"{name} must be a non-negative integer, got {value!r}")
    if value < 0:
        raise ValueError(f"{name} must be non-negative, got {value}")
    return value


def enumerate_pairs(n: int) -> List[Pair]:
    """Return all 2-element subsets of {0, ..., n - 1} in lexicographical order."""
    if n < 2:
        return []
    return list(combinations(range(n), 2))


def compute_audit_stats(edges: Iterable[Iterable[int]]) -> Tuple[int, int, int]:
    """Compute exact (|E|, |shadow|, |D|) for a 3-uniform family of triples.

    Args:
        edges: Iterable of 3-element vertex iterables.

    Returns:
        Tuple (num_edges, num_shadow_pairs, num_d_pairs).
    """
    family: Set[Triple] = {tuple(sorted(int(v) for v in e)) for e in edges}  # type: ignore[misc]
    shadow: Set[Pair] = set()
    link: Dict[Pair, Set[int]] = {}
    for u, v, w in family:
        shadow.add((u, v))
        shadow.add((u, w))
        shadow.add((v, w))
        link.setdefault((v, w), set()).add(u)
        link.setdefault((u, w), set()).add(v)
        link.setdefault((u, v), set()).add(w)
    d_set: Set[Pair] = set()
    for verts in link.values():
        if len(verts) >= 2:
            for pair in combinations(sorted(verts), 2):
                d_set.add(pair)
    return len(family), len(shadow), len(d_set)


def build_audit_model(
    solver: highspy.Highs,
    n: int,
    w_shadow: int,
    w_d: int,
    *,
    known_g: Optional[Dict[int, int]] = None,
    gk_min_k: int = 6,
    gk_max_k: Optional[int] = None,
    fixed_edges: Optional[Set[Triple]] = None,
) -> List[Triple]:
    """Populate a HiGHS instance with the weighted audit 0-1 ILP model.

    Reuses `lineA_ilp.model.build_model` for the binary edge variables x_e,
    continuous disjoint-pair variables y_q, avoidance definition constraints,
    and allowed G_k induced-subhypergraph bounds, then adds:

    Variables:
        - s_p in {0, 1} for each pair p = {x, y} in C([n], 2): shadow indicator.
        - d_p in {0, 1} for each pair p = {x, y} in C([n], 2): D(H) indicator.

    Constraints:
        - Shadow linking: x_e - s_p <= 0 (i.e. s_p >= x_e) for every triple e
          containing pair p.
        - D-set linking: x_{x,a,b} + x_{y,a,b} - d_p <= 1 (i.e. d_p >=
          x_{x,a,b} + x_{y,a,b} - 1) for every pair p = {x, y} and every pair
          {a, b} disjoint from p.

    Objective:
        Maximize 2 * sum_e x_e - w_shadow * sum_p s_p - w_d * sum_p d_p.

    No conjectured inequality or bound derived from [Z26] is added, and no
    degree-sorting (SORT) constraints are added (see audit_ilp/NOTES.md).

    Args:
        solver: Configured empty HiGHS instance to populate.
        n: Number of vertices.
        w_shadow: Non-negative integer weight on |shadow(H)|.
        w_d: Non-negative integer weight on |D(H)|.
        known_g: Optional mapping {k: g_3(k)} for induced-subhypergraph G_k bounds.
        gk_min_k: Minimum subset size k for which G_k constraints are applied.
        gk_max_k: Maximum subset size k for which G_k constraints are applied
            (defaults to n).
        fixed_edges: Optional exact set of triples to fix x_e = 1 (all others 0).

    Returns:
        The list of triples in the exact order of the edge variable columns [0..num_e-1].
    """
    validated_w_shadow = validate_weight(w_shadow, "w_shadow")
    validated_w_d = validate_weight(w_d, "w_d")
    validated_g = validate_known_g(known_g)

    effective_max_k = n if gk_max_k is None else min(gk_max_k, n)

    # Populate definition constraints (x_e, y_q) and allowed G_k rows via lineA_ilp.
    all_edges = build_model(
        solver,
        n,
        maximize_edges=False,
        min_edges=None,
        known_g=validated_g,
        gk_min_k=gk_min_k,
        gk_max_k=effective_max_k,
        fixed_edges=fixed_edges,
    )
    num_e = len(all_edges)
    if num_e == 0:
        return all_edges

    edge_index: Dict[Triple, int] = {e: idx for idx, e in enumerate(all_edges)}

    # Objective term +2 * sum_e x_e (objective sense is already kMaximize from build_model).
    _check_highs_status(
        solver.changeColsCost(
            num_e,
            np.arange(num_e, dtype=np.int32),
            np.full(num_e, 2.0, dtype=np.float64),
        ),
        "changeColsCost(x_e)",
    )

    pairs = enumerate_pairs(n)
    num_p = len(pairs)
    pair_index: Dict[Pair, int] = {p: idx for idx, p in enumerate(pairs)}

    # Add binary shadow indicators s_p and D-set indicators d_p for all pairs p in C([n], 2).
    base_s = solver.getNumCol()
    base_d = base_s + num_p
    num_new_cols = 2 * num_p

    new_costs = np.concatenate(
        (
            np.full(num_p, -float(validated_w_shadow), dtype=np.float64),
            np.full(num_p, -float(validated_w_d), dtype=np.float64),
        )
    )
    new_lower = np.zeros(num_new_cols, dtype=np.float64)
    new_upper = np.ones(num_new_cols, dtype=np.float64)
    empty_i32 = np.empty(0, dtype=np.int32)
    empty_f64 = np.empty(0, dtype=np.float64)

    _check_highs_status(
        solver.addCols(
            num_new_cols,
            new_costs,
            new_lower,
            new_upper,
            0,
            empty_i32,
            empty_i32,
            empty_f64,
        ),
        "addCols(s_p, d_p)",
    )
    _check_highs_status(
        solver.changeColsIntegrality(
            num_new_cols,
            np.arange(base_s, base_s + num_new_cols, dtype=np.int32),
            [highspy.HighsVarType.kInteger] * num_new_cols,
        ),
        "changeColsIntegrality(s_p, d_p)",
    )

    inf = highspy.kHighsInf
    row_lower: List[float] = []
    row_upper: List[float] = []
    row_starts: List[int] = []
    row_indices: List[int] = []
    row_values: List[float] = []

    def append_row(lb: float, ub: float, terms: Iterable[Tuple[int, float]]) -> None:
        """Append a single linear constraint lb <= sum(val * var[idx]) <= ub."""
        row_starts.append(len(row_indices))
        row_lower.append(lb)
        row_upper.append(ub)
        for col_idx, coeff in terms:
            row_indices.append(col_idx)
            row_values.append(coeff)

    # Shadow constraints: for every triple e = {u, v, w} and every pair p subset e,
    # enforce x_e - s_p <= 0 (equivalently s_p >= x_e).
    for e_idx, (u, v, w) in enumerate(all_edges):
        for pair in ((u, v), (u, w), (v, w)):
            append_row(-inf, 0.0, ((e_idx, 1.0), (base_s + pair_index[pair], -1.0)))

    # D-set constraints: for every pair p = {x, y} and every disjoint pair {a, b},
    # enforce x_{x,a,b} + x_{y,a,b} - d_p <= 1 (equivalently d_p >= x_{x,a,b} + x_{y,a,b} - 1).
    # Iterating over {a, b} and disjoint {x, y} visits every ordered pair of disjoint
    # vertex pairs (p, {a, b}) exactly once (6 * C(n, 4) rows; 0 rows when n < 4).
    if n >= 4:
        for a, b in pairs:
            rest = [v for v in range(n) if v != a and v != b]
            for x, y in combinations(rest, 2):
                e_x = edge_index[tuple(sorted((x, a, b)))]  # type: ignore[index]
                e_y = edge_index[tuple(sorted((y, a, b)))]  # type: ignore[index]
                d_col = base_d + pair_index[(x, y)]
                append_row(-inf, 1.0, ((e_x, 1.0), (e_y, 1.0), (d_col, -1.0)))

    num_rows = len(row_lower)
    if num_rows > 0:
        _check_highs_status(
            solver.addRows(
                num_rows,
                np.asarray(row_lower, dtype=np.float64),
                np.asarray(row_upper, dtype=np.float64),
                len(row_indices),
                np.asarray(row_starts, dtype=np.int32),
                np.asarray(row_indices, dtype=np.int32),
                np.asarray(row_values, dtype=np.float64),
            ),
            "addRows(shadow, D)",
        )

    return all_edges
