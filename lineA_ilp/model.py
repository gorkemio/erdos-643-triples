"""HiGHS 0-1 ILP model builder for Erdos #643 (t = 3).

Encodes the local characterization of avoiding 3-uniform hypergraphs from
PROBLEM.md section 1, together with optional cardinality bounds and G_k
induced-subhypergraph bounds from PROBLEM.md section 5.
"""
from __future__ import annotations

from itertools import combinations
from typing import Dict, Iterable, List, Optional, Set, Tuple

import highspy
import numpy as np

Triple = Tuple[int, int, int]


def _check_highs_status(status: highspy.HighsStatus, action: str) -> None:
    """Raise RuntimeError if a HiGHS API call returned HighsStatus.kError."""
    if status == highspy.HighsStatus.kError:
        raise RuntimeError(f"HiGHS returned kError during {action}")


def validate_known_g(known_g: Optional[Dict[int, int]]) -> Dict[int, int]:
    """Validate and copy a G_k upper-bound dictionary.

    Requires `known_g` to be None or a dict mapping integer subset sizes `k`
    (excluding bool) to integer upper bounds (excluding bool).

    Args:
        known_g: Optional mapping {k: bound}.

    Returns:
        A freshly validated dict mapping int -> int.

    Raises:
        TypeError: If `known_g` is not a dict/None or has non-integer keys/values.
    """
    if known_g is None:
        return {}
    if not isinstance(known_g, dict):
        raise TypeError(
            f"known_g must be a dict or None, got {type(known_g).__name__}"
        )
    validated: Dict[int, int] = {}
    for raw_k, raw_bound in known_g.items():
        if not isinstance(raw_k, int) or isinstance(raw_k, bool):
            raise TypeError(
                f"known_g keys must be integers (not bool), got {raw_k!r}"
            )
        if not isinstance(raw_bound, int) or isinstance(raw_bound, bool):
            raise TypeError(
                f"known_g values must be integers (not bool), got {raw_bound!r} for k={raw_k}"
            )
        validated[raw_k] = raw_bound
    return validated


def enumerate_triples(n: int) -> List[Triple]:
    """Return all 3-element subsets of {0, ..., n - 1} in lexicographical order."""
    if n < 3:
        return []
    return list(combinations(range(n), 3))


def enumerate_six_partitions(
    n: int, edge_index: Dict[Triple, int]
) -> Tuple[int, List[Tuple[int, int]]]:
    """Enumerate all unordered complementary triple partitions of 6-element subsets.

    For each 6-element subset S of {0, ..., n - 1}, there are exactly 10 unordered
    partitions {A, B} of S into two disjoint triples (A union B = S, A inter B = empty).
    Each partition is uniquely represented by placing min(S) in A and setting B = S \\ A.

    Returns:
        A pair (num_six_sets, partitions), where `partitions` has length
        10 * num_six_sets and the slice [10 * s : 10 * (s + 1)] contains the 10
        (index_A, index_B) pairs belonging to the s-th 6-element subset.
    """
    if n < 6:
        return 0, []
    partitions: List[Tuple[int, int]] = []
    num_six_sets = 0
    for six_set in combinations(range(n), 6):
        num_six_sets += 1
        first = six_set[0]
        rest = six_set[1:]
        for pair in combinations(rest, 2):
            triple_a = (first, pair[0], pair[1])
            triple_b = tuple(v for v in six_set if v not in triple_a)
            partitions.append((edge_index[triple_a], edge_index[triple_b]))
    return num_six_sets, partitions


def build_model(
    solver: highspy.Highs,
    n: int,
    *,
    maximize_edges: bool,
    minimize_aux: bool = False,
    min_edges: Optional[int] = None,
    exact_edges: bool = False,
    known_g: Optional[Dict[int, int]] = None,
    gk_min_k: int = 6,
    gk_max_k: Optional[int] = None,
    omit_redundant_g6: bool = False,
    use_lemma4_degree_lb: bool = False,
    fixed_edges: Optional[Set[Triple]] = None,
) -> List[Triple]:
    """Populate a HiGHS instance with the Erdos #643 (t = 3) 0-1 ILP model.

    Variables:
        - x_e in {0, 1} for each triple e in C([n], 3): indicator that e is in F.
          When `fixed_edges` is provided, every x_e is fixed to 1 if e is in
          `fixed_edges` and to 0 otherwise.
        - y_p in [0, 1] (continuous) for each 6-subset S and each of its 10
          unordered disjoint-triple partitions p = {A, B}: auxiliary indicator
          forced to 1 whenever both A and B are selected.

    Constraints:
        - Definition linking constraints: x_A + x_B - y_p <= 1.
        - Definition avoidance constraints: sum_{p in P(S)} y_p <= 1 for each
          6-subset S.
        - Optional cardinality constraint: sum_e x_e >= min_edges, or
          sum_e x_e == min_edges when `exact_edges=True` (EXACT, PROBLEM.md section 5).
        - Optional G_k bounds: for each k in `known_g` with gk_min_k <= k <= gk_max_k,
          sum_{e subset S} x_e <= known_g[k] for every k-subset S of [n].
          When `omit_redundant_g6=True`, k = 6 rows with known_g[6] >= 11 are omitted
          because sum_{e subset S} x_e <= 11 is already implied by the LP relaxation
          of the definition constraints.
          When `use_lemma4_degree_lb=True` together with `exact_edges=True` and
          `min_edges is not None`, the k = n - 1 rows (G_{n-1}) are replaced by the
          algebraically equivalent sparser Lemma 4 vertex-degree lower bounds
          sum_{e ni v} x_e >= min_edges - known_g[n - 1] for all v in [n].

    Args:
        solver: Configured empty HiGHS instance to populate.
        n: Number of vertices (must satisfy n >= 3).
        maximize_edges: If True, maximize sum_e x_e.
        minimize_aux: If True, minimize sum_p y_p (mutually exclusive with
            `maximize_edges`). If both are False, use a zero objective.
        min_edges: Optional target edge count m.
        exact_edges: If True and `min_edges` is provided, enforce sum_e x_e == m
            instead of sum_e x_e >= m.
        known_g: Optional mapping {k: g_3(k)} for induced-subhypergraph G_k bounds.
        gk_min_k: Minimum subset size k for which G_k constraints are applied.
        gk_max_k: Maximum subset size k for which G_k constraints are applied
            (defaults to n - 1).
        omit_redundant_g6: If True, omit G_6 rows when known_g[6] >= 11.
        use_lemma4_degree_lb: If True (and `exact_edges=True`, `min_edges` given),
            encode G_{n-1} via the algebraically equivalent Lemma 4 degree bounds.
        fixed_edges: Optional exact set of triples to fix x_e = 1 (all others 0).

    Returns:
        The list of triples in the exact order of the edge variable columns [0..num_e-1].
    """
    if maximize_edges and minimize_aux:
        raise ValueError("maximize_edges and minimize_aux cannot both be True")

    validated_g = validate_known_g(known_g)

    edges = enumerate_triples(n)
    num_e = len(edges)
    edge_index: Dict[Triple, int] = {e: idx for idx, e in enumerate(edges)}

    num_six_sets, partitions = enumerate_six_partitions(n, edge_index)
    num_y = len(partitions)
    num_cols = num_e + num_y

    if num_cols == 0:
        return edges

    inf = highspy.kHighsInf

    # Variable definitions:
    # Columns 0 .. num_e - 1 are binary edge variables x_e in {0, 1}.
    # Columns num_e .. num_e + num_y - 1 are continuous auxiliary pair variables
    # y_p in [0, 1] indexed by unordered disjoint pairs p = {A, B} with |A union B| = 6.
    costs = np.zeros(num_cols, dtype=np.float64)
    obj_sense = highspy.ObjSense.kMaximize
    if maximize_edges:
        costs[:num_e] = 1.0
        obj_sense = highspy.ObjSense.kMaximize
    elif minimize_aux:
        if num_y > 0:
            costs[num_e:] = 1.0
        obj_sense = highspy.ObjSense.kMinimize

    col_lower = np.zeros(num_cols, dtype=np.float64)
    col_upper = np.ones(num_cols, dtype=np.float64)

    if fixed_edges is not None:
        # Fix every edge variable x_e to the exact indicator of `fixed_edges`.
        for idx, triple in enumerate(edges):
            if triple in fixed_edges:
                col_lower[idx] = 1.0
                col_upper[idx] = 1.0
            else:
                col_lower[idx] = 0.0
                col_upper[idx] = 0.0

    empty_i32 = np.empty(0, dtype=np.int32)
    empty_f64 = np.empty(0, dtype=np.float64)
    _check_highs_status(
        solver.addCols(
            num_cols,
            costs,
            col_lower,
            col_upper,
            0,
            empty_i32,
            empty_i32,
            empty_f64,
        ),
        "addCols",
    )
    _check_highs_status(
        solver.changeObjectiveSense(obj_sense),
        "changeObjectiveSense",
    )

    integrality = [highspy.HighsVarType.kInteger] * num_e + [
        highspy.HighsVarType.kContinuous
    ] * num_y
    _check_highs_status(
        solver.changeColsIntegrality(
            num_cols, np.arange(num_cols, dtype=np.int32), integrality
        ),
        "changeColsIntegrality",
    )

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

    # Constraint group 1 (definition -- forward pair linking):
    # For every 6-element subset S and every unordered partition p = {A, B} of S into
    # two disjoint triples, enforce x_A + x_B - y_p <= 1 (equivalently y_p >= x_A + x_B - 1).
    # This forces y_p = 1 whenever both A and B are selected in F.
    for p_idx, (idx_a, idx_b) in enumerate(partitions):
        y_col = num_e + p_idx
        append_row(-inf, 1.0, ((idx_a, 1.0), (idx_b, 1.0), (y_col, -1.0)))

    # Constraint group 2 (definition -- local avoidance on every 6-subset):
    # For every 6-element subset S of [n], at most one of its 10 unordered partitions
    # into two disjoint triples may have both triples selected: sum_{p in P(S)} y_p <= 1.
    # Combined with group 1 and y_p >= 0, this forbids A, B, C, D in F with
    # A inter B = C inter D = empty, A union B = C union D = S, and {A, B} != {C, D}.
    for six_idx in range(num_six_sets):
        base = num_e + six_idx * 10
        append_row(-inf, 1.0, ((base + offset, 1.0) for offset in range(10)))

    # Constraint group 3 (existence cardinality bound / EXACT):
    # When querying whether an avoiding family with at least m edges exists, enforce
    # sum_{e in C([n], 3)} x_e >= m (or == m under EXACT, justified by Lemma 1).
    if min_edges is not None:
        card_ub = float(min_edges) if exact_edges else inf
        append_row(float(min_edges), card_ub, ((idx, 1.0) for idx in range(num_e)))

    # Constraint group 4 (G_k induced-subhypergraph upper bounds and Lemma 4):
    # By Lemma 2, every avoiding family F satisfies |F[S]| <= g_3(k) on every k-element
    # vertex subset S of [n]. Under EXACT (sum x_e = m), the k = n - 1 bound G_{n-1}
    # is algebraically equivalent to the sparser Lemma 4 degree lower bound
    # deg(v) = sum_{e ni v} x_e >= m - known_g[n - 1] for every vertex v in [n].
    if validated_g:
        upper_k = (n - 1) if gk_max_k is None else min(gk_max_k, n)
        can_substitute_lemma4 = (
            use_lemma4_degree_lb and exact_edges and (min_edges is not None)
        )
        for k in sorted(validated_g):
            if k < gk_min_k or k > upper_k:
                continue
            if omit_redundant_g6 and k == 6 and validated_g[k] >= 11:
                continue
            if can_substitute_lemma4 and k == n - 1:
                min_deg = float(min_edges - validated_g[k])
                for v in range(n):
                    incident_cols = [idx for idx, triple in enumerate(edges) if v in triple]
                    append_row(min_deg, inf, ((col, 1.0) for col in incident_cols))
                continue
            bound = float(validated_g[k])
            for subset in combinations(range(n), k):
                sub_edge_cols = [edge_index[t] for t in combinations(subset, 3)]
                append_row(-inf, bound, ((col, 1.0) for col in sub_edge_cols))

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
            "addRows",
        )

    return edges
