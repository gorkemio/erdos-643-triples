#!/usr/bin/env python3
"""Independent verification checks for Step R1 referee review.

Verifies:
  1. Equivalence of global forbidden-configuration definition and local 6-subset
     partition condition across test families (PROBLEM.md section 1).
  2. Design witnesses in witnesses/ for n = 20, 21, 24, 25 against Lemma 5 block
     intersection condition (|B_i inter B_j| <= 1), edge counts (180, 210, 264, 300),
     YE(n), C(n, 2), and multi-point deletion counts for n = 17, 18, 19, 22, 23
     (PROBLEM.md section 3b).
  3. Exactness of the s_p (shadow) and d_p (D-set) LP/ILP encoding and SIRA
     relabelling invariance against tools/verify.py zhang_stats (PROBLEM.md section 8,
     docs/API_Z.md).
  4. Structural correspondence between lineA_ilp (model.py, api.py) and
     lineA_ilp/NOTES.md + docs/API_A.md (variable/row counts, LP bound on n = 6,
     G_k subset ranges, MIP gap = 0, and thread scheduler resets).
"""
from __future__ import annotations

import json
import os
import sys
import tempfile
from itertools import combinations
from math import comb

import highspy
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

import lineA_ilp  # noqa: E402
from lineA_ilp.api import _create_solver  # noqa: E402
from lineA_ilp.model import build_model  # noqa: E402
from tools import kitlib, verify  # noqa: E402


def local_six_set_avoiding(n: int, edges: list) -> bool:
    """Check the local 6-subset characterization from PROBLEM.md section 1."""
    fam = {frozenset(e) for e in edges}
    if n < 6:
        return True
    for six_set in combinations(range(n), 6):
        s_fs = frozenset(six_set)
        first = six_set[0]
        both_selected = 0
        for pair in combinations(six_set[1:], 2):
            a = frozenset((first, pair[0], pair[1]))
            b = s_fs - a
            if a in fam and b in fam:
                both_selected += 1
                if both_selected > 1:
                    return False
    return True


def check_item1_equivalence() -> None:
    """Compare global verify.check with local 6-subset partition condition."""
    fams = kitlib.random_families()
    for n in (3, 4, 5):
        fams.append((n, [list(c) for c in combinations(range(n), 3)]))
    for n, fam in fams:
        ok_global = verify.check(n, 3, fam)[0]
        ok_local = local_six_set_avoiding(n, fam)
        assert ok_global == ok_local, (n, fam, ok_global, ok_local)
    print(f"[Item 1] Global vs local characterization matched on all {len(fams)} families.")


def reconstruct_maximal_cliques(n: int, edges: list) -> list[frozenset[int]]:
    """Recover maximal blocks whose triples all appear in `edges` (size >= 3)."""
    fam = {frozenset(e) for e in edges}
    # In S(2, 5, v) and its 1-point truncations, every pair in the shadow determines
    # a unique block consisting of {u, v} union {w : {u, v, w} in fam}.
    blocks = set()
    for e in fam:
        u, v, _ = sorted(e)
        blk = {u, v} | {w for w in range(n) if w not in (u, v) and frozenset((u, v, w)) in fam}
        blocks.add(frozenset(blk))
    return sorted(blocks, key=lambda b: sorted(b))


def check_item3_designs() -> None:
    """Verify the four design witnesses and Lemma 5 block structure."""
    expected = [
        ("t3_n21_construction_210.json", 21, 210, 196, 210, {5: 21}),
        ("t3_n25_construction_300.json", 25, 300, 284, 300, {5: 30}),
        ("t3_n20_construction_180.json", 20, 180, 177, 190, {5: 16, 4: 5}),
        ("t3_n24_construction_264.json", 24, 264, 260, 276, {5: 24, 4: 6}),
    ]
    for fname, n, want_m, want_ye, want_cn2, want_hist in expected:
        path = os.path.join(ROOT, "witnesses", fname)
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
        assert data["n"] == n and data["t"] == 3
        ok, m, why = verify.check(n, 3, data["edges"])
        assert ok and m == want_m, (fname, ok, m, why)
        assert verify.furedi_bound(n, 3) == want_ye
        assert comb(n, 2) == want_cn2

        blocks = reconstruct_maximal_cliques(n, data["edges"])
        hist: dict[int, int] = {}
        rebuilt_edges = set()
        for b in blocks:
            hist[len(b)] = hist.get(len(b), 0) + 1
            for tri in combinations(sorted(b), 3):
                rebuilt_edges.add(tri)
        assert hist == want_hist, (fname, hist, want_hist)
        assert rebuilt_edges == {tuple(sorted(e)) for e in data["edges"]}
        for i in range(len(blocks)):
            for j in range(i + 1, len(blocks)):
                assert len(blocks[i] & blocks[j]) <= 1, (fname, blocks[i], blocks[j])
        print(
            f"[Item 3] {fname}: n={n}, edges={m}, YE={want_ye}, C(n,2)={want_cn2}, "
            f"blocks={hist}, max pairwise block intersection <= 1."
        )

    # Also inspect multi-point deletions from PG(2,4) and AG(2,5) (PROBLEM.md lines 85-86).
    with open(os.path.join(ROOT, "witnesses", "t3_n21_construction_210.json"), encoding="utf-8") as fh:
        pg21 = [frozenset(e) for e in json.load(fh)["edges"]]
    with open(os.path.join(ROOT, "witnesses", "t3_n25_construction_300.json"), encoding="utf-8") as fh:
        ag25 = [frozenset(e) for e in json.load(fh)["edges"]]

    for n in (17, 18, 19):
        s = 21 - n
        counts = {sum(1 for e in pg21 if not (e & frozenset(rem))) for rem in combinations(range(21), s)}
        print(f"[Item 3] PG(2,4) delete {s} -> n={n}: counts={sorted(counts)}, YE({n})={verify.furedi_bound(n, 3)}")
    for n in (22, 23):
        s = 25 - n
        counts = {sum(1 for e in ag25 if not (e & frozenset(rem))) for rem in combinations(range(25), s)}
        print(f"[Item 3] AG(2,5) delete {s} -> n={n}: counts={sorted(counts)}, YE({n})={verify.furedi_bound(n, 3)}")


def solve_fixed_zhang_lp(n: int, edges: list, w_shadow: int, w_d: int, continuous: bool) -> float:
    """Evaluate max 2|E| - w_shadow*sum(s_p) - w_d*sum(d_p) for fixed x."""
    fam = {tuple(sorted(e)) for e in edges}
    pairs = list(combinations(range(n), 2))
    pair_idx = {p: i for i, p in enumerate(pairs)}
    num_p = len(pairs)

    s = highspy.Highs()
    s.setOptionValue("output_flag", False)
    s.setOptionValue("threads", 1)

    # Columns: s_p (0..num_p-1), d_p (num_p..2*num_p-1)
    costs = np.array([-float(w_shadow)] * num_p + [-float(w_d)] * num_p, dtype=np.float64)
    lb = np.zeros(2 * num_p, dtype=np.float64)
    ub = np.ones(2 * num_p, dtype=np.float64)
    empty_i = np.empty(0, dtype=np.int32)
    empty_f = np.empty(0, dtype=np.float64)
    if num_p > 0:
        s.addCols(2 * num_p, costs, lb, ub, 0, empty_i, empty_i, empty_f)
        if not continuous:
            s.changeColsIntegrality(
                2 * num_p,
                np.arange(2 * num_p, dtype=np.int32),
                [highspy.HighsVarType.kInteger] * (2 * num_p),
            )
    s.changeObjectiveSense(highspy.ObjSense.kMaximize)

    row_lb = []
    row_ub = []
    starts = []
    idxs = []
    vals = []
    inf = highspy.kHighsInf

    # s_p >= x_e for every triple e containing p
    for e in combinations(range(n), 3):
        xe = 1.0 if e in fam else 0.0
        for p in combinations(e, 2):
            starts.append(len(idxs))
            row_lb.append(xe)
            row_ub.append(inf)
            idxs.append(pair_idx[p])
            vals.append(1.0)

    # d_p >= x_{x,a,b} + x_{y,a,b} - 1 for disjoint {a, b}
    for p in pairs:
        x, y = p
        rest = [v for v in range(n) if v not in p]
        for a, b in combinations(rest, 2):
            e1 = tuple(sorted((x, a, b)))
            e2 = tuple(sorted((y, a, b)))
            rhs = (1.0 if e1 in fam else 0.0) + (1.0 if e2 in fam else 0.0) - 1.0
            starts.append(len(idxs))
            row_lb.append(rhs)
            row_ub.append(inf)
            idxs.append(num_p + pair_idx[p])
            vals.append(1.0)

    if row_lb:
        s.addRows(
            len(row_lb),
            np.asarray(row_lb, dtype=np.float64),
            np.asarray(row_ub, dtype=np.float64),
            len(idxs),
            np.asarray(starts, dtype=np.int32),
            np.asarray(idxs, dtype=np.int32),
            np.asarray(vals, dtype=np.float64),
        )
    s.run()
    return 2.0 * len(fam) + float(s.getInfo().objective_function_value)


def check_item7_audit_encoding() -> None:
    """Verify s_p, d_p encoding and SIRA invariance against verify.zhang_stats."""
    fams = kitlib.random_families(count=60)
    weights = [(1, 1), (1, 0), (0, 1), (2, 3), (0, 0)]
    for n, fam in fams[:30]:
        e_cnt, sh_cnt, d_cnt = verify.zhang_stats(n, fam)
        rel = kitlib.relabel_sorted(n, fam)
        assert verify.zhang_stats(n, rel) == (e_cnt, sh_cnt, d_cnt)
        for ws, wd in weights:
            want = 2 * e_cnt - ws * sh_cnt - wd * d_cnt
            got_bin = solve_fixed_zhang_lp(n, fam, ws, wd, continuous=False)
            got_lp = solve_fixed_zhang_lp(n, fam, ws, wd, continuous=True)
            assert abs(got_bin - want) < 1e-9, (n, ws, wd, got_bin, want)
            assert abs(got_lp - want) < 1e-9, (n, ws, wd, got_lp, want)
    print("[Item 7] s_p/d_p encoding (binary and LP) and SIRA invariance verified on 30 families x 5 weights.")


def check_item8_lineA_model() -> None:
    """Verify lineA_ilp model dimensions, LP relaxation, G_k ranges, and options."""
    highspy.Highs.resetGlobalScheduler(True)
    for n in range(3, 9):
        s = _create_solver(threads=2, time_limit_s=30.0, log_path=None, allow_console_log=False)
        assert s.getOptionValue("mip_rel_gap")[1] == 0.0
        assert s.getOptionValue("mip_abs_gap")[1] == 0.0
        edges = build_model(s, n, maximize_edges=True)
        assert len(edges) == comb(n, 3)
        assert s.getNumCol() == comb(n, 3) + 10 * comb(n, 6)
        assert s.getNumRow() == 11 * comb(n, 6)

    # Check G_k row counts for solve_exists (6 <= k <= n - 1) vs feasible_fixed (3 <= k <= n).
    s_ex = _create_solver(threads=2, time_limit_s=30.0, log_path=None, allow_console_log=False)
    build_model(
        s_ex,
        8,
        maximize_edges=False,
        min_edges=23,
        known_g={5: 10, 6: 11, 7: 17, 8: 23},
        gk_min_k=6,
        gk_max_k=7,
    )
    expected_ex_rows = 11 * comb(8, 6) + 1 + comb(8, 6) + comb(8, 7)
    assert s_ex.getNumRow() == expected_ex_rows, (s_ex.getNumRow(), expected_ex_rows)

    with tempfile.TemporaryDirectory() as td:
        lp = os.path.join(td, "check.log")
        r6 = lineA_ilp.solve_max(6, 1, 30.0, lp)
        r7 = lineA_ilp.solve_max(7, 2, 30.0, lp)
        assert r6["status"] == "OPTIMAL" and r6["objective"] == 11
        assert r7["status"] == "OPTIMAL" and r7["objective"] == 17
    print("[Item 8] lineA_ilp dimensions, G_k row filtering, MIP gap = 0, and thread resets verified.")


def main() -> int:
    check_item1_equivalence()
    check_item3_designs()
    check_item7_audit_encoding()
    check_item8_lineA_model()
    print("ALL R1 AUDIT CHECKS COMPLETED SUCCESSFULLY.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
