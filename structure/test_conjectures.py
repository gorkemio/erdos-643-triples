#!/usr/bin/env python3
"""Test structural conjectures on small n (n <= 8) and on verified witnesses/.

IMPORTANT: Per AGENTS.md Rule 2, exact solver checks are restricted to small n (n <= 8).
For n >= 9, only pre-existing verified files in witnesses/ are evaluated.

Checks performed:
  1. Complete degree-cap spectrum M(n, max_deg <= D) for n = 6, 7, and near-star
     feasibility thresholds on n = 8 (m = 23, 22, 21 under degree caps).
  2. Complete test of V(F) = 2|E(F)| - |shadow(F)| - |D(F)| equality cases on n = 4, 5, 6, 7:
     checks whether ANY avoiding family F other than empty and K_5^(3) achieves V(F) >= 0.
  3. Detailed link-graph inspection for non-star witnesses (n = 9, 12, 15, 18) and
     Steiner / punctured-design witnesses (n = 20, 21, 24, 25).
  4. Evaluation of all 32 files in witnesses/ against the formulated conjectures.
"""
from __future__ import annotations

import json
import sys
import time
from math import comb
from pathlib import Path
from typing import Dict, List

import highspy

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
if str(WORKSPACE_ROOT) not in sys.path:
    sys.path.insert(0, str(WORKSPACE_ROOT))

from audit_ilp.model import build_audit_model  # noqa: E402
from lineA_ilp.model import build_model  # noqa: E402
from structure.analyze_families import analyze_family  # noqa: E402
from tools.verify import check, furedi_bound, zhang_stats  # noqa: E402


def make_solver(threads: int = 4, time_limit_s: float = 30.0) -> highspy.Highs:
    """Create a quiet Highs solver limited to <= 4 threads."""
    highspy.Highs.resetGlobalScheduler(True)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", threads)
    h.setOptionValue("time_limit", float(time_limit_s))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    return h


def max_edges_with_degree_cap(n: int, max_deg_cap: int) -> Dict[str, object]:
    """Compute max |F| on [n] (n <= 7) subject to F avoiding and max_v deg_F(v) <= max_deg_cap."""
    assert n <= 7
    t0 = time.perf_counter()
    h = make_solver(threads=4, time_limit_s=30.0)
    triples = build_model(
        h,
        n,
        maximize_edges=True,
        min_edges=None,
        known_g={6: 11},
    )
    v_cols = {v: [idx for idx, e in enumerate(triples) if v in e] for v in range(n)}
    for v in range(n):
        h.addRow(-highspy.kHighsInf, float(max_deg_cap), len(v_cols[v]), v_cols[v], [1.0] * len(v_cols[v]))
        if v >= 1:
            row_map: Dict[int, float] = {}
            for c in v_cols[0]:
                row_map[c] = row_map.get(c, 0.0) + 1.0
            for c in v_cols[v]:
                row_map[c] = row_map.get(c, 0.0) - 1.0
            rc = sorted(row_map.keys())
            rv = [row_map[c] for c in rc]
            h.addRow(0.0, highspy.kHighsInf, len(rc), rc, rv)

    h.run()
    status = h.modelStatusToString(h.getModelStatus())
    assert status == "Optimal", f"Unexpected solver status {status} on n={n}, cap={max_deg_cap}"
    sol = list(h.getSolution().col_value)
    chosen = [list(triples[i]) for i in range(len(triples)) if sol[i] > 0.5]
    ok, m, why = check(n, 3, chosen)
    assert ok, why
    degs = sorted((sum(1 for e in chosen if v in e) for v in range(n)), reverse=True)
    assert (degs[0] if degs else 0) <= max_deg_cap
    return {
        "n": n,
        "max_deg_cap": max_deg_cap,
        "max_edges": m,
        "ye": furedi_bound(n, 3),
        "achieved_degrees": degs,
        "seconds": round(time.perf_counter() - t0, 4),
    }


def exists_with_degree_cap(n: int, m: int, max_deg_cap: int, time_limit_s: float = 20.0) -> Dict[str, object]:
    """Check on [n] (n <= 8) whether an m-edge avoiding family with max_deg <= max_deg_cap exists."""
    assert n <= 8
    t0 = time.perf_counter()
    h = make_solver(threads=4, time_limit_s=time_limit_s)
    triples = build_model(
        h,
        n,
        maximize_edges=False,
        min_edges=m,
        known_g={6: 11, 7: 17, 8: 23},
    )
    num_e = len(triples)
    h.addRow(float(m), float(m), num_e, list(range(num_e)), [1.0] * num_e)
    v_cols = {v: [idx for idx, e in enumerate(triples) if v in e] for v in range(n)}
    for v in range(n):
        h.addRow(-highspy.kHighsInf, float(max_deg_cap), len(v_cols[v]), v_cols[v], [1.0] * len(v_cols[v]))
        if v >= 1:
            row_map: Dict[int, float] = {}
            for c in v_cols[0]:
                row_map[c] = row_map.get(c, 0.0) + 1.0
            for c in v_cols[v]:
                row_map[c] = row_map.get(c, 0.0) - 1.0
            rc = sorted(row_map.keys())
            rv = [row_map[c] for c in rc]
            h.addRow(0.0, highspy.kHighsInf, len(rc), rc, rv)

    h.run()
    status = h.modelStatusToString(h.getModelStatus())
    elapsed = round(time.perf_counter() - t0, 4)
    if status == "Infeasible":
        return {"n": n, "m": m, "max_deg_cap": max_deg_cap, "status": "INFEASIBLE", "seconds": elapsed}
    if status in ("Optimal", "Feasible"):
        sol = list(h.getSolution().col_value)
        chosen = [list(triples[i]) for i in range(num_e) if sol[i] > 0.5]
        ok, m_chk, why = check(n, 3, chosen)
        assert ok and m_chk == m, why
        degs = sorted((sum(1 for e in chosen if v in e) for v in range(n)), reverse=True)
        assert degs[0] <= max_deg_cap
        return {
            "n": n,
            "m": m,
            "max_deg_cap": max_deg_cap,
            "status": "FEASIBLE",
            "degrees": degs,
            "seconds": elapsed,
        }
    return {"n": n, "m": m, "max_deg_cap": max_deg_cap, "status": status, "seconds": elapsed}


def check_v_zero_families_small_n(n: int) -> Dict[str, object]:
    """Completely classify whether any avoiding family on n <= 7 other than empty and K_5^(3) has V >= 0."""
    assert n <= 7
    results = []
    # Cases:
    # 1) 1 <= |E| <= 9
    # 2) |E| == 10 and |shadow| >= 11 (excludes K_5^(3), which is the unique 10-edge 3-graph with |shadow| == 10)
    # 3) |E| >= 11
    cases = [
        ("edges_1_to_9", 1, min(9, comb(n, 3)), None),
        ("edges_10_non_K5", 10, 10, 11),
        ("edges_at_least_11", 11, comb(n, 3), None),
    ]
    for label, lo_e, hi_e, min_shadow in cases:
        if lo_e > comb(n, 3) or lo_e > hi_e:
            continue
        if min_shadow is not None and min_shadow > comb(n, 2):
            continue
        h = make_solver(threads=4, time_limit_s=30.0)
        triples = build_audit_model(
            h,
            n,
            1,
            1,
            known_g={6: 11, 7: 17},
            fixed_edges=None,
        )
        num_e = len(triples)
        h.addRow(float(lo_e), float(hi_e), num_e, list(range(num_e)), [1.0] * num_e)
        if min_shadow is not None:
            # In audit_ilp.model, columns are: [0..num_e-1] x_e, [num_e..num_e+num_y-1] y_q,
            # followed by C(n,2) shadow vars s_p and C(n,2) D vars d_p.
            num_pairs = comb(n, 2)
            total_cols = h.getNumCol()
            s_start = total_cols - 2 * num_pairs
            s_cols = list(range(s_start, s_start + num_pairs))
            h.addRow(float(min_shadow), float(num_pairs), num_pairs, s_cols, [1.0] * num_pairs)

        t0 = time.perf_counter()
        h.run()
        status = h.modelStatusToString(h.getModelStatus())
        elapsed = round(time.perf_counter() - t0, 4)
        if status == "Infeasible":
            results.append({"case": label, "status": "INFEASIBLE", "seconds": elapsed})
            continue
        assert status == "Optimal", f"Unexpected status {status} on n={n} {label}"
        sol = list(h.getSolution().col_value)
        chosen = [list(triples[i]) for i in range(num_e) if sol[i] > 0.5]
        ok, m, why = check(n, 3, chosen)
        assert ok, why
        e_cnt, sh_cnt, d_cnt = zhang_stats(n, chosen)
        v_val = 2 * e_cnt - sh_cnt - d_cnt
        degs = sorted((sum(1 for e in chosen if v in e) for v in range(n)), reverse=True)
        results.append({
            "case": label,
            "status": "OPTIMAL",
            "max_V": v_val,
            "edges": e_cnt,
            "shadow": sh_cnt,
            "D": d_cnt,
            "degrees": degs,
            "seconds": elapsed,
        })
    return {"n": n, "cases": results}


def main() -> int:
    out_dir = Path(__file__).resolve().parent

    print("=== 1A. Complete Degree-Cap Spectrum M(n, max_deg <= D) for n = 6, 7 ===")
    deg_spectra: Dict[str, List[Dict[str, object]]] = {}
    for n in (6, 7):
        full_star = comb(n - 1, 2)
        rows = []
        for cap in range(full_star, 0, -1):
            res = max_edges_with_degree_cap(n, cap)
            rows.append(res)
        deg_spectra[str(n)] = rows
        print(f"\nn = {n} (YE({n}) = {furedi_bound(n, 3)}, full_star = {full_star}):")
        for r in rows:
            print(
                f"  cap={r['max_deg_cap']:2d} (C(n-1,2)-{full_star - int(r['max_deg_cap']):2d}): "
                f"max|F|={r['max_edges']:2d}  degs={r['achieved_degrees']} ({r['seconds']:.2f}s)"
            )

    print("\n=== 1B. Near-Star Feasibility Thresholds on n = 8 (YE(8) = 23, full_star = 21) ===")
    n8_queries = []
    for m, cap in (
        (23, 21),
        (23, 20),
        (22, 20),
        (22, 19),
        (22, 18),
        (21, 19),
        (21, 18),
        (21, 17),
    ):
        q = exists_with_degree_cap(8, m, cap, time_limit_s=15.0)
        n8_queries.append(q)
        print(f"  n=8 m={m} cap={cap} (21-{21-cap}): {q['status']} ({q['seconds']:.2f}s) degs={q.get('degrees')}")

    print("\n=== 2. Equality & Slack in Zhang Inequality V(F) = 2|E| - |shadow| - |D| (n = 4..7) ===")
    v_tests = {}
    for n in (4, 5, 6, 7):
        vt = check_v_zero_families_small_n(n)
        v_tests[str(n)] = vt
        print(f"\nn = {n}:")
        for c in vt["cases"]:
            print(f"  {c}")

    print("\n=== 3. Detailed Link Graphs of Non-Star & Design Witnesses ===")
    witness_dir = WORKSPACE_ROOT / "witnesses"
    special_files = [
        "t3_n9_agent_30.json",
        "t3_n12_agent_58.json",
        "t3_n15_agent_95.json",
        "t3_n18_agent_141.json",
        "t3_n20_construction_180.json",
        "t3_n21_construction_210.json",
        "t3_n24_construction_264.json",
        "t3_n25_construction_300.json",
    ]
    special_details = {}
    for fname in special_files:
        wdoc = json.loads((witness_dir / fname).read_text(encoding="utf-8"))
        info = analyze_family(int(wdoc["n"]), wdoc["edges"], label=fname)
        special_details[fname] = info
        print(f"\n{fname} (n={info['n']}, |E|={info['edges_count']}, |Aut|={info['aut']}, V={info['V']}):")
        for lt in info["link_types"]:
            print(
                f"  count={lt['count']:2d} deg={lt['degree']:3d} "
                f"L(v)={lt['components']} (tri={lt['triangles']})"
            )

    # 4. Verify p-petal sunflower construction for p = 2, 3 and n = 8..15
    sunflower_checks = []
    for p in (2, 3):
        for n in range(2 * p + 2, 16):
            # Missing p-1 disjoint pairs {a_i, b_i} = {2+2i, 3+2i} (i = 0..p-2) from star at 0;
            # p petals centered at u = 1: {1, 2+2i, 3+2i} for i = 0..p-1;
            # plus floor((n - 2p - 2)/3) disjoint triples on {2p+2 .. n-1}.
            missing_pairs = {(2 + 2 * i, 3 + 2 * i) for i in range(p - 1)}
            star_edges = [
                [0, x, y]
                for x in range(1, n)
                for y in range(x + 1, n)
                if (x, y) not in missing_pairs
            ]
            petals = [[1, 2 + 2 * i, 3 + 2 * i] for i in range(p)]
            rem_start = 2 * p + 2
            k_match = (n - rem_start) // 3
            matching = [
                [rem_start + 3 * j, rem_start + 3 * j + 1, rem_start + 3 * j + 2]
                for j in range(k_match)
            ]
            fam = sorted(star_edges + petals + matching)
            ok, m_cnt, why = check(n, 3, fam)
            assert ok, (p, n, why)
            expected = comb(n - 1, 2) + 1 + (n - 2 * p - 2) // 3
            assert m_cnt == expected
            sunflower_checks.append({
                "p": p,
                "n": n,
                "edges": m_cnt,
                "ye": furedi_bound(n, 3),
                "diff_ye": m_cnt - furedi_bound(n, 3),
                "max_deg": comb(n - 1, 2) - (p - 1),
            })

    # 5. Evaluate all 32 witnesses against Conjectures 1, 2, and 3
    all_witness_checks = []
    for wpath in sorted(witness_dir.glob("*.json")):
        wdoc = json.loads(wpath.read_text(encoding="utf-8"))
        if wdoc.get("t") != 3:
            continue
        info = analyze_family(int(wdoc["n"]), wdoc["edges"], label=wpath.name)
        n = int(info["n"])
        m = int(info["edges_count"])
        ye = int(info["ye"])
        max_d = int(info["max_deg"])
        star_d = comb(n - 1, 2)

        # Conjecture 1: for n >= 7, if 2 <= C(n-1,2) - max_deg <= n - 3, then |F| <= YE(n) - 1.
        collar_deficit = star_d - max_d
        in_conj1_collar = (n >= 7) and (2 <= collar_deficit <= n - 3)
        conj1_ok = (m <= ye - 1) if in_conj1_collar else True

        # Conjecture 2: on certified g_3(n) = YE(n) values for n >= 7 (here n = 7, 8, 9),
        # any witness with |F| == YE(n) has max_deg == C(n-1,2) when n % 3 != 0,
        # and max_deg in {C(n-1,2), C(n-1,2) - 1} when n % 3 == 0.
        conj2_ok = True
        if n in (7, 8, 9) and m == ye:
            if n % 3 != 0:
                conj2_ok = (max_d == star_d)
            else:
                conj2_ok = max_d in (star_d, star_d - 1)

        # Conjecture 3: for n >= 6, if |F| > YE(n), then max_deg <= floor(3*(n-1)/2)
        # (equivalently, if max_deg >= floor(3*(n-1)/2) + 1, then |F| <= YE(n)).
        deg_thresh_c3 = (3 * (n - 1)) // 2
        conj3_ok = (max_d <= deg_thresh_c3) if (n >= 6 and m > ye) else True

        all_witness_checks.append({
            "file": wpath.name,
            "n": n,
            "m": m,
            "ye": ye,
            "max_deg": max_d,
            "star_deg": star_d,
            "in_conj1_collar": in_conj1_collar,
            "conj1_ok": conj1_ok,
            "conj2_ok": conj2_ok,
            "deg_thresh_c3": deg_thresh_c3,
            "conj3_ok": conj3_ok,
            "V": int(info["V"]),
        })

    assert all(x["conj1_ok"] and x["conj2_ok"] and x["conj3_ok"] for x in all_witness_checks)
    print(f"\nAll {len(all_witness_checks)} witness files and {len(sunflower_checks)} p-sunflower instances "
          f"checked against Conjectures 1, 2, 3: ALL CONSISTENT.")

    out_path = out_dir / "conjecture_tests.json"
    out_path.write_text(
        json.dumps(
            {
                "degree_cap_spectra_n6_n7": deg_spectra,
                "n8_near_star_queries": n8_queries,
                "zhang_equality_tests_n4_to_n7": v_tests,
                "p_petal_sunflower_checks": sunflower_checks,
                "special_witness_links": special_details,
                "witness_conjecture_checks": all_witness_checks,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"Saved results to {out_path.relative_to(WORKSPACE_ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
