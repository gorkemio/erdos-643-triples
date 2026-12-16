"""Targeted Approach 2A: Deep geometric subgroup relaxation & local branching (G -> H < G).

1. Saves missing low-degree seeds for n=10..13 from Approach 1 winners (Z_10, Z_11, D3_c4_f0, Frob_Z13_d12).
2. Solves key geometric / elementary-abelian groups that timed out at 6s in Approach 1 with a
   deeper 25-30s time limit (e.g. PG24_del2_trans16 on n=19, Z2_4_fix2 on n=18, etc.).
3. Performs genuine 2-step symmetry breaking G -> H < G around the PG(2,4)-punctured families
   on n=15..19: relaxes Z_2^4 -> Z_2^3 -> Z_2^2 -> Z_2 (and PG24 stabilizers -> index-2/3/4
   subgroups) with Hamming local branching (radius 10, 20, 35) around the G-invariant solution!
"""

from __future__ import annotations

import json
import os
import sys
import time
from math import comb
from typing import Dict, List, Sequence, Tuple

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, os.path.join(ROOT_DIR, "tools"))

import verify  # type: ignore  # noqa: E402
from groups import (  # noqa: E402
    _mat3_perm_pg24,
    _pg24_points,
    _restrict_gens_to_complement,
    build_group_catalog,
)
from orbit_ilp import get_space, solve_orbit_ilp, ye_bound  # noqa: E402

DATE_STR = "2026-11-24"


def save_json(path: str, n: int, edges: List[List[int]], method: str) -> None:
    with open(path, "w", encoding="utf-8") as f:
        json.dump(
            {"n": n, "t": 3, "edges": edges, "found_by": "agent", "method": method, "date": DATE_STR},
            f,
        )


def save_missing_lowdeg_seeds_10_13(threads: int = 2) -> None:
    seed_dir = os.path.join(SCRIPT_DIR, "seeds")
    os.makedirs(seed_dir, exist_ok=True)
    targets = {
        10: ["Z_10", "Z5_c2_f0"],
        11: ["Z_11", "Z_8_x_Z3"],
        12: ["D3_c4_f0", "Z6_c2_f0"],
        13: ["Frob_Z13_d12", "D_13"],
    }
    for n, gnames in targets.items():
        cat = dict(build_group_catalog(n))
        for rank, gname in enumerate(gnames, start=1):
            gens = cat[gname]
            res = solve_orbit_ilp(n, gens, time_limit=10.0, forbid_full_star=False, threads=threads)
            ok, m, why = verify.check(n, 3, res["edges"])
            assert ok and m == res["edge_count"], (n, gname, why)
            spath = os.path.join(seed_dir, f"seed_lowdeg_n{n}_r{rank}_m{m}_{gname}.json")
            save_json(spath, n, res["edges"], f"far-from-star symmetric seed ({gname})")
            print(f"[seed 10..13] saved {os.path.basename(spath)} (maxd={res['max_degree']})", flush=True)


def edges_to_orbit_vec(n: int, edges: Sequence[Sequence[int]], gens: Sequence[Sequence[int]]) -> Tuple[List[int], bool]:
    """Convert an edge list into a 0/1 orbit vector under <gens>; also check exact <gens>-invariance."""
    space = get_space(n)
    m2i = space.mask_to_idx
    edge_idx = {m2i[(1 << e[0]) | (1 << e[1]) | (1 << e[2])] for e in edges}
    _, orbits, _ = space.compute_orbits(gens)
    vec = [0] * len(orbits)
    exact_inv = True
    for oid, orb in enumerate(orbits):
        in_cnt = sum(1 for t in orb if t in edge_idx)
        if in_cnt == len(orb):
            vec[oid] = 1
        elif in_cnt > 0:
            exact_inv = False
            vec[oid] = 1 if in_cnt * 2 >= len(orb) else 0
    return vec, exact_inv


def run_pg24_deep_relax(threads: int = 2) -> Dict:
    res_dir = os.path.join(SCRIPT_DIR, "results")
    cand_dir = os.path.join(SCRIPT_DIR, "candidates")
    seed_dir = os.path.join(SCRIPT_DIR, "seeds")
    os.makedirs(res_dir, exist_ok=True)
    os.makedirs(cand_dir, exist_ok=True)
    os.makedirs(seed_dir, exist_ok=True)

    t0 = time.perf_counter()
    logs: List[Dict] = []

    def record(label: str, n: int, res: Dict) -> None:
        ye = ye_bound(n)
        m = res["edge_count"]
        if m > 0:
            ok, m2, why = verify.check(n, 3, res["edges"])
            assert ok and m == m2, (label, n, why)
        if m > ye:
            cpath = os.path.join(cand_dir, f"BEAT_PG24RELAX_n{n}_m{m}_{label}.json")
            save_json(cpath, n, res["edges"], f"PG24 subgroup relaxation ({label})")
            print(f"  *** BEATS YE({n})={ye}! m={m} label={label} -> {cpath} ***", flush=True)
        elif m == ye and not res["is_full_star"]:
            cpath = os.path.join(cand_dir, f"NONSTAR_YE_PG24RELAX_n{n}_m{m}_{label}.json")
            save_json(cpath, n, res["edges"], f"non-star PG24 subgroup relaxation ({label})")
            print(f"  *** NON-STAR YE({n})={ye}! m={m} label={label} ***", flush=True)
        entry = {
            "label": label,
            "n": n,
            "ye": ye,
            "status": res["status"],
            "edge_count": m,
            "upper_bound": res["upper_bound"],
            "is_full_star": res["is_full_star"],
            "max_degree": res["max_degree"],
            "num_orbits": res["num_orbits"],
            "num_alive": res["num_alive"],
            "elapsed": res["elapsed"],
        }
        logs.append(entry)
        print(
            f"  [PG24-relax] n={n} {label:34s} orbs={res['num_orbits']:3d} alive={res['num_alive']:3d} "
            f"m={m:3d} ({res['status'][:4]}) ub={res['upper_bound']:.1f} star={int(res['is_full_star'])} "
            f"maxd={res['max_degree']:3d} t={res['elapsed']:.2f}s",
            flush=True,
        )

    # 1. Deep solve of key PG24 / Z2^4 groups that hit 6s time limit in Approach 1
    deep_targets = [
        (19, "PG24_del2_trans16", 35.0, False),
        (19, "PG24_del2_diag9", 25.0, True),
        (18, "Z2_4_fix2", 25.0, False),
        (18, "PG24_del3col_288_sub_ord8", 25.0, False),
        (16, "AG24_trans16", 20.0, False),
        (15, "PG24_GL24_180_sub_ord6", 20.0, False),
        (14, "PG24_delBaer_GL32_C7_0", 20.0, False),
    ]
    for n, gname, tl, nostar in deep_targets:
        cat = dict(build_group_catalog(n))
        if gname not in cat:
            continue
        res = solve_orbit_ilp(n, cat[gname], time_limit=tl, forbid_full_star=nostar, threads=threads)
        record(f"deep_{gname}", n, res)

    # 2. Explicit 2-step symmetry breaking G -> H < G on PG(2,4) - 2pts (n=19)
    # Build the 4 translation generators of Z_2^4 on PG(2,4) \ {[1:0:0], [0:1:0]}
    pts, pt_map = _pg24_points()
    deleted19 = {pt_map[(1, 0, 0)], pt_map[(0, 1, 0)]}
    g_tx1 = _mat3_perm_pg24(((1, 0, 1), (0, 1, 0), (0, 0, 1)), pts, pt_map)
    g_tx2 = _mat3_perm_pg24(((1, 0, 2), (0, 1, 0), (0, 0, 1)), pts, pt_map)
    g_ty1 = _mat3_perm_pg24(((1, 0, 0), (0, 1, 1), (0, 0, 1)), pts, pt_map)
    g_ty2 = _mat3_perm_pg24(((1, 0, 0), (0, 1, 2), (0, 0, 1)), pts, pt_map)
    g_da = _mat3_perm_pg24(((2, 0, 0), (0, 1, 0), (0, 0, 1)), pts, pt_map)
    g_db = _mat3_perm_pg24(((1, 0, 0), (0, 2, 0), (0, 0, 1)), pts, pt_map)
    g_swap = _mat3_perm_pg24(((0, 1, 0), (1, 0, 0), (0, 0, 1)), pts, pt_map)

    t1, t2, t3, t4, da, db, sw = _restrict_gens_to_complement(
        [g_tx1, g_tx2, g_ty1, g_ty2, g_da, g_db, g_swap], deleted19
    )

    # Get the 153-edge PG(2,4)-2pts solution via full stabilizer
    res_base19 = solve_orbit_ilp(19, [t1, t2, t3, t4, da, db, sw], time_limit=10.0, threads=threads)
    base19_edges = res_base19["edges"]
    assert len(base19_edges) == 153, len(base19_edges)

    # Relax Z_2^4 -> Z_2^3 (order 8), Z_2^2 (order 4), Z_2 (order 2), and Z_3 (da), Z_3xZ_2^2 (order 12)!
    chain_19 = [
        ("n19_split_Z2_3_xy", [t1, t2, t3]),
        ("n19_split_Z2_2_xonly", [t1, t2]),
        ("n19_split_Z2_2_diag", [t1, t3]),
        ("n19_split_Z2_1", [t1]),
        ("n19_split_Z3_x_Z2_2", [da, t3, t4]),
        ("n19_split_Z3_diag_Z2", [da, sw]),
    ]
    for cname, hgens in chain_19:
        center_vec, exact_inv = edges_to_orbit_vec(19, base19_edges, hgens)
        assert exact_inv, f"{cname} does not preserve PG(2,4)-2pts!"
        for rad in (12, 24, 40):
            res_h = solve_orbit_ilp(
                19,
                hgens,
                time_limit=15.0,
                forbid_full_star=False,
                threads=threads,
                hamming_center=center_vec,
                hamming_radius=rad,
            )
            record(f"{cname}_R{rad}", 19, res_h)
            if res_h["edge_count"] > 153 and not res_h["is_full_star"]:
                spath = os.path.join(seed_dir, f"seed_pg24split_n19_m{res_h['edge_count']}_{cname}_R{rad}.json")
                save_json(spath, 19, res_h["edges"], f"PG24 subgroup split {cname} R={rad}")

    # 3. Also test 2-step symmetry breaking on PG(2,4) - triangle (n=18, 129 edges)
    deleted18 = {pt_map[(1, 0, 0)], pt_map[(0, 1, 0)], pt_map[(0, 0, 1)]}
    g18_da = _mat3_perm_pg24(((2, 0, 0), (0, 1, 0), (0, 0, 1)), pts, pt_map)
    g18_db = _mat3_perm_pg24(((1, 0, 0), (0, 2, 0), (0, 0, 1)), pts, pt_map)
    g18_p3 = _mat3_perm_pg24(((0, 1, 0), (0, 0, 1), (1, 0, 0)), pts, pt_map)
    g18_p2 = _mat3_perm_pg24(((0, 1, 0), (1, 0, 0), (0, 0, 1)), pts, pt_map)
    d18a, d18b, p18_3, p18_2 = _restrict_gens_to_complement([g18_da, g18_db, g18_p3, g18_p2], deleted18)
    res_base18 = solve_orbit_ilp(18, [d18a, d18b, p18_3, p18_2], time_limit=10.0, threads=threads)
    base18_edges = res_base18["edges"]
    assert len(base18_edges) == 129, len(base18_edges)

    chain_18 = [
        ("n18_tri_split_Z3xZ3", [d18a, d18b]),
        ("n18_tri_split_Z3_p3", [p18_3]),
        ("n18_tri_split_S3", [p18_3, p18_2]),
        ("n18_tri_split_Z3_da", [d18a]),
    ]
    for cname, hgens in chain_18:
        center_vec, exact_inv = edges_to_orbit_vec(18, base18_edges, hgens)
        assert exact_inv
        for rad in (16, 32):
            res_h = solve_orbit_ilp(
                18,
                hgens,
                time_limit=12.0,
                forbid_full_star=False,
                threads=threads,
                hamming_center=center_vec,
                hamming_radius=rad,
            )
            record(f"{cname}_R{rad}", 18, res_h)

    summary = {"elapsed_sec": round(time.perf_counter() - t0, 2), "logs": logs}
    out_path = os.path.join(res_dir, "pg24_relax.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"=== DONE PG24 deep relax in {summary['elapsed_sec']}s ===", flush=True)
    return summary


if __name__ == "__main__":
    save_missing_lowdeg_seeds_10_13(threads=2)
    run_pg24_deep_relax(threads=2)
