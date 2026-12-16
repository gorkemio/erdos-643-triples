"""Approach 1 runner: Systematic Exact Orbit-Union 0-1 ILP sweep for n = 10..19.

Deduplicates groups by canonical triple-orbit partition, sorts by number of alive
orbits (fastest first), runs both unrestricted and (when needed) no-full-star ILPs,
verifies every candidate with tools/verify.py's check(), saves top non-star seeds
for Approach 2 and @anneal, and checkpoints results to search/symmetric/results/.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from math import comb
from typing import Dict, List, Tuple

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, os.path.join(ROOT_DIR, "tools"))

import verify  # type: ignore  # noqa: E402
from groups import build_group_catalog  # noqa: E402
from orbit_ilp import (  # noqa: E402
    extract_orbit_conflicts,
    get_space,
    orbit_partition_key,
    solve_orbit_ilp,
    ye_bound,
)

DATE_STR = "2026-11-24"


def ensure_dirs() -> Tuple[str, str, str]:
    res_dir = os.path.join(SCRIPT_DIR, "results")
    cand_dir = os.path.join(SCRIPT_DIR, "candidates")
    seed_dir = os.path.join(SCRIPT_DIR, "seeds")
    for d in (res_dir, cand_dir, seed_dir):
        os.makedirs(d, exist_ok=True)
    return res_dir, cand_dir, seed_dir


def save_witness_json(path: str, n: int, edges: List[List[int]], method: str) -> None:
    payload = {
        "n": n,
        "t": 3,
        "edges": edges,
        "found_by": "agent",
        "method": method,
        "date": DATE_STR,
    }
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f)


def choose_time_limit(num_alive: int, base_limit: float) -> float:
    if num_alive <= 60:
        return min(base_limit, 10.0)
    if num_alive <= 140:
        return min(base_limit, 6.0)
    if num_alive <= 240:
        return min(base_limit, 4.0)
    return min(base_limit, 3.0)


def run_for_n(
    n: int,
    time_limit: float = 10.0,
    max_alive: int = 240,
    threads: int = 2,
) -> Dict:
    res_dir, cand_dir, seed_dir = ensure_dirs()
    ye = ye_bound(n)
    max_star_deg = comb(n - 1, 2)
    lowdeg_thresh = int(0.65 * max_star_deg)
    space = get_space(n)

    t0 = time.perf_counter()
    catalog = build_group_catalog(n, include_small_cyclic=True)

    # Deduplicate by triple-orbit partition
    unique_groups: List[Tuple[int, int, str, List[Tuple[int, ...]]]] = []
    seen_keys = set()
    for name, gens in catalog:
        triple_orb, orbits, _ = space.compute_orbits(gens)
        key = orbit_partition_key(orbits)
        if key in seen_keys:
            continue
        seen_keys.add(key)
        unique_groups.append((len(orbits), len(unique_groups), name, gens))

    # Sort ascending by number of orbits so compact symmetric groups solve first
    unique_groups.sort(key=lambda x: (x[0], x[1]))

    print(f"\n=== SWEEP n={n} (YE={ye}, C(n,2)={comb(n,2)}, unique groups={len(unique_groups)}) ===", flush=True)

    records: List[Dict] = []
    best_any = {"edge_count": -1, "group": None, "is_full_star": False}
    best_nonstar = {"edge_count": -1, "group": None, "degree_sequence": []}
    best_lowdeg = {"edge_count": -1, "group": None, "max_degree": 0, "degree_sequence": []}
    top_nonstar: List[Tuple[int, str, List[List[int]], List[int]]] = []
    top_lowdeg: List[Tuple[int, str, List[List[int]], List[int]]] = []
    seen_nonstar_edges = set()
    seen_lowdeg_edges = set()

    for idx, (num_orbs, _, name, gens) in enumerate(unique_groups):
        if num_orbs > max_alive:
            triple_orb, orbits, _ = space.compute_orbits(gens)
            alive_orbs, _, _, _, _ = extract_orbit_conflicts(space, triple_orb, orbits)
            if len(alive_orbs) > max_alive:
                records.append({
                    "group": name,
                    "num_orbits": num_orbs,
                    "num_alive": len(alive_orbs),
                    "skipped": True,
                })
                continue

        # Solve unrestricted orbit ILP
        tl = choose_time_limit(num_orbs, time_limit)
        res = solve_orbit_ilp(n, gens, time_limit=tl, forbid_full_star=False, threads=threads)
        if res["edge_count"] > 0:
            ok, m, why = verify.check(n, 3, res["edges"])
            if not ok or m != res["edge_count"]:
                raise RuntimeError(f"VERIFY FAILED on n={n} group={name}: {why}")

        rec = {
            "group": name,
            "num_orbits": res["num_orbits"],
            "num_alive": res["num_alive"],
            "status": res["status"],
            "edge_count": res["edge_count"],
            "upper_bound": res["upper_bound"],
            "is_full_star": res["is_full_star"],
            "max_degree": res["max_degree"],
            "degree_sequence": res["degree_sequence"],
            "elapsed": res["elapsed"],
        }

        # Check if beats YE(n) or ties YE(n) without full star
        def record_candidate(m_val: int, edges: List[List[int]], is_star: bool, deg_seq: List[int], tag: str) -> None:
            nonlocal best_any, best_nonstar, best_lowdeg
            maxd = deg_seq[0] if deg_seq else 0
            if m_val > best_any["edge_count"]:
                best_any = {"edge_count": m_val, "group": f"{name}{tag}", "is_full_star": is_star}
            if (not is_star) and m_val > best_nonstar["edge_count"]:
                best_nonstar = {
                    "edge_count": m_val,
                    "group": f"{name}{tag}",
                    "degree_sequence": deg_seq,
                }
            if maxd <= lowdeg_thresh and m_val > best_lowdeg["edge_count"]:
                best_lowdeg = {
                    "edge_count": m_val,
                    "group": f"{name}{tag}",
                    "max_degree": maxd,
                    "degree_sequence": deg_seq,
                }
            if m_val > ye:
                cpath = os.path.join(cand_dir, f"BEAT_n{n}_m{m_val}_{name}{tag}.json")
                save_witness_json(cpath, n, edges, f"orbit ILP under {name}{tag}")
                print(
                    f"  *** BEATS YE({n})={ye}! m={m_val} group={name}{tag} star={is_star} -> {cpath} ***",
                    flush=True,
                )
            elif m_val == ye and not is_star:
                cpath = os.path.join(cand_dir, f"NONSTAR_YE_n{n}_m{m_val}_{name}{tag}.json")
                save_witness_json(cpath, n, edges, f"non-star orbit ILP under {name}{tag}")
                print(
                    f"  *** NON-STAR YE({n})={ye}! m={m_val} group={name}{tag} maxdeg={maxd} -> {cpath} ***",
                    flush=True,
                )
            if not is_star and m_val > 0:
                ekey = tuple(tuple(e) for e in edges)
                if ekey not in seen_nonstar_edges:
                    seen_nonstar_edges.add(ekey)
                    top_nonstar.append((m_val, f"{name}{tag}", edges, deg_seq))
                    top_nonstar.sort(key=lambda x: -x[0])
                    if len(top_nonstar) > 6:
                        top_nonstar.pop()
            if maxd <= lowdeg_thresh and m_val > 0:
                ekey = tuple(tuple(e) for e in edges)
                if ekey not in seen_lowdeg_edges:
                    seen_lowdeg_edges.add(ekey)
                    top_lowdeg.append((m_val, f"{name}{tag}", edges, deg_seq))
                    top_lowdeg.sort(key=lambda x: -x[0])
                    if len(top_lowdeg) > 6:
                        top_lowdeg.pop()

        record_candidate(res["edge_count"], res["edges"], res["is_full_star"], res["degree_sequence"], "")

        # If unrestricted hit a full star, also solve with forbid_full_star=True (fast budget for large alive)
        if res["is_full_star"]:
            tl_ns = min(tl, 5.0) if res["num_alive"] <= 100 else 2.5
            res_ns = solve_orbit_ilp(n, gens, time_limit=tl_ns, forbid_full_star=True, threads=threads)
            if res_ns["edge_count"] > 0:
                ok, m, why = verify.check(n, 3, res_ns["edges"])
                if not ok or m != res_ns["edge_count"]:
                    raise RuntimeError(f"VERIFY FAILED (no-star) on n={n} group={name}: {why}")
            rec["nonstar_edge_count"] = res_ns["edge_count"]
            rec["nonstar_status"] = res_ns["status"]
            rec["nonstar_max_degree"] = res_ns["max_degree"]
            rec["nonstar_elapsed"] = res_ns["elapsed"]
            record_candidate(
                res_ns["edge_count"],
                res_ns["edges"],
                res_ns["is_full_star"],
                res_ns["degree_sequence"],
                "_nostar",
            )

        records.append(rec)

        if (
            (idx + 1) % 25 == 0
            or res["edge_count"] >= ye - 1
            or (res["max_degree"] <= lowdeg_thresh and res["edge_count"] >= best_lowdeg["edge_count"] and res["edge_count"] >= int(0.6 * ye))
        ):
            print(
                f"  [{idx+1:3d}/{len(unique_groups)}] {name:28s} orbs={res['num_orbits']:3d} alive={res['num_alive']:3d} "
                f"m={res['edge_count']:3d} ({res['status'][:4]}) star={int(res['is_full_star'])} maxd={res['max_degree']:3d} "
                f"t={res['elapsed']:.2f}s | best_any={best_any['edge_count']} best_ns={best_nonstar['edge_count']} best_lowd={best_lowdeg['edge_count']}",
                flush=True,
            )

    # Save top non-star seeds and top far-from-star (low-degree) seeds for Approach 2 and @anneal
    saved_seeds = []
    for rank, (m_val, gname, edges, deg_seq) in enumerate(top_nonstar[:3], start=1):
        spath = os.path.join(seed_dir, f"seed_n{n}_r{rank}_m{m_val}_{gname}.json")
        save_witness_json(spath, n, edges, f"symmetric non-star seed ({gname})")
        saved_seeds.append({"kind": "nonstar", "rank": rank, "edge_count": m_val, "group": gname, "max_degree": deg_seq[0], "file": spath})
    for rank, (m_val, gname, edges, deg_seq) in enumerate(top_lowdeg[:3], start=1):
        spath = os.path.join(seed_dir, f"seed_lowdeg_n{n}_r{rank}_m{m_val}_{gname}.json")
        save_witness_json(spath, n, edges, f"far-from-star symmetric seed ({gname})")
        saved_seeds.append({"kind": "lowdeg", "rank": rank, "edge_count": m_val, "group": gname, "max_degree": deg_seq[0], "file": spath})

    summary = {
        "n": n,
        "ye": ye,
        "max_star_deg": max_star_deg,
        "total_unique_groups": len(unique_groups),
        "best_any": best_any,
        "best_nonstar": best_nonstar,
        "best_lowdeg": best_lowdeg,
        "saved_seeds": saved_seeds,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "records": records,
    }
    out_path = os.path.join(res_dir, f"sweep_n{n}.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(
        f"=== DONE n={n}: best_any={best_any['edge_count']} ({best_any['group']}, star={best_any['is_full_star']}), "
        f"best_ns={best_nonstar['edge_count']} ({best_nonstar['group']}), "
        f"best_lowd={best_lowdeg['edge_count']} ({best_lowdeg['group']}, maxd={best_lowdeg['max_degree']}), "
        f"YE={ye}, time={summary['elapsed_sec']}s ===",
        flush=True,
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Approach 1: Exact orbit-union ILP sweep")
    parser.add_argument("--n", type=int, nargs="+", default=list(range(10, 20)), help="n values to sweep")
    parser.add_argument("--time-limit", type=float, default=15.0, help="per-group ILP time limit (sec)")
    parser.add_argument("--max-alive", type=int, default=350, help="skip groups with > max_alive orbits")
    parser.add_argument("--threads", type=int, default=2, help="HiGHS threads (keep at 2)")
    args = parser.parse_args()

    for n in args.n:
        run_for_n(n, time_limit=args.time_limit, max_alive=args.max_alive, threads=args.threads)


if __name__ == "__main__":
    main()
