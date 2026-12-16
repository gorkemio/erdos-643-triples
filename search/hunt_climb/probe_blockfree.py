#!/usr/bin/env python3
"""Phase 3: Block-free (no K_5, no H(3)) V-maximization probe + full verification audit."""

import ctypes
import json
import math
import random
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from tools import verify as vmod
from iso import are_isomorphic, describe_structure, find_h_blocks, find_k5_blocks
from climb_driver import (
    RESULTS_DIR,
    edges_to_mask,
    make_seed,
    mask_to_edges,
    save_witness_and_verify,
    _load_lib,
)
from deep_hunt import _load_lib_ext, make_infeasible_vpos_seed


def run_probe_job(job):
    lib = _load_lib_ext()
    n = job["n"]
    M = math.comb(n, 3)
    rng = random.Random(job["seed"])
    out_fams = (ctypes.c_uint8 * (32 * M))()
    out_meta = (ctypes.c_int * (32 * 4))()
    out_summary = (ctypes.c_int * 4)()

    if job["kind"] == "vpos_t2":
        init_edges = make_infeasible_vpos_seed(n, job["seed_kind"], rng)
        init_mask = edges_to_mask(n, init_edges)
        t0 = time.time()
        cnt = lib.run_min_viol_vpos(
            n, init_mask, ctypes.c_uint64(job["seed"]),
            job["steps"], job["target_V"], job["v_deficit_w"],
            2.5, 0.03, 32, out_fams, out_meta, out_summary,
        )
        dt = time.time() - t0
        return {
            "job": job, "found_pos": int(out_summary[0]),
            "min_viol": int(out_summary[1]), "best_V": int(out_summary[2]),
            "steps": int(out_summary[3]), "elapsed": dt,
            "harvested": [
                {"V": int(out_meta[4*i]), "E": int(out_meta[4*i+1]),
                 "shadow": int(out_meta[4*i+2]), "D": int(out_meta[4*i+3]),
                 "edges": mask_to_edges(n, out_fams, i * M, M)}
                for i in range(cnt)
            ],
        }
    else:
        init_edges = make_seed(n, job["seed_kind"], rng)
        init_mask = edges_to_mask(n, init_edges)
        t0 = time.time()
        cnt = lib.run_penalty_sa(
            n, init_mask, ctypes.c_uint64(job["seed"]),
            job["steps"], 3.5, 0.05, 2.5,
            job["ws"], job["wd"], 0.6,
            job["min_E"], 0, -5, 32, out_fams, out_meta, out_summary,
        )
        dt = time.time() - t0
        return {
            "job": job, "found_pos": int(out_summary[0]),
            "best_V": int(out_summary[1]), "steps": int(out_summary[2]),
            "elapsed": dt,
            "harvested": [
                {"V": int(out_meta[4*i]), "E": int(out_meta[4*i+1]),
                 "shadow": int(out_meta[4*i+2]), "D": int(out_meta[4*i+3]),
                 "edges": mask_to_edges(n, out_fams, i * M, M)}
                for i in range(cnt)
            ],
        }


def main():
    ns = [8, 9, 10, 11, 12, 13, 14]
    jobs = []
    sc = 2026112600
    for n in ns:
        # 1. Soft-weight V>=1 and V>=2 violation attacks
        for tv, vw, sk in [
            (1, 2.0, "two_k5_share2"),
            (1, 15.0, "k6_full"),
            (2, 6.0, "two_k5_share2"),
            (1, 2.0, "dense_random"),
        ]:
            sc += 1
            jobs.append({
                "n": n, "kind": "vpos_t2", "target_V": tv, "v_deficit_w": vw,
                "seed_kind": sk, "seed": sc, "steps": 2_000_000,
            })
        # 2. High-tunneling perturbed-weight SA searching for block-free high-V families
        for ws, wd, sk in [
            (0.75, 1.25, "random_partial"),
            (1.25, 0.75, "star_matching"),
            (0.90, 0.90, "random_greedy_maximal"),
        ]:
            sc += 1
            jobs.append({
                "n": n, "kind": "blockfree_sa", "ws": ws, "wd": wd,
                "seed_kind": sk, "seed": sc, "steps": 2_000_000,
                "min_E": 4,
            })

    t0 = time.time()
    best_bf = {n: None for n in ns}
    min_v1 = {n: 10**9 for n in ns}
    total_steps = 0

    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_probe_job, j) for j in jobs]
        for fut in as_completed(futs):
            res = fut.result()
            j = res["job"]
            n = j["n"]
            total_steps += res["steps"]
            if j["kind"] == "vpos_t2" and j["target_V"] == 1:
                min_v1[n] = min(min_v1[n], res["min_viol"])
            for item in res["harvested"]:
                edges = item["edges"]
                if not edges:
                    continue
                ok, _, _ = vmod.check(n, 3, edges)
                assert ok
                ve, vsh, vd = vmod.zhang_stats(n, edges)
                V = 2 * ve - vsh - vd
                if V > 0:
                    wpath = ROOT / "witnesses" / f"t3_n{n}_agent_{ve}.json"
                    v_ok, v_out, _ = save_witness_and_verify(wpath, n, edges, "hunt_climb phase3")
                    assert v_ok
                    print(f"!!! URGENT V>0 VERIFIED: {wpath}\n{v_out}")
                    return 99
                if not find_k5_blocks(n, edges) and not find_h_blocks(n, edges):
                    cur = best_bf[n]
                    if cur is None or (V, ve) > (cur["V"], cur["E"]):
                        best_bf[n] = {"V": V, "E": ve, "shadow": vsh, "D": vd, "edges": edges}

    dt = time.time() - t0
    print(f"=== Phase 3 probe done in {dt:.1f}s ({total_steps:,} steps, {len(jobs)} jobs) ===")
    for n in ns:
        b = best_bf[n]
        bstr = f"V={b['V']} E={b['E']} sh={b['shadow']} D={b['D']} | {describe_structure(n, b['edges'])}" if b else "none"
        print(f"  n={n:2d}: min_viol(V>=1)={min_v1[n]}, best_K5&H3_free: {bstr}")

    # Full audit of results/final/ JSONs + pairwise isomorphism check of all V=0 classes
    print("\n=== Auditing all saved JSON files in search/hunt_climb/results/final/ ===")
    final_dir = RESULTS_DIR / "final"
    all_files = sorted(final_dir.glob("n*/*.json"))
    res = subprocess.run(
        [str(ROOT / "py"), str(ROOT / "tools" / "verify.py"), "--stats"] + [str(p) for p in all_files],
        capture_output=True, text=True, check=False,
    )
    assert res.returncode == 0, f"verify.py failed!\n{res.stdout}\n{res.stderr}"
    ok_lines = [ln for ln in res.stdout.splitlines() if ln.startswith("[ OK ]")]
    assert len(ok_lines) == len(all_files), f"Expected {len(all_files)} OK lines, got {len(ok_lines)}"
    print(f"  [OK] All {len(all_files)} saved JSON files passed ./py tools/verify.py --stats!")

    # Verify strict pairwise non-isomorphism of all V=0 classes per n
    with open(RESULTS_DIR / "final_summary.json", encoding="utf-8") as f:
        summ = json.load(f)
    for n in ns:
        classes = summ["per_n"][str(n)]["v0_classes"]
        fams = []
        for c in classes:
            with open(ROOT / c["path"], encoding="utf-8") as wf:
                fams.append(json.load(wf)["edges"])
        for i in range(len(fams)):
            for j in range(i + 1, len(fams)):
                assert not are_isomorphic(n, fams[i], n, fams[j]), (
                    f"DUPLICATE ISO CLASS at n={n}: {classes[i]['path']} vs {classes[j]['path']}"
                )
        print(f"  [OK] n={n:2d}: all {len(classes)} V=0 classes confirmed pairwise non-isomorphic")

    # Save phase 3 metadata
    p3_meta = {
        "wall_sec": round(dt, 2),
        "jobs": len(jobs),
        "total_steps": total_steps,
        "min_viol_v1": min_v1,
        "best_k5_and_h3_free": {
            str(n): (
                {
                    "V": best_bf[n]["V"], "E": best_bf[n]["E"],
                    "shadow": best_bf[n]["shadow"], "D": best_bf[n]["D"],
                    "structure": describe_structure(n, best_bf[n]["edges"]),
                }
                if best_bf[n] else None
            )
            for n in ns
        },
        "verified_final_json_count": len(all_files),
    }
    with open(RESULTS_DIR / "phase3_probe.json", "w", encoding="utf-8") as f:
        json.dump(p3_meta, f, indent=2)
    print("=== AUDIT COMPLETE ===")
    return 0


if __name__ == "__main__":
    sys.exit(main())
