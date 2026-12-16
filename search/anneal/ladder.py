"""Graduated ladder-climbing and multi-regime deep search for Erdos #643 (t = 3).

Starts from high-density avoiding seeds (punctured PG(2,4), teammate seeds from
search/designs/seeds or search/symmetric/seeds, perturbed stars, or empty) and
climbs one edge at a time (m -> m+1 -> ...) using Tabu+Breakout, Fixed-Size SA,
and Strictly-Avoiding Ruin-and-Recreate. Also runs deep multi-degree-regime
probes at m = YE(n)+1 and m = YE(n) across n = 10..19.
"""

import argparse
import ctypes
import glob
import json
import math
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

sys.path.insert(0, os.path.dirname(__file__))
import driver  # noqa: E402

WORKSPACE = driver.WORKSPACE
YE = driver.YE
STAR_DEG = driver.STAR_DEG
RES_DIR = driver.RES_DIR


def load_seed_file(path):
    with open(path, encoding="utf-8") as f:
        d = json.load(f)
    n = d["n"]
    ids = driver.edges_to_ids(n, d["edges"])
    return n, ids, d


def climb_ladder_worker(cfg):
    """Climb from an initial avoiding seed one edge at a time using multiple methods."""
    n = cfg["n"]
    seed_name = cfg["seed_name"]
    cur_ids = list(cfg["init_ids"])
    max_deg_cap = cfg["max_deg_cap"]
    rung_time_s = cfg["rung_time_s"]
    max_total_s = cfg["max_total_s"]
    seed_base = cfg["seed_base"]
    target_m = cfg.get("target_m", YE[n] + 1)

    t0 = time.time()
    ye = YE[n]
    star_d = STAR_DEG[n]

    # First ensure starting seed is maximal via a short ruin_recreate / greedy pass?
    # Keep exact starting seed so we measure exact gains above it.
    start_m = len(cur_ids)
    best_ids = list(cur_ids)
    best_m = start_m
    history = []
    saved_files = []

    rng = random.Random(seed_base)
    attempts_at_rung = 0
    max_attempts_per_rung = cfg.get("max_attempts_per_rung", 3)

    while best_m < target_m and (time.time() - t0) < max_total_s:
        next_m = best_m + 1
        rem_t = max_total_s - (time.time() - t0)
        if rem_t < 1.5:
            break
        per_try_t = min(rung_time_s, rem_t * 0.45)

        found_next = False
        best_v_rung = 10**9

        # Try 1: Conflict-directed Tabu+Breakout (linear, full non-edge scan when V small)
        for qmode in (0, 1):
            if (time.time() - t0) >= max_total_s:
                break
            job = {
                "n": n,
                "algo": "tabu_breakout",
                "seed_kind": f"ladder_{seed_name}_q{qmode}",
                "target_m": next_m,
                "max_deg_cap": max_deg_cap,
                "quad_mode": qmode,
                "init_ids": best_ids,
                "time_limit_s": min(per_try_t, max_total_s - (time.time() - t0)),
                "tenure_min": max(5, n // 2),
                "tenure_max": max(14, n + 3),
                "stag_breakout": 30 if n <= 14 else 45,
                "stag_2swap": 250 if n <= 14 else 380,
                "cand_r_limit": 48,
                "cand_a_limit": 1000,  # full scan of non-edges!
                "seed": rng.randint(1, 2**31 - 1),
            }
            rec = driver.run_job(job)
            best_v_rung = min(best_v_rung, rec["best_V"])
            if rec["verified_ok"] and rec["best_m"] >= next_m:
                best_ids = driver.edges_to_ids(n, rec["edges"])
                best_m = len(best_ids)
                found_next = True
                history.append({
                    "rung": next_m,
                    "ok": True,
                    "algo": f"tabu_q{qmode}",
                    "t": rec["elapsed_s"],
                    "max_deg": rec["max_deg"],
                })
                if rec.get("saved_path"):
                    saved_files.append(rec["saved_path"])
                break

        # Try 2: Fixed-size Focused SA
        if not found_next and (time.time() - t0) < max_total_s:
            job = {
                "n": n,
                "algo": "fixed_sa",
                "seed_kind": f"ladder_{seed_name}",
                "target_m": next_m,
                "max_deg_cap": max_deg_cap,
                "quad_mode": 0,
                "init_ids": best_ids,
                "time_limit_s": min(per_try_t, max_total_s - (time.time() - t0)),
                "t_start": 1.2,
                "t_end": 0.025,
                "reheat_interval_frac": 0.05,
                "focus_prob": 0.85,
                "seed": rng.randint(1, 2**31 - 1),
            }
            rec = driver.run_job(job)
            best_v_rung = min(best_v_rung, rec["best_V"])
            if rec["verified_ok"] and rec["best_m"] >= next_m:
                best_ids = driver.edges_to_ids(n, rec["edges"])
                best_m = len(best_ids)
                found_next = True
                history.append({
                    "rung": next_m,
                    "ok": True,
                    "algo": "fixed_sa",
                    "t": rec["elapsed_s"],
                    "max_deg": rec["max_deg"],
                })
                if rec.get("saved_path"):
                    saved_files.append(rec["saved_path"])

        # Try 3: Strictly-avoiding Ruin-and-Recreate starting from best_ids
        if not found_next and (time.time() - t0) < max_total_s:
            job = {
                "n": n,
                "algo": "ruin_recreate",
                "seed_kind": f"ladder_{seed_name}",
                "target_m": next_m,
                "max_deg_cap": max_deg_cap,
                "init_ids": best_ids,
                "time_limit_s": min(per_try_t, max_total_s - (time.time() - t0)),
                "max_iters": 200000,
                "plateau_steps": 60 if n <= 14 else 35,
                "seed": rng.randint(1, 2**31 - 1),
            }
            rec = driver.run_job(job)
            if rec["verified_ok"] and rec["best_m"] >= next_m:
                best_ids = driver.edges_to_ids(n, rec["edges"])
                best_m = len(best_ids)
                found_next = True
                history.append({
                    "rung": next_m,
                    "ok": True,
                    "algo": "ruin_recreate",
                    "t": rec["elapsed_s"],
                    "max_deg": rec["max_deg"],
                })
                if rec.get("saved_path"):
                    saved_files.append(rec["saved_path"])

        if found_next:
            attempts_at_rung = 0
        else:
            attempts_at_rung += 1
            history.append({
                "rung": next_m,
                "ok": False,
                "best_V": best_v_rung,
                "attempt": attempts_at_rung,
            })
            if attempts_at_rung >= max_attempts_per_rung:
                break

    edges = driver.ids_to_edges(n, best_ids)
    degs = driver.degree_sequence(n, edges) if edges else []
    max_d = degs[0] if degs else 0
    is_non_star = max_d < star_d

    # Always save the final climbed family if it improved over start_m or beats/ties YE(n)
    final_saved = None
    verify_out = ""
    if best_m > start_m or best_m >= ye:
        tag = f"ladder_{seed_name}_cap{max_deg_cap}"
        if best_m > ye:
            tag = f"BEATS_{tag}"
        elif best_m == ye and is_non_star:
            tag = f"NONSTAR_YE_{tag}"
        ok, sp, vout = driver.save_and_verify_candidate(
            n,
            edges,
            tag,
            f"ladder climb from {seed_name} ({start_m}->{best_m}, max_deg={max_d})",
        )
        if ok:
            final_saved = os.path.relpath(sp, WORKSPACE)
            verify_out = vout

    return {
        "n": n,
        "seed_name": seed_name,
        "max_deg_cap": max_deg_cap,
        "start_m": start_m,
        "best_m": best_m,
        "gain": best_m - start_m,
        "max_deg": max_d,
        "deg_seq": degs,
        "is_non_star": is_non_star,
        "elapsed_s": round(time.time() - t0, 2),
        "history": history,
        "final_saved": final_saved,
        "verify_out": verify_out,
    }


def run_ladder_campaign(ns, phase_name, rung_time_s, max_total_s, workers=2, seed_base=5000):
    os.makedirs(RES_DIR, exist_ok=True)
    jobs = []
    jid = 0

    for n in ns:
        ye = YE[n]
        star_d = STAR_DEG[n]
        reg_cap = int(math.ceil(3.0 * (ye + 1) / n)) + 8
        mid_cap = max(reg_cap + 4, star_d // 2)

        # Gather distinct low-degree (design / non-near-star) external seeds
        ext_seeds = driver.discover_external_seeds(n)
        design_seeds = []
        seen_sig = set()
        for rel_path, init_ids in ext_seeds:
            edges = driver.ids_to_edges(n, init_ids)
            degs = driver.degree_sequence(n, edges) if edges else [0]
            max_d = degs[0]
            if max_d >= star_d - 3:
                continue  # skip near-star seeds for design ladder
            sig = (len(init_ids), max_d)
            if sig in seen_sig:
                continue
            seen_sig.add(sig)
            design_seeds.append((len(init_ids), rel_path, init_ids, max_d))

        design_seeds.sort(key=lambda x: -x[0])
        chosen = design_seeds[:2]

        # If fewer than 1 external design seed, add internal punctured PG(2,4)
        if not chosen and n >= 13:
            rng = random.Random(seed_base + n * 31)
            init_ids = driver.seed_punctured_plane(n, rng, plane="pg24", trials=100)
            edges = driver.ids_to_edges(n, init_ids)
            max_d = driver.degree_sequence(n, edges)[0] if edges else 0
            chosen.append((len(init_ids), "internal_pg24", init_ids, max_d))

        for _, rel_path, init_ids, max_d in chosen:
            sname = os.path.splitext(os.path.basename(rel_path))[0][:28]
            for cap_label, cap in [("reg", max(reg_cap, max_d + 4)), ("mid", mid_cap), ("free", star_d - 1)]:
                jobs.append({
                    "n": n,
                    "seed_name": f"{sname}_{cap_label}",
                    "init_ids": init_ids,
                    "max_deg_cap": cap,
                    "rung_time_s": rung_time_s,
                    "max_total_s": max_total_s,
                    "seed_base": seed_base + jid * 17,
                    "target_m": ye + 1,
                    "max_attempts_per_rung": 2,
                })
                jid += 1

    print(f"[{phase_name}] Launching {len(jobs)} ladder jobs across n={ns} (workers={workers})")
    results = []
    out_file = os.path.join(RES_DIR, f"{phase_name}.json")
    t_all = time.time()

    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(climb_ladder_worker, j) for j in jobs]
        for fut in as_completed(futs):
            rec = fut.result()
            results.append(rec)
            ye = YE[rec["n"]]
            flag = ""
            if rec["best_m"] > ye:
                flag = " *** BEATS YE(n)!!! ***"
            elif rec["best_m"] == ye and rec["is_non_star"]:
                flag = " ** NON-STAR YE(n)! **"
            print(
                f"  [n={rec['n']:2d}] {rec['seed_name']:32s} cap={rec['max_deg_cap']:3d} "
                f"{rec['start_m']:3d} -> {rec['best_m']:3d} (+{rec['gain']:2d}) "
                f"maxd={rec['max_deg']:3d}/{STAR_DEG[rec['n']]} t={rec['elapsed_s']:5.1f}s{flag}",
                flush=True,
            )
            if rec.get("final_saved"):
                print(f"       SAVED: {rec['final_saved']} | {rec['verify_out'].splitlines()[0]}", flush=True)
            with open(out_file, "w", encoding="utf-8") as f:
                json.dump(results, f, indent=2)

    print(f"[{phase_name}] Done in {time.time() - t_all:.1f}s. Saved {len(results)} records to {out_file}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ns", type=str, default="15,16,17,18,19")
    ap.add_argument("--phase", type=str, default="phase2_ladder")
    ap.add_argument("--rung-time", type=float, default=6.0)
    ap.add_argument("--max-total", type=float, default=60.0)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--seed-base", type=int, default=5000)
    args = ap.parse_args()
    ns = [int(x) for x in args.ns.split(",") if x.strip()]
    run_ladder_campaign(ns, args.phase, args.rung_time, args.max_total, min(2, args.workers), args.seed_base)


if __name__ == "__main__":
    main()
