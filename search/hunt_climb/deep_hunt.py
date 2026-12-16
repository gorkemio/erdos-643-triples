#!/usr/bin/env python3
"""Phase 2 Deep Counterexample Hunt for [Z26] Theorem 1.3 (n = 8..14).

Combines:
1. Targeted V >= 1 violation-minimization SA (run_min_viol_vpos) starting from
   V > 0 low-violation infeasible seeds (overlapping K_5, H(3), H(4), K_6, etc.).
2. High-density (min_E > max known V=0) SA/Tabu/ILS sweeps across n = 8..14.
3. Deep V = 0 plateau & non-block exploration to check for any non-{K_5, H(3), H(4)}
   V = 0 families and merge all verified distinct classes with Phase 1.
"""

import ctypes
import json
import math
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from tools import verify as vmod
from iso import IsoPool, describe_structure, find_h_blocks, find_k5_blocks, normalize_edges
from climb_driver import (
    RESULTS_DIR,
    edges_to_mask,
    k5_edges,
    make_seed,
    mask_to_edges,
    save_witness_and_verify,
    _load_lib,
)


def _load_lib_ext():
    lib = _load_lib()
    u8p = ctypes.POINTER(ctypes.c_uint8)
    i32p = ctypes.POINTER(ctypes.c_int)
    lib.run_min_viol_vpos.argtypes = [
        ctypes.c_int, u8p, ctypes.c_uint64, ctypes.c_int,
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, u8p, i32p, i32p,
    ]
    lib.run_min_viol_vpos.restype = ctypes.c_int
    return lib


def h_edges(A, B):
    pa = list(combinations(sorted(A), 2))
    return [sorted(list(p) + [v]) for p in pa for v in B]


def make_infeasible_vpos_seed(n, kind, rng):
    """Build V > 0 low-violation infeasible seeds to attack avoidance repair."""
    perm = list(range(n))
    rng.shuffle(perm)
    if kind == "two_k5_share2":
        # Two K_5 blocks sharing 2 vertices: E=20, shadow=19, D=19 => V=+2, viol=3
        e1 = k5_edges(perm[0:5])
        e2 = k5_edges([perm[0], perm[1], perm[5], perm[6], perm[7]])
        return list({tuple(e) for e in e1 + e2})
    if kind == "k6_full":
        return [list(c) for c in combinations(sorted(perm[0:6]), 3)]
    if kind == "k5_h4_share2" and n >= 10:
        # K_5 on perm[0..4] + H(4) with A=perm[5..7], B=[perm[0],perm[1],perm[8],perm[9]] => V=+1
        e1 = k5_edges(perm[0:5])
        e2 = h_edges(perm[5:8], [perm[0], perm[1], perm[8], perm[9]])
        return list({tuple(e) for e in e1 + e2})
    if kind == "two_h3_share2B" and n >= 10:
        # H(3) + H(3) sharing 2 vertices in B => V=+1
        e1 = h_edges(perm[0:3], perm[3:6])
        e2 = h_edges(perm[6:9], [perm[3], perm[4], perm[9]])
        return list({tuple(e) for e in e1 + e2})
    if kind == "two_h4_share2B" and n >= 12:
        # H(4) + H(4) sharing 2 vertices in B => V=+1
        e1 = h_edges(perm[0:3], perm[3:7])
        e2 = h_edges(perm[7:10], [perm[3], perm[4], perm[10], perm[11]])
        return list({tuple(e) for e in e1 + e2})
    if kind == "k5_plus_h3_share2" and n >= 9:
        e1 = k5_edges(perm[0:5])
        e2 = h_edges(perm[5:8], [perm[0], perm[1], perm[8]])
        return list({tuple(e) for e in e1 + e2})
    if kind == "dense_random":
        all_e = [list(c) for c in combinations(range(n), 3)]
        k = min(len(all_e), rng.randint(20, min(65, len(all_e))))
        return rng.sample(all_e, k)
    # Fallback: two_k5_share2
    e1 = k5_edges(perm[0:5])
    e2 = k5_edges([perm[0], perm[1], perm[5], perm[6], perm[7]])
    return list({tuple(e) for e in e1 + e2})


def run_phase2_job(job):
    lib = _load_lib_ext()
    n = job["n"]
    M = math.comb(n, 3)
    rng = random.Random(job["seed"])

    if job["mode"] == "vpos_attack":
        init_edges = make_infeasible_vpos_seed(n, job["seed_kind"], rng)
        init_mask = edges_to_mask(n, init_edges)
        max_out = 32
        out_fams = (ctypes.c_uint8 * (max_out * M))()
        out_meta = (ctypes.c_int * (max_out * 4))()
        out_summary = (ctypes.c_int * 4)()
        t0 = time.time()
        cnt = lib.run_min_viol_vpos(
            n, init_mask, ctypes.c_uint64(job["seed"]),
            job["steps"], job.get("target_V", 1),
            job.get("v_deficit_w", 6.0),
            job.get("t_start", 2.0), job.get("t_end", 0.05),
            max_out, out_fams, out_meta, out_summary,
        )
        dt = time.time() - t0
        harvested = []
        for i in range(cnt):
            edges = mask_to_edges(n, out_fams, i * M, M)
            harvested.append({
                "V": int(out_meta[4 * i + 0]),
                "E": int(out_meta[4 * i + 1]),
                "shadow": int(out_meta[4 * i + 2]),
                "D": int(out_meta[4 * i + 3]),
                "edges": edges,
            })
        return {
            "job": job,
            "found_pos": int(out_summary[0]),
            "min_viol_at_target": int(out_summary[1]),
            "best_V_at_min_viol": int(out_summary[2]),
            "steps_done": int(out_summary[3]),
            "elapsed": dt,
            "harvested": harvested,
        }

    # Standard SA/Tabu/ILS deep job
    if job["seed_kind"].startswith("h_"):
        perm = list(range(n))
        rng.shuffle(perm)
        if job["seed_kind"] == "h_4":
            init_edges = h_edges(perm[0:3], perm[3:7])
        elif job["seed_kind"] == "h_3":
            init_edges = h_edges(perm[0:3], perm[3:6])
        else:
            init_edges = h_edges(perm[0:3], perm[3:min(n, 8)])
    else:
        init_edges = make_seed(n, job["seed_kind"], rng)

    init_mask = edges_to_mask(n, init_edges)
    max_out = job.get("max_out", 128)
    out_fams = (ctypes.c_uint8 * (max_out * M))()
    out_meta = (ctypes.c_int * (max_out * 4))()
    out_summary = (ctypes.c_int * 4)()

    algo = job["algo"]
    t0 = time.time()
    if algo == "sa":
        cnt = lib.run_penalty_sa(
            n, init_mask, ctypes.c_uint64(job["seed"]),
            job["steps"],
            job.get("t_start", 3.0), job.get("t_end", 0.05),
            job.get("lambda_base", 3.2),
            job.get("w_shadow", 1.0), job.get("w_D", 1.0),
            job.get("anti_k5", 0.0),
            job.get("min_E", 1), job.get("full_support", 0),
            job.get("min_record_V", 0),
            max_out, out_fams, out_meta, out_summary,
        )
    elif algo == "tabu":
        cnt = lib.run_tabu(
            n, init_mask, ctypes.c_uint64(job["seed"]),
            job["steps"],
            job.get("tenure", 10), job.get("lambda_init", 3.0),
            job.get("min_E", 1), job.get("full_support", 0),
            job.get("min_record_V", 0),
            max_out, out_fams, out_meta, out_summary,
        )
    else:
        cnt = lib.run_strict_ils(
            n, init_mask, ctypes.c_uint64(job["seed"]),
            job["steps"],
            job.get("min_E", 1), job.get("full_support", 0),
            job.get("min_record_V", 0),
            max_out, out_fams, out_meta, out_summary,
        )
    dt = time.time() - t0
    harvested = []
    for i in range(cnt):
        edges = mask_to_edges(n, out_fams, i * M, M)
        harvested.append({
            "V": int(out_meta[4 * i + 0]),
            "E": int(out_meta[4 * i + 1]),
            "shadow": int(out_meta[4 * i + 2]),
            "D": int(out_meta[4 * i + 3]),
            "edges": edges,
        })
    return {
        "job": job,
        "found_pos": int(out_summary[0]),
        "best_V": int(out_summary[1]),
        "steps_done": int(out_summary[2]),
        "elapsed": dt,
        "harvested": harvested,
    }


def is_k5_h_union(n, edges):
    """Return True if edges decompose cleanly into K_5 and H(k>=3) blocks."""
    fam = set(normalize_edges(edges))
    if not fam:
        return False
    cov = set()
    for b in find_k5_blocks(n, fam):
        for tri in combinations(b, 3):
            cov.add(tri)
    for k, A, B in find_h_blocks(n, fam):
        pa = list(combinations(A, 2))
        for v in B:
            for p in pa:
                cov.add(tuple(sorted(p + (v,))))
    return cov == fam


def main():
    ns = [8, 9, 10, 11, 12, 13, 14]
    jobs = []
    sc = 2026112500

    # High-density min_E thresholds above max known V=0 edge count
    high_min_e = {
        8: [13, 16, 20],
        9: [21, 25],
        10: [21, 27, 33],
        11: [23, 30, 38],
        12: [31, 40, 48],
        13: [31, 42, 55],
        14: [41, 52, 65],
    }

    for n in ns:
        # 1. Direct V >= 1 violation-minimization attack (diverse infeasible seeds & penalty weights)
        vpos_seeds = ["two_k5_share2", "k6_full", "dense_random"]
        if n >= 9:
            vpos_seeds.append("k5_plus_h3_share2")
        if n >= 10:
            vpos_seeds.extend(["k5_h4_share2", "two_h3_share2B"])
        if n >= 12:
            vpos_seeds.append("two_h4_share2B")
        for sk in vpos_seeds:
            for vw in (3.5, 10.0):
                sc += 1
                jobs.append({
                    "n": n, "mode": "vpos_attack", "algo": "vpos_sa",
                    "seed_kind": sk, "seed": sc, "steps": 2_500_000,
                    "target_V": 1, "v_deficit_w": vw,
                    "t_start": 2.2, "t_end": 0.04,
                })

        # 2. High-density sweeps (strictly above max V=0 edge count)
        for me in high_min_e[n]:
            for sk in ("star_matching", "random_greedy_maximal", "k5_perturbed"):
                sc += 1
                jobs.append({
                    "n": n, "mode": "high_density", "algo": "sa",
                    "seed_kind": sk, "seed": sc, "steps": 2_500_000,
                    "min_E": me, "min_record_V": -12, "max_out": 24,
                    "t_start": 3.0, "t_end": 0.05, "lambda_base": 3.5,
                })
                sc += 1
                jobs.append({
                    "n": n, "mode": "high_density", "algo": "tabu",
                    "seed_kind": sk, "seed": sc, "steps": 35_000,
                    "min_E": me, "min_record_V": -12, "max_out": 24,
                    "tenure": 11, "lambda_init": 3.2,
                })

        # 3. Deep V=0 harvester & non-block V=0 explorer (long Tabu + ILS)
        for sk in ("empty", "h_3", "h_4", "k5_intersecting", "k5_perturbed", "random_partial"):
            sc += 1
            jobs.append({
                "n": n, "mode": "v0_harvest", "algo": "tabu",
                "seed_kind": sk, "seed": sc, "steps": 45_000,
                "min_E": 1, "min_record_V": 0, "max_out": 128,
                "tenure": 8 + (sc % 5), "lambda_init": 2.8,
            })
            sc += 1
            jobs.append({
                "n": n, "mode": "v0_harvest", "algo": "ils",
                "seed_kind": sk, "seed": sc, "steps": 180,
                "min_E": 1, "min_record_V": 0, "max_out": 128,
            })

    print(f"=== Phase 2 Deep Hunt: {len(jobs)} jobs across n=8..14, workers=2 ===", flush=True)
    t0_all = time.time()

    # Load Phase 1 harvested families into unified pools first!
    v0_pools = {n: IsoPool() for n in ns}
    best_nonempty = {n: None for n in ns}
    best_above_v0 = {n: None for n in ns}
    best_non_block = {n: None for n in ns}
    best_full_supp = {n: None for n in ns}
    min_viol_vpos = {n: (10**9, None, None) for n in ns}  # (min_viol, best_V, seed_kind)

    p1_path = RESULTS_DIR / "phase1_main_manifest.json"
    p1_stats = {}
    if p1_path.exists():
        with open(p1_path, encoding="utf-8") as f:
            p1 = json.load(f)
        for n in ns:
            d = p1["per_n"][str(n)]
            p1_stats[n] = dict(d["stats"])
            for c in d["v0_classes"]:
                with open(ROOT / c["path"], encoding="utf-8") as wf:
                    w = json.load(wf)
                v0_pools[n].add(n, w["edges"], {
                    "V": c["V"], "E": c["E"], "shadow": c["shadow"], "D": c["D"],
                    "method": c["method"],
                })
                rec = {
                    "n": n, "V": c["V"], "E": c["E"], "shadow": c["shadow"], "D": c["D"],
                    "edges": w["edges"], "method": c["method"],
                }
                if best_nonempty[n] is None or (rec["V"], rec["E"]) > (best_nonempty[n]["V"], best_nonempty[n]["E"]):
                    best_nonempty[n] = rec
                if len({v for e in w["edges"] for v in e}) == n:
                    if best_full_supp[n] is None or (rec["V"], rec["E"]) > (best_full_supp[n]["V"], best_full_supp[n]["E"]):
                        best_full_supp[n] = rec
            if d.get("best_full_support"):
                bf = d["best_full_support"]
                with open(ROOT / bf["path"], encoding="utf-8") as wf:
                    w = json.load(wf)
                rec = {
                    "n": n, "V": bf["V"], "E": bf["E"], "shadow": bf["shadow"], "D": bf["D"],
                    "edges": w["edges"], "method": bf["method"],
                }
                if best_full_supp[n] is None or (rec["V"], rec["E"]) > (best_full_supp[n]["V"], best_full_supp[n]["E"]):
                    best_full_supp[n] = rec

    p2_stats = {
        n: {"jobs": 0, "sa_steps": 0, "vpos_sa_steps": 0, "tabu_steps": 0, "ils_iters": 0, "cpu_sec": 0.0}
        for n in ns
    }

    urgent_found = None
    done_cnt = 0
    with ProcessPoolExecutor(max_workers=2) as ex:
        fut_map = {ex.submit(run_phase2_job, j): j for j in jobs}
        for fut in as_completed(fut_map):
            res = fut.result()
            done_cnt += 1
            j = res["job"]
            n = j["n"]
            st = p2_stats[n]
            st["jobs"] += 1
            st["cpu_sec"] += res["elapsed"]
            if j["mode"] == "vpos_attack":
                st["vpos_sa_steps"] += res["steps_done"]
                mv = res["min_viol_at_target"]
                bv = res["best_V_at_min_viol"]
                if mv < min_viol_vpos[n][0] or (mv == min_viol_vpos[n][0] and (bv or -99) > (min_viol_vpos[n][1] or -99)):
                    min_viol_vpos[n] = (mv, bv, j["seed_kind"])
            elif j["algo"] == "sa":
                st["sa_steps"] += res["steps_done"]
            elif j["algo"] == "tabu":
                st["tabu_steps"] += res["steps_done"]
            else:
                st["ils_iters"] += res["steps_done"]

            method_tag = f"p2:{j['algo']}/{j['mode']}/{j['seed_kind']}"
            for item in res["harvested"]:
                edges = item["edges"]
                if not edges:
                    continue
                ok, _, why = vmod.check(n, 3, edges)
                if not ok:
                    raise RuntimeError(f"BUG: non-avoiding family returned for n={n}: {why}")
                ve, vsh, vd = vmod.zhang_stats(n, edges)
                V = 2 * ve - vsh - vd
                if (V, ve, vsh, vd) != (item["V"], item["E"], item["shadow"], item["D"]):
                    raise RuntimeError("BUG: C/verify stats mismatch")

                if V > 0:
                    wpath = ROOT / "witnesses" / f"t3_n{n}_agent_{ve}.json"
                    v_ok, v_out, v_err = save_witness_and_verify(wpath, n, edges, f"hunt_climb {method_tag}")
                    if not v_ok:
                        if wpath.exists():
                            wpath.unlink()
                        raise RuntimeError(f"URGENT V>0 failed verify.py: {v_out} {v_err}")
                    print(f"\n!!! URGENT V > 0 VERIFIED: {wpath} !!!\n{v_out}\n", flush=True)
                    urgent_found = {
                        "path": str(wpath), "n": n, "V": V, "E": ve, "shadow": vsh, "D": vd,
                        "method": method_tag, "verify_out": v_out,
                    }
                    for f2 in fut_map:
                        f2.cancel()
                    break

                rec = {
                    "n": n, "V": V, "E": ve, "shadow": vsh, "D": vd,
                    "edges": edges, "method": method_tag,
                }
                if best_nonempty[n] is None or (V, ve) > (best_nonempty[n]["V"], best_nonempty[n]["E"]):
                    best_nonempty[n] = rec

                if V == 0:
                    v0_pools[n].add(n, edges, {"V": V, "E": ve, "shadow": vsh, "D": vd, "method": method_tag})

                if not is_k5_h_union(n, edges):
                    cur_nb = best_non_block[n]
                    if cur_nb is None or (V, ve) > (cur_nb["V"], cur_nb["E"]):
                        best_non_block[n] = rec

                if ve >= high_min_e[n][0]:
                    cur_hi = best_above_v0[n]
                    if cur_hi is None or (V, ve) > (cur_hi["V"], cur_hi["E"]):
                        best_above_v0[n] = rec

                if len({v for e in edges for v in e}) == n:
                    cur_fs = best_full_supp[n]
                    if cur_fs is None or (V, ve) > (cur_fs["V"], cur_fs["E"]):
                        best_full_supp[n] = rec

            if urgent_found:
                break
            if done_cnt % 30 == 0 or done_cnt == len(jobs):
                print(f"  Phase 2 progress: {done_cnt}/{len(jobs)} jobs ({time.time() - t0_all:.1f}s wall)", flush=True)

    wall_p2 = time.time() - t0_all
    if urgent_found:
        with open(RESULTS_DIR / "phase2_URGENT.json", "w", encoding="utf-8") as f:
            json.dump(urgent_found, f, indent=2)
        return 99

    # Write clean unified final results (replace per-n v0 files with unified complete deduplicated set)
    final_dir = RESULTS_DIR / "final"
    final_dir.mkdir(parents=True, exist_ok=True)
    summary = {
        "phase1_wall_sec": p1["wall_sec"] if p1_path.exists() else 0.0,
        "phase2_wall_sec": round(wall_p2, 2),
        "total_wall_sec": round((p1["wall_sec"] if p1_path.exists() else 0.0) + wall_p2, 2),
        "per_n": {},
    }

    for n in ns:
        nd = final_dir / f"n{n}"
        nd.mkdir(parents=True, exist_ok=True)
        # Remove any stale files in nd
        for old in nd.glob("*.json"):
            old.unlink()

        v0_entries = []
        non_block_v0 = 0
        for idx_c, (_, fam, meta) in enumerate(v0_pools[n].all_items(), 1):
            fname = nd / f"n{n}_v0_c{idx_c:02d}_E{len(fam)}.json"
            ok, out, err = save_witness_and_verify(fname, n, fam, f"hunt_climb {meta['method']}")
            assert ok, f"Verification failed on {fname}: {out} {err}"
            in_blocks = is_k5_h_union(n, fam)
            if not in_blocks:
                non_block_v0 += 1
            v0_entries.append({
                "class_id": idx_c,
                "path": str(fname.relative_to(ROOT)),
                "V": meta["V"], "E": meta["E"], "shadow": meta["shadow"], "D": meta["D"],
                "method": meta["method"],
                "structure": describe_structure(n, fam),
                "is_k5_h_union": in_blocks,
            })

        def _save_rep(tag, rec):
            if rec is None:
                return None
            fname = nd / f"n{n}_{tag}_V{rec['V']}_E{rec['E']}.json"
            ok, out, err = save_witness_and_verify(fname, n, rec["edges"], f"hunt_climb {rec['method']}")
            assert ok, f"Verification failed on {fname}: {out} {err}"
            return {
                "path": str(fname.relative_to(ROOT)),
                "V": rec["V"], "E": rec["E"], "shadow": rec["shadow"], "D": rec["D"],
                "method": rec["method"],
                "structure": describe_structure(n, rec["edges"]),
            }

        summary["per_n"][str(n)] = {
            "phase1_stats": p1_stats.get(n, {}),
            "phase2_stats": p2_stats[n],
            "min_viol_at_V_ge_1": {
                "min_viol": min_viol_vpos[n][0],
                "best_V_at_min_viol": min_viol_vpos[n][1],
                "seed_kind": min_viol_vpos[n][2],
            },
            "v0_class_count": len(v0_entries),
            "v0_non_k5_h_count": non_block_v0,
            "v0_classes": v0_entries,
            "best_nonempty": _save_rep("best_nonempty", best_nonempty[n]),
            "best_full_support": _save_rep("best_fullsupp", best_full_supp[n]),
            "best_above_max_v0": _save_rep("best_highE", best_above_v0[n]),
            "best_non_block_union": _save_rep("best_nonblock", best_non_block[n]),
        }

    out_path = RESULTS_DIR / "final_summary.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== Phase 2 COMPLETE ({wall_p2:.1f}s wall, total {summary['total_wall_sec']:.1f}s wall) ===", flush=True)
    for n in ns:
        d = summary["per_n"][str(n)]
        bn = d["best_nonempty"]
        hi = d["best_above_max_v0"]
        nb = d["best_non_block_union"]
        mv = d["min_viol_at_V_ge_1"]
        print(
            f"  n={n:2d}: best_V={bn['V']} (E={bn['E']}), V=0 classes={d['v0_class_count']} "
            f"(non-K5/H={d['v0_non_k5_h_count']}), "
            f"best_highE_V={hi['V'] if hi else None} (E={hi['E'] if hi else None}), "
            f"best_nonblock_V={nb['V'] if nb else None} (E={nb['E'] if nb else None}), "
            f"min_viol(V>=1)={mv['min_viol']} (at V={mv['best_V_at_min_viol']})"
        )
    print(f"Unified summary saved to {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
