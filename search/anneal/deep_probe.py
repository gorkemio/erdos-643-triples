"""Phase 3 deep focused probes for Erdos #643 (t = 3):
  A) Deep multi-degree-regime attacks on small n = 10..14 (m = YE(n)+1 and non-star YE(n),
     including max_deg <= star_d - 2 on n=12 and teammate symmetric seeds).
  B) Deep 5-line-breaking perturbation + high-temperature melting attacks on n = 17, 18, 19
     starting from punctured PG(2,4) with 1..3 complete 5-lines deliberately removed.
"""

import argparse
import json
import math
import os
import random
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations

sys.path.insert(0, os.path.dirname(__file__))
import driver  # noqa: E402

WORKSPACE = driver.WORKSPACE
YE = driver.YE
STAR_DEG = driver.STAR_DEG
RES_DIR = driver.RES_DIR


def extract_5blocks(edges):
    """Find all complete K_5^(3) blocks (10 triples on 5 vertices) present in edges."""
    eset = set(tuple(sorted(e)) for e in edges)
    # Find vertices of pairs with codegree >= 3
    pair_nb = {}
    for a, b, c in eset:
        pair_nb.setdefault((a, b), set()).add(c)
        pair_nb.setdefault((a, c), set()).add(b)
        pair_nb.setdefault((b, c), set()).add(a)
    blocks = set()
    for (u, v), nbs in pair_nb.items():
        if len(nbs) >= 3:
            for w1, w2, w3 in combinations(sorted(nbs), 3):
                blk = tuple(sorted((u, v, w1, w2, w3)))
                if all(t in eset for t in combinations(blk, 3)):
                    blocks.add(blk)
    return sorted(blocks)


def make_line_broken_seed(n, seed_path, drop_lines, rng):
    """Load a design seed and delete all triples belonging to drop_lines chosen 5-blocks."""
    with open(seed_path, encoding="utf-8") as f:
        d = json.load(f)
    edges = [tuple(sorted(e)) for e in d["edges"]]
    blocks = extract_5blocks(edges)
    if len(blocks) >= drop_lines:
        chosen = rng.sample(blocks, drop_lines)
        drop_set = set()
        for blk in chosen:
            for t in combinations(blk, 3):
                drop_set.add(t)
        kept = [e for e in edges if e not in drop_set]
    else:
        rng.shuffle(edges)
        kept = edges[drop_lines * 10:]
    return driver.edges_to_ids(n, kept)


def build_phase3_jobs(seed_base=9000):
    jobs = []
    jid = 0

    # --- Part A: Deep multi-regime probes on small n = 10..14 ---
    small_configs = [
        # (n, target_m, cap_tag, cap, algo, seed_kind, t_s)
        (10, 40, "ns", 35, "tabu_breakout", "empty", 20.0),
        (10, 40, "mid", 22, "tabu_breakout", "two_star", 20.0),
        (10, 40, "ns", 35, "fixed_sa", "star_perturbed", 20.0),
        (10, 39, "ns", 35, "tabu_breakout", "star_gentle", 20.0),
        (10, 39, "ns2", 34, "tabu_breakout", "star_perturbed", 20.0),
        (11, 49, "ns", 44, "tabu_breakout", "star_perturbed", 20.0),
        (11, 49, "mid", 26, "tabu_breakout", "empty", 20.0),
        (11, 48, "ns", 44, "tabu_breakout", "star_gentle", 20.0),
        (11, 48, "ns", 44, "fixed_sa", "star_gentle", 20.0),
        (12, 59, "ns", 54, "tabu_breakout", "star_gentle", 20.0),
        (12, 59, "mid", 32, "tabu_breakout", "empty", 20.0),
        (12, 58, "ns2", 53, "tabu_breakout", "star_perturbed", 20.0),
        (12, 58, "ns2", 53, "ruin_recreate", "empty", 20.0),
        (13, 71, "ns", 65, "tabu_breakout", "two_star", 20.0),
        (13, 70, "ns", 65, "tabu_breakout", "star_gentle", 20.0),
        (14, 83, "ns", 77, "tabu_breakout", "two_star", 20.0),
        (14, 82, "ns", 77, "tabu_breakout", "star_gentle", 20.0),
    ]
    for n, tgt, ctag, cap, algo, skind, ts in small_configs:
        rng = random.Random(seed_base + jid * 37)
        init_ids = driver.make_seed(n, skind, rng)
        cfg = {
            "job_id": f"p3_n{n}_m{tgt}_{ctag}_{algo}_{skind}",
            "n": n,
            "algo": algo,
            "seed_kind": f"{ctag}:{skind}",
            "target_m": tgt,
            "max_deg_cap": cap,
            "quad_mode": 0,
            "init_ids": init_ids,
            "time_limit_s": ts,
            "seed": seed_base + jid * 101,
        }
        if algo == "tabu_breakout":
            cfg.update({
                "tenure_min": max(6, n // 2),
                "tenure_max": max(18, n + 6),
                "stag_breakout": 35,
                "stag_2swap": 250,
                "cand_r_limit": 64,
                "cand_a_limit": 1000,
            })
        elif algo == "fixed_sa":
            cfg.update({
                "t_start": 2.4,
                "t_end": 0.02,
                "reheat_interval_frac": 0.04,
                "focus_prob": 0.82,
            })
        jobs.append(cfg)
        jid += 1

    # --- Part B: Deep 5-line-breaking & melting probes on n = 17, 18, 19 ---
    pg_seeds = {
        19: os.path.join(WORKSPACE, "search", "designs", "seeds", "seed_n19_approach1_153.json"),
        18: os.path.join(WORKSPACE, "search", "designs", "seeds", "seed_n18_approach1_129.json"),
        17: os.path.join(WORKSPACE, "search", "designs", "seeds", "seed_n17_approach1_108.json"),
    }
    large_configs = [
        # (n, target_m, drop_lines, cap_tag, cap, algo, t_s)
        (19, 154, 1, "reg", 34, "tabu_breakout", 25.0),
        (19, 154, 2, "reg", 34, "tabu_breakout", 25.0),
        (19, 154, 2, "mid", 60, "tabu_breakout", 25.0),
        (19, 154, 3, "reg", 38, "fixed_sa", 25.0),
        (19, 160, 2, "reg", 34, "fixed_sa", 25.0),
        (19, 160, 2, "mid", 60, "ruin_recreate", 25.0),
        (19, 160, 1, "free", 152, "ruin_recreate", 25.0),
        (19, 160, 3, "reg", 38, "var_sa", 25.0),
        (18, 130, 1, "reg", 32, "tabu_breakout", 22.0),
        (18, 130, 2, "mid", 55, "tabu_breakout", 22.0),
        (18, 142, 2, "reg", 32, "fixed_sa", 22.0),
        (17, 109, 1, "reg", 30, "tabu_breakout", 20.0),
        (17, 126, 2, "reg", 30, "fixed_sa", 20.0),
    ]
    for n, tgt, dl, ctag, cap, algo, ts in large_configs:
        rng = random.Random(seed_base + jid * 53)
        sp = pg_seeds[n]
        if os.path.exists(sp):
            init_ids = make_line_broken_seed(n, sp, dl, rng)
        else:
            init_ids = driver.seed_punctured_plane(n, rng, plane="pg24", trials=80)
        cfg = {
            "job_id": f"p3_n{n}_m{tgt}_drop{dl}L_{ctag}_{algo}",
            "n": n,
            "algo": algo,
            "seed_kind": f"drop{dl}L_{ctag}",
            "target_m": tgt,
            "max_deg_cap": cap,
            "quad_mode": 0,
            "init_ids": init_ids,
            "time_limit_s": ts,
            "seed": seed_base + jid * 103,
        }
        if algo == "tabu_breakout":
            cfg.update({
                "tenure_min": 8,
                "tenure_max": 24,
                "stag_breakout": 40,
                "stag_2swap": 300,
                "cand_r_limit": 32,
                "cand_a_limit": 450,
            })
        elif algo == "fixed_sa":
            cfg.update({
                "t_start": 3.2,
                "t_end": 0.03,
                "reheat_interval_frac": 0.05,
                "focus_prob": 0.78,
            })
        elif algo == "var_sa":
            cfg.update({
                "t_start": 2.0,
                "t_end": 0.04,
                "lambda_low": 1.05,
                "lambda_high": 2.2,
            })
        jobs.append(cfg)
        jid += 1

    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--phase", type=str, default="phase3_deep")
    args = ap.parse_args()

    os.makedirs(RES_DIR, exist_ok=True)
    jobs = build_phase3_jobs()
    workers = min(2, max(1, args.workers))
    out_file = os.path.join(RES_DIR, f"{args.phase}.json")

    print(f"[{args.phase}] Launching {len(jobs)} deep probe jobs (workers={workers})")
    results = []
    t0 = time.time()

    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(driver.run_job, j) for j in jobs]
        for fut in as_completed(futs):
            rec = fut.result()
            summary = {k: v for k, v in rec.items() if k != "edges"}
            results.append(summary)
            ye = YE[rec["n"]]
            flag = ""
            if rec["verified_ok"] and rec["best_m"] > ye:
                flag = " *** BEATS YE(n)!!! ***"
            elif rec["verified_ok"] and rec["best_m"] == ye and rec["is_non_star"]:
                flag = " ** NON-STAR YE(n)! **"
            print(
                f"  [n={rec['n']:2d}] {rec['algo']:13s} ({rec['seed_kind']:18s}) "
                f"tgt={rec['target_m']:3d} cap={rec['max_deg_cap']:3d} m={rec['best_m']:3d} "
                f"V={rec['best_V']:3d} ok={int(rec['verified_ok'])} maxd={rec['max_deg']:3d}/{STAR_DEG[rec['n']]} "
                f"steps={rec['steps']:9d} t={rec['elapsed_s']:5.1f}s{flag}",
                flush=True,
            )
            if rec.get("saved_path"):
                print(f"       SAVED & VERIFIED: {rec['saved_path']} | {rec['verify_out'].splitlines()[0]}", flush=True)
            with open(out_file, "w", encoding="utf-8") as f:
                json.dump(results, f, indent=2)

    print(f"[{args.phase}] Done in {time.time() - t0:.1f}s. Saved {len(results)} records to {out_file}")


if __name__ == "__main__":
    main()
