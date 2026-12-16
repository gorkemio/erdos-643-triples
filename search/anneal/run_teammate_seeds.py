"""Phase 4 targeted perturbation and ladder-climbing from teammate seeds
(search/symmetric/seeds, search/extend/seeds, search/designs/seeds).
"""

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

sys.path.insert(0, os.path.dirname(__file__))
import driver  # noqa: E402
import ladder  # noqa: E402

WORKSPACE = driver.WORKSPACE
YE = driver.YE
STAR_DEG = driver.STAR_DEG
RES_DIR = driver.RES_DIR


def main():
    os.makedirs(RES_DIR, exist_ok=True)
    seed_files = [
        # @symmetric seeds
        "search/symmetric/seeds/seed_n10_r1_m38_Z3wrZ2_f4_nostar.json",
        "search/symmetric/seeds/seed_n11_r1_m47_Z3wrZ2_f5_nostar.json",
        "search/symmetric/seeds/seed_n13_r1_m69_Z9_plus_Z2_diag_f2_nostar.json",
        "search/symmetric/seeds/seed_lowdeg_n14_r1_m65_Z_13_fix1_nostar.json",
        "search/symmetric/seeds/seed_lowdeg_n14_r2_m64_PG24_delBaer_GL32_sub_ord8.json",
        "search/symmetric/seeds/seed_lowdeg_n15_r1_m79_PG24_delHyperoval_A6_sub_ord24.json",
        # @extend balanced seeds
        "search/extend/seeds/seed_n10_max_d15_n10_m28.json",
        "search/extend/seeds/seed_n10_max_d24_n10_m32.json",
        "search/extend/seeds/seed_n11_max_d16_n11_m35.json",
        "search/extend/seeds/lns_best_nonstar_n10_m37.json",
        # @designs approach3 seeds
        "search/designs/seeds/seed_n10_approach3_38.json",
        "search/designs/seeds/seed_n11_approach3_47.json",
        "search/designs/seeds/seed_n16_approach3_109.json",
        "search/designs/seeds/seed_n17_approach3_124.json",
        "search/designs/seeds/seed_n19_approach3_158.json",
    ]

    jobs = []
    jid = 0
    for rel in seed_files:
        full = os.path.join(WORKSPACE, rel)
        if not os.path.exists(full):
            continue
        n, init_ids, _ = ladder.load_seed_file(full)
        edges = driver.ids_to_edges(n, init_ids)
        max_d = driver.degree_sequence(n, edges)[0] if edges else 0
        ye = YE[n]
        star_d = STAR_DEG[n]
        sname = os.path.splitext(os.path.basename(rel))[0][:30]

        # Choose appropriate cap: keep low-deg seeds in bounded-degree regime,
        # and near-star seeds in non-star regime (star_d - 1).
        if max_d <= star_d // 2:
            cap = max(max_d + 6, int(math.ceil(3.0 * (ye + 1) / n)) + 8)
            jobs.append({
                "n": n,
                "seed_name": f"{sname}_reg",
                "init_ids": init_ids,
                "max_deg_cap": cap,
                "rung_time_s": 5.0,
                "max_total_s": 22.0,
                "seed_base": 12000 + jid * 19,
                "target_m": ye + 1,
                "max_attempts_per_rung": 1,
            })
            jid += 1
        else:
            jobs.append({
                "n": n,
                "seed_name": f"{sname}_ns",
                "init_ids": init_ids,
                "max_deg_cap": star_d - 1,
                "rung_time_s": 5.0,
                "max_total_s": 18.0,
                "seed_base": 12000 + jid * 19,
                "target_m": ye + 1,
                "max_attempts_per_rung": 1,
            })
            jid += 1

    out_file = os.path.join(RES_DIR, "phase4_teammate_seeds.json")
    print(f"[phase4_teammate_seeds] Launching {len(jobs)} jobs (workers=2)")
    results = []
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(ladder.climb_ladder_worker, j) for j in jobs]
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
                f"  [n={rec['n']:2d}] {rec['seed_name']:35s} cap={rec['max_deg_cap']:3d} "
                f"{rec['start_m']:3d} -> {rec['best_m']:3d} (+{rec['gain']:2d}) "
                f"maxd={rec['max_deg']:3d}/{STAR_DEG[rec['n']]} t={rec['elapsed_s']:5.1f}s{flag}",
                flush=True,
            )
            if rec.get("final_saved"):
                print(f"       SAVED: {rec['final_saved']} | {rec['verify_out'].splitlines()[0]}", flush=True)
            with open(out_file, "w", encoding="utf-8") as f:
                json.dump(results, f, indent=2)

    print(f"[phase4_teammate_seeds] Done in {time.time() - t0:.1f}s. Saved {len(results)} records to {out_file}")


if __name__ == "__main__":
    main()
