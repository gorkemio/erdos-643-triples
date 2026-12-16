"""Approach 2 runner: Two-Step Symmetry Breaking & Orbit Relaxation for n = 10..19.

Implements two complementary symmetry-breaking techniques on top of Approach 1 seeds:
  2A. Subgroup Relaxation (G -> H < G):
      Takes strong symmetric families from Approach 1 (and geometric groups) and
      relaxes symmetry to smaller subgroups H (e.g. Z_2, Z_3, Z_4, Z_5 with fixed points
      or cyclic subgroups of G), solving the H-orbit ILP (with local branching when
      the H-orbit count is large).
  2B. Asymmetric Core-Repair LNS (Partial Symmetry Breaking via HiGHS):
      Takes top non-star symmetric seeds F, freezes a core subset of edges (by removing
      1..3 orbits, a vertex neighborhood, or a random 20-35% slice of F), prunes all
      triples incompatible with frozen-frozen pairs, and solves an exact asymmetric
      0-1 ILP over the remaining alive triples (capped at max_free_vars for speed).
      Runs both unrestricted (hunting |F| > YE(n)) and no-full-star (hunting non-star
      |F| == YE(n) or improved non-star seeds).
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import random
import sys
import time
from math import comb
from typing import Dict, List, Optional, Sequence, Set, Tuple

import highspy

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
sys.path.insert(0, SCRIPT_DIR)
sys.path.insert(0, os.path.join(ROOT_DIR, "tools"))

import verify  # type: ignore  # noqa: E402
from groups import cycle_perm, multi_cycle_perm, swap_perm  # noqa: E402
from orbit_ilp import (  # noqa: E402
    get_space,
    solve_fixed_subset_ilp,
    solve_orbit_ilp,
    ye_bound,
)

DATE_STR = "2026-11-24"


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


def degree_stats(n: int, edges: Sequence[Sequence[int]]) -> Tuple[List[int], int, bool]:
    deg = [0] * n
    for a, b, c in edges:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
    deg_seq = sorted(deg, reverse=True)
    max_deg = deg_seq[0] if deg_seq else 0
    return deg_seq, max_deg, max_deg == comb(n - 1, 2)


def find_automorphisms_small(n: int, edges: Sequence[Sequence[int]], gens_candidates: Sequence[Tuple[str, List[Tuple[int, ...]]]]) -> List[Tuple[str, List[Tuple[int, ...]]]]:
    """Return candidate subgroups H from gens_candidates that actually preserve `edges`."""
    edge_set = {tuple(sorted(e)) for e in edges}
    preserving = []
    for name, gens in gens_candidates:
        ok = True
        for g in gens:
            for a, b, c in edge_set:
                na, nb, nc = g[a], g[b], g[c]
                if na > nb:
                    na, nb = nb, na
                if nb > nc:
                    nb, nc = nc, nb
                if na > nb:
                    na, nb = nb, na
                if (na, nb, nc) not in edge_set:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            preserving.append((name, gens))
    return preserving


def small_cyclic_subgroups(n: int) -> List[Tuple[str, List[Tuple[int, ...]]]]:
    """Small relaxed symmetry groups (Z_2, Z_3, Z_4, Z_5 with various cycle counts & fixed pts)."""
    groups: List[Tuple[str, List[Tuple[int, ...]]]] = []
    # Z_2 with different numbers of 2-cycles (from n//2 down to max(2, n//2 - 2))
    max_pairs = n // 2
    for c in range(max(2, max_pairs - 2), max_pairs + 1):
        cycles = [[2 * i, 2 * i + 1] for i in range(c)]
        groups.append((f"relax_Z2_c{c}_f{n - 2 * c}", [multi_cycle_perm(n, cycles)]))
    # Z_3 with maximum and max-1 3-cycles
    max_c3 = n // 3
    for c in range(max(2, max_c3 - 1), max_c3 + 1):
        cycles = [[3 * i, 3 * i + 1, 3 * i + 2] for i in range(c)]
        groups.append((f"relax_Z3_c{c}_f{n - 3 * c}", [multi_cycle_perm(n, cycles)]))
    # Z_4 with max 4-cycles
    max_c4 = n // 4
    if max_c4 >= 2:
        cycles = [[4 * i, 4 * i + 1, 4 * i + 2, 4 * i + 3] for i in range(max_c4)]
        groups.append((f"relax_Z4_c{max_c4}_f{n - 4 * max_c4}", [multi_cycle_perm(n, cycles)]))
    # Z_5 with max 5-cycles
    max_c5 = n // 5
    if max_c5 >= 2:
        cycles = [[5 * i + j for j in range(5)] for i in range(max_c5)]
        groups.append((f"relax_Z5_c{max_c5}_f{n - 5 * max_c5}", [multi_cycle_perm(n, cycles)]))
    # V_4 on 4*k points (e.g. 8, 12, 16) + fixed
    if n >= 12:
        k4 = (n // 4) * 4
        g1 = multi_cycle_perm(n, [[4 * i, 4 * i + 1] for i in range(k4 // 4)] + [[4 * i + 2, 4 * i + 3] for i in range(k4 // 4)])
        g2 = multi_cycle_perm(n, [[4 * i, 4 * i + 2] for i in range(k4 // 4)] + [[4 * i + 1, 4 * i + 3] for i in range(k4 // 4)])
        groups.append((f"relax_V4_on{k4}_f{n - k4}", [g1, g2]))
    return groups


def exact_core_repair(
    n: int,
    fixed_on: Sequence[int],
    preferred_free: Set[int],
    rng: random.Random,
    max_free_vars: int = 240,
    time_limit: float = 8.0,
    forbid_full_star: bool = False,
    threads: int = 2,
) -> Dict:
    """Given a set of frozen edges `fixed_on`, find ALL alive non-frozen triples and solve exact ILP.

    First filters out every triple that conflicts with an existing pair of frozen edges.
    If more than `max_free_vars` triples remain alive, prioritizes `preferred_free`
    (the unfrozen edges from the current family) plus random/low-conflict alive triples.
    """
    space = get_space(n)
    masks = space.masks
    fixed_set = set(fixed_on)
    fixed_list = sorted(fixed_set)

    # All 6-sets already covered by a pair of fixed_on edges
    fixed_pair_6sets: Set[int] = set()
    for i in range(len(fixed_list)):
        ma = masks[fixed_list[i]]
        for j in range(i + 1, len(fixed_list)):
            mb = masks[fixed_list[j]]
            if not (ma & mb):
                fixed_pair_6sets.add(ma | mb)

    # Identify all triples outside fixed_set that do NOT immediately conflict with fixed_pair_6sets
    alive_pref: List[int] = []
    alive_other: List[Tuple[int, int]] = []  # (conflict_score, tidx)
    for tidx in range(space.num_triples):
        if tidx in fixed_set:
            continue
        ma = masks[tidx]
        ok = True
        touch_cnt = 0
        for fidx in fixed_list:
            mb = masks[fidx]
            if not (ma & mb):
                if (ma | mb) in fixed_pair_6sets:
                    ok = False
                    break
                touch_cnt += 1
        if ok:
            if tidx in preferred_free:
                alive_pref.append(tidx)
            else:
                alive_other.append((touch_cnt, tidx))

    # Select free triples up to max_free_vars
    chosen_free = list(alive_pref)
    rem_slots = max(0, max_free_vars - len(chosen_free))
    if len(alive_other) <= rem_slots:
        chosen_free.extend(t for _, t in alive_other)
    else:
        # Mix 50% lowest-touching (least constrained) and 50% uniform random for diversity
        alive_other.sort(key=lambda x: x[0])
        half = rem_slots // 2
        selected = [t for _, t in alive_other[:half]]
        rest_pool = [t for _, t in alive_other[half:]]
        rng.shuffle(rest_pool)
        selected.extend(rest_pool[: rem_slots - len(selected)])
        chosen_free.extend(selected)

    base_edges = [list(space.triples[i]) for i in fixed_list]
    res = solve_fixed_subset_ilp(
        n=n,
        base_edges=base_edges,
        free_triples=chosen_free,
        time_limit=time_limit,
        forbid_full_star=forbid_full_star,
        threads=threads,
    )
    res["total_alive_available"] = len(alive_pref) + len(alive_other)
    res["free_vars_used"] = len(chosen_free)
    return res


def run_relax_for_n(
    n: int,
    lns_rounds: int = 16,
    time_limit_subgroup: float = 12.0,
    time_limit_lns: float = 6.0,
    threads: int = 2,
    seed_val: int = 643,
) -> Dict:
    res_dir = os.path.join(SCRIPT_DIR, "results")
    cand_dir = os.path.join(SCRIPT_DIR, "candidates")
    seed_dir = os.path.join(SCRIPT_DIR, "seeds")
    os.makedirs(res_dir, exist_ok=True)
    os.makedirs(cand_dir, exist_ok=True)
    os.makedirs(seed_dir, exist_ok=True)

    ye = ye_bound(n)
    space = get_space(n)
    m2i = space.mask_to_idx
    rng = random.Random(seed_val + n * 101)
    t0 = time.perf_counter()

    print(f"\n=== APPROACH 2 (RELAX & BREAK) n={n} (YE={ye}) ===", flush=True)

    # ------------------------------------------------------------------
    # Part 2A: Small relaxed symmetry groups (Z_2, Z_3, Z_4, Z_5, V_4)
    # ------------------------------------------------------------------
    subgroup_results = []
    best_any = {"edge_count": -1, "source": None, "is_full_star": False}
    best_nonstar = {"edge_count": -1, "source": None, "degree_sequence": []}
    seed_pool: List[Tuple[int, str, List[List[int]]]] = []

    seen_nonstar_ye_degs: Set[Tuple[int, ...]] = set()

    def check_and_record(edges: List[List[int]], source: str) -> Tuple[int, bool, List[int]]:
        nonlocal best_any, best_nonstar
        if not edges:
            return 0, False, [0] * n
        ok, m, why = verify.check(n, 3, edges)
        if not ok:
            raise RuntimeError(f"VERIFY FAILED n={n} source={source}: {why}")
        deg_seq, max_deg, is_star = degree_stats(n, edges)
        if m > best_any["edge_count"]:
            best_any = {"edge_count": m, "source": source, "is_full_star": is_star}
        if (not is_star) and m > best_nonstar["edge_count"]:
            best_nonstar = {"edge_count": m, "source": source, "degree_sequence": deg_seq}
        if m > ye:
            cpath = os.path.join(cand_dir, f"BEAT_RELAX_n{n}_m{m}_{source}.json")
            save_witness_json(cpath, n, edges, f"symmetry breaking ({source})")
            print(f"  *** BEATS YE({n})={ye}! m={m} source={source} star={is_star} -> {cpath} ***", flush=True)
        elif m == ye and not is_star:
            dkey = tuple(deg_seq)
            if dkey not in seen_nonstar_ye_degs:
                seen_nonstar_ye_degs.add(dkey)
                cpath = os.path.join(cand_dir, f"NONSTAR_YE_RELAX_n{n}_m{m}_{source}.json")
                save_witness_json(cpath, n, edges, f"non-star symmetry breaking ({source})")
                print(f"  *** NON-STAR YE({n})={ye}! m={m} source={source} maxdeg={max_deg} -> {cpath} ***", flush=True)
        return m, is_star, deg_seq

    # Load Approach 1 seeds for n (both non-star and far-from-star low-degree seeds)
    seed_files = sorted(glob.glob(os.path.join(seed_dir, f"seed_lowdeg_n{n}_*.json"))) + sorted(
        glob.glob(os.path.join(seed_dir, f"seed_n{n}_*.json"))
    )
    lowdeg_seeds: List[Tuple[int, str, List[List[int]]]] = []
    for sf in seed_files:
        with open(sf, encoding="utf-8") as f:
            data = json.load(f)
        base_lbl = os.path.basename(sf).replace(".json", "")
        m, is_star, _ = check_and_record(data["edges"], base_lbl)
        if not is_star:
            if "lowdeg" in base_lbl:
                lowdeg_seeds.append((m, base_lbl, data["edges"]))
            else:
                seed_pool.append((m, base_lbl, data["edges"]))

    # Run relaxed small subgroups (forbid_full_star=False and True when needed)
    for gname, gens in small_cyclic_subgroups(n):
        _, orbs, _ = space.compute_orbits(gens)
        # Skip only if > 400 orbits and n >= 18 (give tight limit otherwise)
        tl = time_limit_subgroup if len(orbs) <= 220 else min(time_limit_subgroup, 8.0)
        res = solve_orbit_ilp(n, gens, time_limit=tl, forbid_full_star=False, threads=threads)
        m, is_star, deg_seq = check_and_record(res["edges"], gname)
        rec = {
            "group": gname,
            "num_orbits": res["num_orbits"],
            "num_alive": res["num_alive"],
            "status": res["status"],
            "edge_count": m,
            "is_full_star": is_star,
            "max_degree": deg_seq[0] if deg_seq else 0,
            "elapsed": res["elapsed"],
        }
        if not is_star and m > 0:
            seed_pool.append((m, gname, res["edges"]))
        if is_star:
            res_ns = solve_orbit_ilp(n, gens, time_limit=tl, forbid_full_star=True, threads=threads)
            m_ns, is_star_ns, deg_ns = check_and_record(res_ns["edges"], f"{gname}_nostar")
            rec["nonstar_edge_count"] = m_ns
            rec["nonstar_status"] = res_ns["status"]
            rec["nonstar_elapsed"] = res_ns["elapsed"]
            if not is_star_ns and m_ns > 0:
                seed_pool.append((m_ns, f"{gname}_nostar", res_ns["edges"]))
        subgroup_results.append(rec)
        print(
            f"  [2A] {gname:22s} orbs={res['num_orbits']:3d} m={m:3d} ({res['status'][:4]}) "
            f"star={int(is_star)} ns={rec.get('nonstar_edge_count', m if not is_star else 0):3d} t={res['elapsed']:.2f}s",
            flush=True,
        )

    # Deduplicate and pick top 2 lowdeg (far-from-star) + top 2 near-star non-star seeds for LNS
    lowdeg_seeds.sort(key=lambda x: -x[0])
    seed_pool.sort(key=lambda x: -x[0])
    unique_seeds: List[Tuple[int, str, List[List[int]]]] = []
    seen_s = set()
    for bucket, quota in ((lowdeg_seeds, 2), (seed_pool, 2)):
        added = 0
        for m, name, edges in bucket:
            k = tuple(tuple(e) for e in edges)
            if k not in seen_s:
                seen_s.add(k)
                unique_seeds.append((m, name, edges))
                added += 1
                if added >= quota:
                    break

    # ------------------------------------------------------------------
    # Part 2B: Asymmetric Core-Repair LNS (partial symmetry breaking)
    # ------------------------------------------------------------------
    lns_logs = []
    max_free = 260 if n <= 14 else 220

    for s_idx, (init_m, sname, init_edges) in enumerate(unique_seeds):
        # Run two LNS trajectories per top seed:
        #   mode "unrestricted" (can jump anywhere, hunting |F| > YE(n))
        #   mode "nonstar" (forbid_full_star=True, hunting non-star |F| >= YE(n))
        for mode in ("nonstar", "unrestricted"):
            if mode == "unrestricted" and s_idx >= 2:
                continue  # focus unrestricted on top 2 seeds to keep runtime compact
            forbid_star = mode == "nonstar"
            cur_edges = [list(e) for e in init_edges]
            cur_m = len(cur_edges)
            best_traj_m = cur_m
            best_traj_edges = cur_edges
            rounds = lns_rounds if s_idx < 2 else max(6, lns_rounds // 2)

            for r in range(rounds):
                cur_idx = [m2i[(1 << e[0]) | (1 << e[1]) | (1 << e[2])] for e in cur_edges]
                # Choose a destroy strategy:
                # 0: remove all edges containing 1 or 2 vertices (vertex-link break)
                # 1: remove all edges inside a random k-subset of vertices
                # 2: remove random fraction (20%..38%) of edges
                strat = r % 3
                if strat == 0:
                    # Pick 1 vertex (or 2 for small n) with medium/low degree to rebuild its link
                    deg = [0] * n
                    for a, b, c in cur_edges:
                        deg[a] += 1
                        deg[b] += 1
                        deg[c] += 1
                    # Pick 1 or 2 vertices
                    k_v = 2 if n <= 13 else 1
                    chosen_v = set(rng.sample(range(n), k_v))
                    fixed_on = [t for t in cur_idx if not (chosen_v.intersection(space.triples[t]))]
                    # If too few edges removed, drop extra random edges
                    if len(cur_idx) - len(fixed_on) < max(6, cur_m // 6):
                        drop_extra = rng.sample(fixed_on, min(len(fixed_on), max(6, cur_m // 5)))
                        drop_set = set(drop_extra)
                        fixed_on = [t for t in fixed_on if t not in drop_set]
                elif strat == 1:
                    # Destroy edges having >= 2 vertices in a random subset W of size 5..7
                    w_sz = min(n - 2, rng.choice([5, 6, 7]))
                    w_set = set(rng.sample(range(n), w_sz))
                    fixed_on = [
                        t for t in cur_idx
                        if sum(1 for v in space.triples[t] if v in w_set) < 2
                    ]
                    if len(fixed_on) < int(0.45 * cur_m):
                        # Keep at least 55% of edges
                        keep_back = set(rng.sample([t for t in cur_idx if t not in set(fixed_on)], int(0.55 * cur_m) - len(fixed_on)))
                        fixed_on = sorted(set(fixed_on) | keep_back)
                else:
                    frac = rng.uniform(0.20, 0.36)
                    keep_n = max(1, int(round((1.0 - frac) * len(cur_idx))))
                    fixed_on = rng.sample(cur_idx, keep_n)

                pref_free = set(cur_idx) - set(fixed_on)
                res = exact_core_repair(
                    n=n,
                    fixed_on=fixed_on,
                    preferred_free=pref_free,
                    rng=rng,
                    max_free_vars=max_free,
                    time_limit=time_limit_lns,
                    forbid_full_star=forbid_star,
                    threads=threads,
                )
                new_m = res["edge_count"]
                if new_m > 0:
                    tag = f"LNS_{mode}_s{s_idx}_r{r}"
                    m_chk, is_star, deg_seq = check_and_record(res["edges"], tag)
                    # Accept strict improvements, and accept equal-size moves (plateau exploration)
                    if m_chk > cur_m or (m_chk == cur_m and res["edges"] != cur_edges):
                        cur_edges = res["edges"]
                        cur_m = m_chk
                        if m_chk > best_traj_m:
                            best_traj_m = m_chk
                            best_traj_edges = cur_edges
                            print(
                                f"  [2B] IMPROVED n={n} ({mode}, seed={sname[:22]}) r={r}: "
                                f"{init_m} -> {m_chk} (star={int(is_star)}, maxdeg={deg_seq[0]}, "
                                f"alive={res['total_alive_available']}, free={res['free_vars_used']}, t={res['elapsed']:.2f}s)",
                                flush=True,
                            )

            # Save improved non-star seed if it beat init_m
            deg_b, maxd_b, is_star_b = degree_stats(n, best_traj_edges)
            if (not is_star_b) and best_traj_m > init_m:
                spath = os.path.join(seed_dir, f"seed_relax_n{n}_m{best_traj_m}_{mode}_s{s_idx}.json")
                save_witness_json(spath, n, best_traj_edges, f"2-step symmetry breaking LNS ({mode}) from {sname}")
            lns_logs.append({
                "seed": sname,
                "mode": mode,
                "init_m": init_m,
                "best_m": best_traj_m,
                "best_is_star": is_star_b,
                "best_max_degree": maxd_b,
                "rounds": rounds,
            })

    summary = {
        "n": n,
        "ye": ye,
        "best_any": best_any,
        "best_nonstar": best_nonstar,
        "subgroup_results": subgroup_results,
        "lns_logs": lns_logs,
        "elapsed_sec": round(time.perf_counter() - t0, 2),
    }
    out_path = os.path.join(res_dir, f"relax_n{n}.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(
        f"=== DONE RELAX n={n}: best_any={best_any['edge_count']} ({best_any['source']}, star={best_any['is_full_star']}), "
        f"best_nonstar={best_nonstar['edge_count']} ({best_nonstar['source']}), YE={ye}, time={summary['elapsed_sec']}s ===",
        flush=True,
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Approach 2: Symmetry relaxation & asymmetric core-repair LNS")
    parser.add_argument("--n", type=int, nargs="+", default=list(range(10, 20)), help="n values")
    parser.add_argument("--lns-rounds", type=int, default=14, help="LNS rounds per top seed")
    parser.add_argument("--tl-sub", type=float, default=12.0, help="subgroup ILP time limit")
    parser.add_argument("--tl-lns", type=float, default=6.0, help="LNS step ILP time limit")
    parser.add_argument("--threads", type=int, default=2, help="HiGHS threads (keep at 2)")
    args = parser.parse_args()

    for n in args.n:
        run_relax_for_n(
            n,
            lns_rounds=args.lns_rounds,
            time_limit_subgroup=args.tl_sub,
            time_limit_lns=args.tl_lns,
            threads=args.threads,
        )


if __name__ == "__main__":
    main()
