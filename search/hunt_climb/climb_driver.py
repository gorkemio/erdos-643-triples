#!/usr/bin/env python3
"""Driver for STEP H2 local search / SA / Tabu / ILS counterexample hunt.

Maximizes V(H) = 2|E(H)| - |shadow(H)| - |D(H)| over avoiding 3-uniform
hypergraphs H on [n] for n = 8..14 using compiled C engine libzengine.so.
"""

import argparse
import ctypes
import json
import math
import os
import random
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from tools import verify as vmod
from iso import IsoPool, describe_structure, find_k5_blocks, normalize_edges

LIB_PATH = Path(__file__).resolve().parent / "libzengine.so"
RESULTS_DIR = Path(__file__).resolve().parent / "results"
DATE_STR = "2026-11-24"


def _load_lib():
    lib = ctypes.CDLL(str(LIB_PATH))
    u8p = ctypes.POINTER(ctypes.c_uint8)
    i32p = ctypes.POINTER(ctypes.c_int)

    lib.eval_family.argtypes = [ctypes.c_int, u8p, i32p]
    lib.eval_family.restype = ctypes.c_int

    lib.stress_test_deltas.argtypes = [ctypes.c_int, ctypes.c_uint64, ctypes.c_int]
    lib.stress_test_deltas.restype = ctypes.c_int

    lib.run_penalty_sa.argtypes = [
        ctypes.c_int, u8p, ctypes.c_uint64, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        u8p, i32p, i32p,
    ]
    lib.run_penalty_sa.restype = ctypes.c_int

    lib.run_tabu.argtypes = [
        ctypes.c_int, u8p, ctypes.c_uint64, ctypes.c_int,
        ctypes.c_int, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        u8p, i32p, i32p,
    ]
    lib.run_tabu.restype = ctypes.c_int

    lib.run_strict_ils.argtypes = [
        ctypes.c_int, u8p, ctypes.c_uint64, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        u8p, i32p, i32p,
    ]
    lib.run_strict_ils.restype = ctypes.c_int
    return lib


def edges_table(n):
    return [tuple(c) for c in combinations(range(n), 3)]


def edges_to_mask(n, edges):
    tbl = edges_table(n)
    idx = {e: i for i, e in enumerate(tbl)}
    arr = (ctypes.c_uint8 * len(tbl))()
    for e in edges:
        t = tuple(sorted(int(v) for v in e))
        arr[idx[t]] = 1
    return arr


def mask_to_edges(n, buf, offset, M):
    tbl = edges_table(n)
    return [list(tbl[i]) for i in range(M) if buf[offset + i]]


def c_eval(lib, n, edges):
    arr = edges_to_mask(n, edges)
    stats = (ctypes.c_int * 6)()
    err = lib.eval_family(n, arr, stats)
    return err, int(stats[0]), int(stats[1]), int(stats[2]), int(stats[3]), int(stats[4]), int(stats[5])


# =========================================================================
# SEED GENERATORS (all 5 required initialization families for n = 8..14)
# =========================================================================

def k5_edges(verts):
    return [list(c) for c in combinations(sorted(verts), 3)]


def make_seed(n, kind, rng):
    """Generate a diverse initial family on [n]."""
    all_e = [list(c) for c in combinations(range(n), 3)]

    if kind == "empty":
        return []

    if kind == "random_small":
        k = rng.randint(1, min(10, len(all_e)))
        rng.shuffle(all_e)
        fam = []
        for e in all_e:
            if len(fam) >= k:
                break
            if vmod.check(n, 3, fam + [e])[0]:
                fam.append(e)
        return fam

    if kind == "full_star":
        center = rng.randrange(n)
        return [list(c) for c in combinations(range(n), 3) if center in c]

    if kind == "star_matching":
        # Permuted YE(n)
        perm = list(range(n))
        rng.shuffle(perm)
        base = vmod.construct(n, 3)
        return [sorted(perm[v] for v in e) for e in base]

    if kind == "k5_single":
        verts = rng.sample(range(n), 5)
        return k5_edges(verts)

    if kind == "k5_disjoint":
        perm = list(range(n))
        rng.shuffle(perm)
        fam = []
        for i in range(0, n - 4, 5):
            fam.extend(k5_edges(perm[i:i + 5]))
        return fam

    if kind == "k5_intersecting":
        # Build 1-vertex-intersecting K_5 packings of maximal/varied patterns
        perm = list(range(n))
        rng.shuffle(perm)
        blocks = []
        if n == 8:
            blocks = [perm[0:5]]
        elif n == 9:
            blocks = [perm[0:5], [perm[0]] + perm[5:9]]
        elif n == 10:
            blocks = [perm[0:5], [perm[0]] + perm[5:9]]
        elif n == 11:
            blocks = [perm[0:5], [perm[0]] + perm[5:9]]
        elif n == 12:
            if rng.random() < 0.5:
                # Triangle of 3 K_5's (uses all 12 vertices)
                blocks = [
                    [perm[0], perm[1], perm[2], perm[3], perm[4]],
                    [perm[0], perm[5], perm[6], perm[7], perm[8]],
                    [perm[1], perm[5], perm[9], perm[10], perm[11]],
                ]
            else:
                blocks = [perm[0:5], [perm[0]] + perm[5:9]]
        elif n == 13:
            r = rng.randrange(3)
            if r == 0:
                # Sunflower/star of 3 K_5's sharing vertex perm[0]
                blocks = [
                    [perm[0]] + perm[1:5],
                    [perm[0]] + perm[5:9],
                    [perm[0]] + perm[9:13],
                ]
            elif r == 1:
                # Path of 3 K_5's
                blocks = [
                    perm[0:5],
                    [perm[4]] + perm[5:9],
                    [perm[8]] + perm[9:13],
                ]
            else:
                # Triangle of 3 K_5's + 1 isolated
                blocks = [
                    [perm[0], perm[1], perm[2], perm[3], perm[4]],
                    [perm[0], perm[5], perm[6], perm[7], perm[8]],
                    [perm[1], perm[5], perm[9], perm[10], perm[11]],
                ]
        elif n == 14:
            r = rng.randrange(4)
            if r == 0:
                # K_4-intersection of 4 K_5's (uses all 14 vertices!)
                # 6 shared pairs {0..5}, plus 4*2=8 private vertices {6..13}
                blocks = [
                    [perm[0], perm[1], perm[2], perm[6], perm[7]],
                    [perm[0], perm[3], perm[4], perm[8], perm[9]],
                    [perm[1], perm[3], perm[5], perm[10], perm[11]],
                    [perm[2], perm[4], perm[5], perm[12], perm[13]],
                ]
            elif r == 1:
                # 3 K_5's in star + 1 isolated
                blocks = [
                    [perm[0]] + perm[1:5],
                    [perm[0]] + perm[5:9],
                    [perm[0]] + perm[9:13],
                ]
            elif r == 2:
                # 3 K_5's: two sharing 1 vertex + one disjoint (uses 9+5=14 vertices!)
                blocks = [
                    perm[0:5],
                    [perm[0]] + perm[5:9],
                    perm[9:14],
                ]
            else:
                # 3 K_5's in path + 1 isolated
                blocks = [
                    perm[0:5],
                    [perm[4]] + perm[5:9],
                    [perm[8]] + perm[9:13],
                ]
        fam = []
        for b in blocks:
            fam.extend(k5_edges(b))
        return fam

    if kind == "k5_perturbed":
        # Start from intersecting K_5 packing, delete 1..4 edges and add random avoiding edges
        fam = make_seed(n, "k5_intersecting", rng)
        drops = min(len(fam) - 1, rng.randint(1, 4)) if len(fam) > 1 else 0
        for _ in range(drops):
            fam.pop(rng.randrange(len(fam)))
        rng.shuffle(all_e)
        fam_set = {tuple(sorted(e)) for e in fam}
        added = 0
        for e in all_e:
            t = tuple(e)
            if t in fam_set:
                continue
            if vmod.check(n, 3, fam + [e])[0]:
                fam.append(e)
                fam_set.add(t)
                added += 1
                if added >= 6:
                    break
        return fam

    if kind == "random_greedy_maximal":
        # Fast greedy maximal avoiding family using bitmasks
        rng.shuffle(all_e)
        fam = []
        masks = []
        unions = set()
        for e in all_e:
            m = (1 << e[0]) | (1 << e[1]) | (1 << e[2])
            ok = True
            new_u = []
            for fm in masks:
                if (m & fm) == 0:
                    u = m | fm
                    if u in unions:
                        ok = False
                        break
                    new_u.append(u)
            if ok:
                fam.append(e)
                masks.append(m)
                unions.update(new_u)
        return fam

    if kind == "random_partial":
        fam = make_seed(n, "random_greedy_maximal", rng)
        frac = rng.uniform(0.35, 0.80)
        k = max(1, int(len(fam) * frac))
        return rng.sample(fam, k)

    raise ValueError(f"Unknown seed kind: {kind}")


def max_k5_packing_edges(n):
    """Max edges in a linear packing of K_5 blocks on n vertices."""
    if n < 5:
        return 0
    if n <= 8:
        return 10
    if n <= 11:
        return 20
    if n <= 13:
        return 30
    return 40  # n == 14 has 4-block K_4-intersection


# =========================================================================
# WORKER JOB EXECUTION
# =========================================================================

def run_job(job):
    """Execute one C-engine search job and return harvested strictly avoiding families."""
    lib = _load_lib()
    n = job["n"]
    M = math.comb(n, 3)
    rng = random.Random(job["seed"])
    init_edges = make_seed(n, job["seed_kind"], rng)
    init_mask = edges_to_mask(n, init_edges)

    max_out = job.get("max_out", 64)
    out_fams = (ctypes.c_uint8 * (max_out * M))()
    out_meta = (ctypes.c_int * (max_out * 4))()
    out_summary = (ctypes.c_int * 4)()

    algo = job["algo"]
    t0 = time.time()
    if algo == "sa":
        cnt = lib.run_penalty_sa(
            n, init_mask, ctypes.c_uint64(job["seed"]),
            job["steps"],
            job.get("t_start", 2.5),
            job.get("t_end", 0.08),
            job.get("lambda_base", 3.5),
            job.get("w_shadow", 1.0),
            job.get("w_D", 1.0),
            job.get("anti_k5", 0.0),
            job.get("min_E", 1),
            job.get("full_support", 0),
            job.get("min_record_V", -2),
            max_out, out_fams, out_meta, out_summary,
        )
    elif algo == "tabu":
        cnt = lib.run_tabu(
            n, init_mask, ctypes.c_uint64(job["seed"]),
            job["steps"],
            job.get("tenure", 9),
            job.get("lambda_init", 3.0),
            job.get("min_E", 1),
            job.get("full_support", 0),
            job.get("min_record_V", -2),
            max_out, out_fams, out_meta, out_summary,
        )
    elif algo == "ils":
        cnt = lib.run_strict_ils(
            n, init_mask, ctypes.c_uint64(job["seed"]),
            job["steps"],
            job.get("min_E", 1),
            job.get("full_support", 0),
            job.get("min_record_V", -2),
            max_out, out_fams, out_meta, out_summary,
        )
    else:
        raise ValueError(f"Unknown algo: {algo}")
    dt = time.time() - t0

    harvested = []
    for i in range(cnt):
        edges = mask_to_edges(n, out_fams, i * M, M)
        V = int(out_meta[4 * i + 0])
        E = int(out_meta[4 * i + 1])
        sh = int(out_meta[4 * i + 2])
        d = int(out_meta[4 * i + 3])
        harvested.append({
            "V": V, "E": E, "shadow": sh, "D": d, "edges": edges,
        })

    return {
        "job": job,
        "found_pos": int(out_summary[0]),
        "best_V": int(out_summary[1]),
        "steps_done": int(out_summary[2]),
        "aux": int(out_summary[3]),
        "elapsed": dt,
        "harvested": harvested,
    }


def save_witness_and_verify(path, n, edges, method):
    """Write JSON in AGENTS.md section 6 format and verify via ./py tools/verify.py --stats."""
    payload = {
        "n": n,
        "t": 3,
        "edges": [list(e) for e in normalize_edges(edges)],
        "found_by": "agent",
        "method": method,
        "date": DATE_STR,
    }
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f)
    res = subprocess.run(
        [str(ROOT / "py"), str(ROOT / "tools" / "verify.py"), "--stats", str(path)],
        capture_output=True, text=True, check=False,
    )
    out = res.stdout.strip()
    ok = res.returncode == 0 and out.startswith("[ OK ]")
    return ok, out, res.stderr.strip()


# =========================================================================
# SELF-TEST & VERIFICATION AGAINST tools/verify.py
# =========================================================================

def run_selftest():
    print("=== Running C engine self-test & cross-verification ===")
    lib = _load_lib()

    # 1. Incremental delta stress tests
    for n in (6, 8, 10, 12, 14):
        t0 = time.time()
        err = lib.stress_test_deltas(n, 0x12345 + n, 50000)
        dt = time.time() - t0
        assert err == 0, f"stress_test_deltas failed for n={n}: err={err}"
        print(f"  [OK] stress_test_deltas n={n}: 50,000 ops verified ({dt:.3f}s)")

    # 2. Cross-test against tools/verify.py (check + zhang_stats) on 60 random families
    rng = random.Random(20261124)
    for n in range(6, 15):
        all_e = [list(c) for c in combinations(range(n), 3)]
        for trial in range(8):
            k = rng.randint(0, min(len(all_e), 50))
            fam = rng.sample(all_e, k)
            err, E, sh, d, viol, V, k5 = c_eval(lib, n, fam)
            assert err == 0, f"eval_family internal error {err}"
            ok, _, _ = vmod.check(n, 3, fam)
            assert (viol == 0) == ok, f"Avoidance mismatch n={n}: C viol={viol}, verify ok={ok}"
            ve, vsh, vd = vmod.zhang_stats(n, fam)
            assert (E, sh, d) == (ve, vsh, vd), f"Stats mismatch n={n}: C={(E,sh,d)} vs verify={(ve,vsh,vd)}"
            assert V == 2 * E - sh - d
    print("  [OK] Cross-check against tools/verify.py (check + zhang_stats): 72/72 matched")

    # 3. Cross-test against ./py tools/verify.py --stats on existing witness files (n <= 14)
    wdir = ROOT / "witnesses"
    checked = 0
    for wf in sorted(wdir.glob("*.json")):
        with open(wf, encoding="utf-8") as f:
            w = json.load(f)
        if w.get("t") != 3 or w.get("n", 99) > 14:
            continue
        n = w["n"]
        edges = w["edges"]
        err, E, sh, d, viol, V, k5 = c_eval(lib, n, edges)
        assert err == 0 and viol == 0
        res = subprocess.run(
            [str(ROOT / "py"), str(ROOT / "tools" / "verify.py"), "--stats", str(wf)],
            capture_output=True, text=True, check=True,
        )
        expected_line = f"|E|={E}  |shadow|={sh}  |D|={d}  2|E|-|shadow|-|D|={V}"
        assert expected_line in res.stdout, f"Mismatch on {wf}: expected '{expected_line}', got:\n{res.stdout}"
        checked += 1
    print(f"  [OK] Subprocess cross-check against ./py tools/verify.py --stats on {checked} witness files")

    # 4. Speed benchmark on n=14
    init = make_seed(14, "star_matching", rng)
    mask = edges_to_mask(14, init)
    M = math.comb(14, 3)
    out_f = (ctypes.c_uint8 * (16 * M))()
    out_m = (ctypes.c_int * (16 * 4))()
    out_s = (ctypes.c_int * 4)()

    t0 = time.time()
    lib.run_penalty_sa(14, mask, 42, 500000, 2.5, 0.08, 3.5, 1.0, 1.0, 0.0, 1, 0, -2, 16, out_f, out_m, out_s)
    dt = time.time() - t0
    print(f"  [BENCH] n=14 SA: 500,000 steps in {dt:.3f}s ({500000/dt:,.0f} steps/s), best_V={out_s[1]}")

    t0 = time.time()
    lib.run_tabu(14, mask, 43, 5000, 9, 3.0, 1, 0, -2, 16, out_f, out_m, out_s)
    dt = time.time() - t0
    print(f"  [BENCH] n=14 Tabu: 5,000 full-M steps in {dt:.3f}s ({5000/dt:,.0f} steps/s), best_V={out_s[1]}")

    t0 = time.time()
    lib.run_strict_ils(14, mask, 44, 30, 1, 0, -2, 16, out_f, out_m, out_s)
    dt = time.time() - t0
    print(f"  [BENCH] n=14 ILS: 30 outer iters in {dt:.3f}s, best_V={out_s[1]}")

    # 5. Test isomorphism classifier
    from iso import are_isomorphic
    b1 = k5_edges([0, 1, 2, 3, 4])
    b2 = k5_edges([2, 4, 5, 6, 7])
    assert are_isomorphic(8, b1, 8, b2)
    t1 = k5_edges([0, 1, 2, 3, 4]) + k5_edges([5, 6, 7, 8, 9])
    t2 = k5_edges([0, 1, 2, 3, 4]) + k5_edges([0, 5, 6, 7, 8])
    assert not are_isomorphic(10, t1, 10, t2)
    print("  [OK] Isomorphism classifier sanity tests passed")
    print("=== ALL SELF-TESTS PASSED ===")


# =========================================================================
# MAIN MULTI-REGIME CAMPAIGN FOR n = 8..14
# =========================================================================

def build_jobs(ns, scale=1.0):
    """Build diverse multi-regime jobs covering all 5 seed types and 3 algorithms."""
    jobs = []
    seed_counter = 2026112400

    seed_types = [
        "empty",
        "random_small",
        "full_star",
        "star_matching",
        "k5_single",
        "k5_disjoint",
        "k5_intersecting",
        "k5_perturbed",
        "random_greedy_maximal",
        "random_partial",
    ]

    for n in ns:
        max_k5_e = max_k5_packing_edges(n)
        sa_steps = int(1_200_000 * scale)
        tabu_steps = int(20_000 * scale)
        ils_iters = int(90 * scale)

        # Regime 1: Unrestricted non-empty V maximization (min_E = 1) from ALL seed types
        for sk in seed_types:
            # SA
            seed_counter += 1
            jobs.append({
                "n": n, "regime": "unrestricted", "algo": "sa", "seed_kind": sk,
                "seed": seed_counter, "steps": sa_steps,
                "t_start": 2.5, "t_end": 0.06, "lambda_base": 3.5,
                "min_E": 1, "full_support": 0, "min_record_V": 0, "max_out": 64,
            })
            # Tabu
            seed_counter += 1
            jobs.append({
                "n": n, "regime": "unrestricted", "algo": "tabu", "seed_kind": sk,
                "seed": seed_counter, "steps": tabu_steps,
                "tenure": 7 + (n % 5), "lambda_init": 3.0,
                "min_E": 1, "full_support": 0, "min_record_V": 0, "max_out": 64,
            })
            # Strict ILS + plateau harvesting
            seed_counter += 1
            jobs.append({
                "n": n, "regime": "unrestricted", "algo": "ils", "seed_kind": sk,
                "seed": seed_counter, "steps": ils_iters,
                "min_E": 1, "full_support": 0, "min_record_V": 0, "max_out": 64,
            })

        # Regime 2: Above-K5-packing density regimes (forces search OUTSIDE linear K_5 packings!)
        above_thresholds = [max_k5_e + 1]
        ye_n = vmod.furedi_bound(n, 3)
        mid_e = (max_k5_e + ye_n) // 2
        if mid_e > max_k5_e + 2:
            above_thresholds.append(mid_e)
        for min_e in above_thresholds:
            for sk in ("k5_perturbed", "star_matching", "random_greedy_maximal", "full_star"):
                seed_counter += 1
                jobs.append({
                    "n": n, "regime": f"minE_{min_e}", "algo": "sa", "seed_kind": sk,
                    "seed": seed_counter, "steps": int(1_500_000 * scale),
                    "t_start": 3.0, "t_end": 0.05, "lambda_base": 3.2,
                    "anti_k5": 0.25,
                    "min_E": min_e, "full_support": 0, "min_record_V": -6, "max_out": 32,
                })
                seed_counter += 1
                jobs.append({
                    "n": n, "regime": f"minE_{min_e}", "algo": "tabu", "seed_kind": sk,
                    "seed": seed_counter, "steps": int(25_000 * scale),
                    "tenure": 10, "lambda_init": 3.2,
                    "min_E": min_e, "full_support": 0, "min_record_V": -6, "max_out": 32,
                })
                seed_counter += 1
                jobs.append({
                    "n": n, "regime": f"minE_{min_e}", "algo": "ils", "seed_kind": sk,
                    "seed": seed_counter, "steps": int(70 * scale),
                    "min_E": min_e, "full_support": 0, "min_record_V": -6, "max_out": 32,
                })

        # Regime 3: Full-support hunt (every vertex deg >= 1)
        for sk in ("k5_intersecting", "k5_perturbed", "random_greedy_maximal", "star_matching", "random_small"):
            seed_counter += 1
            jobs.append({
                "n": n, "regime": "full_support", "algo": "sa", "seed_kind": sk,
                "seed": seed_counter, "steps": int(1_200_000 * scale),
                "t_start": 2.5, "t_end": 0.06, "lambda_base": 3.5,
                "min_E": max(1, (n + 2) // 3), "full_support": 1, "min_record_V": -5, "max_out": 32,
            })
            seed_counter += 1
            jobs.append({
                "n": n, "regime": "full_support", "algo": "ils", "seed_kind": sk,
                "seed": seed_counter, "steps": int(80 * scale),
                "min_E": max(1, (n + 2) // 3), "full_support": 1, "min_record_V": -5, "max_out": 32,
            })

        # Regime 4: Perturbed-weight (w_shadow, w_D) exploratory SA + exact (1,1) polish
        weight_pairs = [(0.85, 1.15), (1.15, 0.85), (0.90, 1.00), (1.00, 0.90), (0.80, 0.95)]
        for idx_w, (ws, wd) in enumerate(weight_pairs):
            sk = ("random_partial", "k5_perturbed", "star_matching", "random_greedy_maximal", "k5_intersecting")[idx_w]
            seed_counter += 1
            jobs.append({
                "n": n, "regime": f"weighted_{ws:.2f}_{wd:.2f}", "algo": "sa", "seed_kind": sk,
                "seed": seed_counter, "steps": int(1_500_000 * scale),
                "t_start": 3.0, "t_end": 0.08, "lambda_base": 2.8,
                "w_shadow": ws, "w_D": wd,
                "min_E": 1, "full_support": 0, "min_record_V": -2, "max_out": 48,
            })

        # Regime 5: Deep K_5-free / anti-K5 pressure + high-temperature tunneling SA
        for rep in range(3):
            sk = ("random_small", "random_partial", "star_matching")[rep]
            seed_counter += 1
            jobs.append({
                "n": n, "regime": "anti_k5_tunnel", "algo": "sa", "seed_kind": sk,
                "seed": seed_counter, "steps": int(1_800_000 * scale),
                "t_start": 4.0, "t_end": 0.05, "lambda_base": 2.2,
                "anti_k5": 0.5,
                "min_E": 11, "full_support": 0, "min_record_V": -6, "max_out": 32,
            })

    return jobs


def is_pure_k5_packing(n, edges):
    if not edges:
        return False
    blocks = find_k5_blocks(n, edges)
    covered = set()
    for b in blocks:
        for tri in combinations(b, 3):
            covered.add(tri)
    return len(blocks) > 0 and len(covered) == len(edges)


def run_campaign(ns, workers, scale, phase_name):
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    jobs = build_jobs(ns, scale=scale)
    print(f"=== Campaign '{phase_name}': ns={ns}, {len(jobs)} jobs, workers={workers}, scale={scale} ===", flush=True)

    t_start_all = time.time()
    v0_pools = {n: IsoPool() for n in ns}
    best_nonempty = {n: None for n in ns}
    best_non_k5 = {n: None for n in ns}
    best_full_supp = {n: None for n in ns}

    stats_by_n = {n: {"jobs": 0, "sa_steps": 0, "tabu_steps": 0, "ils_iters": 0, "cpu_sec": 0.0} for n in ns}
    urgent_found = None

    with ProcessPoolExecutor(max_workers=workers) as ex:
        fut_to_job = {ex.submit(run_job, j): j for j in jobs}
        done_cnt = 0
        for fut in as_completed(fut_to_job):
            res = fut.result()
            done_cnt += 1
            j = res["job"]
            n = j["n"]
            st = stats_by_n[n]
            st["jobs"] += 1
            st["cpu_sec"] += res["elapsed"]
            if j["algo"] == "sa":
                st["sa_steps"] += res["steps_done"]
            elif j["algo"] == "tabu":
                st["tabu_steps"] += res["steps_done"]
            elif j["algo"] == "ils":
                st["ils_iters"] += res["steps_done"]

            method_tag = f"{j['algo']}/{j['regime']}/{j['seed_kind']}"
            for item in res["harvested"]:
                edges = item["edges"]
                if not edges:
                    continue
                ok, m, why = vmod.check(n, 3, edges)
                if not ok:
                    raise RuntimeError(f"BUG: C engine returned non-avoiding family for n={n}: {why}")
                ve, vsh, vd = vmod.zhang_stats(n, edges)
                V = 2 * ve - vsh - vd
                if (V, ve, vsh, vd) != (item["V"], item["E"], item["shadow"], item["D"]):
                    raise RuntimeError(f"BUG: stats mismatch C={item} vs verify={(V, ve, vsh, vd)}")

                # URGENT V > 0 PROTOCOL!
                if V > 0:
                    wpath = ROOT / "witnesses" / f"t3_n{n}_agent_{ve}.json"
                    v_ok, v_out, v_err = save_witness_and_verify(wpath, n, edges, f"hunt_climb {method_tag}")
                    if not v_ok:
                        if wpath.exists():
                            wpath.unlink()
                        raise RuntimeError(f"URGENT V>0 failed verify.py! out={v_out} err={v_err}")
                    print(f"\n!!! URGENT V > 0 VERIFIED: {wpath} !!!\n{v_out}\n", flush=True)
                    urgent_found = {
                        "path": str(wpath), "n": n, "V": V, "E": ve, "shadow": vsh, "D": vd,
                        "method": method_tag, "verify_out": v_out,
                    }
                    # Cancel remaining jobs immediately
                    for f2 in fut_to_job:
                        f2.cancel()
                    break

                # Track best non-empty
                rec = {
                    "n": n, "V": V, "E": ve, "shadow": vsh, "D": vd,
                    "edges": edges, "method": method_tag,
                }
                cur = best_nonempty[n]
                if cur is None or (V, ve) > (cur["V"], cur["E"]):
                    best_nonempty[n] = rec

                # Track all distinct V = 0 non-empty families up to isomorphism
                if V == 0:
                    v0_pools[n].add(n, edges, {"V": V, "E": ve, "shadow": vsh, "D": vd, "method": method_tag})

                # Track best non-pure-K5-packing family
                if not is_pure_k5_packing(n, edges):
                    cur_nk = best_non_k5[n]
                    if cur_nk is None or (V, ve) > (cur_nk["V"], cur_nk["E"]):
                        best_non_k5[n] = rec

                # Track best full-support family
                supp = len({v for e in edges for v in e})
                if supp == n:
                    cur_fs = best_full_supp[n]
                    if cur_fs is None or (V, ve) > (cur_fs["V"], cur_fs["E"]):
                        best_full_supp[n] = rec

            if urgent_found:
                break
            if done_cnt % 40 == 0 or done_cnt == len(jobs):
                elapsed_all = time.time() - t_start_all
                print(f"  Progress: {done_cnt}/{len(jobs)} jobs ({elapsed_all:.1f}s wall)", flush=True)

    wall_sec = time.time() - t_start_all
    if urgent_found:
        summary_path = RESULTS_DIR / f"{phase_name}_URGENT.json"
        with open(summary_path, "w", encoding="utf-8") as f:
            json.dump(urgent_found, f, indent=2)
        return 99

    # Save all representative best-V, best non-K5, best full-support, and ALL distinct V=0 families
    saved_manifest = {
        "phase": phase_name,
        "wall_sec": round(wall_sec, 2),
        "total_jobs": len(jobs),
        "per_n": {},
    }

    for n in ns:
        n_dir = RESULTS_DIR / f"n{n}"
        n_dir.mkdir(parents=True, exist_ok=True)
        entry = {
            "stats": stats_by_n[n],
            "v0_classes": [],
            "best_nonempty": None,
            "best_non_k5": None,
            "best_full_support": None,
        }

        # Save all distinct V=0 families
        v0_items = v0_pools[n].all_items()
        for idx_c, (_, fam, meta) in enumerate(v0_items, 1):
            fname = n_dir / f"n{n}_v0_class{idx_c:02d}_E{len(fam)}.json"
            ok, out, err = save_witness_and_verify(fname, n, fam, f"hunt_climb {meta['method']}")
            assert ok, f"Verification failed for {fname}: {out} {err}"
            entry["v0_classes"].append({
                "class_id": idx_c,
                "path": str(fname.relative_to(ROOT)),
                "V": meta["V"], "E": meta["E"], "shadow": meta["shadow"], "D": meta["D"],
                "method": meta["method"],
                "structure": describe_structure(n, fam),
                "is_pure_k5_packing": is_pure_k5_packing(n, fam),
            })

        # Save best non-empty
        if best_nonempty[n]:
            b = best_nonempty[n]
            fname = n_dir / f"n{n}_best_nonempty_V{b['V']}_E{b['E']}.json"
            ok, out, err = save_witness_and_verify(fname, n, b["edges"], f"hunt_climb {b['method']}")
            assert ok, f"Verification failed for {fname}: {out} {err}"
            entry["best_nonempty"] = {
                "path": str(fname.relative_to(ROOT)),
                "V": b["V"], "E": b["E"], "shadow": b["shadow"], "D": b["D"],
                "method": b["method"],
                "structure": describe_structure(n, b["edges"]),
            }

        # Save best non-K5-packing
        if best_non_k5[n]:
            b = best_non_k5[n]
            fname = n_dir / f"n{n}_best_nonk5_V{b['V']}_E{b['E']}.json"
            ok, out, err = save_witness_and_verify(fname, n, b["edges"], f"hunt_climb {b['method']}")
            assert ok, f"Verification failed for {fname}: {out} {err}"
            entry["best_non_k5"] = {
                "path": str(fname.relative_to(ROOT)),
                "V": b["V"], "E": b["E"], "shadow": b["shadow"], "D": b["D"],
                "method": b["method"],
                "structure": describe_structure(n, b["edges"]),
            }

        # Save best full-support
        if best_full_supp[n]:
            b = best_full_supp[n]
            fname = n_dir / f"n{n}_best_fullsupp_V{b['V']}_E{b['E']}.json"
            ok, out, err = save_witness_and_verify(fname, n, b["edges"], f"hunt_climb {b['method']}")
            assert ok, f"Verification failed for {fname}: {out} {err}"
            entry["best_full_support"] = {
                "path": str(fname.relative_to(ROOT)),
                "V": b["V"], "E": b["E"], "shadow": b["shadow"], "D": b["D"],
                "method": b["method"],
                "structure": describe_structure(n, b["edges"]),
            }

        saved_manifest["per_n"][str(n)] = entry

    manifest_path = RESULTS_DIR / f"{phase_name}_manifest.json"
    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(saved_manifest, f, indent=2)

    print(f"\n=== Campaign '{phase_name}' COMPLETE in {wall_sec:.1f}s wall ===", flush=True)
    for n in ns:
        e = saved_manifest["per_n"][str(n)]
        bn = e["best_nonempty"]
        nk = e["best_non_k5"]
        fs = e["best_full_support"]
        print(
            f"  n={n:2d}: best_V={bn['V'] if bn else None} (E={bn['E'] if bn else None}), "
            f"V=0 classes={len(e['v0_classes'])}, "
            f"best_nonK5_V={nk['V'] if nk else None} (E={nk['E'] if nk else None}), "
            f"best_fullsupp_V={fs['V'] if fs else None} (E={fs['E'] if fs else None})"
        )
    print(f"Manifest saved to {manifest_path}", flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--ns", default="8,9,10,11,12,13,14")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--scale", type=float, default=1.0)
    ap.add_argument("--phase", default="phase1_main")
    args = ap.parse_args()

    if args.selftest:
        run_selftest()
        return 0

    if args.workers > 2:
        raise ValueError("Max 2 workers allowed for @climb")
    ns = [int(x) for x in args.ns.split(",") if x.strip()]
    return run_campaign(ns, args.workers, args.scale, args.phase)


if __name__ == "__main__":
    sys.exit(main())
