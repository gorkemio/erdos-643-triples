"""Python driver and orchestration layer for the Erdos #643 C search engine.

Wraps search/anneal/libengine.so via ctypes, builds diverse initial seeds
(random, perturbed star+matching, punctured PG(2,4) / AG(2,5), and external
seed JSONs from teammate directories), runs multi-method searches across
n = 10..19 with at most 2 parallel worker processes, checkpoints all results,
and verifies every candidate through tools/verify.py.
"""

import argparse
import ctypes
import glob
import json
import math
import os
import random
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations

WORKSPACE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
LIB_PATH = os.path.join(os.path.dirname(__file__), "libengine.so")
CAND_DIR = os.path.join(os.path.dirname(__file__), "candidates")
RES_DIR = os.path.join(os.path.dirname(__file__), "results")
LOG_DIR = os.path.join(os.path.dirname(__file__), "logs")

YE = {n: math.comb(n - 1, 2) + (n - 1) // 3 for n in range(6, 22)}
STAR_DEG = {n: math.comb(n - 1, 2) for n in range(6, 22)}
TODAY = "2026-11-24"


class SearchResult(ctypes.Structure):
    _fields_ = [
        ("best_V", ctypes.c_int),
        ("best_m", ctypes.c_int),
        ("steps", ctypes.c_int64),
        ("elapsed_s", ctypes.c_double),
        ("breakouts", ctypes.c_int),
        ("verified_ok", ctypes.c_int),
    ]


def load_lib():
    lib = ctypes.CDLL(LIB_PATH)

    lib.run_tabu_breakout.argtypes = [
        ctypes.c_int,                    # n
        ctypes.c_int,                    # target_m
        ctypes.c_int,                    # max_deg_cap
        ctypes.c_int,                    # quad_mode
        ctypes.POINTER(ctypes.c_int),    # init_edges
        ctypes.c_int,                    # init_len
        ctypes.c_int64,                  # max_steps
        ctypes.c_double,                 # time_limit_s
        ctypes.c_int,                    # tenure_min
        ctypes.c_int,                    # tenure_max
        ctypes.c_int,                    # stag_breakout
        ctypes.c_int,                    # stag_2swap
        ctypes.c_int,                    # cand_r_limit
        ctypes.c_int,                    # cand_a_limit
        ctypes.c_uint64,                 # seed
        ctypes.POINTER(ctypes.c_int),    # out_best_edges
        ctypes.POINTER(SearchResult),    # out_res
    ]
    lib.run_tabu_breakout.restype = None

    lib.run_fixed_sa.argtypes = [
        ctypes.c_int,                    # n
        ctypes.c_int,                    # target_m
        ctypes.c_int,                    # max_deg_cap
        ctypes.c_int,                    # quad_mode
        ctypes.POINTER(ctypes.c_int),    # init_edges
        ctypes.c_int,                    # init_len
        ctypes.c_int64,                  # max_steps
        ctypes.c_double,                 # time_limit_s
        ctypes.c_double,                 # t_start
        ctypes.c_double,                 # t_end
        ctypes.c_double,                 # reheat_interval_frac
        ctypes.c_double,                 # focus_prob
        ctypes.c_uint64,                 # seed
        ctypes.POINTER(ctypes.c_int),    # out_best_edges
        ctypes.POINTER(SearchResult),    # out_res
    ]
    lib.run_fixed_sa.restype = None

    lib.run_ruin_recreate.argtypes = [
        ctypes.c_int,                    # n
        ctypes.c_int,                    # target_m
        ctypes.c_int,                    # max_deg_cap
        ctypes.POINTER(ctypes.c_int),    # init_edges
        ctypes.c_int,                    # init_len
        ctypes.c_int,                    # max_iters
        ctypes.c_int,                    # plateau_steps
        ctypes.c_double,                 # time_limit_s
        ctypes.c_uint64,                 # seed
        ctypes.POINTER(ctypes.c_int),    # out_best_edges
        ctypes.POINTER(SearchResult),    # out_res
    ]
    lib.run_ruin_recreate.restype = None

    lib.run_var_sa.argtypes = [
        ctypes.c_int,                    # n
        ctypes.c_int,                    # target_m
        ctypes.c_int,                    # max_deg_cap
        ctypes.POINTER(ctypes.c_int),    # init_edges
        ctypes.c_int,                    # init_len
        ctypes.c_int64,                  # max_steps
        ctypes.c_double,                 # time_limit_s
        ctypes.c_double,                 # t_start
        ctypes.c_double,                 # t_end
        ctypes.c_double,                 # lambda_low
        ctypes.c_double,                 # lambda_high
        ctypes.c_uint64,                 # seed
        ctypes.POINTER(ctypes.c_int),    # out_best_edges
        ctypes.POINTER(SearchResult),    # out_res
    ]
    lib.run_var_sa.restype = None

    return lib


def build_triple_tables(n):
    triples = list(combinations(range(n), 3))
    t2i = {t: i for i, t in enumerate(triples)}
    return triples, t2i


def edges_to_ids(n, edges):
    _, t2i = build_triple_tables(n)
    ids = []
    for e in edges:
        t = tuple(sorted(int(x) for x in e))
        if len(t) == 3 and t in t2i:
            ids.append(t2i[t])
    return ids


def ids_to_edges(n, ids):
    triples, _ = build_triple_tables(n)
    return [list(triples[i]) for i in sorted(set(ids))]


def degree_sequence(n, edges):
    deg = [0] * n
    for a, b, c in edges:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
    return sorted(deg, reverse=True)


def verify_witness_file(path):
    py_exe = os.path.join(WORKSPACE, "py")
    verify_py = os.path.join(WORKSPACE, "tools", "verify.py")
    proc = subprocess.run(
        [py_exe, verify_py, "--stats", path],
        capture_output=True,
        text=True,
        check=False,
    )
    out = proc.stdout.strip()
    ok = proc.returncode == 0 and out.startswith("[ OK ]")
    return ok, out


def save_and_verify_candidate(n, edges, tag, method_desc):
    os.makedirs(CAND_DIR, exist_ok=True)
    m = len(edges)
    fname = f"t3_n{n}_{tag}_{m}.json"
    path = os.path.join(CAND_DIR, fname)
    payload = {
        "n": n,
        "t": 3,
        "edges": sorted([sorted(e) for e in edges]),
        "found_by": "agent",
        "method": method_desc,
        "date": TODAY,
    }
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f)
    ok, out = verify_witness_file(path)
    if not ok:
        os.remove(path)
        return False, None, out
    return True, path, out


# ---------------------------------------------------------------------------
# Seed generators
# ---------------------------------------------------------------------------

def seed_star_gentle(n, rng, drop_k=2):
    """Start from star+matching and drop only drop_k star edges (V=0, max_deg = star_d - drop_k)."""
    _, t2i = build_triple_tables(n)
    star = [(0, i, j) for i in range(1, n) for j in range(i + 1, n)]
    k = (n - 1) // 3
    matching = [(1 + 3 * i, 2 + 3 * i, 3 + 3 * i) for i in range(k)]
    rng.shuffle(star)
    keep = star[drop_k:] + matching
    return [t2i[tuple(sorted(e))] for e in keep]


def seed_star_perturbed(n, rng, drop_frac=0.35, n_blocks=1):
    """Start from star+matching, drop fraction of star edges, add disjoint 5-block(s)."""
    _, t2i = build_triple_tables(n)
    star = [(0, i, j) for i in range(1, n) for j in range(i + 1, n)]
    rng.shuffle(star)
    keep_star = star[int(len(star) * drop_frac):]
    # Add random 5-blocks on [1..n-1]
    edges = set(keep_star)
    verts = list(range(1, n))
    for _ in range(n_blocks):
        if len(verts) >= 5:
            blk = sorted(rng.sample(verts, 5))
            for t in combinations(blk, 3):
                edges.add(t)
    return [t2i[t] for t in edges]


def load_plane_edges(filename):
    path = os.path.join(WORKSPACE, "witnesses", filename)
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    return data["n"], [tuple(sorted(e)) for e in data["edges"]]


def seed_punctured_plane(n, rng, plane="pg24", trials=80):
    """Induce a dense n-vertex subgraph from PG(2,4) or AG(2,5) by vertex deletion."""
    if plane == "pg24":
        pn, pedges = load_plane_edges("t3_n21_construction_210.json")
    else:
        pn, pedges = load_plane_edges("t3_n25_construction_300.json")
    if n >= pn:
        return []

    best_sub = []
    # Try both random subsets and greedy minimum-degree vertex deletions
    for t in range(trials):
        if t == 0:
            # Greedy delete vertices minimizing lost edges
            alive = set(range(pn))
            cur = list(pedges)
            while len(alive) > n:
                deg = {v: 0 for v in alive}
                for a, b, c in cur:
                    deg[a] += 1
                    deg[b] += 1
                    deg[c] += 1
                min_d = min(deg.values())
                cands = [v for v, d in deg.items() if d == min_d]
                drop = rng.choice(cands)
                alive.remove(drop)
                cur = [e for e in cur if drop not in e]
            keep = sorted(alive)
            sub = cur
        else:
            keep = sorted(rng.sample(range(pn), n))
            kset = set(keep)
            sub = [e for e in pedges if e[0] in kset and e[1] in kset and e[2] in kset]
        if len(sub) > len(best_sub):
            mapping = {v: i for i, v in enumerate(keep)}
            best_sub = [tuple(sorted((mapping[a], mapping[b], mapping[c]))) for a, b, c in sub]

    _, t2i = build_triple_tables(n)
    return [t2i[e] for e in best_sub]


def seed_two_star(n, rng):
    """Two partial stars on vertices 0 and 1 plus random blocks."""
    _, t2i = build_triple_tables(n)
    edges = []
    # Include all {0, 1, x}
    for x in range(2, n):
        edges.append((0, 1, x))
    # Split remaining pairs between vertex 0 and vertex 1
    rest = list(combinations(range(2, n), 2))
    rng.shuffle(rest)
    half = len(rest) // 2
    for a, b in rest[:half]:
        edges.append((0, a, b))
    for a, b in rest[half:]:
        edges.append((1, a, b))
    return [t2i[tuple(sorted(e))] for e in edges]


def discover_external_seeds(n):
    """Discover seed JSON files shared by @designs, @symmetric, or @extend."""
    patterns = [
        os.path.join(WORKSPACE, "search", "designs", "seeds", "*.json"),
        os.path.join(WORKSPACE, "search", "designs", "candidates", "*.json"),
        os.path.join(WORKSPACE, "search", "symmetric", "seeds", "*.json"),
        os.path.join(WORKSPACE, "search", "symmetric", "candidates", "*.json"),
        os.path.join(WORKSPACE, "search", "extend", "seeds", "*.json"),
        os.path.join(WORKSPACE, "search", "extend", "candidates", "*.json"),
    ]
    found = []
    for pat in patterns:
        for path in sorted(glob.glob(pat)):
            try:
                with open(path, encoding="utf-8") as f:
                    d = json.load(f)
                if d.get("n") == n and d.get("t", 3) == 3 and isinstance(d.get("edges"), list):
                    found.append((os.path.relpath(path, WORKSPACE), edges_to_ids(n, d["edges"])))
            except Exception:
                continue
    return found


def make_seed(n, seed_kind, rng, ext_edges=None):
    if seed_kind == "empty":
        return []
    elif seed_kind == "star_gentle":
        return seed_star_gentle(n, rng, drop_k=rng.choice([1, 2, 3]))
    elif seed_kind == "star_perturbed":
        return seed_star_perturbed(n, rng, drop_frac=rng.uniform(0.25, 0.55), n_blocks=rng.choice([1, 2]))
    elif seed_kind == "pg24_del":
        return seed_punctured_plane(n, rng, plane="pg24", trials=60)
    elif seed_kind == "ag25_del":
        return seed_punctured_plane(n, rng, plane="ag25", trials=60)
    elif seed_kind == "two_star":
        return seed_two_star(n, rng)
    elif seed_kind == "external" and ext_edges is not None:
        return list(ext_edges)
    return []


# ---------------------------------------------------------------------------
# Single-job wrapper (picklable for ProcessPoolExecutor)
# ---------------------------------------------------------------------------

def run_job(cfg):
    lib = load_lib()
    n = cfg["n"]
    algo = cfg["algo"]
    target_m = cfg["target_m"]
    max_deg_cap = cfg["max_deg_cap"]
    time_limit_s = cfg["time_limit_s"]
    seed_int = cfg["seed"]
    init_ids = cfg.get("init_ids", [])

    init_arr = (ctypes.c_int * max(1, len(init_ids)))()
    for i, e in enumerate(init_ids):
        init_arr[i] = e
    out_arr = (ctypes.c_int * 1200)()
    res = SearchResult()

    if algo == "tabu_breakout":
        lib.run_tabu_breakout(
            n,
            target_m,
            max_deg_cap,
            cfg.get("quad_mode", 0),
            init_arr,
            len(init_ids),
            cfg.get("max_steps", 20000000),
            time_limit_s,
            cfg.get("tenure_min", 7),
            cfg.get("tenure_max", 22),
            cfg.get("stag_breakout", 40),
            cfg.get("stag_2swap", 350),
            cfg.get("cand_r_limit", 24),
            cfg.get("cand_a_limit", 250),
            seed_int,
            out_arr,
            ctypes.byref(res),
        )
    elif algo == "fixed_sa":
        lib.run_fixed_sa(
            n,
            target_m,
            max_deg_cap,
            cfg.get("quad_mode", 0),
            init_arr,
            len(init_ids),
            cfg.get("max_steps", 200000000),
            time_limit_s,
            cfg.get("t_start", 1.8),
            cfg.get("t_end", 0.04),
            cfg.get("reheat_interval_frac", 0.08),
            cfg.get("focus_prob", 0.78),
            seed_int,
            out_arr,
            ctypes.byref(res),
        )
    elif algo == "ruin_recreate":
        lib.run_ruin_recreate(
            n,
            target_m,
            max_deg_cap,
            init_arr,
            len(init_ids),
            cfg.get("max_iters", 200000),
            cfg.get("plateau_steps", 45),
            time_limit_s,
            seed_int,
            out_arr,
            ctypes.byref(res),
        )
    elif algo == "var_sa":
        lib.run_var_sa(
            n,
            target_m,
            max_deg_cap,
            init_arr,
            len(init_ids),
            cfg.get("max_steps", 200000000),
            time_limit_s,
            cfg.get("t_start", 1.5),
            cfg.get("t_end", 0.05),
            cfg.get("lambda_low", 1.08),
            cfg.get("lambda_high", 2.2),
            seed_int,
            out_arr,
            ctypes.byref(res),
        )
    else:
        raise ValueError(f"Unknown algo: {algo}")

    best_ids = [out_arr[i] for i in range(res.best_m)]
    edges = ids_to_edges(n, best_ids)
    degs = degree_sequence(n, edges) if edges else []
    max_d = degs[0] if degs else 0
    is_non_star = max_d < STAR_DEG[n]

    record = {
        "job_id": cfg.get("job_id", ""),
        "n": n,
        "algo": algo,
        "seed_kind": cfg.get("seed_kind", ""),
        "target_m": target_m,
        "max_deg_cap": max_deg_cap,
        "best_V": res.best_V,
        "best_m": res.best_m,
        "steps": res.steps,
        "elapsed_s": round(res.elapsed_s, 3),
        "breakouts_or_cycles": res.breakouts,
        "verified_ok": bool(res.verified_ok),
        "max_deg": max_d,
        "deg_seq": degs,
        "is_non_star": is_non_star,
        "edges": edges if res.verified_ok else [],
    }

    # Auto-save and verify if avoiding and interesting:
    # 1. Beats YE(n)
    # 2. Equals YE(n) and is non-star
    # 3. High non-star lower bound (within 4 of YE(n))
    saved_path = None
    verify_out = ""
    if res.verified_ok:
        ye = YE[n]
        if res.best_m > ye or (res.best_m == ye and is_non_star) or (is_non_star and res.best_m >= ye - 4):
            tag = f"{algo}_{cfg.get('seed_kind', 's')}_{seed_int % 10000}"
            if res.best_m > ye:
                tag = f"BEATS_{tag}"
            elif res.best_m == ye and is_non_star:
                tag = f"NONSTAR_YE_{tag}"
            ok, sp, vout = save_and_verify_candidate(
                n,
                edges,
                tag,
                f"{algo} ({cfg.get('seed_kind', '')}, max_deg={max_d})",
            )
            if ok:
                saved_path = os.path.relpath(sp, WORKSPACE)
                verify_out = vout
            else:
                record["verify_error"] = vout
    record["saved_path"] = saved_path
    record["verify_out"] = verify_out
    return record


# ---------------------------------------------------------------------------
# Self-test & benchmark
# ---------------------------------------------------------------------------

def run_selftest():
    print("=== Running C engine self-test on n=6,7,8,9 and benchmark on n=10,19 ===")
    tests = [
        {"n": 6, "algo": "tabu_breakout", "target_m": 11, "max_deg_cap": 10, "time_limit_s": 2.0, "seed": 101},
        {"n": 7, "algo": "fixed_sa", "target_m": 17, "max_deg_cap": 15, "time_limit_s": 2.0, "seed": 102},
        {"n": 8, "algo": "ruin_recreate", "target_m": 23, "max_deg_cap": 21, "time_limit_s": 2.0, "seed": 103},
        {"n": 9, "algo": "var_sa", "target_m": 30, "max_deg_cap": 28, "time_limit_s": 3.0, "seed": 104},
        {"n": 10, "algo": "tabu_breakout", "target_m": 39, "max_deg_cap": 35, "time_limit_s": 2.0, "seed": 105},
        {"n": 10, "algo": "fixed_sa", "target_m": 40, "max_deg_cap": 35, "time_limit_s": 2.0, "seed": 106},
        {"n": 19, "algo": "fixed_sa", "target_m": 160, "max_deg_cap": 152, "time_limit_s": 2.0, "seed": 107},
        {"n": 19, "algo": "ruin_recreate", "target_m": 160, "max_deg_cap": 152, "time_limit_s": 2.0, "seed": 108},
    ]
    for t in tests:
        rec = run_job(t)
        rate = rec["steps"] / max(rec["elapsed_s"], 1e-6)
        print(
            f"n={rec['n']:2d} {rec['algo']:14s} target={rec['target_m']:3d} "
            f"best_m={rec['best_m']:3d} best_V={rec['best_V']:3d} ok={rec['verified_ok']} "
            f"max_deg={rec['max_deg']:3d} steps={rec['steps']:8d} ({rate:,.0f}/s) "
            f"t={rec['elapsed_s']:.2f}s"
        )
        if rec["verified_ok"] and rec["n"] in (6, 7, 8, 9):
            ok, sp, vout = save_and_verify_candidate(rec["n"], rec["edges"], f"selftest_{rec['algo']}", "selftest")
            assert ok, f"verify.py failed on selftest: {vout}"
            os.remove(sp)
            print(f"   -> verify.py OK: {vout.splitlines()[0]}")
    print("=== Self-test finished ===")


def run_batch(ns, phase_name, time_per_job, workers=2, seed_base=1000, modes="all"):
    os.makedirs(RES_DIR, exist_ok=True)
    os.makedirs(LOG_DIR, exist_ok=True)

    jobs = []
    jid = 0
    for n in ns:
        ye = YE[n]
        star_d = STAR_DEG[n]
        ext_seeds = discover_external_seeds(n)

        if modes in ("all", "fixed_beat"):
            # Method 1A: Tabu + Breakout targeting m = YE(n) + 1 (Lemma 6 cap: star_d - 1)
            for si, skind in enumerate(["empty", "pg24_del" if n >= 13 else "star_perturbed", "two_star"]):
                rng = random.Random(seed_base + n * 100 + jid)
                init_ids = make_seed(n, skind, rng)
                jobs.append({
                    "job_id": f"{phase_name}_n{n}_tabu_beat_{skind}_{si}",
                    "n": n,
                    "algo": "tabu_breakout",
                    "seed_kind": skind,
                    "target_m": ye + 1,
                    "max_deg_cap": star_d - 1,
                    "quad_mode": 0 if si != 2 else 1,
                    "init_ids": init_ids,
                    "time_limit_s": time_per_job,
                    "tenure_min": max(6, n // 2),
                    "tenure_max": max(15, n + 4),
                    "stag_breakout": 35 if n <= 14 else 55,
                    "stag_2swap": 300 if n <= 14 else 450,
                    "cand_r_limit": 24 if n <= 14 else 16,
                    "cand_a_limit": 220 if n <= 14 else 180,
                    "seed": seed_base + n * 1000 + jid,
                })
                jid += 1

            # Method 1B: Fixed-size Focused SA targeting m = YE(n) + 1
            for si, skind in enumerate(["empty", "pg24_del" if n >= 14 else "star_perturbed"]):
                rng = random.Random(seed_base + n * 100 + jid)
                init_ids = make_seed(n, skind, rng)
                jobs.append({
                    "job_id": f"{phase_name}_n{n}_fsa_beat_{skind}_{si}",
                    "n": n,
                    "algo": "fixed_sa",
                    "seed_kind": skind,
                    "target_m": ye + 1,
                    "max_deg_cap": star_d - 1,
                    "quad_mode": 0,
                    "init_ids": init_ids,
                    "time_limit_s": time_per_job,
                    "t_start": 1.6,
                    "t_end": 0.035,
                    "reheat_interval_frac": 0.06,
                    "focus_prob": 0.80,
                    "seed": seed_base + n * 1000 + jid,
                })
                jid += 1

        if modes in ("all", "nonstar_ye"):
            # Method 1A targeting non-isomorphic YE(n) with max_deg <= star_d - 1
            for si, skind in enumerate(["star_gentle", "star_perturbed", "pg24_del" if n >= 13 else "two_star"]):
                rng = random.Random(seed_base + n * 100 + jid)
                init_ids = make_seed(n, skind, rng)
                jobs.append({
                    "job_id": f"{phase_name}_n{n}_tabu_nonstar_{skind}_{si}",
                    "n": n,
                    "algo": "tabu_breakout",
                    "seed_kind": skind,
                    "target_m": ye,
                    "max_deg_cap": star_d - 1,
                    "quad_mode": 0,
                    "init_ids": init_ids,
                    "time_limit_s": time_per_job,
                    "tenure_min": max(6, n // 2),
                    "tenure_max": max(15, n + 4),
                    "stag_breakout": 35,
                    "stag_2swap": 280,
                    "cand_r_limit": 24 if n <= 14 else 16,
                    "cand_a_limit": 220 if n <= 14 else 180,
                    "seed": seed_base + n * 1000 + jid,
                })
                jid += 1

        if modes in ("all", "regular"):
            # Near-regular degree-capped regime (escapes star basin completely)
            reg_cap = int(math.ceil(3.0 * (ye + 1) / n)) + 6
            for algo, skind in [
                ("tabu_breakout", "pg24_del" if n >= 13 else "empty"),
                ("ruin_recreate", "pg24_del" if n >= 13 else "empty"),
                ("fixed_sa", "ag25_del" if n >= 14 else "empty"),
            ]:
                rng = random.Random(seed_base + n * 100 + jid)
                init_ids = make_seed(n, skind, rng)
                jobs.append({
                    "job_id": f"{phase_name}_n{n}_reg_{algo}_{skind}",
                    "n": n,
                    "algo": algo,
                    "seed_kind": f"reg:{skind}",
                    "target_m": ye + 1,
                    "max_deg_cap": reg_cap,
                    "quad_mode": 0,
                    "init_ids": init_ids,
                    "time_limit_s": time_per_job,
                    "seed": seed_base + n * 1000 + jid,
                })
                jid += 1

        if modes in ("all", "variable"):
            # Method 2A: Strictly-Avoiding Ruin-and-Recreate / ILS (non-star capped)
            for si, skind in enumerate(["empty", "pg24_del" if n >= 13 else "star_perturbed"]):
                rng = random.Random(seed_base + n * 100 + jid)
                init_ids = make_seed(n, skind, rng)
                jobs.append({
                    "job_id": f"{phase_name}_n{n}_ils_nonstar_{skind}_{si}",
                    "n": n,
                    "algo": "ruin_recreate",
                    "seed_kind": skind,
                    "target_m": ye + 1,
                    "max_deg_cap": star_d - 1,
                    "init_ids": init_ids,
                    "time_limit_s": time_per_job,
                    "max_iters": 500000,
                    "plateau_steps": 45 if n <= 14 else 30,
                    "seed": seed_base + n * 1000 + jid,
                })
                jid += 1

            # Method 2B: Variable-size Soft-Penalty SA (strategic oscillation, non-star capped)
            rng = random.Random(seed_base + n * 100 + jid)
            skind = "pg24_del" if n >= 14 else "star_perturbed"
            init_ids = make_seed(n, skind, rng)
            jobs.append({
                "job_id": f"{phase_name}_n{n}_varsa_{skind}",
                "n": n,
                "algo": "var_sa",
                "seed_kind": skind,
                "target_m": ye + 1,
                "max_deg_cap": star_d - 1,
                "init_ids": init_ids,
                "time_limit_s": time_per_job,
                "t_start": 1.4,
                "t_end": 0.04,
                "lambda_low": 1.06,
                "lambda_high": 2.1,
                "seed": seed_base + n * 1000 + jid,
            })
            jid += 1

        # External seeds from teammates (if any exist for this n)
        if modes in ("all", "external") and ext_seeds:
            for ext_name, ext_ids in ext_seeds[:3]:
                for algo in ("tabu_breakout", "ruin_recreate"):
                    jobs.append({
                        "job_id": f"{phase_name}_n{n}_{algo}_ext_{os.path.basename(ext_name)}",
                        "n": n,
                        "algo": algo,
                        "seed_kind": f"ext:{os.path.basename(ext_name)}",
                        "target_m": ye + 1,
                        "max_deg_cap": star_d - 1,
                        "init_ids": ext_ids,
                        "time_limit_s": time_per_job,
                        "seed": seed_base + n * 1000 + jid,
                    })
                    jid += 1

    print(f"[{phase_name}] Launching {len(jobs)} jobs across n={ns} (workers={workers}, t={time_per_job}s/job)")
    results = []
    out_file = os.path.join(RES_DIR, f"{phase_name}.json")
    t_start_all = time.time()

    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run_job, j) for j in jobs]
        for fut in as_completed(futs):
            rec = fut.result()
            # Drop bulky edges from summary JSON unless verified and saved
            summary = {k: v for k, v in rec.items() if k != "edges"}
            results.append(summary)
            flag = ""
            ye = YE[rec["n"]]
            if rec["verified_ok"] and rec["best_m"] > ye:
                flag = " *** BEATS YE(n)!!! ***"
            elif rec["verified_ok"] and rec["best_m"] == ye and rec["is_non_star"]:
                flag = " ** NON-STAR YE(n)! **"
            print(
                f"  [n={rec['n']:2d}] {rec['algo']:13s} ({rec['seed_kind']:14s}) "
                f"tgt={rec['target_m']:3d} m={rec['best_m']:3d} V={rec['best_V']:2d} "
                f"ok={int(rec['verified_ok'])} maxd={rec['max_deg']:3d}/{STAR_DEG[rec['n']]} "
                f"steps={rec['steps']:9d} t={rec['elapsed_s']:5.1f}s{flag}",
                flush=True,
            )
            if rec.get("saved_path"):
                print(f"       SAVED & VERIFIED: {rec['saved_path']} | {rec['verify_out'].splitlines()[0]}", flush=True)
            # Checkpoint incrementally
            with open(out_file, "w", encoding="utf-8") as f:
                json.dump(results, f, indent=2)

    print(f"[{phase_name}] Done in {time.time() - t_start_all:.1f}s. Saved {len(results)} records to {out_file}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--ns", type=str, default="10,11,12,13,14,15,16,17,18,19")
    ap.add_argument("--phase", type=str, default="phase1")
    ap.add_argument("--time", type=float, default=12.0)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--seed-base", type=int, default=1000)
    ap.add_argument("--modes", type=str, default="all", choices=["all", "fixed_beat", "nonstar_ye", "regular", "variable", "external"])
    args = ap.parse_args()

    if args.selftest:
        run_selftest()
        return

    ns = [int(x) for x in args.ns.split(",") if x.strip()]
    workers = min(2, max(1, args.workers))
    run_batch(ns, args.phase, args.time, workers=workers, seed_base=args.seed_base, modes=args.modes)


if __name__ == "__main__":
    main()
