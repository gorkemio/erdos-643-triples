"""Generate all verified representative JSON files in search/hunt_exact/results/
and write search/hunt_exact/summary.json.
"""
from __future__ import annotations

from itertools import combinations
import json
import os
import subprocess
import sys

from search.hunt_exact.exact_ilp import (
    canonical_form,
    compute_stats,
    describe_structure,
    is_avoiding,
    save_family_json,
)

RESULTS_DIR = "search/hunt_exact/results"


def build_k5() -> list[tuple[int, int, int]]:
    return sorted(combinations(range(5), 3))


def build_t3k(k: int) -> list[tuple[int, int, int]]:
    """All triples with 2 vertices in A={0,1,2} and 1 vertex in B={3,...,2+k}."""
    a_verts = [0, 1, 2]
    b_verts = list(range(3, 3 + k))
    return sorted(
        (u, v, b) for u, v in combinations(a_verts, 2) for b in b_verts
    )


def build_2k5_share1() -> list[tuple[int, int, int]]:
    b1 = set(combinations([0, 1, 2, 3, 4], 3))
    b2 = set(combinations([0, 5, 6, 7, 8], 3))
    return sorted(b1 | b2)


def main() -> None:
    os.makedirs(RESULTS_DIR, exist_ok=True)
    # Remove any non-witness raw files from results/.
    raw_path = os.path.join(RESULTS_DIR, "enum_s8_raw.json")
    if os.path.exists(raw_path):
        os.remove(raw_path)

    k5 = build_k5()
    t32 = build_t3k(2)
    t33 = build_t3k(3)
    t34 = build_t3k(4)
    t35 = build_t3k(5)
    k3 = [(0, 1, 2)]
    two_edges_4 = [(0, 1, 2), (0, 1, 3)]
    k5_k3 = sorted(k5 + [(5, 6, 7)])
    two_k5_9 = build_2k5_share1()

    # Every isomorphism class of non-empty V = 0 families for n = 5..8,
    # plus best full-support / non-K_5-union / non-empty witnesses and n = 9 2*K_5.
    specs = [
        # n = 3 (0 V>=0 classes; best non-empty & full-support has V = -1)
        (
            "n3_best_nonempty_fullsupp_K3_e1.json",
            3,
            k3,
            "exact_ilp+bruteforce: unique non-empty family on n=3 (K_3, V=-1)",
        ),
        # n = 4 (0 V>=0 classes; best non-empty has V = -1, best full-support has V = -2)
        (
            "n4_best_nonempty_K3_iso1_e1.json",
            4,
            k3,
            "exact_ilp+bruteforce: max-V non-empty avoiding family on n=4 (K_3 + 1 iso, V=-1)",
        ),
        (
            "n4_best_fullsupp_2edges_e2.json",
            4,
            two_edges_4,
            "exact_ilp+bruteforce: max-V full-support avoiding family on n=4 (2 edges sharing a pair, V=-2)",
        ),
        # n = 5 (1 V=0 class; best non-K_5 non-empty & full-support have V = -1)
        (
            "n5_v0_c1_K5_e10.json",
            5,
            k5,
            "exact_ilp+bruteforce: unique non-empty V=0 class on n=5 (K_5, full support)",
        ),
        (
            "n5_best_nonK5_K3_iso2_e1.json",
            5,
            k3,
            "exact_ilp+bruteforce: max-V non-empty non-K_5 avoiding family on n=5 (K_3 + 2 iso, V=-1)",
        ),
        (
            "n5_best_fullsupp_nonK5_T32_e6.json",
            5,
            t32,
            "exact_ilp+bruteforce: max-V full-support non-K_5 avoiding family on n=5 (T_{3,2}, V=-1)",
        ),
        # n = 6 (2 V=0 classes: K_5 + 1 iso, T_{3,3})
        (
            "n6_v0_c1_K5_iso1_e10.json",
            6,
            k5,
            "exact_ilp+bruteforce: V=0 class 1/2 on n=6 (K_5 + 1 isolated vertex, max |E|=10)",
        ),
        (
            "n6_v0_c2_T33_e9.json",
            6,
            t33,
            "exact_ilp+bruteforce: V=0 class 2/2 on n=6 (T_{3,3} = K_{3,3}^{(2,1)}, unique full-support & non-K_5 V=0)",
        ),
        # n = 7 (3 V=0 classes: T_{3,4}, K_5 + 2 iso, T_{3,3} + 1 iso)
        (
            "n7_v0_c1_T34_e12.json",
            7,
            t34,
            "exact_ilp: V=0 class 1/3 on n=7 (T_{3,4} = K_{3,4}^{(2,1)}, unique full-support V=0, max |E|=12)",
        ),
        (
            "n7_v0_c2_K5_iso2_e10.json",
            7,
            k5,
            "exact_ilp: V=0 class 2/3 on n=7 (K_5 + 2 isolated vertices)",
        ),
        (
            "n7_v0_c3_T33_iso1_e9.json",
            7,
            t33,
            "exact_ilp: V=0 class 3/3 on n=7 (T_{3,3} + 1 isolated vertex)",
        ),
        # n = 8 (3 V=0 classes: T_{3,4} + 1 iso, K_5 + 3 iso, T_{3,3} + 2 iso;
        #        0 full-support V>=0 classes; best full-support has proved exact max V = -1)
        (
            "n8_v0_c1_T34_iso1_e12.json",
            8,
            t34,
            "exact_ilp: V=0 class 1/3 on n=8 (T_{3,4} + 1 isolated vertex, max |E|=12 with V>=0)",
        ),
        (
            "n8_v0_c2_K5_iso3_e10.json",
            8,
            k5,
            "exact_ilp: V=0 class 2/3 on n=8 (K_5 + 3 isolated vertices)",
        ),
        (
            "n8_v0_c3_T33_iso2_e9.json",
            8,
            t33,
            "exact_ilp: V=0 class 3/3 on n=8 (T_{3,3} + 2 isolated vertices)",
        ),
        (
            "n8_best_fullsupp_T35_e15.json",
            8,
            t35,
            "exact_ilp: connected full-support avoiding family on n=8 attaining proved exact max V=-1 (T_{3,5} = K_{3,5}^{(2,1)})",
        ),
        (
            "n8_best_fullsupp_K5_K3_e11.json",
            8,
            k5_k3,
            "exact_ilp: disconnected full-support avoiding family on n=8 attaining proved exact max V=-1 (K_5 disjoint union K_3)",
        ),
        # n = 9 (2*K_5 sharing 1 vertex, V = 0 equality witness)
        (
            "n9_v0_2K5_share1_e20.json",
            9,
            two_k5_9,
            "exact_ilp+verify: two K_5 blocks sharing 1 vertex on n=9 (|E|=20, |shadow|=20, |D|=20, V=0)",
        ),
    ]

    saved_paths = []
    v0_canons_by_n: dict[int, set] = {}

    for fname, n, edges, method in specs:
        assert is_avoiding(n, edges), f"Not avoiding: {fname}"
        e, sh, d, v = compute_stats(edges)
        assert v <= 0, f"Unexpected V > 0 on {fname}!"
        path = os.path.join(RESULTS_DIR, fname)
        save_family_json(path, n, edges, method=method, date="2026-11-24")
        saved_paths.append(path)
        if "_v0_" in fname:
            c = canonical_form(n, edges)
            s_set = v0_canons_by_n.setdefault(n, set())
            assert c not in s_set, f"Duplicate V=0 iso class on n={n}: {fname}"
            s_set.add(c)
        print(
            f"Saved {path}: n={n} E={e} sh={sh} D={d} V={v} "
            f"supp={describe_structure(n, edges)['support_size']}/{n}"
        )

    # Cross-verify EVERY saved file via ./py tools/verify.py --stats.
    print("\n--- Running ./py tools/verify.py --stats on all saved files ---")
    proc = subprocess.run(
        ["./py", "tools/verify.py", "--stats", *saved_paths],
        capture_output=True,
        text=True,
        check=False,
    )
    print(proc.stdout)
    if proc.stderr:
        print("STDERR:", proc.stderr)
    assert proc.returncode == 0, f"verify.py failed with rc={proc.returncode}"

    summary = {
        "date": "2026-11-24",
        "solver": "HiGHS 1.16.0 (exact 0-1 ILP, mip_rel_gap=0, mip_abs_gap=0, threads=2)",
        "audit_ilp_check": {
            "n3_to_n7": "solve_zhang(n, 1, 1) returned OPTIMAL obj=0 (empty family) for n=3..7 in 2.2s total",
            "ledger_certified": "Z(5)=Z(6)=Z(7)=Z(8)=0 certified by both Line A and Line B in ledger/LOGBOOK.md; g_3(7)=17, g_3(8)=23, g_3(9)=30 certified",
        },
        "full_support_v_ge_0_enumeration": {
            "3": {"complete": True, "classes": 0, "time_s": 0.004, "nodes": 0, "brute_checked": True},
            "4": {"complete": True, "classes": 0, "time_s": 0.001, "nodes": 0, "brute_checked": True},
            "5": {"complete": True, "classes": 1, "time_s": 0.06, "nodes": 5, "brute_checked": True, "atoms": ["K_5 (E=10,sh=10,D=10,V=0)"]},
            "6": {"complete": True, "classes": 1, "time_s": 0.18, "nodes": 117, "brute_checked": True, "atoms": ["T_{3,3} (E=9,sh=12,D=6,V=0)"]},
            "7": {"complete": True, "classes": 1, "time_s": 2.55, "nodes": 5285, "plain_time_s": 4.16, "plain_nodes": 10301, "atoms": ["T_{3,4} (E=12,sh=15,D=9,V=0)"]},
            "8": {"complete": True, "classes": 0, "time_s": 267.16, "nodes": 283386, "atoms": []},
        },
        "exact_table_n3_to_n8": {
            "3": {"max_E_V_ge_0_nonempty": None, "v0_nonempty_classes": 0, "complete": True, "max_V_nonempty": -1, "max_V_full_support": -1, "max_V_non_K5_union": -1},
            "4": {"max_E_V_ge_0_nonempty": None, "v0_nonempty_classes": 0, "complete": True, "max_V_nonempty": -1, "max_V_full_support": -2, "max_V_non_K5_union": -1},
            "5": {"max_E_V_ge_0_nonempty": 10, "v0_nonempty_classes": 1, "complete": True, "max_V_nonempty": 0, "max_V_full_support": 0, "max_V_non_K5_union": -1},
            "6": {"max_E_V_ge_0_nonempty": 10, "v0_nonempty_classes": 2, "complete": True, "max_V_nonempty": 0, "max_V_full_support": 0, "max_V_non_K5_union": 0},
            "7": {"max_E_V_ge_0_nonempty": 12, "v0_nonempty_classes": 3, "complete": True, "max_V_nonempty": 0, "max_V_full_support": 0, "max_V_non_K5_union": 0},
            "8": {"max_E_V_ge_0_nonempty": 12, "v0_nonempty_classes": 3, "complete": True, "max_V_nonempty": 0, "max_V_full_support": -1, "max_V_non_K5_union": 0, "plain_E_ge_13_infeasible_s": 66.11, "plain_E_ge_13_nodes": 74941},
        },
        "n9_checks": {
            "two_K5_share1": {"E": 20, "shadow": 20, "D": 20, "V": 0, "avoiding": True, "file": "search/hunt_exact/results/n9_v0_2K5_share1_e20.json"},
            "two_K5_neighborhood": {
                "add_1_edge": {"avoiding_count": 16, "total": 64, "best_V": -5},
                "del_1_edge": {"best_V": -2},
                "swap_1_for_1": {"avoiding_count": 368, "best_V": -4},
                "add_2_edges": {"avoiding_count": 72, "best_V": -8},
            },
            "ilp_E_ge_21_V_ge_0": {"status": "TIME_LIMIT", "time_limit_s": 240.0, "nodes": 85912, "incumbent_found": False},
        },
        "saved_files": saved_paths,
    }
    with open("search/hunt_exact/summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")
    print("Wrote search/hunt_exact/summary.json successfully.")


if __name__ == "__main__":
    main()
