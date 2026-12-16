"""Step 1: Evaluate V(H) = 2|E| - |shadow| - |D| on all existing workspace families.

Scans (read-only):
- witnesses/*.json
- structure/extremal_n*.json
- search/{anneal,designs,extend,symmetric}/**/*.json (witness-style files with 'n' and 'edges')
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

from core import (
    ROOT,
    RESULTS_DIR,
    WITNESS_DIR,
    check_avoiding,
    describe_k5_structure,
    eval_stats,
    handle_potential_counterexample,
    normalize_edges,
)


def extract_families_from_json(path: Path) -> List[Tuple[str, int, List[List[int]]]]:
    """Extract (label, n, edges) entries from a witness or extremal classification JSON."""
    try:
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
    except Exception:
        return []

    out: List[Tuple[str, int, List[List[int]]]] = []
    if not isinstance(data, dict):
        return out

    # Standard witness format
    if isinstance(data.get("n"), int) and isinstance(data.get("edges"), list):
        if data.get("t", 3) == 3:
            out.append((str(path.relative_to(ROOT)), data["n"], data["edges"]))
        return out

    # Extremal classification format (structure/extremal_n*.json)
    if isinstance(data.get("n"), int) and isinstance(data.get("classes"), list):
        n = data["n"]
        for i, cls in enumerate(data["classes"]):
            if isinstance(cls, dict) and isinstance(cls.get("edges"), list):
                out.append((f"{path.relative_to(ROOT)}#class{i}", n, cls["edges"]))
    return out


def main() -> int:
    records: List[Dict[str, Any]] = []

    # 1. witnesses/
    witness_files = sorted(WITNESS_DIR.glob("*.json"))
    # 2. structure/
    structure_files = sorted((ROOT / "structure").glob("extremal_n*.json"))
    # 3. search/ H1 read-only directories
    h1_dirs = ["anneal", "designs", "extend", "symmetric"]
    h1_files: List[Path] = []
    for d in h1_dirs:
        base = ROOT / "search" / d
        if base.exists():
            h1_files.extend(sorted(base.rglob("*.json")))

    all_sources = [
        ("witnesses", witness_files),
        ("structure", structure_files),
        ("search_h1", h1_files),
    ]

    for source_name, paths in all_sources:
        for p in paths:
            for label, n, edges in extract_families_from_json(p):
                if not edges:
                    continue
                # Quick sanity check that edges are 3-tuples
                if not isinstance(edges[0], list) or len(edges[0]) != 3:
                    continue
                ok, why = check_avoiding(n, edges)
                if not ok:
                    records.append(
                        {
                            "source": source_name,
                            "label": label,
                            "n": n,
                            "avoiding": False,
                            "reason": why,
                        }
                    )
                    continue
                e_cnt, s_cnt, d_cnt, v_val = eval_stats(n, edges)
                if v_val > 0:
                    handle_potential_counterexample(
                        n, edges, method=f"existing family {label}"
                    )
                rec = {
                    "source": source_name,
                    "label": label,
                    "n": n,
                    "avoiding": True,
                    "E": e_cnt,
                    "shadow": s_cnt,
                    "D": d_cnt,
                    "V": v_val,
                    "structure": describe_k5_structure(n, normalize_edges(edges)),
                }
                records.append(rec)

    # Print witnesses table
    print("=== WITNESSES TABLE ===")
    w_recs = [r for r in records if r["source"] == "witnesses" and r["avoiding"]]
    w_recs.sort(key=lambda r: (r["n"], -r["V"], -r["E"], r["label"]))
    print(f"{'File':45s} | {'n':>2s} | {'|E|':>4s} | {'|sh|':>4s} | {'|D|':>4s} | {'V':>4s}")
    print("-" * 78)
    for r in w_recs:
        print(
            f"{r['label']:45s} | {r['n']:2d} | {r['E']:4d} | {r['shadow']:4d} | {r['D']:4d} | {r['V']:4d}"
        )

    # Print structure table
    print("\n=== STRUCTURE/EXTREMAL TABLE ===")
    s_recs = [r for r in records if r["source"] == "structure" and r["avoiding"]]
    for r in s_recs:
        print(
            f"{r['label']:45s} | n={r['n']} |E|={r['E']} |sh|={r['shadow']} |D|={r['D']} V={r['V']}"
        )

    # Print H1 search summary: best V per n, plus any V >= -6
    h1_recs = [r for r in records if r["source"] == "search_h1" and r["avoiding"]]
    invalid_h1 = [r for r in records if r["source"] == "search_h1" and not r["avoiding"]]
    print(f"\n=== SEARCH H1 SUMMARY: {len(h1_recs)} valid avoiding families ({len(invalid_h1)} non-avoiding skipped) ===")
    by_n: Dict[int, List[Dict[str, Any]]] = defaultdict(list)
    for r in h1_recs:
        by_n[r["n"]].append(r)

    print(f"{'n':>2s} | {'cnt':>4s} | {'best V':>6s} | {'|E|':>4s} | {'|sh|':>4s} | {'|D|':>4s} | Best file")
    print("-" * 105)
    for n in sorted(by_n):
        lst = sorted(by_n[n], key=lambda r: (-r["V"], -r["E"], r["label"]))
        b = lst[0]
        print(
            f"{n:2d} | {len(lst):4d} | {b['V']:6d} | {b['E']:4d} | {b['shadow']:4d} | {b['D']:4d} | {b['label']}"
        )

    print("\n=== ALL H1 FAMILIES WITH V >= -6 ===")
    high_h1 = [r for r in h1_recs if r["V"] >= -6]
    high_h1.sort(key=lambda r: (-r["V"], r["n"], -r["E"]))
    for r in high_h1[:50]:
        print(
            f"n={r['n']:2d} V={r['V']:3d} |E|={r['E']:3d} |sh|={r['shadow']:3d} |D|={r['D']:3d} | {r['label']} | {r['structure']}"
        )

    out_path = Path(__file__).resolve().parent / "existing_summary.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(records, f, indent=2)
    print(f"\nSaved full summary ({len(records)} records) to {out_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
