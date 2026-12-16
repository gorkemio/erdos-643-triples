"""Approach 1a: Direct lineA_ilp.api.solve_exists probes on small n (10, 11).

Runs lineA_ilp.api.solve_exists with certified known_g = {6: 11, 7: 17, 8: 23, 9: 30},
threads=2, time_limit_s=300 for:
  - n=10, m=40 (YE(10) + 1)
  - n=11, m=49 (YE(11) + 1)

Logs HiGHS outputs to search/extend/logs/ and writes a JSON summary.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

WORKSPACE_ROOT = Path(__file__).resolve().parents[2]
if str(WORKSPACE_ROOT) not in sys.path:
    sys.path.insert(0, str(WORKSPACE_ROOT))

from lineA_ilp.api import solve_exists
from search.extend.common import (
    EXTEND_DIR,
    KNOWN_G_CERTIFIED,
    LOGS_DIR,
    save_and_verify_candidate,
)


def main() -> int:
    targets = [
        (10, 40),
        (11, 49),
    ]
    results = []
    for n, m in targets:
        log_path = LOGS_DIR / f"solve_exists_n{n}_m{m}.log"
        print(f"[Approach 1a] Starting solve_exists(n={n}, m={m}, known_g={KNOWN_G_CERTIFIED}, threads=2, limit=300s)", flush=True)
        res = solve_exists(
            n=n,
            m=m,
            known_g=KNOWN_G_CERTIFIED,
            threads=2,
            time_limit_s=300.0,
            log_path=str(log_path),
        )
        summary = {
            "n": n,
            "m": m,
            "known_g": KNOWN_G_CERTIFIED,
            "status": res["status"],
            "objective": res["objective"],
            "dual_bound": res["dual_bound"],
            "solver": res["solver"],
            "nodes": res["nodes"],
            "seconds": round(float(res["seconds"]), 3),
            "log_path": str(log_path.relative_to(WORKSPACE_ROOT)),
        }
        if res["status"] == "FEASIBLE" and res["edges"] is not None:
            ver = save_and_verify_candidate(
                n=n,
                edges=res["edges"],
                method=f"lineA_ilp solve_exists n={n} m={m}",
                tag="solve_exists",
                promote_to_witnesses=True,
            )
            summary["verification"] = ver
            print(f"[Approach 1a] FOUND FEASIBLE n={n} m={len(res['edges'])}: {ver}", flush=True)
        else:
            print(
                f"[Approach 1a] n={n} m={m} -> status={summary['status']} "
                f"nodes={summary['nodes']} dual={summary['dual_bound']} "
                f"seconds={summary['seconds']}s",
                flush=True,
            )
        results.append(summary)

    out_path = EXTEND_DIR / "solve_exists_results.json"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"[Approach 1a] Wrote summary to {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
