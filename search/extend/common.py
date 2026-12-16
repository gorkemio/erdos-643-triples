"""Shared utilities for Erdos #643 (t = 3) ILP extension and LNS search."""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

import highspy

Triple = Tuple[int, int, int]

WORKSPACE_ROOT = Path(__file__).resolve().parents[2]
EXTEND_DIR = WORKSPACE_ROOT / "search" / "extend"
CANDIDATES_DIR = EXTEND_DIR / "candidates"
SEEDS_DIR = EXTEND_DIR / "seeds"
LOGS_DIR = EXTEND_DIR / "logs"
WITNESSES_DIR = WORKSPACE_ROOT / "witnesses"

DATE_STR = "2026-11-24"
KNOWN_G_CERTIFIED: Dict[int, int] = {6: 11, 7: 17, 8: 23, 9: 30}

_LAST_THREADS: Optional[int] = None


def ye_bound(n: int) -> int:
    """Return the star+matching baseline YE(n) = C(n-1, 2) + floor((n-1)/3)."""
    return math.comb(n - 1, 2) + (n - 1) // 3


def star_degree(n: int) -> int:
    """Return the degree C(n-1, 2) of a full star center on [n]."""
    return math.comb(n - 1, 2)


def normalize_edges(edges: Iterable[Sequence[int]]) -> List[List[int]]:
    """Return a sorted deduplicated list of sorted triples as lists of ints."""
    uniq: Set[Triple] = set()
    for e in edges:
        t = tuple(sorted(int(v) for v in e))
        if len(t) != 3 or len(set(t)) != 3:
            raise ValueError(f"Invalid triple: {e!r}")
        uniq.add((t[0], t[1], t[2]))
    return [list(t) for t in sorted(uniq)]


def degree_sequence(n: int, edges: Sequence[Sequence[int]]) -> List[int]:
    """Return vertex degrees sorted in non-increasing order."""
    deg = [0] * n
    for a, b, c in edges:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
    return sorted(deg, reverse=True)


def check_avoiding_fast(n: int, edges: Sequence[Sequence[int]]) -> Tuple[bool, Optional[str]]:
    """Fast local check matching tools/verify.py avoidance definition."""
    masks: List[int] = []
    seen: Set[int] = set()
    for e in edges:
        if len(e) != 3:
            return False, f"Edge {e!r} does not have length 3"
        a, b, c = int(e[0]), int(e[1]), int(e[2])
        if not (0 <= a < n and 0 <= b < n and 0 <= c < n):
            return False, f"Edge {e!r} out of range [0, {n})"
        if a == b or b == c or a == c:
            return False, f"Edge {e!r} has repeated vertex"
        m = (1 << a) | (1 << b) | (1 << c)
        if m in seen:
            return False, f"Duplicate edge {e!r}"
        seen.add(m)
        masks.append(m)

    unions: Dict[int, Tuple[int, int]] = {}
    num = len(masks)
    for i in range(num):
        mi = masks[i]
        for j in range(i + 1, num):
            mj = masks[j]
            if mi & mj:
                continue
            u = mi | mj
            if u in unions:
                return False, f"Forbidden configuration on union mask {u}"
            unions[u] = (mi, mj)
    return True, None


def is_non_star(n: int, edges: Sequence[Sequence[int]]) -> bool:
    """Return True if max vertex degree is strictly less than C(n-1, 2)."""
    degs = degree_sequence(n, edges)
    return (max(degs) if degs else 0) < star_degree(n)


def create_highs(
    threads: int = 2,
    time_limit_s: Optional[float] = None,
    log_path: Optional[str] = None,
    log_to_console: bool = False,
) -> highspy.Highs:
    """Create a configured HiGHS instance with safe global scheduler handling."""
    global _LAST_THREADS
    if _LAST_THREADS != threads:
        highspy.Highs.resetGlobalScheduler(True)
        _LAST_THREADS = threads

    solver = highspy.Highs()
    solver.setOptionValue("log_to_console", log_to_console)
    if log_path:
        os.makedirs(os.path.dirname(os.path.abspath(log_path)), exist_ok=True)
        solver.setOptionValue("output_flag", True)
        solver.setOptionValue("log_file", str(log_path))
    else:
        solver.setOptionValue("output_flag", log_to_console)

    solver.setOptionValue("threads", threads)
    solver.setOptionValue("mip_rel_gap", 0.0)
    solver.setOptionValue("mip_abs_gap", 0.0)
    if time_limit_s is not None:
        solver.setOptionValue("time_limit", float(time_limit_s))
    return solver


def run_verify_cli(path: Path, stats: bool = False) -> Tuple[bool, str]:
    """Run `./py tools/verify.py` on a witness file and return (ok, output)."""
    cmd = [str(WORKSPACE_ROOT / "py"), str(WORKSPACE_ROOT / "tools" / "verify.py")]
    if stats:
        cmd.append("--stats")
    cmd.append(str(path))
    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=str(WORKSPACE_ROOT))
    out = (proc.stdout + proc.stderr).strip()
    ok = proc.returncode == 0 and out.startswith("[ OK ]")
    return ok, out


def save_witness_payload(
    path: Path,
    n: int,
    edges: Sequence[Sequence[int]],
    method: str,
    found_by: str = "agent",
    date: str = DATE_STR,
) -> Path:
    """Write a witness JSON file adhering to AGENTS.md section 6 format."""
    path.parent.mkdir(parents=True, exist_ok=True)
    norm = normalize_edges(edges)
    payload = {
        "n": int(n),
        "t": 3,
        "edges": norm,
        "found_by": found_by,
        "method": method,
        "date": date,
    }
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh)
    return path


def save_and_verify_candidate(
    n: int,
    edges: Sequence[Sequence[int]],
    method: str,
    tag: str,
    promote_to_witnesses: bool = True,
) -> Dict[str, Any]:
    """Save a candidate under search/extend/candidates/, verify it, and promote if notable.

    Promotes to witnesses/t3_n<n>_agent_<m>.json only if:
      - verified [ OK ] by tools/verify.py
      - (|F| > YE(n)) or (|F| == YE(n) and non-star)
      - the target filename in witnesses/ does not already exist.
    """
    norm = normalize_edges(edges)
    m = len(norm)
    ye = ye_bound(n)
    degs = degree_sequence(n, norm)
    non_star = is_non_star(n, norm)

    cand_path = CANDIDATES_DIR / f"t3_n{n}_{tag}_{m}.json"
    save_witness_payload(cand_path, n, norm, method=method)
    ok, verify_out = run_verify_cli(cand_path, stats=True)
    if not ok:
        cand_path.unlink(missing_ok=True)
        return {
            "ok": False,
            "n": n,
            "m": m,
            "ye": ye,
            "verify_out": verify_out,
        }

    witness_path: Optional[Path] = None
    witness_already_exists = False
    if promote_to_witnesses and (m > ye or (m == ye and non_star)):
        target = WITNESSES_DIR / f"t3_n{n}_agent_{m}.json"
        if target.exists():
            witness_already_exists = True
        else:
            save_witness_payload(target, n, norm, method=method)
            w_ok, w_out = run_verify_cli(target, stats=True)
            if w_ok:
                witness_path = target
                verify_out = w_out
            else:
                target.unlink(missing_ok=True)
                raise RuntimeError(f"Promoted witness failed verify.py: {w_out}")

    return {
        "ok": True,
        "n": n,
        "m": m,
        "ye": ye,
        "beats_ye": m > ye,
        "non_star": non_star,
        "max_deg": degs[0] if degs else 0,
        "min_deg": degs[-1] if degs else 0,
        "degrees": degs,
        "candidate_path": str(cand_path.relative_to(WORKSPACE_ROOT)),
        "witness_path": str(witness_path.relative_to(WORKSPACE_ROOT)) if witness_path else None,
        "witness_already_exists": witness_already_exists,
        "verify_out": verify_out,
    }


def load_edges_from_json(path: Path) -> Tuple[int, List[List[int]]]:
    """Load (n, edges) from either a witness JSON or extremal_n*.json."""
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    if "edges" in data:
        return int(data["n"]), normalize_edges(data["edges"])
    if "classes" in data and data["classes"]:
        return int(data["n"]), normalize_edges(data["classes"][0]["edges"])
    raise ValueError(f"Unrecognized family JSON format: {path}")


def star_matching_edges(n: int) -> List[List[int]]:
    """Construct star+matching family on [n] with center 0."""
    star = [list(c) for c in combinations(range(n), 3) if 0 in c]
    k = (n - 1) // 3
    matching = [list(range(1 + 3 * i, 1 + 3 * (i + 1))) for i in range(k)]
    return sorted(star + matching)
