"""Batch dual-verifier comparing tools/verify.py CLI output against indep_check.py.

Runs ./py tools/verify.py --stats as an external subprocess and compares every
reported (|E|, |shadow|, |D|, V) value against indep_check.check_file.
"""

import re
import subprocess
import sys

from indep_check import check_file

HEADER_RE = re.compile(r"^\[ (OK|FAIL|\?\?) \]\s+(\S+):\s+n=(\d+)")
STATS_RE = re.compile(
    r"^\s*\|E\|=(\d+)\s+\|shadow\|=(\d+)\s+\|D\|=(\d+)\s+2\|E\|-\|shadow\|-\|D\|=(-?\d+)"
)


def parse_verify_stdout(stdout: str) -> dict[str, tuple[bool, int, int, int, int]]:
    results: dict[str, tuple[bool, int, int, int, int]] = {}
    lines = stdout.splitlines()
    i = 0
    while i < len(lines):
        m = HEADER_RE.match(lines[i])
        if m:
            ok = m.group(1) == "OK"
            path = m.group(2)
            if ok and i + 1 < len(lines):
                sm = STATS_RE.match(lines[i + 1])
                if sm:
                    results[path] = (
                        True,
                        int(sm.group(1)),
                        int(sm.group(2)),
                        int(sm.group(3)),
                        int(sm.group(4)),
                    )
                    i += 2
                    continue
            results[path] = (False, 0, 0, 0, 0)
        i += 1
    return results


def main(argv: list[str]) -> int:
    if not argv:
        print("Usage: dual_verify.py <json_file> [...]", file=sys.stderr)
        return 2

    proc = subprocess.run(
        ["./py", "tools/verify.py", "--stats", *argv],
        capture_output=True,
        text=True,
        check=False,
    )
    cli_map = parse_verify_stdout(proc.stdout)

    mismatches = 0
    failures = 0
    v_pos = []
    v_zero = 0
    v_neg = 0
    max_v = None

    for path in argv:
        ok_i, msg_i, n_i, m_i, s_i, d_i, v_i = check_file(path)
        cli_entry = cli_map.get(path)
        if cli_entry is None:
            print(f"[MISMATCH] {path}: missing from tools/verify.py output")
            mismatches += 1
            continue
        ok_c, m_c, s_c, d_c, v_c = cli_entry
        if (ok_i, m_i, s_i, d_i, v_i) != (ok_c, m_c, s_c, d_c, v_c):
            print(
                f"[MISMATCH] {path}: indep={(ok_i, m_i, s_i, d_i, v_i)} "
                f"vs verify.py={(ok_c, m_c, s_c, d_c, v_c)}"
            )
            mismatches += 1
        if not ok_i:
            print(f"[FAIL] {path}: {msg_i}")
            failures += 1
        else:
            if max_v is None or v_i > max_v:
                max_v = v_i
            if v_i > 0:
                v_pos.append((path, n_i, m_i, s_i, d_i, v_i))
            elif v_i == 0:
                v_zero += 1
            else:
                v_neg += 1

    print(
        f"Dual-verified {len(argv)} files: failures={failures}, mismatches={mismatches}, "
        f"V>0={len(v_pos)}, V=0={v_zero}, V<0={v_neg}, max_V={max_v}"
    )
    for item in v_pos:
        print(f"  [URGENT V>0] {item}")
    return 1 if (mismatches or failures or proc.returncode != 0) else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
