#!/usr/bin/env python3
"""run_lineA.py -- run the line-A 0-1 model (HiGHS) of this repository directly.

  python3 run_lineA.py N        plain maximisation on N points          (lineA_ilp.api.solve_max)
  python3 run_lineA.py N M      "is there an avoiding family on N points with at least M edges?"
                                                                        (lineA_ilp.api.solve_exists)

Options:
  --threads T      HiGHS threads (default 4)
  --hours H        time limit in hours (default 1)
  --assume K=V     use g_3(K) <= V as a G_K constraint; repeatable. Without it, the bounds for
                   K = 6 .. N-1 are read from data.json, which lists only the values this
                   repository records as exact. A bound given here is an assumption of the run.
  --log PATH       where HiGHS writes its log (default: a file in the system temp directory)

Requirements: Python >= 3.9 and `pip install highspy`.

This wrapper is a convenience for readers. It calls the functions specified in docs/API_A.md and
writes no record. The records in evidence/ were produced by the project's kit, not by this file.
An "INFEASIBLE" answer of a floating-point MIP solver is not a proof certificate.
"""
import argparse
import json
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def parse_assumption(text):
    key, sep, value = text.partition("=")
    if not sep:
        raise argparse.ArgumentTypeError("expected K=V, got %r" % text)
    return int(key), int(value)


def known_bounds(n, assumed):
    with open(os.path.join(HERE, "data.json"), encoding="utf-8") as handle:
        recorded = dict((int(k), v) for k, v in json.load(handle)["certified"].items())
    bounds = dict((k, recorded[k]) for k in range(6, n) if k in recorded)
    bounds.update(dict((k, v) for k, v in assumed if 6 <= k <= n - 1))
    return bounds


def main(argv=None):
    parser = argparse.ArgumentParser(description="Run the line-A 0-1 model (HiGHS).")
    parser.add_argument("n", type=int)
    parser.add_argument("m", type=int, nargs="?")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--hours", type=float, default=1.0)
    parser.add_argument("--assume", type=parse_assumption, action="append", default=[], metavar="K=V")
    parser.add_argument("--log")
    args = parser.parse_args(argv)

    from lineA_ilp import api

    tag = "max" if args.m is None else "exists_m%d" % args.m
    log_path = args.log or os.path.join(tempfile.mkdtemp(prefix="lineA_"), "n%d_%s.log" % (args.n, tag))
    limit = args.hours * 3600.0

    if args.m is None:
        print("n = %d: plain maximisation, %d threads, limit %g h" % (args.n, args.threads, args.hours))
        result = api.solve_max(args.n, args.threads, limit, log_path)
    else:
        bounds = known_bounds(args.n, args.assume)
        missing = [k for k in range(6, args.n) if k not in bounds]
        print("n = %d, m >= %d: %d threads, limit %g h" % (args.n, args.m, args.threads, args.hours))
        print("G_k bounds used: %s" % (bounds if bounds else "none"))
        if missing:
            print("no bound for k = %s (not recorded as exact; pass --assume K=V to add one)" % missing)
        result = api.solve_exists(args.n, args.m, bounds, args.threads, limit, log_path)

    print("status: %s" % result["status"])
    if result.get("objective") is not None:
        print("edges found: %s" % result["objective"])
    print("solver: %s, nodes: %s, seconds: %.1f" % (result.get("solver"), result.get("nodes"), result.get("seconds") or 0.0))
    print("log: %s" % log_path)
    return 0 if result["status"] in ("OPTIMAL", "FEASIBLE", "INFEASIBLE") else 1


if __name__ == "__main__":
    sys.exit(main())
