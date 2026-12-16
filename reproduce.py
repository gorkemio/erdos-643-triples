#!/usr/bin/env python3
"""reproduce.py -- re-run the checks of this package from scratch (Erdos problem #643, t = 3).

  python3 reproduce.py verify            check every witness with the independent verifier
  python3 reproduce.py sat N M           "no avoiding family with exactly M edges on N points":
                                         CaDiCaL + DRAT proof replayed by drat-trim
  python3 reproduce.py classify N        re-check the stored classification of the maximum families
  python3 reproduce.py scip N [M]        the reference 0-1 model with SCIP (maximum, or ">= M ?")
  python3 reproduce.py audit N           max of 2|E| - |shadow| - |D| over avoiding families (SCIP)

Requirements: Python >= 3.9. For `scip`/`audit`: pip install pyscipopt. For `sat`/`classify`:
the programs `cadical` and `drat-trim` on PATH. The bounds g(k) used as G_k constraints are read
from data.json (they are the values established in this package for smaller k).
"""
import glob
import json
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "tools"))
import verify  # noqa: E402

DATA = json.load(open(os.path.join(HERE, "data.json"), encoding="utf-8"))
CERT = dict((int(k), v) for k, v in DATA["certified"].items())


def known_g(n, top=None):
    top = n - 1 if top is None else top
    return dict((k, CERT[k]) for k in range(6, top + 1) if k in CERT)


def tools():
    import sat_core
    cad, dt = sat_core.find_tool("cadical"), sat_core.find_tool("drat-trim")
    if not cad or not dt:
        sys.exit("cadical and drat-trim must be on PATH")
    return sat_core, cad, dt


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    cmd = argv[1]
    if cmd == "verify":
        files = sorted(glob.glob(os.path.join(HERE, "witnesses", "*.json")))
        ok = all([verify.verify_file(f, stats=True) for f in files])
        print("ALL WITNESSES VALID" if ok else "SOME WITNESSES FAILED")
        return 0 if ok else 1
    n = int(argv[2])
    if cmd == "sat":
        m = int(argv[3])
        sat_core, cad, dt = tools()
        r = sat_core.solve_once(n, m, known_g(n), False, tempfile.mkdtemp(prefix="repro643_"), 24 * 3600, cad, dt)
        print("n=%d m=%d: %s%s  (G_k used: %s; cnf sha256 %s)" % (
            n, m, r["result"], (" / DRAT " + ("VERIFIED" if r.get("drat_verified") else "NOT verified"))
            if r["result"] == "UNSAT" else "", known_g(n), r["cnf_sha256"]))
        return 0 if (r["result"] == "UNSAT" and r.get("drat_verified")) or r["result"] == "SAT" else 1
    if cmd == "classify":
        sat_core, cad, dt = tools()
        stored = json.load(open(os.path.join(HERE, "classification", "extremal_n%d.json" % n), encoding="utf-8"))
        fams = [c["edges"] for c in stored["classes"]]
        r = sat_core.classify(n, stored["m"], known_g(n), tempfile.mkdtemp(prefix="repro643_"), 24 * 3600, cad, dt,
                              known=fams)
        same = r["result"] == "COMPLETE" and len(r["classes"]) == len(fams)
        print("n=%d, %d edges: %s, %d classes (stored list: %d)%s" % (
            n, stored["m"], r["result"], len(r["classes"]), len(fams),
            "" if r["result"] != "COMPLETE" else "; final cnf sha256 %s (stored %s)" % (
                r["final"]["cnf_sha256"], stored.get("cnf_sha256"))))
        return 0 if same else 1
    import ref_scip
    if cmd == "scip":
        if len(argv) > 3:
            m = int(argv[3])
            r = ref_scip.solve_exists(n, m, known_g(n), 1, 7 * 24 * 3600, os.path.join(tempfile.mkdtemp(), "scip.log"))
            print("n=%d, at least %d edges: %s  (G_k used: %s; %s; %s s)" % (
                n, m, r["status"], known_g(n), r["solver"], r["seconds"]))
        else:
            r = ref_scip.solve_max(n, 1, 7 * 24 * 3600, os.path.join(tempfile.mkdtemp(), "scip.log"))
            print("n=%d: %s, maximum %s  (plain model; %s; %s s)" % (n, r["status"], r["objective"], r["solver"], r["seconds"]))
        return 0
    if cmd == "audit":
        g = known_g(n, top=n)
        g.pop(6, None)
        r = ref_scip.solve_zhang(n, 1, 1, g, 1, 7 * 24 * 3600, os.path.join(tempfile.mkdtemp(), "scip.log"))
        print("n=%d: %s, max of 2|E|-|shadow|-|D| = %s  (G_k used: %s; %s; %s s)" % (
            n, r["status"], r["objective"], g, r["solver"], r["seconds"]))
        if r.get("edges") is not None:
            print("maximiser stats (|E|, |shadow|, |D|):", verify.zhang_stats(n, r["edges"]))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
