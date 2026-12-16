# -*- coding: utf-8 -*-
"""sat_core.py -- SAT solving with DRAT certificates for Erdos #643. The agent must NOT modify it.

Standalone (Python standard library + ref_cnf.py + verify.py); used by the kit's ./sat command
and by the public reproduction script. External programs: CaDiCaL (solver) and drat-trim
(independent proof checker).

  solve_once : "is there an avoiding family on [n] with exactly m edges?"  SAT answers are
               verified by verify.check, UNSAT answers by replaying the DRAT proof in drat-trim.
  classify   : all avoiding families with exactly m edges up to isomorphism. Every family that
               is found is verified, then all of its n! relabellings are excluded; the list is
               complete when the final formula is UNSAT with a verified DRAT proof.
"""
from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
import time

import ref_cnf
import verify


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def find_tool(name, candidates=()):
    for c in list(candidates) + [shutil.which(name)]:
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    return None


def tool_version(path):
    try:
        out = subprocess.run([path, "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             timeout=20).stdout.decode("utf-8", "replace").strip().splitlines()
        return out[0][:80] if out else "?"
    except Exception:  # noqa: BLE001
        return "?"


def run_cadical(cad, cnf_path, proof_path, log_path, seconds):
    """Exit code 10 = satisfiable, 20 = unsatisfiable, anything else = unknown."""
    cmd = [cad, "-t", str(int(seconds)), cnf_path, proof_path]
    with open(log_path, "w") as lf:
        return subprocess.call(cmd, stdout=lf, stderr=subprocess.STDOUT)


def read_model(log_path):
    lits = []
    with open(log_path, errors="replace") as f:
        for line in f:
            if line.startswith("v "):
                lits += [int(x) for x in line[2:].split()]
    return [x for x in lits if x != 0]


def run_drat_trim(dt, cnf_path, proof_path, log_path, seconds):
    """Replay a binary DRAT proof. Returns (verified, checker output)."""
    cmd = [dt, cnf_path, proof_path, "-i", "-t", str(int(seconds))]
    with open(log_path, "w") as lf:
        subprocess.call(cmd, stdout=lf, stderr=subprocess.STDOUT)
    with open(log_path, errors="replace") as f:
        txt = f.read()
    return ("s VERIFIED" in txt), txt


def _solve_cnf(cnf, edges, n, m, workdir, seconds, cad, dt, extra_clauses=(), keep_proof=False, say=None):
    os.makedirs(workdir, exist_ok=True)
    cnf_path = os.path.join(workdir, "f.cnf")
    proof = os.path.join(workdir, "proof.drat")
    ref_cnf.write_dimacs(cnf, cnf_path, extra_clauses=extra_clauses)
    t0 = time.time()
    rc = run_cadical(cad, cnf_path, proof, os.path.join(workdir, "cadical.log"), seconds)
    t_solve = time.time() - t0
    out = {"solve_seconds": round(t_solve, 2), "cnf_sha256": sha256_file(cnf_path), "workdir": workdir}
    if rc == 10:
        fam = ref_cnf.decode(read_model(os.path.join(workdir, "cadical.log")), edges)
        ok, cnt, why = verify.check(n, 3, fam)
        out.update(result="SAT", edges=fam, verified=bool(ok and (cnt >= m)), why=why, count=cnt)
        if os.path.exists(proof):
            os.remove(proof)
        return out
    if rc != 20:
        out.update(result="UNKNOWN")
        if os.path.exists(proof):
            os.remove(proof)
        return out
    size = os.path.getsize(proof)
    if say:
        say("unsat", t_solve, size)
    t1 = time.time()
    ok, _ = run_drat_trim(dt, cnf_path, proof, os.path.join(workdir, "drat-trim.log"),
                          max(3600, 40 * t_solve))
    out.update(result="UNSAT", drat_verified=ok, check_seconds=round(time.time() - t1, 2),
               proof_bytes=size, proof_sha256=sha256_file(proof))
    if not keep_proof and os.path.exists(proof):
        os.remove(proof)
    return out


def solve_once(n, m, G, plain, workdir, seconds, cad, dt, keep_proof=False, say=None):
    """Solve one instance. Returns a dict with result = SAT | UNSAT | UNKNOWN and details.
    plain=True uses only the definition and 'at least m' (no EXACT, SORT, G_k)."""
    if plain:
        cnf, edges, E, info = ref_cnf.build(n, m, exact=False, sort=False, G={})
    else:
        cnf, edges, E, info = ref_cnf.build(n, m, exact=True, sort=True, G=G)
    if say:
        say("cnf", info)
    out = _solve_cnf(cnf, edges, n, m, workdir, seconds, cad, dt, keep_proof=keep_proof, say=say)
    out["info"] = info
    return out


def degree_sequence(n, fam):
    d = [0] * n
    for e in fam:
        for v in e:
            d[v] += 1
    return sorted(d, reverse=True)


def class_blocks(n, E, fam):
    """Deterministic list of blocking clauses for the isomorphism class of `fam`, and |Aut|."""
    images = ref_cnf.orbit_images(n, fam)
    fact = 1
    for i in range(2, n + 1):
        fact *= i
    return sorted(ref_cnf.blocking_clauses(E, images)), fact // len(images)


def classify(n, m, G, workdir, seconds, cad, dt, max_classes=200, known=None, keep_proof=False, say=None):
    """Classify the avoiding families with exactly m edges up to isomorphism.

    `known` (optional) is a list of families to start from (they are verified and must be
    pairwise non-isomorphic); this is how a stored classification is re-checked.
    Returns dict(result = COMPLETE | TOO_MANY | UNKNOWN | ERROR, classes=[...], final={...})."""
    cnf, edges, E, info = ref_cnf.build(n, m, exact=True, sort=True, G=G)
    blocks, classes, seen = [], [], set()
    t_start = time.time()

    def add_class(fam):
        fam = sorted(sorted(int(v) for v in e) for e in fam)
        ok, cnt, why = verify.check(n, 3, fam)
        if not ok or cnt != m:
            return "family is not an avoiding family with exactly %d edges (%s)" % (m, why or cnt)
        key = frozenset(tuple(e) for e in fam)
        if key in seen:
            return "family is isomorphic to an earlier one"
        bl, aut = class_blocks(n, E, fam)
        for c in bl:
            seen.add(frozenset(edges[-lit - 1] for lit in c))
        blocks.extend(bl)
        classes.append({"edges": fam, "aut": aut, "degrees": degree_sequence(n, fam)})
        if say:
            say("class", len(classes), aut, classes[-1]["degrees"], time.time() - t_start)
        return None

    for fam in known or []:
        err = add_class(fam)
        if err:
            return {"result": "ERROR", "why": err, "classes": classes, "info": info}
    step = 0
    while True:
        left = seconds - (time.time() - t_start)
        if left <= 1:
            return {"result": "UNKNOWN", "classes": classes, "info": info}
        if len(classes) > max_classes:
            return {"result": "TOO_MANY", "classes": classes, "info": info}
        step += 1
        r = _solve_cnf(cnf, edges, n, m, os.path.join(workdir, "step%03d" % step), left, cad, dt,
                       extra_clauses=blocks, keep_proof=keep_proof, say=say)
        if r["result"] == "SAT":
            if not r["verified"]:
                return {"result": "ERROR", "why": "solver model failed verification: %s" % r.get("why"),
                        "classes": classes, "info": info}
            err = add_class(r["edges"])
            if err:
                return {"result": "ERROR", "why": err, "classes": classes, "info": info}
            continue
        if r["result"] == "UNSAT":
            return {"result": "COMPLETE" if r["drat_verified"] else "ERROR",
                    "why": None if r["drat_verified"] else "drat-trim did not verify the final proof",
                    "classes": classes, "final": r, "info": info, "blocking_clauses": len(blocks),
                    "seconds": round(time.time() - t_start, 1)}
        return {"result": "UNKNOWN", "classes": classes, "info": info}
