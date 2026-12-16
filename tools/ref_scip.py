# -*- coding: utf-8 -*-
"""ref_scip.py -- line B: the kit's reference 0-1 model (SCIP). The agent must NOT modify it.

Independent of line A (the agent's HiGHS model): different author, different solver. It has
to pass the same gate (tools/gate.py) and offers the same API (docs/API_A.md and docs/API_Z.md).
This file lives OUTSIDE the agent workspace, so the agent never sees it; the independence of
the two lines is physical, not a promise.

Model (PROBLEM.md, sections 1 and 5):
  x_e in {0,1}  for every triple e;   y_p in {0,1}  for every partition p = {A,B} of a 6-set
  x_A + x_B - y_p <= 1            (if A and B are both chosen then y_p = 1)
  sum_{p in S} y_p <= 1           (every 6-set S: at most one partition fully chosen)
  G_k:  sum_{e in S} x_e <= g(k)  (every k-subset S, 7 <= k <= n-1; CERTIFIED g(k) only.
                                   k = 6 is not written: it follows from the two rows above.)

Audit model (PROBLEM.md, section 8) adds, for every pair p = {x, y}:
  s_p >= x_e                      for every triple e containing p          (shadow)
  d_p >= x_{x,a,b} + x_{y,a,b} - 1   for every pair {a,b} disjoint from p   (the set D)
  maximise  2 * sum x  -  w_shadow * sum s  -  w_d * sum d
"""
from __future__ import annotations

import itertools
import os
import time

T = 3
SOLVER = "SCIP"


def _scip():
    import pyscipopt
    return pyscipopt


def solver_version():
    ps = _scip()
    m = ps.Model()
    return "SCIP %s (pyscipopt %s)" % (m.version(), ps.__version__)


def _model(n, known_g=None, min_edges=None, maximize=True, log_path=None, time_limit_s=None,
           verbose=False, g_upto=None):
    ps = _scip()
    mdl = ps.Model("erdos643_n%d" % n)
    if not verbose:
        mdl.hideOutput()
    if log_path:
        os.makedirs(os.path.dirname(os.path.abspath(log_path)), exist_ok=True)
        mdl.setLogfile(log_path)
    edges = list(itertools.combinations(range(n), T))
    X = dict((e, mdl.addVar(vtype="B", name="x_%d_%d_%d" % e)) for e in edges)
    for S in itertools.combinations(range(n), 2 * T):
        ys = []
        for rest in itertools.combinations(S[1:], T - 1):
            a = (S[0],) + rest
            b = tuple(v for v in S if v not in a)
            y = mdl.addVar(vtype="B")
            mdl.addCons(X[a] + X[b] - y <= 1)
            ys.append(y)
        mdl.addCons(ps.quicksum(ys) <= 1)
    top = (n - 1) if g_upto is None else g_upto
    for k, gk in sorted((known_g or {}).items()):
        k = int(k)
        # k = 6 is skipped: the LP relaxation already implies it (adding the ten partition rows
        # of a 6-set gives sum x_e <= 10 + sum y_p <= 11); the extra rows only slow SCIP down.
        if 2 * T < k <= top:
            for S in itertools.combinations(range(n), k):
                mdl.addCons(ps.quicksum(X[e] for e in itertools.combinations(S, T)) <= int(gk))
    total = ps.quicksum(X[e] for e in edges)
    if min_edges is not None:
        mdl.addCons(total >= int(min_edges))
    mdl.setObjective(total if maximize else 0, "maximize")
    if time_limit_s:
        mdl.setParam("limits/time", float(time_limit_s))
    return mdl, edges, X


def _edges_of(mdl, edges, X):
    return [list(e) for e in edges if mdl.getVal(X[e]) > 0.5]


def _fix(mdl, all_e, X, edges):
    chosen = set(tuple(sorted(int(v) for v in e)) for e in edges)
    for e in all_e:
        if e in chosen:
            mdl.chgVarLb(X[e], 1.0)
        else:
            mdl.chgVarUb(X[e], 0.0)


def _base_result(mdl, t0):
    return {"solver": solver_version(), "nodes": int(mdl.getNNodes()),
            "seconds": round(time.time() - t0, 2), "objective": None, "dual_bound": None,
            "edges": None, "raw_status": mdl.getStatus()}


# ------------------------------------------------------------------------------- main API
def feasible_fixed(n, edges, known_g):
    """Is the model feasible when x is fixed to exactly `edges` (G_k rows included)?"""
    mdl, all_e, X = _model(n, known_g=known_g, maximize=False, time_limit_s=60)
    _fix(mdl, all_e, X, edges)
    mdl.optimize()
    st = mdl.getStatus()
    if st == "optimal":
        return True
    if st == "infeasible":
        return False
    raise RuntimeError("unexpected solver status: %s" % st)


def solve_max(n, threads, time_limit_s, log_path):
    """Plain model, maximise the number of edges. (SCIP uses one core; `threads` is ignored.)"""
    t0 = time.time()
    mdl, edges, X = _model(n, maximize=True, log_path=log_path, time_limit_s=time_limit_s,
                           verbose=bool(os.environ.get("KIT643_VERBOSE")))
    mdl.optimize()
    out = _base_result(mdl, t0)
    st = out["raw_status"]
    if st == "optimal":
        out["status"] = "OPTIMAL"
        out["objective"] = int(round(mdl.getObjVal()))
        out["dual_bound"] = float(mdl.getDualbound())
        out["edges"] = _edges_of(mdl, edges, X)
    elif st == "timelimit":
        out["status"] = "TIME_LIMIT"
        out["dual_bound"] = float(mdl.getDualbound())
        if mdl.getNSols() > 0:
            out["objective"] = int(round(mdl.getObjVal()))
            out["edges"] = _edges_of(mdl, edges, X)
    else:
        out["status"] = "ERROR"
    return out


def solve_exists(n, m, known_g, threads, time_limit_s, log_path):
    """Is there an avoiding family with at least m edges? The G_k rows of `known_g` are added."""
    t0 = time.time()
    mdl, edges, X = _model(n, known_g=known_g, min_edges=m, maximize=False, log_path=log_path,
                           time_limit_s=time_limit_s,
                           verbose=bool(os.environ.get("KIT643_VERBOSE")))
    mdl.optimize()
    out = _base_result(mdl, t0)
    st = out["raw_status"]
    if st == "optimal":
        out["status"] = "FEASIBLE"
        out["edges"] = _edges_of(mdl, edges, X)
        out["objective"] = len(out["edges"])
    elif st == "infeasible":
        out["status"] = "INFEASIBLE"
    elif st == "timelimit":
        out["status"] = "TIME_LIMIT"
    else:
        out["status"] = "ERROR"
    return out


# ------------------------------------------------------------------------------- audit API
def _audit_model(n, w_shadow, w_d, known_g, log_path=None, time_limit_s=None, verbose=False):
    ps = _scip()
    # In the audit the total cap G_n (sum x <= g(n)) is valid as well, hence g_upto = n.
    mdl, edges, X = _model(n, known_g=known_g, maximize=True, log_path=log_path,
                           time_limit_s=time_limit_s, verbose=verbose, g_upto=n)
    V = range(n)
    pairs = list(itertools.combinations(V, 2))
    S = dict((p, mdl.addVar(vtype="B")) for p in pairs)
    D = dict((p, mdl.addVar(vtype="B")) for p in pairs)
    for p in pairs:
        x, y = p
        others = [v for v in V if v not in p]
        for c in others:
            mdl.addCons(S[p] >= X[tuple(sorted((x, y, c)))])
        for a, b in itertools.combinations(others, 2):
            mdl.addCons(D[p] >= X[tuple(sorted((x, a, b)))] + X[tuple(sorted((y, a, b)))] - 1)
    mdl.setObjective(2 * ps.quicksum(X[e] for e in edges)
                     - int(w_shadow) * ps.quicksum(S[p] for p in pairs)
                     - int(w_d) * ps.quicksum(D[p] for p in pairs), "maximize")
    return mdl, edges, X


def zhang_fixed(n, edges, w_shadow, w_d, known_g):
    """Optimal value of the audit model with x fixed to `edges`; None if that is infeasible.
    For an avoiding family this must equal 2|E| - w_shadow*|shadow| - w_d*|D|."""
    mdl, all_e, X = _audit_model(n, w_shadow, w_d, known_g, time_limit_s=60)
    _fix(mdl, all_e, X, edges)
    mdl.optimize()
    st = mdl.getStatus()
    if st == "optimal":
        return int(round(mdl.getObjVal()))
    if st == "infeasible":
        return None
    raise RuntimeError("unexpected solver status: %s" % st)


def solve_zhang(n, w_shadow, w_d, known_g, threads, time_limit_s, log_path):
    """Maximise 2|E| - w_shadow*|shadow| - w_d*|D| over all avoiding families on [n]."""
    t0 = time.time()
    mdl, edges, X = _audit_model(n, w_shadow, w_d, known_g, log_path=log_path,
                                 time_limit_s=time_limit_s,
                                 verbose=bool(os.environ.get("KIT643_VERBOSE")))
    mdl.optimize()
    out = _base_result(mdl, t0)
    st = out["raw_status"]
    if st == "optimal":
        out["status"] = "OPTIMAL"
        out["objective"] = int(round(mdl.getObjVal()))
        out["dual_bound"] = float(mdl.getDualbound())
        out["edges"] = _edges_of(mdl, edges, X)
    elif st == "timelimit":
        out["status"] = "TIME_LIMIT"
        out["dual_bound"] = float(mdl.getDualbound())
        if mdl.getNSols() > 0:
            out["objective"] = int(round(mdl.getObjVal()))
            out["edges"] = _edges_of(mdl, edges, X)
    else:
        out["status"] = "ERROR"
    return out
