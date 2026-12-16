# -*- coding: utf-8 -*-
"""kitlib.py -- shared helpers of the Erdos #643 kit.

The agent must NOT modify this file. Everything here is deterministic and trusts no AI
output. Evidence records (ledger/evidence) are written only by the user-side commands
(./ilp, ./scip, ./sat) and are signed with a key that lives outside the agent workspace.

Two copies of this file exist: the master copy in <kit>/operator/tools (user side) and a
working copy in <kit>/ws643/tools (what the agent sees). Both resolve WS = <kit>/ws643.

Language policy: identifiers, comments and docstrings are English. Messages are English by
default; the kit wrappers export KIT643_LANG=tr, so the operator sees Turkish.
"""
from __future__ import annotations

import hashlib
import hmac
import json
import os
import random
import signal
import sys
import time
from itertools import combinations

TOOLS = os.path.dirname(os.path.abspath(__file__))
_PARENT = os.path.dirname(TOOLS)
if os.path.basename(_PARENT) == "operator":
    WS = os.path.join(os.path.dirname(_PARENT), "ws643")
else:
    WS = _PARENT
if TOOLS not in sys.path:
    sys.path.insert(0, TOOLS)
import verify  # noqa: E402

LEDGER = os.path.join(WS, "ledger")
EVIDENCE_DIR = os.path.join(LEDGER, "evidence")
WITNESS_DIR = os.path.join(WS, "witnesses")
LOGBOOK = os.path.join(LEDGER, "LOGBOOK.md")
ATTEMPTS = os.path.join(LEDGER, "attempts.jsonl")
T = 3
# For n < 2t every family is avoiding (g = C(n,3)); for n = 6, g = 11 (verify.py --selftest
# confirms this by exhaustive search). These are the "elementary" values.
ELEMENTARY = {3: 1, 4: 4, 5: 10, 6: 11}
NMAX = 25
KEY_ENV = "KIT643_KEY"


def L(tr, en):
    """Operator-facing text: English by default, Turkish when KIT643_LANG=tr (kit wrappers)."""
    return tr if os.environ.get("KIT643_LANG", "en").lower().startswith("tr") else en


# ---------------------------------------------------------------------------- generic helpers
def now():
    return time.strftime("%Y-%m-%d %H:%M:%S")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def sha256_tree(folder, exts=(".py",)):
    """Combined digest of all source files below `folder`, and the number of files."""
    items = []
    for root, dirs, files in os.walk(folder):
        dirs[:] = sorted(d for d in dirs if d not in ("__pycache__", "logs", "runs"))
        for fn in sorted(files):
            if fn.endswith(exts):
                p = os.path.join(root, fn)
                items.append((os.path.relpath(p, folder), sha256_file(p)))
    h = hashlib.sha256()
    for rel, digest in items:
        h.update(rel.encode("utf-8") + b"\0" + digest.encode("ascii") + b"\n")
    return h.hexdigest(), len(items)


def read_json(path, default=None):
    try:
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    except (OSError, ValueError):
        return default


def write_json(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=1, sort_keys=True)
        f.write("\n")
    os.replace(tmp, path)


def log_line(text):
    """Append one line to the logbook (English, technical)."""
    os.makedirs(LEDGER, exist_ok=True)
    with open(LOGBOOK, "a", encoding="utf-8") as f:
        f.write("%s | %s\n" % (now(), text))


def log_attempt(rec):
    """Record a run that ended without a decisive result (for example a time-out)."""
    os.makedirs(LEDGER, exist_ok=True)
    rec = dict(rec)
    rec["date"] = now()
    with open(ATTEMPTS, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False, sort_keys=True) + "\n")


def read_attempts():
    out = []
    try:
        with open(ATTEMPTS, encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if line:
                    try:
                        out.append(json.loads(line))
                    except ValueError:
                        pass
    except OSError:
        pass
    return out


class Timeout(Exception):
    pass


class time_limit(object):
    """`with time_limit(60): ...` raises Timeout when the limit is exceeded (Unix only)."""

    def __init__(self, seconds):
        self.seconds = int(seconds)
        self.old = None

    def _handler(self, signum, frame):
        raise Timeout("time limit of %d s exceeded" % self.seconds)

    def __enter__(self):
        if hasattr(signal, "SIGALRM"):
            self.old = signal.signal(signal.SIGALRM, self._handler)
            signal.alarm(self.seconds)
        return self

    def __exit__(self, *exc):
        if hasattr(signal, "SIGALRM"):
            signal.alarm(0)
            signal.signal(signal.SIGALRM, self.old)
        return False


# ---------------------------------------------------------------------------- signatures
def get_key():
    k = os.environ.get(KEY_ENV, "").strip()
    return k or None


def _canonical(obj):
    o = dict((k, v) for k, v in obj.items() if k != "signature")
    return json.dumps(o, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def sign(obj, key=None):
    key = key or get_key()
    if not key:
        return None
    return hmac.new(bytes.fromhex(key), _canonical(obj), hashlib.sha256).hexdigest()


def signature_ok(obj, key=None):
    key = key or get_key()
    if not key or not isinstance(obj, dict) or not obj.get("signature"):
        return False
    return hmac.compare_digest(sign(obj, key), str(obj["signature"]))


def save_signed(path, obj):
    """Write a signed record. Without the key (agent sandbox) nothing is written."""
    key = get_key()
    if not key:
        return None
    obj = dict(obj)
    obj["schema"] = 2
    obj["date"] = now()
    obj["signature"] = sign(obj, key)
    write_json(path, obj)
    return path


def save_evidence(ev):
    tag = ("m%d" % ev["m"]) if ev.get("m") else ("max" if ev["method"] != "zhang" else "audit")
    name = "%s_%s_n%d_%s_%s.json" % (ev["line"], ev["method"], ev["n"], tag,
                                     time.strftime("%Y%m%d-%H%M%S"))
    return save_signed(os.path.join(EVIDENCE_DIR, name), ev)


def load_evidence(key=None):
    """Return (records with a valid signature, file names with an invalid signature)."""
    good, bad = [], []
    if not os.path.isdir(EVIDENCE_DIR):
        return good, bad
    for fn in sorted(os.listdir(EVIDENCE_DIR)):
        if not fn.endswith(".json"):
            continue
        ev = read_json(os.path.join(EVIDENCE_DIR, fn))
        if isinstance(ev, dict) and signature_ok(ev, key):
            ev["_file"] = fn
            good.append(ev)
        else:
            bad.append(fn)
    return good, bad


# ---------------------------------------------------------------------------- families, witnesses
def normalize_edges(edges):
    return sorted(sorted(int(x) for x in e) for e in edges)


def degrees(n, edges):
    d = [0] * n
    for e in edges:
        for v in e:
            d[v] += 1
    return d


def relabel_sorted(n, edges):
    """Relabel the vertices so that degrees are non-increasing (an isomorphic family)."""
    d = degrees(n, edges)
    order = sorted(range(n), key=lambda v: (-d[v], v))
    new = dict((old, i) for i, old in enumerate(order))
    return normalize_edges([[new[v] for v in e] for e in edges])


zhang_stats = verify.zhang_stats  # trusted (|E|, |shadow|, |D|), see verify.py


def zhang_value(n, edges, w_shadow=1, w_d=1):
    e, s, d = zhang_stats(n, edges)
    return 2 * e - w_shadow * s - w_d * d


def scan_witnesses():
    """Verify every file below witnesses/ with the trusted verifier.
    Returns ({n: (edge_count, file)}, [(file, reason)])."""
    best, bad = {}, []
    if not os.path.isdir(WITNESS_DIR):
        return best, bad
    for fn in sorted(os.listdir(WITNESS_DIR)):
        if not fn.endswith(".json"):
            continue
        w = read_json(os.path.join(WITNESS_DIR, fn))
        if not (isinstance(w, dict) and isinstance(w.get("n"), int)
                and isinstance(w.get("edges"), list)):
            bad.append((fn, L("biçim hatalı (n / edges alanı yok)", "malformed (no n / edges field)")))
            continue
        if w.get("t") != T:
            continue  # other uniformities do not enter this table
        ok, m, why = verify.check(w["n"], T, w["edges"])
        if not ok:
            bad.append((fn, why))
            continue
        n = w["n"]
        # Largest family wins; among equally large ones prefer the explicit constructions.
        if (n not in best or m > best[n][0]
                or (m == best[n][0] and "construction" in fn and "construction" not in best[n][1])):
            best[n] = (m, fn)
    return best, bad


def save_witness(n, edges, found_by, method):
    """Verify a family and write it below witnesses/. Returns (file_name, edge_count)."""
    edges = normalize_edges(edges)
    ok, m, why = verify.check(n, T, edges)
    if not ok:
        raise ValueError("witness failed verification: %s" % why)
    base = "t3_n%d_%s_%d" % (n, found_by, m)
    fn = base + ".json"
    i = 1
    while os.path.exists(os.path.join(WITNESS_DIR, fn)):
        old = read_json(os.path.join(WITNESS_DIR, fn)) or {}
        if normalize_edges(old.get("edges") or []) == edges:
            return fn, m
        i += 1
        fn = "%s_v%d.json" % (base, i)
    write_json(os.path.join(WITNESS_DIR, fn), {"n": n, "t": T, "edges": edges, "found_by": found_by,
                                               "method": method, "date": now()})
    return fn, m


# ---------------------------------------------------------------------------- certification logic
def lemma3_upper(n, g_prev):
    """Averaging bound (PROBLEM.md, Lemma 3): g(n) <= floor(n * g(n-1) / (n-3))."""
    return (n * g_prev) // (n - T)


def certified(key=None):
    """Compute the status table from witnesses and signed evidence.

    A value g(n) is CERTIFIED  <=>  the verified witness size (lower bound) equals the upper
    bound proved by line A and the upper bound proved by line B, and every g(k), k < n, that
    those proofs depend on is itself certified.
    Returns (table, certified_values, bad_witnesses, unsigned_evidence_files)."""
    best, bad_w = scan_witnesses()
    evs, bad_ev = load_evidence(key)
    cert = dict(ELEMENTARY)
    table = {}
    for n in range(7, NMAX + 1):
        lower, lfile = best.get(n, (None, None))
        usable = {"A": [], "B": []}
        waiting = []
        for ev in evs:
            if ev.get("n") != n or ev.get("t", T) != T or ev.get("line") not in usable:
                continue
            if ev.get("method") == "zhang" or not isinstance(ev.get("upper"), int):
                continue
            deps = ev.get("deps") or {}
            if all(cert.get(int(k)) == v for k, v in deps.items()):
                usable[ev["line"]].append(ev)
            else:
                waiting.append(ev)
        row = {"lower": lower, "lower_file": lfile, "waiting": waiting, "certified": False,
               "contradiction": False}
        for line in ("A", "B"):
            lst = sorted(usable[line], key=lambda e: e["upper"])
            row[line] = lst[0]["upper"] if lst else None
            row[line + "_ev"] = lst
        ups = [u for u in (row["A"], row["B"]) if u is not None]
        if lower is not None and ups and min(ups) < lower:
            row["contradiction"] = True
        elif lower is not None and row["A"] == lower and row["B"] == lower:
            row["certified"] = True
            cert[n] = lower
        row["lemma3"] = lemma3_upper(n, cert[n - 1]) if (n - 1) in cert else None
        table[n] = row
    return table, cert, bad_w, bad_ev


def zhang_table(key=None):
    """Audit results for the inequality of PROBLEM.md section 8: {n: {"A": value, "B": value}}."""
    evs, _ = load_evidence(key)
    out = {}
    for ev in evs:
        if ev.get("method") == "zhang" and ev.get("result") == "OPTIMAL" and isinstance(ev.get("value"), int):
            out.setdefault(ev["n"], {})[ev["line"]] = ev["value"]
    return out


def classify_table(key=None):
    """Certified classifications of the maximum families: {n: evidence record}."""
    evs, _ = load_evidence(key)
    out = {}
    for ev in evs:
        if ev.get("method") == "sat-classify" and ev.get("result") == "COMPLETE":
            out[ev["n"]] = ev
    return out


def known_g_for(n, cert):
    """G_k bounds usable for n: 6 <= k <= n-1 with g(k) certified."""
    return dict((k, cert[k]) for k in range(2 * T, n) if k in cert)


# ---------------------------------------------------------------------------- test families for the gate
def random_families(seed=643, count=240):
    """A deterministic mix of avoiding and non-avoiding families for the semantic tests."""
    rng = random.Random(seed)
    out = []
    for _ in range(count):
        n = rng.choice([6, 6, 7, 7, 8])
        all_e = list(combinations(range(n), T))
        mode = rng.random()
        if mode < 0.30:
            fam = rng.sample(all_e, rng.randint(0, 6))
        elif mode < 0.55:
            v = rng.randrange(n)
            star = [e for e in all_e if v in e]
            fam = rng.sample(star, rng.randint(len(star) // 2, len(star)))
            others = [e for e in all_e if v not in e]
            fam += rng.sample(others, rng.randint(0, 3))
        elif mode < 0.80:
            perm = list(range(n))
            rng.shuffle(perm)
            fam = [tuple(sorted(perm[x] for x in e)) for e in verify.construct(n, T)]
            r = rng.random()
            if r < 0.35:
                fam.pop(rng.randrange(len(fam)))
            elif r < 0.75:
                rest = [e for e in all_e if e not in set(fam)]
                fam.append(rng.choice(rest))
        else:
            fam = rng.sample(all_e, rng.randint(7, min(len(all_e), 16)))
        out.append((n, normalize_edges(set(tuple(sorted(e)) for e in fam))))
    # fixed corner cases
    out.append((6, []))
    out.append((6, [[0, 1, 2], [3, 4, 5], [0, 1, 3], [2, 4, 5]]))   # the smallest forbidden structure
    out.append((6, [[0, 1, 2], [3, 4, 5]]))
    out.append((7, [[0, 1, 2], [3, 4, 5], [0, 1, 3], [2, 4, 6]]))   # different unions: allowed
    for n in (6, 7, 8, 9):
        out.append((n, normalize_edges(verify.construct(n, T))))
    return out
