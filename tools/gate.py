#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gate.py -- the GATE TEST of a model line. The agent must NOT modify this file, but RUNS it.

  ./py tools/gate.py --line A     the agent's extremal model     (lineA_ilp/api.py)
  ./py tools/gate.py --line ZA    the agent's audit model        (audit_ilp/api.py)
  (--line B / ZB: the kit's reference models; they live outside the workspace and can only be
   run on the user side)

The gate checks, without trusting the model at all, that it encodes exactly the definition of
PROBLEM.md: it fixes families and compares the model's verdict with the independent verifier
(tools/verify.py), and it makes the model recompute known small values.
Exit code: 0 = every check passed, 1 = at least one failed.
"""
from __future__ import annotations

import importlib.util
import inspect
import json
import os
import sys
import tempfile
import traceback

TOOLS = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, TOOLS)
import kitlib  # noqa: E402
import verify  # noqa: E402
from kitlib import L  # noqa: E402

WS = kitlib.WS
ALLOWED = ("OPTIMAL", "FEASIBLE", "INFEASIBLE", "TIME_LIMIT", "ERROR")
LINES = ("A", "B", "ZA", "ZB")
SIGS_MAIN = {
    "feasible_fixed": ["n", "edges", "known_g"],
    "solve_max": ["n", "threads", "time_limit_s", "log_path"],
    "solve_exists": ["n", "m", "known_g", "threads", "time_limit_s", "log_path"],
}
SIGS_AUDIT = {
    "zhang_fixed": ["n", "edges", "w_shadow", "w_d", "known_g"],
    "solve_zhang": ["n", "w_shadow", "w_d", "known_g", "threads", "time_limit_s", "log_path"],
}
# Reference optima W(n; a, b) = max over avoiding families of 2|E| - a|shadow| - b|D|.
# Computed during kit development by three independent routes (SCIP, CP-SAT, brute force).
W_REF = {
    5: {(1, 1): 0, (1, 0): 10, (0, 1): 10},
    6: {(1, 1): 0, (1, 0): 10, (0, 1): 14},
    7: {(1, 1): 0, (1, 0): 13, (0, 1): 17},
}
WEIGHTS = [(1, 1), (1, 0), (0, 1), (2, 3)]


def is_audit(line):
    return line in ("ZA", "ZB")


def line_paths(line):
    """Return (folder, entry file) of a line."""
    if line == "A":
        folder = os.path.join(WS, "lineA_ilp")
        return folder, os.path.join(folder, "api.py")
    if line == "ZA":
        folder = os.path.join(WS, "audit_ilp")
        return folder, os.path.join(folder, "api.py")
    ref = os.path.join(os.path.dirname(WS), "operator", "tools")   # outside the workspace
    return ref, os.path.join(ref, "ref_scip.py")


def code_hash(line):
    """Digest of the source code a gate record is valid for, and the number of files."""
    folder, path = line_paths(line)
    if line == "A":
        return kitlib.sha256_tree(folder)
    if line == "ZA":
        # The audit module may import the extremal model, so both folders are covered.
        h1, n1 = kitlib.sha256_tree(folder)
        h2, n2 = kitlib.sha256_tree(os.path.join(WS, "lineA_ilp"))
        return kitlib.hashlib.sha256((h1 + h2).encode("ascii")).hexdigest(), n1 + n2
    return (kitlib.sha256_file(path), 1) if os.path.isfile(path) else ("", 0)


def load_api(line):
    folder, path = line_paths(line)
    if not os.path.isfile(path):
        raise FileNotFoundError(L("%s bulunamadı", "%s not found") % os.path.relpath(path, WS))
    for p in (WS, folder):
        if p not in sys.path:
            sys.path.insert(0, p)
    spec = importlib.util.spec_from_file_location("line_%s_api" % line, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def short_exc():
    et, ev, tb = sys.exc_info()
    last = traceback.extract_tb(tb)[-1]
    return "%s: %s (%s:%d)" % (et.__name__, str(ev)[:200], os.path.basename(last.filename), last.lineno)


def fmt_edges(edges, limit=14):
    s = json.dumps(edges)
    return s if len(edges) <= limit else json.dumps(edges[:limit])[:-1] + ", ...]"


def check_result_format(res):
    if not isinstance(res, dict):
        return L("dönüş değeri dict değil (%s)", "return value is not a dict (%s)") % type(res).__name__
    if res.get("status") not in ALLOWED:
        return L("status alanı %r; izin verilenler: %s", "status is %r; allowed: %s") % (
            res.get("status"), ", ".join(ALLOWED))
    e = res.get("edges")
    if e is not None:
        if not isinstance(e, (list, tuple)) or any(
                not isinstance(x, (list, tuple)) or len(x) != 3 for x in e):
            return L("edges alanı üçlülerin listesi değil", "edges is not a list of triples")
    return None


def as_int(x):
    if x is None or isinstance(x, bool):
        return None
    try:
        r = int(round(float(x)))
        return r if abs(float(x) - r) < 1e-6 else None
    except (TypeError, ValueError):
        return None


class Checks(object):
    def __init__(self, quiet):
        self.items = []
        self.quiet = quiet

    def add(self, cid, ok, msg):
        self.items.append({"id": cid, "ok": bool(ok), "msg": msg})
        if not self.quiet:
            print("[%s] %s  %s" % (L("GEÇTİ", "PASS") if ok else L("KALDI", "FAIL"), cid, msg))
            sys.stdout.flush()


def _load_and_signatures(line, sigs, c, prefix):
    try:
        api = load_api(line)
        c.add(prefix + "1", True, L("modül yüklendi", "module loaded"))
    except Exception:
        c.add(prefix + "1", False, L("modül yüklenemedi: ", "module failed to load: ") + short_exc())
        return None
    bad = []
    for name, want in sigs.items():
        fn = getattr(api, name, None)
        if not callable(fn):
            bad.append(L("%s tanımlı değil", "%s is not defined") % name)
            continue
        got = list(inspect.signature(fn).parameters)[:len(want)]
        if got != want:
            bad.append(L("%s parametreleri %s olmalı, bulunan %s", "%s must take %s, found %s") % (name, want, got))
    c.add(prefix + "2", not bad, L("API fonksiyonları doğru imzayla tanımlı",
                                   "API functions are defined with the right signatures") if not bad else "; ".join(bad))
    return None if bad else api


# ------------------------------------------------------------------------------- lines A / B
def run_main_gate(line, c):
    api = _load_and_signatures(line, SIGS_MAIN, c, "K")
    if api is None:
        return
    # K3 -- semantic test: model verdict == verifier verdict. Two rounds: without and with G_k.
    # (The G_k bounds hold for every avoiding family, so the verdict must not change.)
    fams = kitlib.random_families()
    for cid, g, label in (("K3a", {}, L("yalın model", "plain model")),
                          ("K3b", {6: 11, 7: 17}, L("G_k sınırlarıyla", "with G_k bounds"))):
        mism, errs = [], []
        for n, fam in fams:
            want = verify.check(n, 3, fam)[0]
            gg = dict((k, v) for k, v in g.items() if k < n)
            try:
                with kitlib.time_limit(60):
                    got = bool(api.feasible_fixed(n, [list(e) for e in fam], gg))
            except Exception:
                errs.append(L("n=%d, %d kenar: %s", "n=%d, %d edges: %s") % (n, len(fam), short_exc()))
                if len(errs) >= 3:
                    break
                continue
            if got != want:
                yes, no = L("olurlu", "feasible"), L("olursuz", "infeasible")
                mism.append(L("n=%d aile=%s -> model '%s' dedi, doğrusu '%s'",
                              "n=%d family=%s -> model said '%s', correct is '%s'") % (
                    n, fmt_edges(fam), yes if got else no, yes if want else no))
        if errs:
            c.add(cid, False, L("feasible_fixed hata verdi (%s): %s", "feasible_fixed raised (%s): %s") % (
                label, " | ".join(errs[:3])))
        elif mism:
            c.add(cid, False, L("%s: %d/%d ailede model ile doğrulayıcı uyuşmuyor. Örnekler: %s",
                                "%s: model and verifier disagree on %d/%d families. Examples: %s") % (
                label, len(mism), len(fams), " | ".join(mism[:3])))
        else:
            c.add(cid, True, L("%s: %d ailenin hepsinde model kararı = doğrulayıcı kararı",
                               "%s: model verdict = verifier verdict on all %d families") % (label, len(fams)))

    tmpdir = tempfile.mkdtemp(prefix="gate643_")

    def call_max(n, want, tl):
        log = os.path.join(tmpdir, "max_n%d.log" % n)
        try:
            with kitlib.time_limit(tl + 30):
                res = api.solve_max(n, 2, float(tl), log)
        except Exception:
            return False, L("solve_max(%d) hata verdi: %s", "solve_max(%d) raised: %s") % (n, short_exc()), None
        f = check_result_format(res)
        if f:
            return False, "solve_max(%d): %s" % (n, f), None
        if res["status"] != "OPTIMAL":
            return False, L("solve_max(%d) durumu %s (OPTIMAL bekleniyordu)",
                            "solve_max(%d) returned status %s (expected OPTIMAL)") % (n, res["status"]), log
        obj = as_int(res.get("objective"))
        if obj != want:
            return False, L("solve_max(%d) = %r; doğru değer %d", "solve_max(%d) = %r; the correct value is %d") % (
                n, res.get("objective"), want), log
        ok, m, why = verify.check(n, 3, kitlib.normalize_edges(res.get("edges") or []))
        if not ok or m != want:
            return False, L("solve_max(%d) döndürdüğü aile geçersiz: %s",
                            "solve_max(%d) returned an invalid family: %s") % (n, why or ("%d" % m)), log
        db = res.get("dual_bound")
        if db is None or abs(float(db) - want) > 1e-6:
            return False, L("solve_max(%d): dual_bound %r, amaç değerine eşit olmalı",
                            "solve_max(%d): dual_bound %r must equal the objective") % (n, db), log
        return True, L("solve_max(%d) = %d, aile doğrulandı", "solve_max(%d) = %d, family verified") % (n, want), log

    # K4, K5 -- known values
    ok, msg, _ = call_max(6, 11, 60)
    c.add("K4", ok, msg)
    ok, msg, log7 = call_max(7, 17, 120)
    c.add("K5", ok, msg)
    # K6 -- solver log
    if log7 and os.path.isfile(log7) and os.path.getsize(log7) > 0:
        c.add("K6", True, L("çözücü günlüğü log_path dosyasına yazılıyor", "the solver log is written to log_path"))
    else:
        c.add("K6", False, L("solve_max, çözücü günlüğünü log_path ile verilen dosyaya yazmıyor",
                             "solve_max does not write the solver log to the file given by log_path"))

    # K7 -- existence queries (with and without G_k)
    cases = [
        (6, 12, {}, "INFEASIBLE", 60),
        (7, 18, {}, "INFEASIBLE", 120),
        (7, 18, {6: 11}, "INFEASIBLE", 120),
        (7, 17, {6: 11}, "FEASIBLE", 120),
        (8, 23, {6: 11, 7: 17}, "FEASIBLE", 300),
        (8, 24, {6: 11, 7: 17}, "INFEASIBLE", 300),
    ]
    fails = []
    for n, m, g, want, tl in cases:
        log = os.path.join(tmpdir, "ex_n%d_m%d_%d.log" % (n, m, len(g)))
        label = "solve_exists(%d, %d, %s)" % (n, m, g)
        try:
            with kitlib.time_limit(tl + 30):
                res = api.solve_exists(n, m, dict(g), 2, float(tl), log)
        except Exception:
            fails.append(L("%s hata verdi: %s", "%s raised: %s") % (label, short_exc()))
            continue
        f = check_result_format(res)
        if f:
            fails.append("%s: %s" % (label, f))
            continue
        if res["status"] != want:
            fails.append(L("%s -> %s (%s bekleniyordu)", "%s -> %s (expected %s)") % (label, res["status"], want))
            continue
        if want == "FEASIBLE":
            ok, cnt, why = verify.check(n, 3, kitlib.normalize_edges(res.get("edges") or []))
            if not ok or cnt < m:
                fails.append(L("%s: döndürülen aile geçersiz (%s)", "%s: returned family is invalid (%s)") % (
                    label, why or ("%d" % cnt)))
    c.add("K7", not fails, L("6 'var mı?' sorgusunun hepsi doğru (G_k ile ve G_k'sız)",
                             "all 6 existence queries are correct (with and without G_k)") if not fails
          else " | ".join(fails))


# ------------------------------------------------------------------------------- lines ZA / ZB
def run_audit_gate(line, c):
    api = _load_and_signatures(line, SIGS_AUDIT, c, "Z")
    if api is None:
        return
    # Z3 -- semantic test: with x fixed, the model value equals the trusted value
    #       2|E| - a|shadow| - b|D| for avoiding families, and is None for the others.
    fams = kitlib.random_families()
    for cid, g, label in (("Z3a", {}, L("yalın model", "plain model")),
                          ("Z3b", {6: 11, 7: 17}, L("G_k sınırlarıyla", "with G_k bounds"))):
        mism, errs = [], []
        for i, (n, fam) in enumerate(fams):
            a, b = WEIGHTS[(i + (1 if g else 0)) % len(WEIGHTS)]
            avoiding = verify.check(n, 3, fam)[0]
            want = kitlib.zhang_value(n, fam, a, b) if avoiding else None
            gg = dict((k, v) for k, v in g.items() if k <= n)
            try:
                with kitlib.time_limit(60):
                    got = api.zhang_fixed(n, [list(e) for e in fam], a, b, gg)
            except Exception:
                errs.append(L("n=%d, %d kenar: %s", "n=%d, %d edges: %s") % (n, len(fam), short_exc()))
                if len(errs) >= 3:
                    break
                continue
            got_i = None if got is None else as_int(got)
            if got_i != want or (got is not None and got_i is None):
                mism.append(L("n=%d (a,b)=(%d,%d) aile=%s -> model %r, doğrusu %r",
                              "n=%d (a,b)=(%d,%d) family=%s -> model %r, correct %r") % (
                    n, a, b, fmt_edges(fam), got, want))
        if errs:
            c.add(cid, False, L("zhang_fixed hata verdi (%s): %s", "zhang_fixed raised (%s): %s") % (
                label, " | ".join(errs[:3])))
        elif mism:
            c.add(cid, False, L("%s: %d/%d ailede model değeri yanlış. Örnekler: %s",
                                "%s: wrong model value on %d/%d families. Examples: %s") % (
                label, len(mism), len(fams), " | ".join(mism[:3])))
        else:
            c.add(cid, True, L("%s: %d ailenin hepsinde model değeri = güvenilir değer",
                               "%s: model value = trusted value on all %d families") % (label, len(fams)))

    tmpdir = tempfile.mkdtemp(prefix="gate643z_")
    logs = []

    def call(n, a, b, g, tl):
        want = W_REF[n][(a, b)]
        log = os.path.join(tmpdir, "z_n%d_%d%d_%d.log" % (n, a, b, len(g)))
        label = "solve_zhang(%d, %d, %d, %s)" % (n, a, b, g)
        try:
            with kitlib.time_limit(tl + 30):
                res = api.solve_zhang(n, a, b, dict(g), 2, float(tl), log)
        except Exception:
            return L("%s hata verdi: %s", "%s raised: %s") % (label, short_exc())
        f = check_result_format(res)
        if f:
            return "%s: %s" % (label, f)
        if res["status"] != "OPTIMAL":
            return L("%s durumu %s (OPTIMAL bekleniyordu)", "%s returned status %s (expected OPTIMAL)") % (
                label, res["status"])
        obj = as_int(res.get("objective"))
        if obj != want:
            return L("%s = %r; doğru değer %d", "%s = %r; the correct value is %d") % (label, res.get("objective"), want)
        fam = kitlib.normalize_edges(res.get("edges") or [])
        ok, _, why = verify.check(n, 3, fam)
        if not ok:
            return L("%s: döndürülen aile geçersiz (%s)", "%s: returned family is invalid (%s)") % (label, why)
        if kitlib.zhang_value(n, fam, a, b) != want:
            return L("%s: döndürülen ailenin gerçek değeri %d (beklenen %d)",
                     "%s: the returned family has true value %d (expected %d)") % (
                label, kitlib.zhang_value(n, fam, a, b), want)
        db = res.get("dual_bound")
        if db is None or abs(float(db) - want) > 1e-6:
            return L("%s: dual_bound %r, amaç değerine eşit olmalı", "%s: dual_bound %r must equal the objective") % (label, db)
        logs.append(log)
        return None

    for cid, n, g, tl in (("Z4", 5, {}, 60), ("Z5", 6, {}, 120), ("Z6", 7, {}, 300),
                          ("Z7", 7, {6: 11, 7: 17}, 300)):
        fails = [f for f in (call(n, a, b, g, tl) for (a, b) in sorted(W_REF[n])) if f]
        c.add(cid, not fails, L("n=%d: üç ağırlık çiftinde en büyük değer doğru %s",
                                "n=%d: the optimum is correct for all three weight pairs %s") % (
            n, L("(G_k ile)", "(with G_k)") if g else "") if not fails else " | ".join(fails))
    good = [p for p in logs if os.path.isfile(p) and os.path.getsize(p) > 0]
    c.add("Z8", bool(logs) and len(good) == len(logs),
          L("çözücü günlüğü log_path dosyasına yazılıyor", "the solver log is written to log_path")
          if logs and len(good) == len(logs) else
          L("solve_zhang, çözücü günlüğünü log_path ile verilen dosyaya yazmıyor",
            "solve_zhang does not write the solver log to the file given by log_path"))


def run_gate(line, quiet=False):
    c = Checks(quiet)
    sha, nfiles = code_hash(line)
    try:
        (run_audit_gate if is_audit(line) else run_main_gate)(line, c)
    except Exception:
        c.add("X0", False, L("kapı beklenmeyen bir hatayla durdu: ", "the gate stopped with an unexpected error: ") + short_exc())
    ok_all = bool(c.items) and all(x["ok"] for x in c.items)
    return {"line": line, "ok": ok_all, "checks": c.items, "code_sha": sha, "nfiles": nfiles}


def record_path(line):
    return os.path.join(kitlib.LEDGER, "gate_%s.json" % line)


def valid_record(line, key=None):
    """Is there a signed, passing gate record for the code as it is now?"""
    rec = kitlib.read_json(record_path(line))
    if not rec or not kitlib.signature_ok(rec, key):
        return None
    if not rec.get("ok") or rec.get("code_sha") != code_hash(line)[0]:
        return None
    return rec


def main(argv):
    import argparse
    ap = argparse.ArgumentParser(description="Erdos #643 gate test")
    ap.add_argument("--line", choices=LINES, required=True)
    ap.add_argument("--json", action="store_true", help="print the result as JSON (quiet)")
    a = ap.parse_args(argv[1:])
    res = run_gate(a.line, quiet=a.json)
    saved = kitlib.save_signed(record_path(a.line), res)
    if a.json:
        print(json.dumps(res, ensure_ascii=False))
    else:
        n_ok = sum(x["ok"] for x in res["checks"])
        print("-" * 60)
        print(L("KAPI %s: %s  (%d/%d kontrol geçti)", "GATE %s: %s  (%d/%d checks passed)") % (
            a.line, (L("GEÇTİ", "PASSED") if res["ok"] else L("KALDI", "FAILED")), n_ok, len(res["checks"])))
        if not saved:
            print(L("Not: bu çalıştırma kayda geçmedi (imza anahtarı yok). Kullanıcı kit kökünde\n"
                    "     ./durum çalıştırdığında kapı yeniden ve kayıtlı olarak çalışır.",
                    "Note: this run was not recorded (no signing key). The gate runs again, recorded,\n"
                    "      when the user runs ./durum in the kit root."))
    return 0 if res["ok"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
