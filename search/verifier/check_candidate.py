#!/usr/bin/env python3
"""Independent candidate verification, schema check, and isomorphism checker for Step H1.

Usage:
  ./py search/verifier/check_candidate.py FILE.json [--compare OTHER1.json OTHER2.json ...]

All mathematical validity checks defer to tools/verify.py as the single source of truth;
this script additionally checks AGENTS.md Section 6 JSON schema compliance, degree
invariants, star+matching isomorphism (Lemma 6 and exact permutation search), and
pairwise hypergraph isomorphism for n <= 25.
"""
import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb
import os
import re
import sys

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from tools.verify import check, construct, furedi_bound, zhang_stats  # noqa: E402

DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
REQUIRED_AGENT_KEYS = ("n", "t", "edges", "found_by", "method", "date")


def normalize_edges(edges):
    """Return sorted tuple of sorted 3-tuples."""
    return tuple(sorted(tuple(sorted(int(v) for v in e)) for e in edges))


def compute_invariants(n, edge_tuples):
    """Compute structural invariants used for fast non-isomorphism filtering and diagnostics."""
    deg = [0] * n
    codeg = Counter()
    for a, b, c in edge_tuples:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
        codeg[(a, b)] += 1
        codeg[(a, c)] += 1
        codeg[(b, c)] += 1

    deg_seq = tuple(sorted(deg, reverse=True))
    codeg_hist = tuple(sorted(Counter(codeg.values()).items()))

    # Vertex signature: (deg[v], sorted tuple of codegrees incident to v, sorted multiset of edge degree-multisets)
    vert_sigs = []
    edge_deg_multisets_per_v = [[] for _ in range(n)]
    for a, b, c in edge_tuples:
        et = tuple(sorted((deg[a], deg[b], deg[c]), reverse=True))
        edge_deg_multisets_per_v[a].append(et)
        edge_deg_multisets_per_v[b].append(et)
        edge_deg_multisets_per_v[c].append(et)

    for v in range(n):
        inc_codeg = tuple(
            sorted(
                (codeg[(min(v, u), max(v, u))] for u in range(n) if u != v),
                reverse=True,
            )
        )
        inc_edge_types = tuple(sorted(edge_deg_multisets_per_v[v]))
        vert_sigs.append((deg[v], inc_codeg, inc_edge_types))

    return {
        "degrees_by_vertex": deg,
        "degree_sequence": deg_seq,
        "max_degree": deg_seq[0] if n > 0 else 0,
        "min_degree": deg_seq[-1] if n > 0 else 0,
        "full_star_degree": comb(n - 1, 2) if n >= 3 else 0,
        "codegree_histogram": codeg_hist,
        "vertex_signatures": vert_sigs,
        "sorted_vertex_signatures": tuple(sorted(vert_sigs)),
    }


def are_isomorphic_3uniform(n, edges1, edges2):
    """Exact isomorphism check between two 3-uniform hypergraphs on [n]."""
    if len(edges1) != len(edges2):
        return False, None

    set1 = set(edges1)
    set2 = set(edges2)
    if set1 == set2:
        return True, list(range(n))

    inv1 = compute_invariants(n, edges1)
    inv2 = compute_invariants(n, edges2)
    if (
        inv1["degree_sequence"] != inv2["degree_sequence"]
        or inv1["codegree_histogram"] != inv2["codegree_histogram"]
        or inv1["sorted_vertex_signatures"] != inv2["sorted_vertex_signatures"]
    ):
        return False, None

    sigs1 = inv1["vertex_signatures"]
    sigs2 = inv2["vertex_signatures"]

    # Group vertices by refined signature
    sig_to_v2 = {}
    for v2, s in enumerate(sigs2):
        sig_to_v2.setdefault(s, []).append(v2)

    # Order vertices of H1 by smallest candidate bucket first, then highest degree
    order1 = sorted(
        range(n),
        key=lambda v: (len(sig_to_v2[sigs1[v]]), -inv1["degrees_by_vertex"][v], v),
    )
    pos_in_order = [0] * n
    for idx, v in enumerate(order1):
        pos_in_order[v] = idx

    # Pre-bucket edges of H1 by the maximum index in order1 so constraints check immediately
    edges_at_step = [[] for _ in range(n)]
    non_edges_check_pairs = [[] for _ in range(n)]
    for idx in range(n):
        v = order1[idx]
        for i in range(idx):
            for j in range(i + 1, idx):
                u, w = order1[i], order1[j]
                e = tuple(sorted((u, w, v)))
                if e in set1:
                    edges_at_step[idx].append((u, w))
                else:
                    non_edges_check_pairs[idx].append((u, w))

    mapping = [-1] * n
    used2 = [False] * n

    def backtrack(idx):
        if idx == n:
            return True
        v1 = order1[idx]
        req_edges = edges_at_step[idx]
        req_non_edges = non_edges_check_pairs[idx]
        for v2 in sig_to_v2[sigs1[v1]]:
            if used2[v2]:
                continue
            # Check all induced triples among already-mapped vertices
            valid = True
            for u1, w1 in req_edges:
                u2, w2 = mapping[u1], mapping[w1]
                a, b, c = sorted((u2, w2, v2))
                if (a, b, c) not in set2:
                    valid = False
                    break
            if not valid:
                continue
            for u1, w1 in req_non_edges:
                u2, w2 = mapping[u1], mapping[w1]
                a, b, c = sorted((u2, w2, v2))
                if (a, b, c) in set2:
                    valid = False
                    break
            if not valid:
                continue

            mapping[v1] = v2
            used2[v2] = True
            if backtrack(idx + 1):
                return True
            used2[v2] = False
            mapping[v1] = -1
        return False

    if backtrack(0):
        return True, mapping
    return False, None


def check_schema(path, data, edge_count, require_agent=False):
    """Validate AGENTS.md Section 6 witness JSON format and filename rules."""
    issues = []
    for k in REQUIRED_AGENT_KEYS:
        if k not in data:
            issues.append(f"missing key '{k}'")

    if data.get("t") != 3:
        issues.append(f"expected t == 3, got {data.get('t')!r}")

    found_by = data.get("found_by")
    if require_agent and found_by != "agent":
        issues.append(f"expected found_by == 'agent', got {found_by!r}")
    elif found_by not in ("agent", "kit", "construction"):
        issues.append(f"unexpected found_by == {found_by!r}")

    method = data.get("method")
    if not isinstance(method, str) or not method.strip():
        issues.append("'method' must be a non-empty string")
    else:
        if any(ord(ch) > 127 for ch in method):
            issues.append("'method' contains non-ASCII characters (must be English)")

    date_val = data.get("date")
    if date_val is not None:
        if not isinstance(date_val, str) or not DATE_RE.match(date_val):
            issues.append(f"'date' must match YYYY-MM-DD, got {date_val!r}")

    norm_path = os.path.normpath(path)
    parts = norm_path.split(os.sep)
    if "witnesses" in parts and found_by == "agent":
        expected_name = f"t3_n{data.get('n')}_agent_{edge_count}.json"
        actual_name = os.path.basename(norm_path)
        if actual_name != expected_name:
            issues.append(
                f"witnesses/ filename mismatch: got '{actual_name}', expected '{expected_name}'"
            )

    return issues


def analyze_file(path, compare_paths=None, require_agent=False):
    with open(path, encoding="utf-8") as f:
        data = json.load(f)

    n = data.get("n")
    t = data.get("t")
    edges = data.get("edges")

    ok, m, why = check(n, t, edges)
    print(f"=== Candidate Check: {path} ===")
    if not ok:
        print(f"VALIDITY: FAIL ({why})")
        return 1

    fb = furedi_bound(n, t)
    e_cnt, shadow_cnt, d_cnt = zhang_stats(n, edges)
    norm_e = normalize_edges(edges)
    inv = compute_invariants(n, norm_e)

    rel = "==" if m == fb else (">" if m > fb else "<")
    print(f"VALIDITY: OK (n={n}, t={t}, |F|={m} {rel} YE({n})={fb})")
    print(
        f"ZHANG_STATS: |E|={e_cnt}, |shadow|={shadow_cnt}, |D|={d_cnt}, "
        f"2|E|-|shadow|-|D|={2 * e_cnt - shadow_cnt - d_cnt}"
    )
    print(
        f"DEGREES: max={inv['max_degree']} (C({n-1},2)={inv['full_star_degree']}), "
        f"min={inv['min_degree']}, seq={list(inv['degree_sequence'])}"
    )

    schema_issues = check_schema(path, data, m, require_agent=require_agent)
    if schema_issues:
        print("SCHEMA: ISSUES -> " + "; ".join(schema_issues))
    else:
        print("SCHEMA: OK")

    # Star + matching comparison
    sm_edges = normalize_edges(construct(n, 3))
    has_full_star = inv["max_degree"] == inv["full_star_degree"]
    if m == fb:
        iso_sm, mapping = are_isomorphic_3uniform(n, norm_e, sm_edges)
        print(
            f"STAR_MATCHING_CHECK (|F|==YE({n})): has_full_star={has_full_star}, "
            f"isomorphic_to_star_matching={iso_sm}"
        )
        if has_full_star and not iso_sm:
            print("WARNING: Unexpected state (Lemma 6 implies full star at YE(n) is star+matching)!")
    else:
        print(f"FULL_STAR_VERTEX_PRESENT: {has_full_star}")

    if compare_paths:
        for other_path in compare_paths:
            with open(other_path, encoding="utf-8") as f2:
                other_data = json.load(f2)
            ok2, m2, _ = check(other_data.get("n"), other_data.get("t"), other_data.get("edges"))
            if not ok2 or other_data.get("n") != n:
                print(f"COMPARE {other_path}: different n or invalid")
                continue
            other_norm = normalize_edges(other_data["edges"])
            iso, _ = are_isomorphic_3uniform(n, norm_e, other_norm)
            print(f"COMPARE {other_path}: |F|={m2}, isomorphic={iso}")

    return 0


def main():
    parser = argparse.ArgumentParser(description="Verify candidate family and check isomorphism.")
    parser.add_argument("path", help="Path to candidate JSON file")
    parser.add_argument("--compare", nargs="*", default=[], help="Other JSON files to test isomorphism against")
    parser.add_argument("--agent", action="store_true", help="Enforce strict AGENTS.md Section 6 agent schema")
    args = parser.parse_args()
    sys.exit(analyze_file(args.path, args.compare, require_agent=args.agent))


if __name__ == "__main__":
    main()
