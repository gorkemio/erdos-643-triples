"""Core utilities for STEP H2 structured counterexample hunt.

Provides:
- Independent evaluation of avoidance, |E|, |shadow(H)|, |D(H)|, and V(H) = 2|E| - |shadow| - |D|.
- Fast incremental hypergraph state (FastHypergraph) for exact 1-edge/2-edge/swap scans.
- Exact hypergraph isomorphism checking and canonical invariant signatures.
- Witness JSON I/O and the urgent V > 0 protocol handler.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

ROOT = Path(__file__).resolve().parents[2]
WITNESS_DIR = ROOT / "witnesses"
RESULTS_DIR = Path(__file__).resolve().parent / "results"
VERIFY_PY = ROOT / "tools" / "verify.py"
PY_BIN = ROOT / "py"


def normalize_edges(edges: Iterable[Sequence[int]]) -> List[Tuple[int, int, int]]:
    """Return sorted list of sorted 3-tuples."""
    return sorted({tuple(sorted(int(v) for v in e)) for e in edges})


def check_avoiding(n: int, edges: Sequence[Sequence[int]]) -> Tuple[bool, Optional[str]]:
    """Check strictly from PROBLEM.md section 1 whether a 3-uniform family is avoiding."""
    masks: List[int] = []
    seen: Set[int] = set()
    for e in edges:
        if len(e) != 3:
            return False, f"edge {e} does not have size 3"
        a, b, c = int(e[0]), int(e[1]), int(e[2])
        if not (0 <= a < n and 0 <= b < n and 0 <= c < n):
            return False, f"edge {e} vertex out of [0, {n})"
        if a == b or b == c or a == c:
            return False, f"edge {e} has repeated vertex"
        m = (1 << a) | (1 << b) | (1 << c)
        if m in seen:
            return False, f"duplicate edge {sorted((a, b, c))}"
        seen.add(m)
        masks.append(m)

    unions: Dict[int, Tuple[int, int]] = {}
    k = len(masks)
    for i in range(k):
        mi = masks[i]
        for j in range(i + 1, k):
            mj = masks[j]
            if mi & mj:
                continue
            u = mi | mj
            if u in unions:
                return False, f"forbidden configuration on union mask {u}"
            unions[u] = (mi, mj)
    return True, None


def eval_stats(n: int, edges: Sequence[Sequence[int]]) -> Tuple[int, int, int, int]:
    """Compute (|E|, |shadow(H)|, |D(H)|, V(H)) strictly from PROBLEM.md section 8."""
    fam = {tuple(sorted((int(e[0]), int(e[1]), int(e[2])))) for e in edges}
    shadow: Set[Tuple[int, int]] = set()
    pair_third: Dict[Tuple[int, int], List[int]] = defaultdict(list)
    for a, b, c in fam:
        shadow.add((a, b))
        shadow.add((a, c))
        shadow.add((b, c))
        pair_third[(a, b)].append(c)
        pair_third[(a, c)].append(b)
        pair_third[(b, c)].append(a)

    dset: Set[Tuple[int, int]] = set()
    for vs in pair_third.values():
        if len(vs) >= 2:
            vs_sorted = sorted(vs)
            for i in range(len(vs_sorted)):
                x = vs_sorted[i]
                for j in range(i + 1, len(vs_sorted)):
                    dset.add((x, vs_sorted[j]))

    e_cnt = len(fam)
    s_cnt = len(shadow)
    d_cnt = len(dset)
    return e_cnt, s_cnt, d_cnt, 2 * e_cnt - s_cnt - d_cnt


def verify_with_tool(path: Path) -> Tuple[bool, str]:
    """Run ./py tools/verify.py --stats on a JSON file."""
    proc = subprocess.run(
        [str(PY_BIN), str(VERIFY_PY), "--stats", str(path)],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    out = (proc.stdout + "\n" + proc.stderr).strip()
    ok = proc.returncode == 0 and proc.stdout.lstrip().startswith("[ OK ]")
    return ok, out


def save_family_json(
    path: Path,
    n: int,
    edges: Sequence[Sequence[int]],
    method: str,
    found_by: str = "agent",
    date: str = "2026-11-24",
    extra: Optional[dict] = None,
) -> Path:
    """Write a witness-format JSON file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    norm = [list(e) for e in normalize_edges(edges)]
    payload = {
        "n": int(n),
        "t": 3,
        "edges": norm,
        "found_by": found_by,
        "method": method,
        "date": date,
    }
    if extra:
        payload.update(extra)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    return path


def handle_potential_counterexample(
    n: int, edges: Sequence[Sequence[int]], method: str
) -> Optional[Path]:
    """Urgent V > 0 protocol: validate, save to witnesses/, verify via tools/verify.py."""
    ok, why = check_avoiding(n, edges)
    if not ok:
        return None
    e_cnt, s_cnt, d_cnt, v_val = eval_stats(n, edges)
    if v_val <= 0:
        return None

    fname = WITNESS_DIR / f"t3_n{n}_agent_{e_cnt}.json"
    if fname.exists():
        # Never overwrite an existing witness file; choose an unused suffix only if needed.
        raise RuntimeError(f"Refusing to overwrite existing witness file {fname}")
    save_family_json(fname, n, edges, method=method, found_by="agent", date="2026-11-24")
    tool_ok, out = verify_with_tool(fname)
    if not tool_ok:
        fname.unlink(missing_ok=True)
        raise RuntimeError(f"Urgent V>0 verification FAILED and file deleted:\n{out}")
    print(f"\n!!! URGENT V>0 VERIFIED COUNTEREXAMPLE: {fname} !!!")
    print(f"n={n}, |E|={e_cnt}, |shadow|={s_cnt}, |D|={d_cnt}, V={v_val}")
    print(out)
    return fname


class FastHypergraph:
    """Incremental 3-uniform hypergraph evaluator for exact local neighborhoods.

    Maintains:
    - active edge set (by edge index)
    - exact avoidance via 6-set union counts
    - exact shadow counts per pair
    - exact D(H) multiplicity counts per pair
    """

    def __init__(self, n: int, edges: Sequence[Sequence[int]] = ()):
        self.n = n
        self.all_edges: List[Tuple[int, int, int]] = list(combinations(range(n), 3))
        self.num_all_edges = len(self.all_edges)
        self.edge_to_idx: Dict[Tuple[int, int, int], int] = {
            e: i for i, e in enumerate(self.all_edges)
        }
        self.all_pairs: List[Tuple[int, int]] = list(combinations(range(n), 2))
        self.num_pairs = len(self.all_pairs)
        self.pair_to_idx: Dict[Tuple[int, int], int] = {
            p: i for i, p in enumerate(self.all_pairs)
        }

        # Precompute lookup tables for pair index from two distinct vertices
        self.pair_id: List[List[int]] = [[-1] * n for _ in range(n)]
        for idx, (u, v) in enumerate(self.all_pairs):
            self.pair_id[u][v] = idx
            self.pair_id[v][u] = idx

        # Precompute per-edge metadata
        self.edge_mask: List[int] = []
        self.edge_subpairs: List[Tuple[Tuple[int, int], Tuple[int, int], Tuple[int, int]]] = []
        for a, b, c in self.all_edges:
            self.edge_mask.append((1 << a) | (1 << b) | (1 << c))
            self.edge_subpairs.append(
                (
                    (self.pair_id[a][b], c),
                    (self.pair_id[a][c], b),
                    (self.pair_id[b][c], a),
                )
            )

        # State
        self.in_H: List[bool] = [False] * self.num_all_edges
        self.active_edges: Set[int] = set()
        self.pair_third: List[Set[int]] = [set() for _ in range(self.num_pairs)]
        self.shadow_size: int = 0
        self.d_mult: List[int] = [0] * self.num_pairs
        self.d_size: int = 0
        self.union_count: Dict[int, int] = defaultdict(int)
        self.violations: int = 0

        for e in edges:
            t = tuple(sorted((int(e[0]), int(e[1]), int(e[2]))))
            self.add_edge(self.edge_to_idx[t])

    @property
    def e_count(self) -> int:
        return len(self.active_edges)

    @property
    def V(self) -> int:
        return 2 * len(self.active_edges) - self.shadow_size - self.d_size

    def current_edges(self) -> List[Tuple[int, int, int]]:
        return sorted(self.all_edges[i] for i in self.active_edges)

    def add_edge(self, idx: int) -> None:
        if self.in_H[idx]:
            return
        m = self.edge_mask[idx]
        uc = self.union_count
        em = self.edge_mask
        for other in self.active_edges:
            if (em[other] & m) == 0:
                u = em[other] | m
                c = uc[u]
                if c >= 1:
                    self.violations += 1
                uc[u] = c + 1

        self.in_H[idx] = True
        self.active_edges.add(idx)

        pt = self.pair_third
        dm = self.d_mult
        pid = self.pair_id
        for p, v in self.edge_subpairs[idx]:
            s = pt[p]
            if not s:
                self.shadow_size += 1
            else:
                pid_v = pid[v]
                for w in s:
                    q = pid_v[w]
                    if dm[q] == 0:
                        self.d_size += 1
                    dm[q] += 1
            s.add(v)

    def remove_edge(self, idx: int) -> None:
        if not self.in_H[idx]:
            return
        self.in_H[idx] = False
        self.active_edges.remove(idx)

        m = self.edge_mask[idx]
        uc = self.union_count
        em = self.edge_mask
        for other in self.active_edges:
            if (em[other] & m) == 0:
                u = em[other] | m
                c = uc[u]
                if c >= 2:
                    self.violations -= 1
                if c == 1:
                    del uc[u]
                else:
                    uc[u] = c - 1

        pt = self.pair_third
        dm = self.d_mult
        pid = self.pair_id
        for p, v in self.edge_subpairs[idx]:
            s = pt[p]
            s.remove(v)
            if not s:
                self.shadow_size -= 1
            else:
                pid_v = pid[v]
                for w in s:
                    q = pid_v[w]
                    dm[q] -= 1
                    if dm[q] == 0:
                        self.d_size -= 1

    def can_add_avoiding(self, idx: int) -> bool:
        """Fast check whether adding idx keeps violations == 0 (assumes currently avoiding)."""
        if self.in_H[idx]:
            return False
        m = self.edge_mask[idx]
        uc = self.union_count
        em = self.edge_mask
        for other in self.active_edges:
            if (em[other] & m) == 0:
                if uc.get(em[other] | m, 0) >= 1:
                    return False
        return True

    def delta_v_add(self, idx: int) -> int:
        """Compute change in V if edge idx were added (without mutating state)."""
        ds = 0
        new_d: Set[int] = set()
        pt = self.pair_third
        dm = self.d_mult
        pid = self.pair_id
        for p, v in self.edge_subpairs[idx]:
            s = pt[p]
            if not s:
                ds += 1
            else:
                pid_v = pid[v]
                for w in s:
                    q = pid_v[w]
                    if dm[q] == 0:
                        new_d.add(q)
        return 2 - ds - len(new_d)

    def delta_v_remove(self, idx: int) -> int:
        """Compute change in V if edge idx were removed (without mutating state)."""
        ds = 0
        lost_d_counts: Dict[int, int] = {}
        pt = self.pair_third
        dm = self.d_mult
        pid = self.pair_id
        for p, v in self.edge_subpairs[idx]:
            s = pt[p]
            if len(s) == 1:
                ds -= 1
            else:
                pid_v = pid[v]
                for w in s:
                    if w == v:
                        continue
                    q = pid_v[w]
                    lost_d_counts[q] = lost_d_counts.get(q, 0) + 1
        dd = 0
        for q, cnt in lost_d_counts.items():
            if dm[q] == cnt:
                dd -= 1
        return -2 - ds - dd


# --- Isomorphism utilities (for non-empty V=0 deduplication on n <= 14) ---

def active_support(edges: Sequence[Tuple[int, int, int]]) -> Tuple[int, List[Tuple[int, int, int]]]:
    """Compress edges onto their non-isolated vertices 0..k-1."""
    verts = sorted({v for e in edges for v in e})
    mp = {v: i for i, v in enumerate(verts)}
    comp = sorted(tuple(sorted((mp[a], mp[b], mp[c]))) for a, b, c in edges)
    return len(verts), comp


def vertex_invariant_signature(k: int, edges: Sequence[Tuple[int, int, int]]) -> Tuple:
    """Compute a strong isomorphism invariant on the support hypergraph."""
    deg = [0] * k
    codeg = [[0] * k for _ in range(k)]
    for a, b, c in edges:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
        codeg[a][b] += 1
        codeg[b][a] += 1
        codeg[a][c] += 1
        codeg[c][a] += 1
        codeg[b][c] += 1
        codeg[c][b] += 1
    v_sigs = tuple(sorted((deg[v], tuple(sorted(codeg[v]))) for v in range(k)))
    return (k, len(edges), v_sigs)


def are_isomorphic_support(
    k1: int, edges1: Sequence[Tuple[int, int, int]],
    k2: int, edges2: Sequence[Tuple[int, int, int]],
) -> bool:
    """Exact isomorphism check between two support-compressed 3-uniform hypergraphs."""
    if k1 != k2 or len(edges1) != len(edges2):
        return False
    if vertex_invariant_signature(k1, edges1) != vertex_invariant_signature(k2, edges2):
        return False
    k = k1
    if k == 0:
        return True

    def build_info(edges: Sequence[Tuple[int, int, int]]):
        deg = [0] * k
        codeg = [[0] * k for _ in range(k)]
        eset = set(edges)
        for a, b, c in edges:
            deg[a] += 1
            deg[b] += 1
            deg[c] += 1
            codeg[a][b] += 1
            codeg[b][a] += 1
            codeg[a][c] += 1
            codeg[c][a] += 1
            codeg[b][c] += 1
            codeg[c][b] += 1
        # 2-step Weisfeiler-Leman style vertex colors
        colors = [(deg[v], tuple(sorted(codeg[v]))) for v in range(k)]
        for _ in range(2):
            new_colors = []
            for v in range(k):
                nbr = tuple(sorted((codeg[v][u], colors[u]) for u in range(k) if u != v))
                new_colors.append((colors[v], nbr))
            colors = new_colors
        return deg, codeg, eset, colors

    deg1, codeg1, eset1, col1 = build_info(edges1)
    deg2, codeg2, eset2, col2 = build_info(edges2)
    if Counter(col1) != Counter(col2):
        return False

    # Order vertices of H1 by rarest color class first, then highest degree
    col_counts = Counter(col1)
    order = sorted(range(k), key=lambda v: (col_counts[col1[v]], -deg1[v], v))
    candidates_by_col: Dict[object, List[int]] = defaultdict(list)
    for u in range(k):
        candidates_by_col[col2[u]].append(u)

    # Precompute triples in H1 indexed by their latest vertex in `order`
    pos_in_order = {v: i for i, v in enumerate(order)}
    triples_at_step: List[List[Tuple[int, int, int]]] = [[] for _ in range(k)]
    for a, b, c in edges1:
        mx = max(pos_in_order[a], pos_in_order[b], pos_in_order[c])
        triples_at_step[mx].append((a, b, c))

    mapping = [-1] * k
    used = [False] * k

    def backtrack(step: int) -> bool:
        if step == k:
            return True
        v = order[step]
        for u in candidates_by_col[col1[v]]:
            if used[u]:
                continue
            # Check codegree consistency with already-mapped vertices
            ok = True
            for prev_step in range(step):
                pv = order[prev_step]
                pu = mapping[pv]
                if codeg1[v][pv] != codeg2[u][pu]:
                    ok = False
                    break
            if not ok:
                continue
            mapping[v] = u
            # Check triples that become fully mapped at this step
            for a, b, c in triples_at_step[step]:
                ma, mb, mc = mapping[a], mapping[b], mapping[c]
                t = (ma, mb, mc)
                if t[0] > t[1]:
                    t = (t[1], t[0], t[2])
                if t[1] > t[2]:
                    t = (t[0], t[2], t[1])
                if t[0] > t[1]:
                    t = (t[1], t[0], t[2])
                if t not in eset2:
                    ok = False
                    break
            if not ok:
                mapping[v] = -1
                continue
            used[u] = True
            if backtrack(step + 1):
                return True
            used[u] = False
            mapping[v] = -1
        return False

    return backtrack(0)


def describe_k5_structure(n: int, edges: Sequence[Tuple[int, int, int]]) -> str:
    """Check if edges form a union of K_5 cliques (partial linear space) or describe structure."""
    eset = set(normalize_edges(edges))
    if not eset:
        return "empty"
    # Find all K_5 cliques present in H
    verts = sorted({v for e in eset for v in e})
    k5_blocks: List[Tuple[int, ...]] = []
    # Quick filter: vertices in a K_5 have degree >= 6
    deg = Counter()
    for a, b, c in eset:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
    cand_verts = [v for v in verts if deg[v] >= 6]
    covered_by_k5: Set[Tuple[int, int, int]] = set()
    for blk in combinations(cand_verts, 5):
        tris = list(combinations(blk, 3))
        if all(t in eset for t in tris):
            k5_blocks.append(blk)
            covered_by_k5.update(tris)
    if k5_blocks and covered_by_k5 == eset:
        # Check pairwise intersections
        inter_sizes = Counter()
        for i in range(len(k5_blocks)):
            si = set(k5_blocks[i])
            for j in range(i + 1, len(k5_blocks)):
                inter_sizes[len(si & set(k5_blocks[j]))] += 1
        v_used = len(verts)
        deg_blocks = Counter()
        for blk in k5_blocks:
            for v in blk:
                deg_blocks[v] += 1
        bdeg_hist = dict(sorted(Counter(deg_blocks.values()).items()))
        return (
            f"exact union of {len(k5_blocks)} K_5 blocks on {v_used}/{n} active vertices "
            f"(intersections={dict(inter_sizes)}, vertex_block_deg={bdeg_hist})"
        )
    k5_note = f"{len(k5_blocks)} K_5 blocks covering {len(covered_by_k5)}/{len(eset)} edges" if k5_blocks else "0 K_5 blocks"
    dvals = sorted(deg.values(), reverse=True)
    return f"{len(eset)} edges on {len(verts)}/{n} active verts; {k5_note}; max_deg={dvals[0]}, min_act_deg={dvals[-1]}"


def selftest() -> None:
    """Cross-verify FastHypergraph and eval_stats against tools/verify.py."""
    sys.path.insert(0, str(ROOT / "tools"))
    import verify as tv

    for fn in ["t3_n6_construction.json", "t3_n8_construction.json", "t3_n9_agent_30.json", "t3_n21_construction_210.json"]:
        p = WITNESS_DIR / fn
        with open(p, encoding="utf-8") as f:
            w = json.load(f)
        n, edges = w["n"], w["edges"]
        ok1, _ = check_avoiding(n, edges)
        ok2, _, _ = tv.check(n, 3, edges)
        assert ok1 == ok2 == True, fn
        e1, s1, d1, v1 = eval_stats(n, edges)
        e2, s2, d2 = tv.zhang_stats(n, edges)
        assert (e1, s1, d1) == (e2, s2, d2), (fn, (e1, s1, d1), (e2, s2, d2))
        assert v1 == 2 * e2 - s2 - d2

    # Test FastHypergraph incremental add/remove/delta on n=9
    import random
    rng = random.Random(42)
    fh = FastHypergraph(9)
    for _ in range(300):
        idx = rng.randrange(fh.num_all_edges)
        if fh.in_H[idx]:
            dv = fh.delta_v_remove(idx)
            old_v = fh.V
            fh.remove_edge(idx)
            assert fh.V - old_v == dv, (fh.V, old_v, dv)
        else:
            can = fh.can_add_avoiding(idx) if fh.violations == 0 else None
            dv = fh.delta_v_add(idx)
            old_v = fh.V
            fh.add_edge(idx)
            assert fh.V - old_v == dv, (fh.V, old_v, dv)
            if can is not None:
                assert can == (fh.violations == 0)
        # Periodically cross-check full state
        if rng.random() < 0.25:
            cur = fh.current_edges()
            e1, s1, d1, v1 = eval_stats(9, cur)
            assert (fh.e_count, fh.shadow_size, fh.d_size, fh.V) == (e1, s1, d1, v1)
            ok, _ = check_avoiding(9, cur)
            assert ok == (fh.violations == 0)

    print("[ OK ] core.py selftest passed 100% against tools/verify.py!")


if __name__ == "__main__":
    selftest()
