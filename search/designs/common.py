"""Core utilities, combinatorial designs, and exact HiGHS completion engine for Erdos #643 (t=3)."""

import json
import os
import subprocess
import sys
import time
from itertools import combinations
from math import comb

import highspy


def ye_bound(n):
    """Return star+matching lower bound YE(n) = C(n-1, 2) + floor((n-1)/3)."""
    return comb(n - 1, 2) + (n - 1) // 3


def star_matching_edges(n, center=0):
    """Return star+matching family on [n] centered at `center`."""
    others = [v for v in range(n) if v != center]
    edges = [tuple(sorted((center, a, b))) for a, b in combinations(others, 2)]
    for i in range(0, len(others) - 2, 3):
        edges.append(tuple(sorted((others[i], others[i + 1], others[i + 2]))))
    return sorted(edges)


def check_avoiding(n, edges):
    """Fast check that `edges` is a valid avoiding 3-uniform family on [n]."""
    seen = set()
    masks = []
    for e in edges:
        if len(e) != 3:
            return False, "edge not of size 3"
        t = tuple(sorted(e))
        if t[0] < 0 or t[2] >= n or len(set(t)) != 3:
            return False, f"invalid edge {t}"
        if t in seen:
            return False, f"duplicate edge {t}"
        seen.add(t)
        masks.append((1 << t[0]) | (1 << t[1]) | (1 << t[2]))
    unions = set()
    m = len(masks)
    for i in range(m):
        mi = masks[i]
        for j in range(i + 1, m):
            mj = masks[j]
            if (mi & mj) == 0:
                u = mi | mj
                if u in unions:
                    return False, "forbidden configuration"
                unions.add(u)
    return True, None


def degree_sequence(n, edges):
    """Return descending vertex degree sequence of a 3-uniform family on [n]."""
    deg = [0] * n
    for a, b, c in edges:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
    return sorted(deg, reverse=True)


def is_star_matching(n, edges):
    """Return True if family has a full star vertex of degree C(n-1, 2)."""
    if not edges:
        return False
    return degree_sequence(n, edges)[0] == comb(n - 1, 2)


def save_witness_json(path, n, edges, method, date="2026-11-24"):
    """Save family in AGENTS.md section 6 JSON format."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    data = {
        "n": int(n),
        "t": 3,
        "edges": [sorted(int(x) for x in e) for e in sorted(edges)],
        "found_by": "agent",
        "method": method,
        "date": date,
    }
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f)
    return path


def verify_with_tool(path):
    """Run ./py tools/verify.py on `path` and return (ok, stdout)."""
    res = subprocess.run(
        ["./py", "tools/verify.py", "--stats", path],
        capture_output=True,
        text=True,
        check=False,
    )
    out = (res.stdout + res.stderr).strip()
    return out.startswith("[ OK ]"), out


# ---------------------------------------------------------------------------
# Finite field arithmetic and classical designs
# ---------------------------------------------------------------------------

def _gf4_ops():
    """Return addition and multiplication tables for GF(4) = {0, 1, 2, 3} with x^2+x+1=0."""
    # 0=0, 1=1, 2=w, 3=w+1
    add = [
        [0, 1, 2, 3],
        [1, 0, 3, 2],
        [2, 3, 0, 1],
        [3, 2, 1, 0],
    ]
    mul = [
        [0, 0, 0, 0],
        [0, 1, 2, 3],
        [0, 2, 3, 1],
        [0, 3, 1, 2],
    ]
    return add, mul


def pg2_4():
    """Construct PG(2, 4): 21 points and 21 lines of size 5, plus geometric subsets."""
    add, mul = _gf4_ops()
    # Canonical projective points: first nonzero coordinate is 1
    pts = []
    for x in range(4):
        for y in range(4):
            for z in range(4):
                if (x, y, z) == (0, 0, 0):
                    continue
                if x == 1 or (x == 0 and y == 1) or (x == 0 and y == 0 and z == 1):
                    pts.append((x, y, z))
    assert len(pts) == 21
    pt_idx = {p: i for i, p in enumerate(pts)}

    lines = []
    for a, b, c in pts:
        line = []
        for idx, (x, y, z) in enumerate(pts):
            val = add[add[mul[a][x]][mul[b][y]]][mul[c][z]]
            if val == 0:
                line.append(idx)
        assert len(line) == 5
        lines.append(tuple(sorted(line)))
    assert len(lines) == 21

    # Geometric subsets of PG(2,4):
    # 1) Baer subplane PG(2,2): points with coordinates in GF(2) = {0, 1}
    baer = [i for i, (x, y, z) in enumerate(pts) if x in (0, 1) and y in (0, 1) and z in (0, 1)]
    assert len(baer) == 7

    # 2) Hyperoval (6 points, no 3 collinear): conic x*y + z^2 = 0 plus nucleus (0,0,1)
    # Wait: check y*z + x^2 = 0 -> (0,1,0), (0,0,1), (1,1,1), (1,2,3), (1,3,2), plus nucleus (1,0,0)
    conic = []
    for i, (x, y, z) in enumerate(pts):
        if add[mul[y][z]][mul[x][x]] == 0:
            conic.append(i)
    # Find nucleus (point whose lines with conic points are all tangents)
    hyperoval = list(conic)
    for i in range(21):
        if i in hyperoval:
            continue
        ok = True
        for line in lines:
            cnt = sum(1 for p in hyperoval + [i] if p in line)
            if cnt > 2:
                ok = False
                break
        if ok:
            hyperoval.append(i)
            break
    assert len(hyperoval) == 6

    # 3) Hermitian unital: x^3 + y^3 + z^3 = 0 over GF(4) (a^3 = 1 for nonzero a, 0 for 0)
    # Actually x^3 + y^3 + z^3 = 0 has 9 points in PG(2,4), each line meets in 1 or 3 pts
    unital = []
    for i, (x, y, z) in enumerate(pts):
        cube = lambda v: 0 if v == 0 else 1
        if add[add[cube(x)][cube(y)]][cube(z)] == 0:
            unital.append(i)
    assert len(unital) == 9

    return {
        "n": 21,
        "points": pts,
        "lines": lines,
        "baer": sorted(baer),
        "hyperoval": sorted(hyperoval),
        "unital": sorted(unital),
    }


def ag2_4():
    """Construct AG(2, 4): 16 points, 20 lines of size 4 grouped into 5 parallel classes."""
    add, mul = _gf4_ops()
    pts = [(x, y) for x in range(4) for y in range(4)]
    pt_idx = {p: i for i, p in enumerate(pts)}
    pclasses = []
    # 4 slope classes y = m*x + b
    for m in range(4):
        cls = []
        for b in range(4):
            line = tuple(sorted(pt_idx[(x, add[mul[m][x]][b])] for x in range(4)))
            cls.append(line)
        pclasses.append(cls)
    # Vertical lines x = c
    vcls = []
    for c in range(4):
        line = tuple(sorted(pt_idx[(c, y)] for y in range(4)))
        vcls.append(line)
    pclasses.append(vcls)
    lines = [l for cls in pclasses for l in cls]
    assert len(lines) == 20
    return {"n": 16, "points": pts, "lines": lines, "parallel_classes": pclasses}


def ag2_5():
    """Construct AG(2, 5): 25 points, 30 lines of size 5 grouped into 6 parallel classes."""
    pts = [(x, y) for x in range(5) for y in range(5)]
    pt_idx = {p: i for i, p in enumerate(pts)}
    pclasses = []
    for m in range(5):
        cls = []
        for b in range(5):
            line = tuple(sorted(pt_idx[(x, (m * x + b) % 5)] for x in range(5)))
            cls.append(line)
        pclasses.append(cls)
    vcls = []
    for c in range(5):
        line = tuple(sorted(pt_idx[(c, y)] for y in range(5)))
        vcls.append(line)
    pclasses.append(vcls)
    lines = [l for cls in pclasses for l in cls]
    assert len(lines) == 30
    return {"n": 25, "points": pts, "lines": lines, "parallel_classes": pclasses}


def pg2_3():
    """Construct PG(2, 3): 13 points and 13 lines of size 4."""
    pts = []
    for x in range(3):
        for y in range(3):
            for z in range(3):
                if (x, y, z) == (0, 0, 0):
                    continue
                if x == 1 or (x == 0 and y == 1) or (x == 0 and y == 0 and z == 1):
                    pts.append((x, y, z))
    assert len(pts) == 13
    lines = []
    for a, b, c in pts:
        line = tuple(sorted(i for i, (x, y, z) in enumerate(pts) if (a * x + b * y + c * z) % 3 == 0))
        assert len(line) == 4
        lines.append(line)
    assert len(lines) == 13
    return {"n": 13, "points": pts, "lines": lines}


def blocks_to_edges(blocks, use_star_for_large=True):
    """Convert pairwise-|B_i cap B_j|<=1 blocks to an avoiding 3-uniform edge list via Lemma 5."""
    edges = set()
    for b in blocks:
        b = sorted(b)
        k = len(b)
        if k < 3:
            continue
        if k <= 5:
            for tri in combinations(b, 3):
                edges.add(tri)
        elif use_star_for_large:
            # Place star+matching on block b
            for tri in star_matching_edges(k, center=0):
                edges.add(tuple(sorted((b[tri[0]], b[tri[1]], b[tri[2]]))))
    return sorted(edges)


def puncture_blocks(n_orig, blocks, delete_pts):
    """Delete `delete_pts` from ground set [n_orig], relabeling survivors to [n_new]."""
    del_set = set(delete_pts)
    survivors = [p for p in range(n_orig) if p not in del_set]
    remap = {old: new for new, old in enumerate(survivors)}
    new_blocks = []
    for b in blocks:
        nb = tuple(sorted(remap[p] for p in b if p not in del_set))
        if len(nb) >= 2:
            new_blocks.append(nb)
    return len(survivors), new_blocks


# ---------------------------------------------------------------------------
# Exact HiGHS completion / restricted-pool optimization engine
# ---------------------------------------------------------------------------

def filter_compatible_candidates(n, fixed_edges, candidate_edges=None):
    """Return candidate triples individually compatible with avoiding family `fixed_edges`.

    Also returns `fixed_unions` (set of 6-bit masks already having a disjoint fixed pair).
    """
    fixed_set = set(tuple(sorted(e)) for e in fixed_edges)
    fixed_masks = [(1 << a) | (1 << b) | (1 << c) for a, b, c in fixed_set]
    fixed_unions = set()
    mf = len(fixed_masks)
    for i in range(mf):
        mi = fixed_masks[i]
        for j in range(i + 1, mf):
            mj = fixed_masks[j]
            if (mi & mj) == 0:
                fixed_unions.add(mi | mj)

    if candidate_edges is None:
        pool = [e for e in combinations(range(n), 3) if e not in fixed_set]
    else:
        pool = [tuple(sorted(e)) for e in candidate_edges if tuple(sorted(e)) not in fixed_set]
        pool = sorted(set(pool))

    compat = []
    for e in pool:
        me = (1 << e[0]) | (1 << e[1]) | (1 << e[2])
        ok = True
        for mf_mask in fixed_masks:
            if (me & mf_mask) == 0:
                if (me | mf_mask) in fixed_unions:
                    ok = False
                    break
        if ok:
            compat.append(e)
    return compat, fixed_unions


def exact_complete(
    n,
    fixed_edges,
    candidate_edges=None,
    time_limit=30.0,
    threads=2,
    verbose=False,
    max_cand_vars=None,
    mip_rel_gap=0.0,
    forbid_full_star=False,
):
    """Solve exact 0-1 ILP with HiGHS to maximize |fixed_edges| + |chosen subset of candidates|.

    Returns dict with keys: status, edges, added, total, upper_bound, n_compat, elapsed.
    """
    t0 = time.time()
    fixed_list = sorted(set(tuple(sorted(e)) for e in fixed_edges))
    compat, fixed_unions = filter_compatible_candidates(n, fixed_list, candidate_edges)
    if max_cand_vars is not None and len(compat) > max_cand_vars:
        return {
            "status": "SKIPPED_TOO_LARGE",
            "edges": fixed_list,
            "added": 0,
            "total": len(fixed_list),
            "upper_bound": None,
            "n_compat": len(compat),
            "elapsed": time.time() - t0,
        }
    if not compat:
        return {
            "status": "OPTIMAL",
            "edges": fixed_list,
            "added": 0,
            "total": len(fixed_list),
            "upper_bound": len(fixed_list),
            "n_compat": 0,
            "elapsed": time.time() - t0,
        }

    fixed_masks = [(1 << a) | (1 << b) | (1 << c) for a, b, c in fixed_list]
    cand_masks = [(1 << a) | (1 << b) | (1 << c) for a, b, c in compat]
    nc = len(compat)

    # Map each 6-set mask U -> lists of fc candidates and cc candidate pairs
    fc_by_u = {}
    for ci, cm in enumerate(cand_masks):
        for fm in fixed_masks:
            if (cm & fm) == 0:
                u = cm | fm
                # u cannot be in fixed_unions because compat was filtered
                fc_by_u.setdefault(u, []).append(ci)

    cc_by_u = {}
    pairwise_conflicts = []
    for i in range(nc):
        mi = cand_masks[i]
        for j in range(i + 1, nc):
            mj = cand_masks[j]
            if (mi & mj) == 0:
                u = mi | mj
                if u in fixed_unions:
                    pairwise_conflicts.append((i, j))
                else:
                    cc_by_u.setdefault(u, []).append((i, j))

    # Build HiGHS model
    h = highspy.Highs()
    h.setOptionValue("output_flag", bool(verbose))
    h.setOptionValue("threads", int(threads))
    h.setOptionValue("time_limit", float(time_limit))
    if mip_rel_gap > 0:
        h.setOptionValue("mip_rel_gap", float(mip_rel_gap))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)

    # Add binary x_0..x_{nc-1}
    inf = highspy.kHighsInf
    h.addVars(nc, [0.0] * nc, [1.0] * nc)
    for i in range(nc):
        h.changeColCost(i, 1.0)
        h.changeColIntegrality(i, highspy.HighsVarType.kInteger)

    # Optional: forbid full star vertex (deg(v) <= C(n-1,2) - 1)
    if forbid_full_star:
        max_deg = comb(n - 1, 2) - 1
        fdeg = [0] * n
        for a, b, c in fixed_list:
            fdeg[a] += 1
            fdeg[b] += 1
            fdeg[c] += 1
        inc = [[] for _ in range(n)]
        for ci, (a, b, c) in enumerate(compat):
            inc[a].append(ci)
            inc[b].append(ci)
            inc[c].append(ci)
        for v in range(n):
            rhs = max_deg - fdeg[v]
            if rhs < 0:
                # Already has full star in fixed_edges
                return {
                    "status": "INFEASIBLE",
                    "edges": fixed_list,
                    "added": 0,
                    "total": len(fixed_list),
                    "upper_bound": None,
                    "n_compat": nc,
                    "elapsed": time.time() - t0,
                }
            if inc[v] and len(inc[v]) > rhs:
                h.addRow(-inf, float(rhs), len(inc[v]), inc[v], [1.0] * len(inc[v]))

    # Pairwise conflicts where U already has a fixed-fixed pair: x_i + x_j <= 1
    for i, j in pairwise_conflicts:
        h.addRow(-inf, 1.0, 2, [i, j], [1.0, 1.0])

    # Constraints for every 6-set U not in fixed_unions
    all_u = set(fc_by_u.keys()) | set(cc_by_u.keys())
    next_var = nc
    aux_pairs = []  # collect auxiliary y_p variables to batch add
    deferred_rows = []

    for u in all_u:
        fcs = fc_by_u.get(u, ())
        ccs = cc_by_u.get(u, ())
        nf = len(fcs)
        np = len(ccs)
        if nf + np <= 1:
            continue
        if np == 0:
            # Pure clique among fixed-cand pairs: sum_{c in fcs} x_c <= 1
            h.addRow(-inf, 1.0, nf, list(fcs), [1.0] * nf)
        elif np == 1:
            i, j = ccs[0]
            if nf >= 2:
                h.addRow(-inf, 1.0, nf, list(fcs), [1.0] * nf)
            # If x_i = x_j = 1, none of fcs can be 1: sum(fcs) + x_i + x_j <= 2
            if nf >= 1:
                cols = list(fcs) + [i, j]
                h.addRow(-inf, 2.0, len(cols), cols, [1.0] * len(cols))
        else:
            # np >= 2: introduce continuous y_p in [0, 1] with y_p >= x_i + x_j - 1
            # and sum_{c in fcs} x_c + sum_{p in ccs} y_p <= 1
            y_indices = []
            for i, j in ccs:
                yi = next_var
                next_var += 1
                aux_pairs.append((yi, i, j))
                y_indices.append(yi)
            deferred_rows.append((list(fcs) + y_indices, 1.0))

    if aux_pairs:
        n_aux = len(aux_pairs)
        h.addVars(n_aux, [0.0] * n_aux, [1.0] * n_aux)
        # x_i + x_j - y_p <= 1
        for yi, i, j in aux_pairs:
            h.addRow(-inf, 1.0, 3, [i, j, yi], [1.0, 1.0, -1.0])
        for cols, rhs in deferred_rows:
            h.addRow(-inf, rhs, len(cols), cols, [1.0] * len(cols))

    h.run()
    mstat = h.getModelStatus()
    info = h.getInfo()
    sol = h.getSolution()

    chosen = []
    if len(sol.col_value) >= nc and info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible:
        for i in range(nc):
            if sol.col_value[i] > 0.5:
                chosen.append(compat[i])

    full_edges = sorted(fixed_list + chosen)
    ok, why = check_avoiding(n, full_edges)
    if not ok:
        raise RuntimeError(f"ILP returned invalid family: {why}")

    ub = None
    if info.mip_dual_bound < 1e20:
        ub = len(fixed_list) + int(info.mip_dual_bound + 1e-6)

    status_map = {
        highspy.HighsModelStatus.kOptimal: "OPTIMAL",
        highspy.HighsModelStatus.kTimeLimit: "TIME_LIMIT",
        highspy.HighsModelStatus.kInfeasible: "INFEASIBLE",
    }
    return {
        "status": status_map.get(mstat, str(mstat)),
        "edges": full_edges,
        "added": len(chosen),
        "total": len(full_edges),
        "upper_bound": ub,
        "n_compat": nc,
        "n_aux": len(aux_pairs),
        "n_conflicts": len(pairwise_conflicts),
        "elapsed": time.time() - t0,
    }


if __name__ == "__main__":
    # Quick self-test of constructions and exact_complete
    p = pg2_4()
    e21 = blocks_to_edges(p["lines"])
    ok, why = check_avoiding(21, e21)
    assert ok and len(e21) == 210, (ok, len(e21), why)

    a5 = ag2_5()
    e25 = blocks_to_edges(a5["lines"])
    ok, why = check_avoiding(25, e25)
    assert ok and len(e25) == 300, (ok, len(e25), why)

    a4 = ag2_4()
    e16 = blocks_to_edges(a4["lines"])
    ok, why = check_avoiding(16, e16)
    assert ok and len(e16) == 80, (ok, len(e16), why)

    p3 = pg2_3()
    e13 = blocks_to_edges(p3["lines"])
    ok, why = check_avoiding(13, e13)
    assert ok and len(e13) == 52, (ok, len(e13), why)

    # Test exact_complete on 5-block in n=6 (should complete 10 -> 11)
    res = exact_complete(6, list(combinations(range(5), 3)))
    assert res["status"] == "OPTIMAL" and res["total"] == 11, res

    # Test exact_complete on empty n=6 (should get 11)
    res2 = exact_complete(6, [])
    assert res2["status"] == "OPTIMAL" and res2["total"] == 11, res2

    print("common.py selftest PASSED")
