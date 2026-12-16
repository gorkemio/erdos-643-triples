# Exact Analysis of [Z26] Theorem 1.3 for `n <= 8` (and `n = 9` Check)

All code and data in `search/hunt_exact/` study the inequality of [Z26] Theorem 1.3:
$$V(H) = 2|E(H)| - |\partial H| - |D(H)| \le 0$$
for avoiding 3-uniform hypergraphs $H$ on $[n] = \{0, \dots, n-1\}$, strictly from the definitions in `PROBLEM.md` §§1, 8. No inequality or bound from `[HMY26]` or `[Z26]` is ever used as a constraint.

## Exact Method

1. **Support-size decomposition (exact):** Removing isolated vertices preserves avoidance, $|E(H)|$, $|\partial H|$, $|D(H)|$, and $V(H)$. Thus the isomorphism classes of non-empty avoiding families on $[n]$ with $V(H) \ge 0$ are in exact bijection with the disjoint union over $s \in \{3, \dots, n\}$ of the isomorphism classes of **full-support** ($\deg_H(v) \ge 1$ for all $v \in [s]$) avoiding families on $[s]$ with $V(H) \ge 0$, each padded with $n - s$ isolated vertices.
2. **Exact HiGHS 0-1 ILP (`exact_ilp.py`, `enum_full_support.py`):**
   - Binary edge variables $x_e \in \{0, 1\}$, continuous 6-subset partition indicators $y_q \in [0, 1]$ encoding avoidance, and binary shadow/$D$-set indicators $s_p, d_p \in \{0, 1\}$ with exact lower-bound linking rows.
   - Because the minimum feasible values of $s_p, d_p$ for any binary $x$ equal the exact indicators of $\partial H$ and $D(H)$, the constraint $2\sum x_e - \sum s_p - \sum d_p \ge 0$ is feasible in $(s, d)$ if and only if $V(H) \ge 0$.
   - Certified $G_k$ rows from `ledger/LOGBOOK.md` (`g_3(6)=11, g_3(7)=17, g_3(8)=23, g_3(9)=30`) and optional elementary $D$-set co-degree identities $\sum_{\{x,y\} \subseteq [n]\setminus\{a,b\}} d_{x,y} \ge r \cdot c_{a,b} - r(r+1)/2$ ($r \in \{1, 2\}$, following from $\binom{m}{2} \ge rm - r(r+1)/2$ for every integer $m \ge 0$, independent of avoidance and `[Z26]`).
   - Exact iterative orbit blocking via no-good cuts until HiGHS proves `INFEASIBLE` (`mip_rel_gap = mip_abs_gap = 0`, `threads = 2`).
3. **Independent cross-checks:**
   - Exhaustive brute-force enumeration of ALL avoiding families for $n = 3, 4, 5$ ($2^{\binom{n}{3}}$ families) and $n = 6$ (all $255{,}878$ non-empty avoiding families) in `test_and_bench.py`.
   - Direct plain ILP (no extra $D$-set identities) verification on $n = 7$ (full-support enumeration) and $n = 8$ (`|E| >= 13, V >= 0` proved `INFEASIBLE` in 66.11 s).
   - Every saved family in `results/` verified via `./py tools/verify.py --stats`.

## Complete Exact Results (`n = 3..8`)

| `n` | Max `|E|` with `V>=0`, non-empty | Non-empty `V=0` iso classes | Completeness | Full-support `V>=0` classes (solve time / nodes) | Max `V` (full support) | Max `V` (non-`K_5`-union, non-empty) |
|---:|---:|---:|---|---|---:|---:|
| 3 | none (infeasible) | 0 | **COMPLETE** (ILP + brute) | 0 (0.004 s / 0) | -1 (`K_3`, E=1) | -1 (`K_3`, E=1) |
| 4 | none (infeasible) | 0 | **COMPLETE** (ILP + brute) | 0 (0.001 s / 0) | -2 (2 edges, E=2) | -1 (`K_3`+iso, E=1) |
| 5 | 10 (`K_5`) | 1 | **COMPLETE** (ILP + brute) | 1 (0.06 s / 5) | 0 (`K_5`, E=10) | -1 (`K_3`+2 iso, E=1; full-supp `T_{3,2}`, E=6) |
| 6 | 10 (`K_5`+1 iso) | 2 | **COMPLETE** (ILP + brute) | 1 (0.18 s / 117) | 0 (`T_{3,3}`, E=9) | 0 (`T_{3,3}`, E=9) |
| 7 | 12 (`T_{3,4}`) | 3 | **COMPLETE** (ILP) | 1 (2.55 s / 5,285; plain 4.16 s / 10,301) | 0 (`T_{3,4}`, E=12) | 0 (`T_{3,4}`, E=12; `T_{3,3}`+iso, E=9) |
| 8 | 12 (`T_{3,4}`+1 iso) | 3 | **COMPLETE** (ILP) | 0 (267.16 s / 283,386) | **-1** (`T_{3,5}`, E=15; `K_5 ⊔ K_3`, E=11) | 0 (`T_{3,4}`+iso, E=12; `T_{3,3}`+2 iso, E=9) |

### Atomic Full-Support `V = 0` Equality Classes (`s <= 8`)

Every non-empty avoiding family with $V(H) \ge 0$ on $n \le 8$ has $V(H) = 0$ and is isomorphic to one of exactly **three** full-support atoms plus $n - s$ isolated vertices:
1. **`K_5` (`s = 5`)**: all 10 triples on 5 vertices (`|E|=10, |shadow|=10, |D|=10, V=0`, deg seq `[6^5]`).
2. **`T_{3,3} = K_{3,3}^{(2,1)}` (`s = 6`)**: vertex partition $A \sqcup B$ with $|A|=3, |B|=3$, all triples with 2 vertices in $A$ and 1 in $B$ (`|E|=9, |shadow|=12, |D|=6, V=0`, deg seq `[6^3, 3^3]`, intersecting hence trivially avoiding).
3. **`T_{3,4} = K_{3,4}^{(2,1)}` (`s = 7`)**: vertex partition $A \sqcup B$ with $|A|=3, |B|=4$, all triples with 2 vertices in $A$ and 1 in $B$ (`|E|=12, |shadow|=15, |D|=9, V=0`, deg seq `[8^3, 3^4]`, intersecting hence trivially avoiding).
   - In general, $T_{3,k}$ has $|E|=3k, |\partial H|=3+3k, |D|=3+\binom{k}{2}$, so $V(T_{3,k}) = -(k-3)(k-4)/2$, achieving $V = 0$ iff $k \in \{3, 4\}$ and $V = -1$ at $k \in \{2, 5\}$.

### `n = 9` Check

- Two `K_5` blocks sharing 1 vertex (`results/n9_v0_2K5_share1_e20.json`) is verified avoiding with `|E|=20, |shadow|=20, |D|=20, V=0` (full support).
- Exhaustive nearby perturbations of `2*K_5` on `n = 9`: `+1` edge (16/64 avoiding, best `V = -5`), `-1` edge (best `V = -2`), `1-for-1` swap (368 avoiding, best `V = -4`), `+2` edges (72 avoiding, best `V = -8`).
- Exact ILP feasibility check for `n = 9, |E| >= 21, V >= 0` (`G_{6..9}`, 2 threads, 240 s limit): `TIME_LIMIT` at 85,912 nodes with no feasible solution found (status: unknown / open for exact proof at `n = 9`).
