# Mathematical Formulation and Correctness Notes (`lineA_ilp`)

This document is a self-contained mathematical description of the Line A 0-1 integer linear programming (ILP) model for Erdos #643 (`t = 3`). It can be read without inspecting any source code. All definitions and lemmas are taken exclusively from `PROBLEM.md` (sections 1, 4, and 5).

---

## 1. Problem Definition

Let $n \ge 3$ and $[n] = \{0, 1, \dots, n - 1\}$. Denote by $E_n = \binom{[n]}{3}$ the set of all 3-element subsets (triples) of $[n]$. A **family** is a subset $F \subseteq E_n$.

A **forbidden configuration** in $F$ consists of four triples $A, B, C, D \in F$ such that:
$$A \cap B = \emptyset, \qquad C \cap D = \emptyset, \qquad A \cup B = C \cup D, \qquad \{A, B\} \ne \{C, D\}.$$
(Notice that if $A = C$ then $B = (A \cup B) \setminus A = (C \cup D) \setminus C = D$, so $\{A, B\} \ne \{C, D\}$ automatically implies that $A, B, C, D$ are four pairwise distinct triples.)

A family $F$ is **avoiding** if it contains no forbidden configuration. The target extremal number is:
$$g_3(n) = \max \{ |F| : F \subseteq E_n \text{ is avoiding} \}.$$

**Local characterization (`PROBLEM.md` section 1).** Every 6-element subset $S \in \binom{[n]}{6}$ admits exactly $\frac{1}{2}\binom{6}{3} = 10$ unordered partitions into two disjoint triples. Write
$$\mathcal{P}(S) = \bigl\{ \{A, B\} \subseteq E_n : A \cap B = \emptyset,\; A \cup B = S \bigr\}, \qquad |\mathcal{P}(S)| = 10.$$
Then $F \subseteq E_n$ is avoiding if and only if, for every $S \in \binom{[n]}{6}$, at most one partition $\{A, B\} \in \mathcal{P}(S)$ has both $A \in F$ and $B \in F$.

(For $n \in \{3, 4, 5\}$, $\binom{[n]}{6} = \emptyset$, so no disjoint pair of triples exists; every family is avoiding and $g_3(n) = \binom{n}{3}$.)

---

## 2. Mathematical Description of the Plain Model

### 2.1 Variables

1. **Edge selection variables (binary):** For every triple $e \in E_n$,
   $$x_e \in \{0, 1\},$$
   where $x_e = 1$ represents $e \in F$ and $x_e = 0$ represents $e \notin F$. There are $\binom{n}{3}$ binary variables.

2. **Auxiliary disjoint-pair variables (continuous):** For every 6-element subset $S \in \binom{[n]}{6}$ and every unordered partition $p = \{A, B\} \in \mathcal{P}(S)$,
   $$y_p \in [0, 1].$$
   Since every unordered pair of disjoint triples uniquely determines its 6-element union $S = A \cup B$, there are $10 \binom{n}{6}$ auxiliary variables. Because $y_p$ is continuous rather than integer, the branch-and-bound tree branches exclusively on the $\binom{n}{3}$ binary variables $x_e$; Section 3 proves that this mixed-integer model is still exact.

### 2.2 Objective Function

- In the maximization model (`solve_max`), the objective is:
  $$\max \sum_{e \in E_n} x_e.$$
- In the fixed-family check (`feasible_fixed`), and in `solve_exists` when $m \le 0$ or $n < 6$, the objective is identically $0$ (pure feasibility).
- In `solve_exists` for $n \ge 6$ and $m \ge 1$ (Step A2), the objective is $\min \sum_{S \in \binom{[n]}{6}} \sum_{p \in \mathcal{P}(S)} y_p$ with `mip_max_improving_sols = 1`, which preserves the exact feasible set while breaking LP dual degeneracy on $y_p$ and activating strong branching (see Section 6 for the equivalence proof).

### 2.3 Definition Constraints (Plain Model)

For every 6-element subset $S \in \binom{[n]}{6}$:

1. **Forward pair-linking constraints** ($10$ constraints per 6-subset):
   For every $p = \{A, B\} \in \mathcal{P}(S)$,
   $$x_A + x_B - y_p \le 1 \qquad (\text{equivalently, } y_p \ge x_A + x_B - 1). \tag{L}$$

2. **At-most-one-partition constraint** ($1$ constraint per 6-subset):
   $$\sum_{p \in \mathcal{P}(S)} y_p \le 1. \tag{A}$$

The **plain model** consists solely of the variable bounds $x_e \in \{0, 1\}$, $y_p \in [0, 1]$, the objective $\max \sum_{e \in E_n} x_e$, and constraints (L) and (A) over all $S \in \binom{[n]}{6}$. No additional constraints are added in `solve_max`.

---

## 3. Two-Way Proof: Plain Model Optimum Equals $g_3(n)$

**Claim.** Let $M_{\text{plain}}(n)$ denote the plain model above, and let $\mathrm{OPT}(M_{\text{plain}}(n))$ be its optimal objective value. Then:
1. A vector $x \in \{0, 1\}^{E_n}$ can be extended to a feasible solution $(x, y)$ of $M_{\text{plain}}(n)$ if and only if the corresponding family $F(x) = \{e \in E_n : x_e = 1\}$ is avoiding.
2. Consequently, $\mathrm{OPT}(M_{\text{plain}}(n)) = g_3(n)$.

**Proof.**

*Direction 1 ($\mathrm{OPT}(M_{\text{plain}}(n)) \ge g_3(n)$: every avoiding family is feasible).*
Let $F \subseteq E_n$ be any avoiding family. Define $x \in \{0, 1\}^{E_n}$ by $x_e = 1$ if $e \in F$ and $x_e = 0$ otherwise. For every $S \in \binom{[n]}{6}$ and every $p = \{A, B\} \in \mathcal{P}(S)$, define
$$y_p = x_A \cdot x_B \in \{0, 1\} \subseteq [0, 1].$$
We check both constraint groups:
- **Constraint (L):** If $x_A = x_B = 1$, then $y_p = 1$ and $x_A + x_B - y_p = 1 + 1 - 1 = 1 \le 1$. If at least one of $x_A, x_B$ is $0$, then $y_p = 0$ and $x_A + x_B - y_p \le 1 + 0 - 0 = 1$. Thus (L) holds for all $p$.
- **Constraint (A):** For a fixed 6-element subset $S$, $y_p = 1$ if and only if both triples of $p = \{A, B\}$ belong to $F$. Since $F$ is avoiding, the local characterization ensures that at most one $p \in \mathcal{P}(S)$ has both triples in $F$. Therefore $\sum_{p \in \mathcal{P}(S)} y_p \le 1$, so (A) holds.

Thus $(x, y)$ is feasible for $M_{\text{plain}}(n)$ with objective value $\sum_{e \in E_n} x_e = |F|$. Taking $F$ to be a maximum avoiding family gives $\mathrm{OPT}(M_{\text{plain}}(n)) \ge g_3(n)$.

*Direction 2 ($\mathrm{OPT}(M_{\text{plain}}(n)) \le g_3(n)$: every feasible solution encodes an avoiding family).*
Let $(x, y)$ be any feasible solution of $M_{\text{plain}}(n)$, with $x \in \{0, 1\}^{E_n}$ and $y_p \in [0, 1]$, and let $F = \{e \in E_n : x_e = 1\}$. Suppose for the sake of contradiction that $F$ is not avoiding. Then there exist four triples $A, B, C, D \in F$ with $A \cap B = \emptyset$, $C \cap D = \emptyset$, $A \cup B = C \cup D =: S$, and $\{A, B\} \ne \{C, D\}$.

Then $|S| = |A| + |B| = 6$, so $S \in \binom{[n]}{6}$, and $p_1 = \{A, B\}$ and $p_2 = \{C, D\}$ are two distinct partitions in $\mathcal{P}(S)$. Since $A, B, C, D \in F$, we have $x_A = x_B = x_C = x_D = 1$. Applying constraint (L) to $p_1$ and $p_2$ gives:
$$y_{p_1} \ge x_A + x_B - 1 = 1 + 1 - 1 = 1, \qquad y_{p_2} \ge x_C + x_D - 1 = 1 + 1 - 1 = 1.$$
Because $y_p \ge 0$ for all remaining $p \in \mathcal{P}(S) \setminus \{p_1, p_2\}$, summing over $\mathcal{P}(S)$ yields:
$$\sum_{p \in \mathcal{P}(S)} y_p \ge y_{p_1} + y_{p_2} \ge 1 + 1 = 2 > 1,$$
contradicting constraint (A) for $S$. Hence $F$ contains no forbidden configuration, i.e., $F$ is avoiding. Therefore $|F| = \sum_{e \in E_n} x_e \le g_3(n)$, and maximizing over all feasible solutions yields $\mathrm{OPT}(M_{\text{plain}}(n)) \le g_3(n)$.

Combining both directions gives $\mathrm{OPT}(M_{\text{plain}}(n)) = g_3(n)$. $\square$

**Remark (why upper linking constraints $y_p \le x_A, y_p \le x_B$ are unnecessary).**
The reverse inequalities $y_p \le x_A$ and $y_p \le x_B$ are not needed either for integer correctness or for LP relaxation strength. Indeed, if $(x, y) \in [0, 1]^{E_n} \times [0, 1]^{\mathcal{P}}$ satisfies (L) and (A), then replacing each $y_p$ by $y'_p = \max(0, x_A + x_B - 1)$ preserves (L), cannot increase $\sum_{p \in \mathcal{P}(S)} y_p$ (so preserves (A)), and automatically satisfies $0 \le y'_p \le \min(x_A, x_B) \le 1$ because $x_A, x_B \in [0, 1]$. Hence omitting $y_p \le x_A, y_p \le x_B$ leaves the projection onto $x$-space identical while eliminating $20\binom{n}{6}$ redundant rows.

---

## 4. Why the Forward Linking Direction ($A, B \in F \implies y_p = 1$) Is Essential

Constraint (L), $y_p \ge x_A + x_B - 1$, enforces the **forward implication**:
$$(x_A = 1 \text{ and } x_B = 1) \implies y_p = 1.$$

Suppose someone mistakenly replaced (L) with only the **reverse implication** ("if $y_p = 1$, then both $A$ and $B$ are selected"):
$$y_p \le x_A, \qquad y_p \le x_B.$$
Then the model would be completely broken: for **every** $x \in \{0, 1\}^{E_n}$ — including the complete hypergraph $x_e = 1$ for all $e \in E_n$, or the minimal forbidden configuration $F = \{\{0,1,2\}, \{3,4,5\}, \{0,1,3\}, \{2,4,5\}\}$ — setting $y_p = 0$ for all $p$ trivially satisfies:
- $0 = y_p \le x_A$ and $0 = y_p \le x_B$ (since $x_e \ge 0$), and
- $\sum_{p \in \mathcal{P}(S)} y_p = 0 \le 1$ (constraint (A)).

Because constraint (A) only bounds $\sum y_p$ from **above**, the solver can evade (A) by setting $y_p = 0$ unless a lower bound forces $y_p = 1$ whenever $x_A = x_B = 1$. That lower bound is precisely (L): $x_A + x_B - y_p \le 1$. Without it, the constraint $\sum_{p \in \mathcal{P}(S)} y_p \le 1$ forbids nothing at all, and the model would falsely accept every non-avoiding family (yielding optimum $\binom{n}{3}$ instead of $g_3(n)$).

---

## 5. Soundness of the $G_k$ Constraints

In `feasible_fixed(n, edges, known_g)` (for all applicable integer $k \in \text{known\_g}$ with $3 \le k \le n$) and conceptually in `solve_exists(n, m, known_g, ...)` (for all integer $k \in \text{known\_g}$ with $6 \le k \le n - 1$; see Section 6.1 for the LP-redundant $G_6$ omission and the equivalent Lemma 4 encoding of $G_{n-1}$), the induced-subhypergraph constraints are:
$$\sum_{\substack{e \in E_n \\ e \subseteq S}} x_e \le g_3(k) \qquad \forall S \in \binom{[n]}{k}. \tag{$G_k$}$$

**Claim (no avoiding family is cut off).** Whenever the supplied value `known_g[k]` satisfies $\text{known\_g}[k] \ge g_3(k)$ (in particular, when $\text{known\_g}[k] = g_3(k)$ is a certified exact value), every avoiding family $F \subseteq E_n$ satisfies all ($G_k$) constraints.

**Proof (`PROBLEM.md` Lemmas 1 and 2).**
Let $F \subseteq E_n$ be an avoiding family, and let $S \subseteq [n]$ be any $k$-element subset. Consider the induced subfamily
$$F[S] = \{ e \in F : e \subseteq S \}.$$
1. Since $F[S] \subseteq F$, any forbidden configuration in $F[S]$ would use four triples of $F$ and would therefore also be a forbidden configuration in $F$. Because $F$ is avoiding, $F[S]$ is avoiding (**Lemma 1**).
2. Every triple of $F[S]$ is contained in $S$. Choosing any bijection $\phi : S \to [k]$ maps $F[S]$ to a family $\phi(F[S]) \subseteq \binom{[k]}{3}$ of the same cardinality $|F[S]|$. Because disjointness, union, and distinctness of triples are preserved under bijections of the vertex set, $\phi(F[S])$ is avoiding on $[k]$.
3. By definition of $g_3(k)$ as the maximum cardinality of an avoiding family on $[k]$,
   $$|F[S]| = |\phi(F[S])| \le g_3(k) \le \text{known\_g}[k].$$
In variable form, $\sum_{e \subseteq S} x_e = |F[S]| \le \text{known\_g}[k]$ holds for every $S \in \binom{[n]}{k}$ (**Lemma 2**). Thus no avoiding family is excluded by ($G_k$). $\square$

**Remark (interaction with the plain LP relaxation for $k = 6$).**
For any 6-element subset $S$, every triple $e \in \binom{S}{3}$ belongs to exactly one complementary partition $p = \{e, S \setminus e\} \in \mathcal{P}(S)$. Summing the 10 linking constraints (L) over $p \in \mathcal{P}(S)$ and adding constraint (A) gives:
$$\sum_{e \in \binom{S}{3}} x_e = \sum_{\{A, B\} \in \mathcal{P}(S)} (x_A + x_B) \le 10 + \sum_{p \in \mathcal{P}(S)} y_p \le 11 = g_3(6).$$
Thus the $G_6$ bound $\sum_{e \subseteq S} x_e \le 11$ is already implied by the LP relaxation of the plain model. In `feasible_fixed`, $G_6$ is always emitted explicitly so any test bound in `known_g[6]` is enforced directly; in `solve_exists`, $G_6$ rows are omitted when $\text{known\_g}[6] \ge 11$ (where they are LP-redundant and slow down the solver) and emitted explicitly whenever $\text{known\_g}[6] < 11$ (see Section 6). For $k \ge 7$, $G_k$ strictly tightens the LP relaxation relative to the plain model.

---

## 6. Design Decisions and Equivalence Proofs for `solve_exists` (Step A2)

### 6.1 Final `solve_exists` Model (`m >= 1`)

In `solve_exists(n, m, known_g, threads, time_limit_s, log_path)`, we decide whether there exists an avoiding family $F \subseteq E_n$ with $|F| \ge m$ satisfying all supplied $G_k$ bounds ($6 \le k \le n - 1$). For $n \ge 3$ and $m \ge 1$, the model uses four mathematically equivalent refinements allowed by `PROBLEM.md` sections 4 and 5:

1. **Exact cardinality (`EXACT`, `PROBLEM.md` section 5):**
   $$\sum_{e \in E_n} x_e = m. \tag{E}$$
2. **Omission of LP-redundant $G_6$ rows when `known_g[6] >= 11`:**
   Explicit rows $\sum_{e \subseteq S} x_e \le \text{known\_g}[6]$ for $S \in \binom{[n]}{6}$ are omitted whenever $\text{known\_g}[6] \ge 11$ (and emitted unchanged if $\text{known\_g}[6] < 11$).
3. **Lemma 4 vertex-degree substitution for $G_{n-1}$ (`PROBLEM.md` sections 4 and 5):**
   Whenever $(n - 1) \in \text{known\_g}$ (and not already omitted as LP-redundant $G_6$ at $n = 7$), the $n$ dense rows of $G_{n-1}$ ($\sum_{e \subseteq [n] \setminus \{v\}} x_e \le \text{known\_g}[n - 1]$, each having $\binom{n-1}{3}$ nonzeros) are replaced by the $n$ sparser vertex-degree lower bounds:
   $$\deg(v) = \sum_{\substack{e \in E_n \\ v \in e}} x_e \ge m - \text{known\_g}[n - 1] \qquad \forall v \in [n], \tag{D}$$
   each having only $\binom{n-1}{2}$ nonzeros (for $n = 9$: $28$ vs. $56$ nonzeros per row; for $n = 10$: $36$ vs. $84$ nonzeros per row). All other supplied $G_k$ bounds with $6 \le k \le n - 2$ (in particular $G_7$ for $n = 9$, and $G_7, G_8$ for $n = 10$) are emitted explicitly as standard ($G_k$) rows.
4. **Auxiliary pair-pressure objective with immediate stop on first feasible solution:**
   Instead of a zero objective, the model minimizes
   $$\min \sum_{S \in \binom{[n]}{6}} \sum_{p \in \mathcal{P}(S)} y_p, \tag{O}$$
   with HiGHS option `mip_max_improving_sols = 1`. (When $n < 6$, there are no $y_p$ variables, so the objective is identically $0$. When $m \le 0$, `solve_exists` falls back to $\sum_e x_e \ge m$ with a zero objective so negative $m$ still accepts the empty family.)

`SORT` ($\deg(0) \ge \deg(1) \ge \dots \ge \deg(n - 1)$) is **not** enabled because it breaks HiGHS's built-in $S_n$ symmetry detection and degrades performance severely (Section 6.3). `feasible_fixed` and `solve_max` are completely unchanged from Step A1.

---

### 6.2 Proofs That Each Change Leaves the Decision Unchanged

Let $\mathcal{F}_{\text{orig}}(n, m, \text{known\_g})$ be the set of avoiding families $F \subseteq E_n$ satisfying $|F| \ge m$ and $|F[S]| \le \text{known\_g}[k]$ for every $k \in \text{known\_g}$ with $6 \le k \le n - 1$ and every $S \in \binom{[n]}{k}$. Let $\mathcal{M}_{\text{A2}}(n, m, \text{known\_g})$ denote the Step A2 model above (for $n \ge 3, m \ge 1$).

**Theorem (Equivalence of `solve_exists`).**
$\mathcal{M}_{\text{A2}}(n, m, \text{known\_g})$ is feasible if and only if $\mathcal{F}_{\text{orig}}(n, m, \text{known\_g}) \ne \emptyset$. Moreover, every integer feasible solution $(x, y)$ of $\mathcal{M}_{\text{A2}}$ decodes to a family $F(x) \in \mathcal{F}_{\text{orig}}(n, m, \text{known\_g})$ of size $m$.

**Proof.** We establish each of the four steps in turn.

1. **Soundness of `EXACT` (constraint (E)).**
   - If $F \in \mathcal{F}_{\text{orig}}$ has $|F| \ge m \ge 1$, delete $|F| - m$ arbitrary triples from $F$ to obtain $F' \subseteq F$ with $|F'| = m$. By Lemma 1 (`PROBLEM.md` section 4), $F'$ is avoiding. For every $k$-subset $S$, $F'[S] \subseteq F[S]$, so $|F'[S]| \le |F[S]| \le \text{known\_g}[k]$. Hence $F'$ satisfies (L), (A), (E), and all ($G_k$) bounds.
   - Conversely, every $F'$ with $|F'| = m$ trivially satisfies $|F'| \ge m$.

2. **Exact LP-redundancy of $G_6$ when $\text{known\_g}[6] \ge 11$.**
   Let $(x, y) \in [0, 1]^{E_n} \times [0, 1]^{\mathcal{P}}$ satisfy (L) and (A). As shown in Section 5, for every 6-element subset $S \in \binom{[n]}{6}$, the 10 complementary partitions $p = \{A, B\} \in \mathcal{P}(S)$ partition $\binom{S}{3}$ into 10 disjoint pairs. Summing (L) over $p \in \mathcal{P}(S)$ and adding (A) yields:
   $$\sum_{e \in \binom{S}{3}} x_e = \sum_{\{A, B\} \in \mathcal{P}(S)} (x_A + x_B) \le 10 + \sum_{p \in \mathcal{P}(S)} y_p \le 11 \le \text{known\_g}[6].$$
   Therefore, omitting $G_6$ when $\text{known\_g}[6] \ge 11$ leaves both the LP relaxation polytope and the integer feasible set completely unchanged.

3. **Exact algebraic equivalence of Lemma 4 (D) and $G_{n-1}$ under `EXACT` (E).**
   Fix any vertex $v \in [n]$. Every triple $e \in E_n$ either contains $v$ or is a subset of $[n] \setminus \{v\}$, and these two cases are disjoint. Therefore, for **every** real vector $x \in \mathbb{R}^{E_n}$ satisfying (E) ($\sum_{e \in E_n} x_e = m$),
   $$\sum_{e \subseteq [n] \setminus \{v\}} x_e + \sum_{e \ni v} x_e = \sum_{e \in E_n} x_e = m \implies \sum_{e \subseteq [n] \setminus \{v\}} x_e = m - \sum_{e \ni v} x_e.$$
   Consequently,
   $$\sum_{e \subseteq [n] \setminus \{v\}} x_e \le \text{known\_g}[n - 1] \iff \sum_{e \ni v} x_e \ge m - \text{known\_g}[n - 1].$$
   Thus replacing $G_{n-1}$ by (D) preserves the **exact same LP relaxation polytope** and the **exact same integer feasible set** (no solutions are added or removed).

4. **Invariance under the auxiliary objective (O) and `mip_max_improving_sols = 1`.**
   Changing the objective from $0$ to $\min \sum_p y_p$ does not alter any constraint or variable bound, so the feasible region is identical.
   - *Infeasible case:* No feasible integer solution exists, so `mip_max_improving_sols = 1` never triggers. HiGHS terminates with `kInfeasible` only when every branch-and-bound node is proved infeasible under the same exact tolerances (`mip_rel_gap = 0.0`, `mip_abs_gap = 0.0`, default feasibility/integrality tolerances), returning `"INFEASIBLE"`.
   - *Feasible case:* Because $y_p \in [0, 1]$ is bounded, the objective is finite on every feasible point. As soon as HiGHS finds a single feasible integer solution $(x, y)$, `mip_max_improving_sols = 1` halts search with `kSolutionLimit` (or `kOptimal` if optimality is certified simultaneously). `solve_exists` verifies primal feasibility, integrality of every $x_e$ within $10^{-5}$, and $|F(x)| = m$, and returns `"FEASIBLE"` with $F(x)$.

Combining (1)–(4), `solve_exists` returns `"FEASIBLE"` with a valid avoiding family of size $m$ if and only if $\mathcal{F}_{\text{orig}} \ne \emptyset$, and `"INFEASIBLE"` if and only if $\mathcal{F}_{\text{orig}} = \emptyset$. $\square$

**Why $\min \sum_p y_p$ accelerates HiGHS.**
Under a zero objective (Step A1), HiGHS performs zero strong branching (`0` strong-branching LP iterations) and zero pseudocost guidance, and the $10\binom{n}{6}$ continuous auxiliary variables $y_p$ suffer massive LP degeneracy whenever $\sum_{p \in \mathcal{P}(S)} \max(0, x_A + x_B - 1) < 1$. Assigning cost $+1$ to each $y_p$ uniquely pins $y_p^* = \max(0, x_A^* + x_B^* - 1)$ at every LP optimum, preserves full $S_n$ symmetry (so HiGHS still detects all $n - 1$ symmetry generators), and gives strong branching a direct measure of how much setting $x_e = 1$ increases disjoint-pair conflict pressure toward violating (A).

---

### 6.3 Empirical Justification (Step A2 Benchmarks)

All candidates were benchmarked on the same machine with HiGHS 1.16.0 (`threads = 4`, `mip_rel_gap = 0`, `mip_abs_gap = 0`, default numerical tolerances) on `(n=8, m=24, known_g={6:11, 7:17})` and `(n=9, m=31, known_g={7:17, 8:23})` (plus `{6:11, 7:17, 8:23}` matching the kit call):

- **Baseline (Step A1: zero obj, $\ge m$, all $G_k$):**
  - `(8, 24, G6+G7)`: `2.00 s`, `2,542` nodes.
  - `(9, 31, G7+G8)`: `TIME_LIMIT` at `240.00 s` (`111,296` nodes, `186` open, `96.62%` explored).
  - `(9, 31, G6+G7+G8)`: `TIME_LIMIT` at `240.01 s` (`96,006` nodes, `655` open, `75.86%` explored; prior 8-thread ledger run took `747.30 s`, `472,015` nodes).
- **Selected Step A2 model (`min sum y_p`, `EXACT`, drop $G_6 \ge 11$, Lemma 4 for $G_{n-1}$, keep $G_k$ for $7 \le k \le n-2$):**
  - `(8, 24, G6+G7)`: `1.99–2.00 s`, `1,324` nodes (almost half the nodes).
  - `(9, 31, G7+G8)` and `(9, 31, G6+G7+G8)`: **solved completely to `INFEASIBLE` in `80.21–80.38 s` / `80.31 s`, `29,034` nodes (`0` open, `0` restarts)** — more than **3x faster** than the 4-thread baseline on `{7, 8}` and roughly **9.3x faster** (with **16.3x fewer nodes**) than the 8-thread Step A1 ledger run on `{6, 7, 8}`.
  - Multi-seed completion check on `(9, 31, G7+G8)` (`threads = 4`): `random_seed = 0`: `80.21–80.38 s` (`29,034` nodes); `random_seed = 1`: `128.74 s` (`44,636` nodes); `random_seed = 2`: `180.43 s` (`53,195` nodes) — all three seeds finish well within `240 s` (mean `129.8 s`), confirming the speedup is structural rather than a single-seed artifact.
  - Feasible queries `(7, 17)`, `(8, 23)`, `(9, 30)`: solved in `<= 0.01 s` (`0` B&B nodes).
- **Rejected alternatives:**
  - *Auxiliary-variable-free 4-tuple formulation ($x_A + x_B + x_C + x_D \le 3$):* weaker LP relaxation; `19.69 s` (`44,617` nodes) on `(8, 24)` — nearly 10x slower.
  - *`SORT` ($\deg(0) \ge \dots \ge \deg(n-1)$):* destroys HiGHS symmetry detection; `10.87 s` (`12,581` nodes) on `(8, 24)` and only `1.01%` explored in `30 s` on `(9, 31)`.
  - *Keeping $G_6$ alongside `min sum y_p` + `EXACT` + Lemma 4:* regressed `(8, 24)` to `2.19 s` (`1,963` nodes) and `(9, 31)` from `80.38 s` to `182.98 s` (`49,139` nodes, 2.28x slower).
  - *Dropping $G_7$ (keeping only $G_8$ / Lemma 4):* regressed `(9, 31)` to `TIME_LIMIT` at `240.01 s` (`99,397` nodes, `1,387` open).
  - *Keeping dense $G_8$ instead of Lemma 4 under `EXACT`:* `(8, 24)` took `1.77 s` (`1,464` nodes), but `(9, 31)` regressed from `80.38 s` to `235.85 s` (`80,474` nodes, 2.93x slower).
  - *Emitting both dense $G_{n-1}$ and Lemma 4 simultaneously:* regressed `(8, 24)` to `2.36 s` (`2,322` nodes) and `(9, 31)` to `TIME_LIMIT` at `240.02 s` (`94,297` nodes, `935` open, `99.53%`).
  - *`max sum x_e` with $\ge m$ and $G_7 + G_8$:* solved `(9, 31)` in `141.60 s` (`46,128` nodes) — strong improvement over baseline, but slower than `min sum y_p` + `EXACT` + Lemma 4 (`80.38 s`).
  - *Inclusion-exclusion encoding of $G_{n-2}$ via auxiliary degree variables $d_v$:* Writing $d_v = \sum_{e \ni v} x_e$ as equalities caused HiGHS presolve to eliminate one $d_v$ (via $\sum_v d_v = 3m$), dropping $S_9$ symmetry from 8 to 7 generators and timing out at `90 s` (`94.33%`). Using inequalities $d_v \le \sum_{e \ni v} x_e$ with integer $d_v \ge m - g_3(n-1)$ and $d_u + d_v - \sum_{w \notin \{u,v\}} x_{\{u,v,w\}} \ge m - g_3(n-2)$ preserved all 8 root generators and solved `seed = 0` in `62.07 s` (`22,412` nodes), but regressed on `seed = 1` (`TIME_LIMIT` at `140.01 s`, `59,111` nodes, `96.71%`) and `seed = 2` (`TIME_LIMIT` at `140.00 s`, `42,377` nodes, `98.88%`) because slackable integer $d_v$ enlarged the branching space. Adding $\sum_v d_v \ge 3m$ to remove slackness regressed `seed = 0` to `85 s` `TIME_LIMIT` (`77.51%`).
  - *Non-default HiGHS option overrides:* `mip_pscost_minreliable` in `{4, 16}`, `mip_lp_age_limit` in `{5, 20}`, and disabling sub-MIP heuristics (`RENS`/`RINS`/`root_reduced_cost`) all regressed `(9, 31)` to `90–95+ s`; `mip_heuristic_effort = 0.0` (`81.22 s`, `28,797` nodes), `mip_heuristic_run_feasibility_jump = False` (`80.31 s`, `29,034` nodes), `parallel = "on"` (`80.96 s`, `29,034` nodes), and `simplex_scale_strategy = 0` (`80.55 s`, `29,034` nodes) gave no meaningful gain. Turning off `mip_detect_symmetry` on the selected A2 model increased `(8, 24)` runtime by **13.7x** (`1.99 s` / `1,324` nodes $\to$ `27.26 s` / `24,372` nodes). Therefore HiGHS's default symmetry, cut, branching, presolve, and heuristic settings are retained, adding only `mip_max_improving_sols = 1` for `solve_exists`.

### 6.4 Continuous vs. Binary Auxiliary Variables

Benchmarks on `solve_max(8)` with HiGHS 1.16.0 (`threads = 4`) and on `(8, 24)` confirmed that continuous $y_p \in [0, 1]$ with forward linking (L) only outperforms binary or implicit-integer $y_p$:
- Continuous $y_p \in [0, 1]$, forward linking (L) only (`solve_max(8)`): 798 nodes, 1.26 s.
- Binary $y_p \in \{0, 1\}$, forward linking (L) only (`solve_max(8)`): 2,236 nodes, 3.90 s.
- Binary $y_p \in \{0, 1\}$, both forward (L) and reverse ($y_p \le x_A, y_p \le x_B$) (`solve_max(8)`): 1,642 nodes, 4.39 s.
- Implicit-integer $y_p$ with forward and reverse linking (`(8, 24)`, `max sum x_e`): 696 nodes, 3.20 s vs. 386 nodes, 1.32 s for continuous $y_p$ with forward linking only.

### 6.5 Solver Options and Numerical Safeguards

- `threads`: explicitly set on every `Highs()` instance (`threads = 2` in `feasible_fixed`). Before switching to a thread count different from the previous solve in the same process, `highspy.Highs.resetGlobalScheduler(True)` is called via the centralized helper `_create_solver` in `lineA_ilp/api.py`.
- `mip_rel_gap = 0.0` and `mip_abs_gap = 0.0`: required to close the optimality gap completely on the integer objective.
- `mip_max_improving_sols = 1` (in `solve_exists` for `m >= 1` only): halts search as soon as a first feasible avoiding family of size `m` is found; never triggers on infeasible instances.
- `time_limit`: passed directly from `time_limit_s`.
- `log_file` / `log_to_console`: solver output is written to `log_path`; console output is suppressed unless `KIT643_VERBOSE` is set to a truthy value.
- **Numerical tolerances:** all HiGHS feasibility, optimality, and integrality tolerances are left at their default values. When decoding solutions in `api.py`, every binary variable $x_e$ is verified to lie within $10^{-5}$ of $0$ or $1$, `solve_exists` verifies $|F(x)| = m$ (under `EXACT`) or $|F(x)| \ge m$ before returning `"FEASIBLE"`, and `solve_max` returns `"OPTIMAL"` only when HiGHS reports `kOptimal`, a valid integer primal solution is extracted, and $|\text{dual\_bound} - \text{objective}| < 10^{-6}$. Any ambiguous or unexpected solver status is mapped to `"ERROR"` rather than `"OPTIMAL"`, `"FEASIBLE"`, or `"INFEASIBLE"`.
