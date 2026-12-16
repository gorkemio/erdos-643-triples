# Mathematical Formulation and Correctness Notes (`audit_ilp`)

This document is a self-contained mathematical specification of the audit 0-1 integer linear programming (ILP) model in `audit_ilp/`. It can be read without inspecting any source code. All definitions, lemmas, and allowed extra constraints come exclusively from `PROBLEM.md` (sections 1, 4, and 8) and `docs/API_Z.md`. Neither [Z26] Theorem 1.3 nor any bound derived from it is assumed or encoded in the model.

---

## 1. Problem Definition

Let $n \ge 3$ and $[n] = \{0, 1, \dots, n - 1\}$. Write:
- $E_n = \binom{[n]}{3}$ for the set of all 3-element subsets (triples) of $[n]$,
- $P_n = \binom{[n]}{2}$ for the set of all 2-element subsets (unordered pairs) of $[n]$.

A 3-uniform family $H \subseteq E_n$ is **avoiding** (`PROBLEM.md` section 1) if it contains no four triples $A, B, C, D \in H$ with $A \cap B = \emptyset$, $C \cap D = \emptyset$, $A \cup B = C \cup D$, and $\{A, B\} \ne \{C, D\}$. Equivalently, for every 6-element subset $S \in \binom{[n]}{6}$, at most one of the $10$ unordered partitions in
$$\mathcal{P}(S) = \bigl\{ \{A, B\} \subseteq E_n : A \cap B = \emptyset,\; A \cup B = S \bigr\}$$
has both triples in $H$.

For any family $H \subseteq E_n$, define (`PROBLEM.md` section 8):
- **Shadow** $\partial H \subseteq P_n$:
  $$\partial H = \{ p \in P_n : \exists e \in H \text{ such that } p \subseteq e \}.$$
- **Co-link pair set** $D(H) \subseteq P_n$:
  $$D(H) = \bigl\{ \{x, y\} \in P_n : \exists \{a, b\} \in \binom{[n] \setminus \{x, y\}}{2} \text{ such that } \{x, a, b\} \in H \text{ and } \{y, a, b\} \in H \bigr\}.$$
  (Note that $x, y, a, b$ are four pairwise distinct vertices; when $n < 4$, no disjoint pair $\{a, b\}$ exists, so $D(H) = \emptyset$.)

For non-negative integer weights $a = w_{\text{shadow}} \ge 0$ and $b = w_d \ge 0$, the target weighted audit optimum is:
$$W(n; a, b) = \max \bigl\{ 2|E(H)| - a|\partial H| - b|D(H)| : H \subseteq E_n \text{ is avoiding} \bigr\}.$$
The special case $a = b = 1$ is the audit number $Z(n) = W(n; 1, 1)$ testing the inequality $2|E(H)| \le |\partial H| + |D(H)|$ of [Z26] Theorem 1.3. Because the empty family $H = \emptyset$ is avoiding and has objective value $0$, we always have $W(n; a, b) \ge 0$. (For $n < 3$, $E_n = \emptyset$, so only $H = \emptyset$ exists and $W(n; a, b) = 0$.)

---

## 2. Variables, Objective, and Constraints

### 2.1 Variables

1. **Edge selection variables (binary, from `lineA_ilp`):** For every triple $e \in E_n$,
   $$x_e \in \{0, 1\} \qquad \left(\binom{n}{3} \text{ variables}\right),$$
   encoding $H(x) = \{ e \in E_n : x_e = 1 \}$. In `zhang_fixed`, every $x_e$ is fixed to $1$ if $e \in H$ and $0$ otherwise.
2. **Disjoint-pair auxiliary variables (continuous, from `lineA_ilp`):** For every $S \in \binom{[n]}{6}$ and every unordered partition $q = \{A, B\} \in \mathcal{P}(S)$,
   $$y_q \in [0, 1] \qquad \left(10\binom{n}{6} \text{ variables}\right).$$
3. **Shadow indicator variables (binary):** For every unordered pair $p \in P_n$,
   $$s_p \in \{0, 1\} \qquad \left(\binom{n}{2} \text{ variables}\right).$$
4. **$D$-set indicator variables (binary):** For every unordered pair $p \in P_n$,
   $$d_p \in \{0, 1\} \qquad \left(\binom{n}{2} \text{ variables}\right).$$

### 2.2 Objective Function

Maximize:
$$f_{a,b}(x, s, d) = 2 \sum_{e \in E_n} x_e - a \sum_{p \in P_n} s_p - b \sum_{p \in P_n} d_p.$$

### 2.3 Constraints

1. **Avoidance definition constraints (reused from `lineA_ilp/model.py`):**
   For every $S \in \binom{[n]}{6}$ and every $q = \{A, B\} \in \mathcal{P}(S)$:
   $$x_A + x_B - y_q \le 1 \qquad (\text{i.e., } y_q \ge x_A + x_B - 1), \tag{L}$$
   and for every $S \in \binom{[n]}{6}$:
   $$\sum_{q \in \mathcal{P}(S)} y_q \le 1. \tag{A}$$
2. **Shadow linking constraints:**
   For every triple $e \in E_n$ and every pair $p \in \binom{e}{2}$ ($3\binom{n}{3} = \binom{n}{2}(n - 2)$ rows):
   $$x_e - s_p \le 0 \qquad (\text{i.e., } s_p \ge x_e). \tag{S}$$
3. **$D$-set linking constraints:**
   For every pair $p = \{x, y\} \in P_n$ and every disjoint pair $\{a, b\} \in \binom{[n] \setminus \{x, y\}}{2}$ ($6\binom{n}{4}$ rows; $0$ rows when $n < 4$):
   $$x_{\{x, a, b\}} + x_{\{y, a, b\}} - d_p \le 1 \qquad (\text{i.e., } d_p \ge x_{\{x, a, b\}} + x_{\{y, a, b\}} - 1). \tag{D}$$
4. **Optional $G_k$ constraints (`known_g`, when supplied):**
   For each certified integer $k \in \text{known\_g}$ with $6 \le k \le n$ in `solve_zhang` (or $3 \le k \le n$ in `zhang_fixed`), and for every $k$-element subset $S \in \binom{[n]}{k}$:
   $$\sum_{\substack{e \in E_n \\ e \subseteq S}} x_e \le \text{known\_g}[k]. \tag{$G_k$}$$
   Notice that when $k = n$, $\binom{[n]}{n} = \{[n]\}$, so ($G_n$) is the single total-edge bound $\sum_{e \in E_n} x_e \le \text{known\_g}[n]$.

Let $M_{\text{audit}}(n; a, b)$ denote the base model consisting of the variable bounds and constraints (L), (A), (S), and (D) (without $G_k$).

---

## 3. Proof That the Optimal Value Equals $W(n; a, b)$

**Theorem.** For every $n \ge 3$ and every pair of non-negative integers $a, b \ge 0$:
1. The optimal objective value of $M_{\text{audit}}(n; a, b)$ equals $W(n; a, b)$.
2. For any fixed avoiding family $H \subseteq E_n$ with indicator $x \in \{0, 1\}^{E_n}$, the maximum of $f_{a,b}(x, s, d)$ over all feasible $(y, s, d)$ equals $2|E(H)| - a|\partial H| - b|D(H)|$; if $H$ is not avoiding, the fixed-$x$ model is infeasible.
3. In every optimal solution $(x^*, y^*, s^*, d^*)$ of $M_{\text{audit}}(n; a, b)$ with family $H^* = H(x^*)$:
   - $H^*$ is an avoiding family attaining $2|E(H^*)| - a|\partial H^*| - b|D(H^*)| = W(n; a, b)$;
   - if $a > 0$, then $s^*_p = \mathbf{1}[p \in \partial H^*]$ for every $p \in P_n$;
   - if $b > 0$, then $d^*_p = \mathbf{1}[p \in D(H^*)]$ for every $p \in P_n$;
   - if $a = 0$ (respectively $b = 0$), the variables $s_p$ for $p \notin \partial H^*$ (respectively $d_p$ for $p \notin D(H^*)$) have zero objective coefficient and may take either value in $\{0, 1\}$ without changing the objective, while $s_p = \mathbf{1}[p \in \partial H^*]$ (respectively $d_p = \mathbf{1}[p \in D(H^*)]$) remains optimal.

**Proof.**

### Step 1: Projection of (L) and (A) onto $x$-space

As proved in `lineA_ilp/NOTES.md` section 3, a binary vector $x \in \{0, 1\}^{E_n}$ can be extended to a vector $y \in [0, 1]^{10\binom{n}{6}}$ satisfying (L) and (A) if and only if the family $H = \{e \in E_n : x_e = 1\}$ is avoiding:
- If $H$ is avoiding, setting $y_{\{A, B\}} = x_A x_B \in \{0, 1\}$ satisfies (L) and (A).
- If $H$ contains a forbidden configuration $A, B, C, D$ with union $S$, then (L) forces $y_{\{A, B\}} \ge 1$ and $y_{\{C, D\}} \ge 1$, so $\sum_{q \in \mathcal{P}(S)} y_q \ge 2 > 1$, contradicting (A).

Because constraints (S) and (D) depend only on $(x, s)$ and $(x, d)$ respectively and are always satisfied by $s_p = 1$, $d_p = 1$, adding variables $(s, d)$ and constraints (S), (D) neither creates nor removes any feasible $x \in \{0, 1\}^{E_n}$. Hence a binary vector $x$ is feasible in $M_{\text{audit}}(n; a, b)$ if and only if $H(x)$ is avoiding.

### Step 2: Exact indicator behavior of $s_p$ and $d_p$ for fixed $x \in \{0, 1\}^{E_n}$

Fix any avoiding family $H \subseteq E_n$ and its binary indicator $x \in \{0, 1\}^{E_n}$.

**Shadow variables $s_p$.** Fix any pair $p \in P_n$. The constraints involving $s_p$ are $s_p \in \{0, 1\}$ and $s_p \ge x_e$ for all $e \in E_n$ with $p \subseteq e$.
- If $p \in \partial H$, there exists $e \in H$ with $p \subseteq e$, so $x_e = 1$. Constraint (S) forces $s_p \ge 1$, and $s_p \in \{0, 1\}$ forces $s_p = 1$.
- If $p \notin \partial H$, then $x_e = 0$ for every $e \in E_n$ containing $p$. Every constraint (S) for $p$ reduces to $s_p \ge 0$, so both $s_p = 0$ and $s_p = 1$ are feasible.

Combining both cases, $(s_p)_{p \in P_n}$ is feasible for fixed $x$ if and only if
$$s_p \in \{0, 1\} \quad \text{and} \quad s_p \ge \mathbf{1}[p \in \partial H] \qquad \forall p \in P_n.$$
Since $a \ge 0$, every feasible $s$ satisfies
$$-a \sum_{p \in P_n} s_p \le -a \sum_{p \in P_n} \mathbf{1}[p \in \partial H] = -a|\partial H|,$$
with equality achieved at $s_p = \mathbf{1}[p \in \partial H]$. Moreover, when $a > 0$, any pair $p \notin \partial H$ with $s_p = 1$ strictly decreases the objective by $a > 0$; therefore equality holds **if and only if** $s_p = \mathbf{1}[p \in \partial H]$ for every $p \in P_n$. When $a = 0$, the term $-a \sum_p s_p$ is identically $0 = -0 \cdot |\partial H|$ regardless of the values of $s_p$ for $p \notin \partial H$.

**$D$-set variables $d_p$.** Fix any pair $p = \{x_0, y_0\} \in P_n$. The constraints involving $d_p$ are $d_p \in \{0, 1\}$ and $d_p \ge x_{\{x_0, a, b\}} + x_{\{y_0, a, b\}} - 1$ for every $\{a, b\} \in \binom{[n] \setminus \{x_0, y_0\}}{2}$.
- If $p \in D(H)$, then by definition there exists $\{a, b\} \in \binom{[n] \setminus \{x_0, y_0\}}{2}$ with both $\{x_0, a, b\} \in H$ and $\{y_0, a, b\} \in H$, so $x_{\{x_0, a, b\}} = x_{\{y_0, a, b\}} = 1$. Constraint (D) forces $d_p \ge 1 + 1 - 1 = 1$, and $d_p \in \{0, 1\}$ forces $d_p = 1$.
- If $p \notin D(H)$, then for every $\{a, b\} \in \binom{[n] \setminus \{x_0, y_0\}}{2}$ at most one of $\{x_0, a, b\}$ and $\{y_0, a, b\}$ belongs to $H$, so $x_{\{x_0, a, b\}} + x_{\{y_0, a, b\}} - 1 \le 0$. Every constraint (D) for $p$ reduces to $d_p \ge 0$ (when $n = 3$, there are no disjoint pairs $\{a, b\}$ and $D(H) = \emptyset$, so the set of constraints (D) is empty). Hence both $d_p = 0$ and $d_p = 1$ are feasible.

Combining both cases, $(d_p)_{p \in P_n}$ is feasible for fixed $x$ if and only if
$$d_p \in \{0, 1\} \quad \text{and} \quad d_p \ge \mathbf{1}[p \in D(H)] \qquad \forall p \in P_n.$$
Since $b \ge 0$, every feasible $d$ satisfies
$$-b \sum_{p \in P_n} d_p \le -b \sum_{p \in P_n} \mathbf{1}[p \in D(H)] = -b|D(H)|,$$
with equality achieved at $d_p = \mathbf{1}[p \in D(H)]$. When $b > 0$, any pair $p \notin D(H)$ with $d_p = 1$ strictly decreases the objective by $b > 0$, so equality holds **if and only if** $d_p = \mathbf{1}[p \in D(H)]$ for every $p \in P_n$. When $b = 0$, the term $-b \sum_p d_p$ is identically $0 = -0 \cdot |D(H)|$.

This immediately establishes statement (2) (including correctness of `zhang_fixed`). Notice also that the same argument holds without modification if $s_p, d_p$ are relaxed to continuous variables in $[0, 1]$: for any fixed binary $x$, the lower bounds in (S) and (D) are already integers in $\{0, 1\}$.

### Step 3: Two-way optimality proof ($\mathrm{OPT} = W(n; a, b)$)

Let $\mathrm{OPT} = \max \{ f_{a,b}(x, s, d) : (x, y, s, d) \text{ feasible in } M_{\text{audit}}(n; a, b) \}$.

- **Lower bound ($\mathrm{OPT} \ge W(n; a, b)$):** Let $H^*$ be an avoiding family on $[n]$ achieving $W(n; a, b)$. Define $x^*_e = \mathbf{1}[e \in H^*]$, $y^*_{\{A, B\}} = x^*_A x^*_B$, $s^*_p = \mathbf{1}[p \in \partial H^*]$, and $d^*_p = \mathbf{1}[p \in D(H^*)]$. By Steps 1 and 2, $(x^*, y^*, s^*, d^*)$ is feasible in $M_{\text{audit}}(n; a, b)$, and
  $$f_{a,b}(x^*, s^*, d^*) = 2|E(H^*)| - a|\partial H^*| - b|D(H^*)| = W(n; a, b).$$
  Thus $\mathrm{OPT} \ge W(n; a, b)$.

- **Upper bound ($\mathrm{OPT} \le W(n; a, b)$):** Let $(x, y, s, d)$ be any feasible solution of $M_{\text{audit}}(n; a, b)$, and let $H = H(x)$. By Step 1, $H$ is avoiding. By Step 2 and $a, b \ge 0$,
  $$f_{a,b}(x, s, d) = 2|E(H)| - a \sum_{p \in P_n} s_p - b \sum_{p \in P_n} d_p \le 2|E(H)| - a|\partial H| - b|D(H)| \le W(n; a, b).$$
  Taking the maximum over all feasible solutions gives $\mathrm{OPT} \le W(n; a, b)$.

Therefore $\mathrm{OPT} = W(n; a, b)$. Finally, if $(x^*, y^*, s^*, d^*)$ is any optimal solution with family $H^* = H(x^*)$, the chain of inequalities above becomes an equality:
$$W(n; a, b) = f_{a,b}(x^*, s^*, d^*) \le 2|E(H^*)| - a|\partial H^*| - b|D(H^*)| \le W(n; a, b).$$
Hence $H^*$ attains $W(n; a, b)$, and by Step 2, $s^*_p = \mathbf{1}[p \in \partial H^*]$ whenever $a > 0$ and $d^*_p = \mathbf{1}[p \in D(H^*)]$ whenever $b > 0$. $\square$

---

## 4. Why the Allowed Extra Constraints Do Not Change $W(n; a, b)$

`PROBLEM.md` section 8 and `docs/API_Z.md` permit only two families of extra constraints in `solve_zhang` (and only $G_k$ in `zhang_fixed`):

### 4.1 $G_k$ Induced-Subhypergraph Bounds ($6 \le k \le n$)

Suppose `known_g` supplies certified exact values $\text{known\_g}[k] = g_3(k)$ (or any valid upper bound $\ge g_3(k)$) for integers $k \le n$. For every avoiding family $H \subseteq E_n$ and every $k$-element subset $S \in \binom{[n]}{k}$:
- By `PROBLEM.md` Lemma 1, the induced subfamily $H[S] = \{e \in H : e \subseteq S\} \subseteq H$ is avoiding.
- By `PROBLEM.md` Lemma 2, relabeling $S$ onto $[k]$ yields an avoiding family on $[k]$ of size $|H[S]|$, so
  $$\sum_{\substack{e \in E_n \\ e \subseteq S}} x_e = |H[S]| \le g_3(k) \le \text{known\_g}[k].$$
- For the special case $k = n$, the unique $n$-subset is $S = [n]$, so $H[[n]] = H$ and ($G_n$) is simply $|E(H)| \le g_3(n)$, which holds for every avoiding family on $[n]$ by definition of $g_3(n)$.

Because **every** avoiding family on $[n]$ already satisfies every ($G_k$) row, adding ($G_k$) leaves the feasible set in $x$-space completely unchanged. Therefore the optimal value $W(n; a, b)$ is strictly unchanged.

### 4.2 Degree Sorting (`SORT`) — Permitted Mathematically, Omitted Empirically

For any bijection $\sigma : [n] \to [n]$ and any family $H \subseteq E_n$, let $\sigma(H) = \{ \sigma(e) : e \in H \}$. Relabeling vertices preserves disjointness, unions, cardinality, shadows ($\partial(\sigma(H)) = \sigma(\partial H)$), co-link pairs ($D(\sigma(H)) = \sigma(D(H))$), and the symmetric family of ($G_k$) inequalities. Consequently, if $H^*$ is any avoiding family maximizing $2|E| - a|\partial H| - b|D(H)|$, relabeling vertices in non-increasing order of degree produces an isomorphic avoiding family $\sigma(H^*)$ that satisfies $\deg(0) \ge \deg(1) \ge \dots \ge \deg(n - 1)$ (`SORT`), satisfies all ($G_k$) rows, and achieves the exact same objective value $W(n; a, b)$. (In `zhang_fixed`, `SORT` is never applied because the vertex labels of the fixed input family are fixed.)

However, `PROBLEM.md` section 5 notes that `SORT` can interfere with an ILP solver's built-in symmetry detection. Section 5 below confirms on $n = 7$ that adding `SORT` slows HiGHS down by roughly $1.7\times$ on the main audit objective. Therefore `audit_ilp/model.py` does **not** add `SORT`; the only extra constraints ever added are the caller-supplied $G_k$ rows from `known_g`.

### 4.3 Forbidden Extra Constraints

- `EXACT` ($\sum_e x_e = m$) is **never** used: the audit objective is not edge cardinality.
- No inequality from [Z26] (such as $2|E| - |\partial H| - |D(H)| \le 0$ or $|E| \le \binom{n}{2}$) is ever added, as testing [Z26] Theorem 1.3 is the entire purpose of this module.

---

## 5. Implementation Benchmarks ($n = 7$) and Solver Settings

### 5.1 Binary vs. Continuous $(s_p, d_p)$ and Effect of `SORT`

Four mathematically equivalent variants of `solve_zhang` were benchmarked on $n = 7$ with HiGHS 1.16.0 (`threads = 4`, `mip_rel_gap = 0`, `mip_abs_gap = 0`), both without $G_k$ (`known_g = {}`) and with $G_k$ (`known_g = {6: 11, 7: 17}`):

| Formulation (`s_p, d_p` type / `SORT`) | $(1,1)$, `{}` | $(1,1)$, $G_{6,7}$ | $(1,0)$, `{}` | $(1,0)$, $G_{6,7}$ | $(0,1)$, `{}` | $(0,1)$, $G_{6,7}$ | Total time |
|---|---|---|---|---|---|---|---|
| Binary, no `SORT` (**selected**) | 2,447 nodes / 1.49 s | 2,154 nodes / 1.55 s | 889 nodes / 1.27 s | 729 nodes / 0.65 s | 1,747 nodes / 1.09 s | 1,583 nodes / 0.91 s | **6.96 s** |
| Continuous, no `SORT` | 2,582 nodes / 1.45 s | 4,951 nodes / 2.39 s | 847 nodes / 1.33 s | 725 nodes / 0.52 s | 1,742 nodes / 0.91 s | 1,899 nodes / 1.00 s | 7.60 s |
| Binary, with `SORT` | 4,757 nodes / 2.55 s | 4,279 nodes / 2.60 s | 206 nodes / 1.20 s | 194 nodes / 0.65 s | 4,144 nodes / 2.15 s | 4,434 nodes / 2.17 s | 11.31 s |
| Continuous, with `SORT` | 4,576 nodes / 2.56 s | 4,486 nodes / 2.55 s | 359 nodes / 1.12 s | 191 nodes / 0.57 s | 3,176 nodes / 1.68 s | 3,111 nodes / 1.56 s | 10.03 s |

Declaring $s_p, d_p \in \{0, 1\}$ binary without `SORT` matches `docs/API_Z.md` directly and cuts the branch-and-bound tree on the realistic $G_k$-constrained $(1, 1)$ instance by more than half compared to continuous $s_p, d_p$ (2,154 vs. 4,951 nodes), while avoiding the $\sim 1.7\times$ slowdown caused by `SORT`.

### 5.2 Solver Options and Numerical Safeguards

- Solver creation uses `_create_audit_solver` in `audit_ilp/api.py`, which delegates option validation, banner suppression, log setup, and gap settings (`mip_rel_gap = 0.0`, `mip_abs_gap = 0.0`, `time_limit`, `log_file`, `KIT643_VERBOSE`, and explicit `threads = 2` inside `zhang_fixed`) to `_create_solver` in `lineA_ilp/api.py` and unconditionally resets HiGHS's global thread scheduler (`highspy.Highs.resetGlobalScheduler(True)`) so thread changes from any caller or separate module instance within the same process never fail.
- All HiGHS feasibility, optimality, and integrality tolerances remain at their default values.
- When decoding a solution in `solve_zhang`, every edge variable $x_e$ is verified to lie within $10^{-5}$ of $0$ or $1$, the exact integer audit value $2|E| - w_{\text{shadow}}|\partial H| - w_d|D(H)|$ is recomputed independently from the extracted edges, and `"OPTIMAL"` is returned only when HiGHS reports `kOptimal`, $|\text{obj}_{\text{HiGHS}} - \text{obj}_{\text{int}}| < 10^{-5}$, and $|\text{dual\_bound} - \text{obj}_{\text{int}}| < 10^{-6}$. Any ambiguous or unexpected status returns `"ERROR"`.
