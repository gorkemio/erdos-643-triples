# Theorem A: Elementary Pen-and-Paper Proof that $g_3(7) = 17$

**Status & Rigor Classification.** Every definition, construction, lemma, theorem, and corollary in **§1 (Preliminaries and Foundations)**, **§2 (Primary Proof)**, **§3 (Bonus Corollary: Extremal Uniqueness at $m = 17$)**, and **§4 (Appendix A: Alternative Independent Proof)** carries label **`(a)`** (elementary and completely proved on paper), relying solely on the definitions and elementary lemmas established in `PROBLEM.md` (§1, §2, §3a, and §4 Lemmas 1, 2, 4, 6; `PROBLEM.md` Lemma 3 is recorded in §1 purely as background context showing $g_3(7) \le 19$ and is not required anywhere in the proof chain). No computer-assisted proof steps, exhaustive searches, or preprints (`[HMY26]`, `[Z26]`) are used anywhere in the proof. **§5 (Appendix B)** carries label **`(d)`** (*independent computational sanity checks, not relied upon in any `(a)` proof*) and documents independent numerical sanity checks of all algebraic identities, degree-partition bounds, witness files, and small-case inequalities executed via `./py` across all 16 scripts in `teamwork/TW1/checks/`.

---

## 1. Preliminaries and Foundations `(a)`

All definitions and baseline results below are taken directly from `PROBLEM.md`:

- **Avoiding $3$-uniform families (`PROBLEM.md` §1) `(a)`.** For an integer $n \ge 0$, let $[n] = \{0, 1, \dots, n-1\}$ (with $[0] := \emptyset$). A $3$-uniform family $F \subseteq \binom{[n]}{3}$ is **avoiding** if it contains no four edges $A, B, C, D \in F$ such that
  $$A \cap B = \emptyset, \qquad C \cap D = \emptyset, \qquad A \cup B = C \cup D, \qquad \{A, B\} \neq \{C, D\}.$$
  (Note that if $A = C$, then $B = (A \cup B) \setminus A = (C \cup D) \setminus C = D$, so $\{A, B\} \neq \{C, D\}$ implies all four edges are distinct.) Equivalently, in local form, every $6$-element subset $S \subseteq [n]$ has $\frac{1}{2}\binom{6}{3} = 10$ partitions into an unordered pair $\{A, S \setminus A\}$ of complementary triples, and $F$ is avoiding if and only if for every $S \in \binom{[n]}{6}$, at most one of these $10$ complementary pairs has both triples in $F$. For every integer $n \ge 0$, let $g_3(n)$ denote the maximum number of edges $|F|$ of an avoiding $3$-uniform family $F \subseteq \binom{[n]}{3}$; in particular, $g_3(0) := 0$ by convention, and likewise $g_3(1) = g_3(2) = 0$ since $\binom{[n]}{3} = \emptyset$ for $n < 3$.

- **Graph-theoretic parameters of $F$ `(a)`.** For any $3$-uniform family $F \subseteq \binom{[n]}{3}$ ($n \ge 1$) with $m = |F|$ edges:
  - The **degree** of vertex $v \in [n]$ is $\deg_F(v) := |\{e \in F : v \in e\}|$. Double-counting pairs $(v, e)$ with $v \in e \in F$ gives
    $$\sum_{v \in [n]} \deg_F(v) = 3m.$$
  - The **codegree** of an unordered pair $\{u, v\} \in \binom{[n]}{2}$ is $d_F(u, v) := |\{e \in F : \{u, v\} \subseteq e\}|$. Double-counting $(\{u, v\}, e)$ with $\{u, v\} \subseteq e \in F$ gives
    $$\sum_{\{u, v\} \in \binom{[n]}{2}} d_F(u, v) = 3m.$$
    Moreover, for each fixed $u \in [n]$, each edge $e \in F$ containing $u$ contains exactly two pairs $\{u, v\}$ with $v \neq u$, so
    $$\sum_{v \in [n] \setminus \{u\}} d_F(u, v) = 2 \deg_F(u).$$
  - The **disjoint-pair count** of $F$ is
    $$P(F) := \bigl|\bigl\{\{A, B\} \subseteq F : A \cap B = \emptyset\bigr\}\bigr|.$$

- **Star + Matching family $\mathcal{YE}(n)$ and cardinality $YE(n)$ (`PROBLEM.md` §3a) `(a)`.** For $n \ge 6$, let $\mathcal{YE}(n) \subseteq \binom{[n]}{3}$ denote the **Star + Matching** family consisting of all $\binom{n-1}{2}$ triples containing vertex $0$ (the *star* edges) together with $\lfloor (n-1)/3 \rfloor$ pairwise disjoint triples inside $\{1, \dots, n-1\}$ (the *matching* edges, e.g., $\{3j+1, 3j+2, 3j+3\}$ for $0 \le j < \lfloor (n-1)/3 \rfloor$), and let
  $$YE(n) := |\mathcal{YE}(n)| = \binom{n-1}{2} + \left\lfloor \frac{n-1}{3} \right\rfloor.$$
  As proved elementarily in `PROBLEM.md` §3a, $\mathcal{YE}(n)$ is avoiding. Indeed, consider any disjoint pair $\{A, B\} \subseteq \mathcal{YE}(n)$ ($A \cap B = \emptyset$) and set $U := A \cup B$. Since every edge of $\mathcal{YE}(n)$ is either a star edge (containing $0$) or a matching edge (avoiding $0$), $\{A, B\}$ falls into one of three cases:
  1. *Two star edges:* Impossible, since both edges contain $0$ and therefore cannot be disjoint.
  2. *Two matching edges $\{M_1, M_2\}$:* Their union $U = M_1 \cup M_2$ avoids $0$, so any competing disjoint pair $\{C, D\} \subseteq \mathcal{YE}(n)$ with $C \cap D = \emptyset$ and $C \cup D = U$ must consist of two edges avoiding $0$, i.e., two matching edges inside $U$. Because the matching edges of $\mathcal{YE}(n)$ are pairwise disjoint, $M_1$ and $M_2$ are the only matching edges contained in $U$, so $\{C, D\} = \{M_1, M_2\}$.
  3. *One star edge $S$ and one matching edge $M$:* Their union $U = S \cup M$ contains $0$ with $|U \setminus \{0\}| = 5$. Any competing disjoint pair $\{S', M'\} \subseteq \mathcal{YE}(n)$ with $S' \cap M' = \emptyset$ and $S' \cup M' = U$ cannot have two star edges (by Case 1) and cannot have two matching edges (since $0 \in U$), so without loss of generality $S'$ is a star edge ($0 \in S'$) and $M'$ is a matching edge ($0 \notin M'$, hence $M' \subseteq U \setminus \{0\}$). Since a $5$-element set cannot contain two disjoint triples and the matching edges of $\mathcal{YE}(n)$ are pairwise disjoint, we must have $M' = M$, and hence $S' = U \setminus M' = U \setminus M = S$. Thus $\{S', M'\} = \{S, M\}$.

  In particular, for $n = 6$, taking all $10$ triples containing $0$ together with $\{1, 2, 3\}$ gives $\mathcal{YE}(6)$ of size $|\mathcal{YE}(6)| = YE(6) = \binom{5}{2} + \lfloor 5/3 \rfloor = 11$. For $n = 7$, taking all $15$ triples containing $0$ together with $\{1, 2, 3\}$ and $\{4, 5, 6\}$ gives $\mathcal{YE}(7)$ of size $|\mathcal{YE}(7)| = YE(7) = \binom{6}{2} + \lfloor 6/3 \rfloor = 17$, establishing $g_3(7) \ge 17$.

- **Baseline $g_3(6) = 11$ (`PROBLEM.md` §2) `(a)`.** On $[6]$, the $20$ triples partition into $10$ complementary pairs. At most one pair can contribute both of its triples to an avoiding family $F$, and each of the other $9$ pairs contributes at most $1$ triple, so $|F| \le 2 + 9 = 11$. Equality is attained by the Star + Matching family $\mathcal{YE}(6)$, which has cardinality $YE(6) = \binom{5}{2} + \lfloor 5/3 \rfloor = 11$. Thus $g_3(6) = 11$.

- **Foundational Lemmas from `PROBLEM.md` §4 `(a)`:**
  - **Subfamily (`PROBLEM.md` Lemma 1):** If $F$ is avoiding, then every $F' \subseteq F$ is avoiding.
  - **Induced Bound (`PROBLEM.md` Lemma 2):** If $F$ is avoiding on $[n]$, then for every integer $k \ge 0$ and every $k$-element subset $S \subseteq [n]$, the induced subfamily $F[S] := \{e \in F : e \subseteq S\}$ satisfies $|F[S]| \le g_3(k)$ (with $g_3(0) = g_3(1) = g_3(2) = 0$).
  - **Averaging Upper Bound (`PROBLEM.md` Lemma 3 — background context, not required in the proof chain):** For $n \ge 4$, $g_3(n) \le \bigl\lfloor \frac{n\, g_3(n-1)}{n-3} \bigr\rfloor$ (giving the baseline context $g_3(7) \le \lfloor 7 \cdot 11 / 4 \rfloor = 19$ directly from $g_3(6) = 11$).
  - **Minimum Degree (`PROBLEM.md` Lemma 4):** If $n \ge 1$, $F \subseteq \binom{[n]}{3}$ is avoiding, and $|F| = m$, then for every vertex $v \in [n]$,
    $$\deg_F(v) = m - \bigl|F[[n] \setminus \{v\}]\bigr| \ge m - g_3(n-1).$$
  - **Full Star (`PROBLEM.md` Lemma 6):** If $n \ge 6$, $F \subseteq \binom{[n]}{3}$ is avoiding, and $F$ contains all $\binom{n-1}{2}$ triples containing some vertex $v \in [n]$, then the edges of $F$ not containing $v$ are pairwise disjoint, and hence $|F| \le \binom{n-1}{2} + \lfloor (n-1)/3 \rfloor = YE(n)$.

---

## 2. Primary Proof: Global Disjoint-Pair & General-$n$ Cauchy–Schwarz / SOS Method `(a)`

This proof requires zero casework. It bounds $P(F)$ from above using the avoiding property and from below using an exact quadratic identity combined with a general-$n$ Cauchy–Schwarz (equivalently, explicit sum-of-squares) inequality on pair codegrees.

### Lemma 2.1 `(a)` (Disjoint-Pair Upper Bound)
Let $n \ge 6$ and let $F \subseteq \binom{[n]}{3}$ be an avoiding family. Then
$$P(F) \le \binom{n}{6}.$$
In particular, $P(F) \le 1$ when $n = 6$, and $P(F) \le 7$ when $n = 7$.

*Proof.* Every unordered pair $\{A, B\} \subseteq F$ of disjoint triples has union $S = A \cup B$ of size $|A| + |B| = 6$, forming a complementary pair $\{A, S \setminus A\}$ inside $S$. By the local avoiding definition (`PROBLEM.md` §1), each $6$-element subset $S \in \binom{[n]}{6}$ is the union of at most one disjoint pair $\{A, B\} \subseteq F$. Hence the map $\{A, B\} \mapsto A \cup B$ is an injection from the set of disjoint edge pairs of $F$ into $\binom{[n]}{6}$, giving $P(F) \le \binom{n}{6}$. Substituting $n = 6$ and $n = 7$ yields $\binom{6}{6} = 1$ and $\binom{7}{6} = 7$. $\square$

---

### Lemma 2.2 `(a)` (Exact Disjoint-Pair Identity)
For every $3$-uniform family $F \subseteq \binom{[n]}{3}$ ($n \ge 1$) with $m = |F|$ edges,
$$2 P(F) = m^2 - m - \sum_{v \in [n]} \deg_F(v)^2 + \sum_{\{u, v\} \in \binom{[n]}{2}} d_F(u, v)^2.$$

*Proof.* For any $k \in \{0, 1, 2, 3\}$, the quadratic polynomial $\frac{1}{2}(k-1)(k-2) = 1 - k + \binom{k}{2}$ evaluates to:
- $1$ at $k = 0$,
- $0$ at $k = 1$,
- $0$ at $k = 2$,
- $1$ at $k = 3$.

For any ordered pair $(A, B) \in F \times F$, we have $k := |A \cap B| \in \{0, 1, 2, 3\}$, and $k = 3$ holds if and only if $A = B$. Thus the pointwise identity
$$\mathbf{1}_{A \cap B = \emptyset} + \mathbf{1}_{A = B} = 1 - |A \cap B| + \binom{|A \cap B|}{2}$$
holds for every $(A, B) \in F \times F$. Summing both sides over all $m^2$ ordered pairs $(A, B) \in F \times F$:
- On the left-hand side, each unordered disjoint pair $\{A, B\}$ contributes $2$ (for $(A, B)$ and $(B, A)$), and the diagonal $A = B$ contributes $m$:
  $$\sum_{A, B \in F} \bigl(\mathbf{1}_{A \cap B = \emptyset} + \mathbf{1}_{A = B}\bigr) = 2 P(F) + m.$$
- On the right-hand side, swapping the order of summation gives:
  $$\sum_{A, B \in F} 1 = m^2,$$
  $$\sum_{A, B \in F} |A \cap B| = \sum_{v \in [n]} \sum_{A, B \in F} \mathbf{1}_{v \in A} \mathbf{1}_{v \in B} = \sum_{v \in [n]} \deg_F(v)^2,$$
  $$\sum_{A, B \in F} \binom{|A \cap B|}{2} = \sum_{\{u, v\} \in \binom{[n]}{2}} \sum_{A, B \in F} \mathbf{1}_{\{u,v\} \subseteq A} \mathbf{1}_{\{u,v\} \subseteq B} = \sum_{\{u, v\} \in \binom{[n]}{2}} d_F(u, v)^2.$$

Equating the two sides and subtracting $m$ proves the identity. $\square$

---

### Lemma 2.3 `(a)` (General-$n$ Cauchy–Schwarz / Sum-of-Squares Codegree Bound)
Let $n \ge 4$ and let $F \subseteq \binom{[n]}{3}$ be any $3$-uniform family with $m = |F|$ edges. Then
$$2(n-2) P(F) \ge \left(n - 2 - \frac{18}{n-1}\right) m^2 - (n-2) m - (n-6) \sum_{v \in [n]} \deg_F(v)^2,$$
or equivalently, in cleared-denominator form,
$$2(n-1)(n-2) P(F) \ge \bigl((n-1)(n-2) - 18\bigr) m^2 - (n-1)(n-2) m - (n-1)(n-6) \sum_{v \in [n]} \deg_F(v)^2.$$
In particular:
- For $n = 6$: $20 P(F) \ge m(m - 10)$.
- For $n = 7$: $10 P(F) \ge 2m^2 - 5m - \sum_{v \in [7]} \deg_F(v)^2$, with exact remainder
  $$10 P(F) = 2m^2 - 5m - \sum_{v \in [7]} \deg_F(v)^2 + \frac{1}{5} Q, \qquad Q := \sum_{\{u, v\} \in \binom{[7]}{2}} \Bigl(5 d_F(u, v) - 2\bigl(\deg_F(u) + \deg_F(v)\bigr) + m\Bigr)^2 \ge 0.$$

*Proof.* For each unordered pair $\{u, v\} \in \binom{[n]}{2}$, set
$$x_{uv} := (n-2)\, d_F(u, v) - 2\bigl(\deg_F(u) + \deg_F(v)\bigr).$$
Using $\sum_{\{u,v\}} d_F(u, v) = 3m$ and the fact that each vertex belongs to $n-1$ pairs, we have
$$\sum_{\{u, v\} \in \binom{[n]}{2}} x_{uv} = (n-2)\cdot 3m - 2(n-1) \sum_{v \in [n]} \deg_F(v) = 3(n-2)m - 6(n-1)m = -3nm.$$
Next, we compute $\sum_{\{u, v\}} x_{uv}^2$ by expanding each square:
$$x_{uv}^2 = (n-2)^2 d_F(u, v)^2 - 4(n-2)\, d_F(u, v)\bigl(\deg_F(u) + \deg_F(v)\bigr) + 4\bigl(\deg_F(u) + \deg_F(v)\bigr)^2.$$
Sum the second and third terms over all $\binom{n}{2}$ pairs:
1. By $\sum_{v \neq u} d_F(u, v) = 2 \deg_F(u)$,
   $$\sum_{\{u, v\} \in \binom{[n]}{2}} d_F(u, v)\bigl(\deg_F(u) + \deg_F(v)\bigr) = \sum_{u \in [n]} \deg_F(u) \sum_{v \neq u} d_F(u, v) = 2 \sum_{u \in [n]} \deg_F(u)^2.$$
2. Writing $(\deg_F(u) + \deg_F(v))^2 = \deg_F(u)^2 + \deg_F(v)^2 + 2 \deg_F(u)\deg_F(v)$ and using
   $$2 \sum_{\{u, v\} \in \binom{[n]}{2}} \deg_F(u)\deg_F(v) = \left(\sum_{v \in [n]} \deg_F(v)\right)^2 - \sum_{v \in [n]} \deg_F(v)^2 = 9m^2 - \sum_{v \in [n]} \deg_F(v)^2,$$
   we obtain
   $$\sum_{\{u, v\} \in \binom{[n]}{2}} \bigl(\deg_F(u) + \deg_F(v)\bigr)^2 = (n-1)\sum_{v \in [n]} \deg_F(v)^2 + 9m^2 - \sum_{v \in [n]} \deg_F(v)^2 = (n-2)\sum_{v \in [n]} \deg_F(v)^2 + 9m^2.$$

Combining these sums yields
$$\begin{aligned}
\sum_{\{u, v\} \in \binom{[n]}{2}} x_{uv}^2 &= (n-2)^2 \sum_{\{u, v\}} d_F(u, v)^2 - 8(n-2)\sum_v \deg_F(v)^2 + 4(n-2)\sum_v \deg_F(v)^2 + 36m^2 \\
&= (n-2)^2 \sum_{\{u, v\}} d_F(u, v)^2 - 4(n-2)\sum_{v \in [n]} \deg_F(v)^2 + 36m^2.
\end{aligned}$$

Now apply the Cauchy–Schwarz inequality over the $\binom{n}{2} = \frac{n(n-1)}{2}$ pairs (equivalently, center $x_{uv}$ around its mean $\bar{x} = \frac{-3nm}{n(n-1)/2} = -\frac{6m}{n-1}$ by setting $(n-1)x_{uv} + 6m$):
$$\sum_{\{u, v\} \in \binom{[n]}{2}} x_{uv}^2 \ge \frac{\bigl(\sum_{\{u,v\}} x_{uv}\bigr)^2}{\binom{n}{2}} = \frac{9n^2 m^2}{n(n-1)/2} = \frac{18n}{n-1} m^2.$$
Explicitly, in cleared-denominator sum-of-squares form,
$$Q_n := \sum_{\{u, v\} \in \binom{[n]}{2}} \Bigl((n-1)(n-2) d_F(u, v) - 2(n-1)\bigl(\deg_F(u) + \deg_F(v)\bigr) + 6m\Bigr)^2 = \sum_{\{u, v\} \in \binom{[n]}{2}} \bigl((n-1)x_{uv} + 6m\bigr)^2 \ge 0.$$
Expanding $\sum_{\{u,v\}} \bigl((n-1)x_{uv} + 6m\bigr)^2$ using $\sum_{\{u,v\}} x_{uv} = -3nm$ and $\binom{n}{2} = \frac{n(n-1)}{2}$ gives
$$Q_n = (n-1)^2 \sum_{\{u, v\}} x_{uv}^2 + 12(n-1)m(-3nm) + \binom{n}{2}(36m^2) = (n-1)^2 \sum_{\{u, v\}} x_{uv}^2 - 18n(n-1)m^2.$$
Substituting our expression for $\sum_{\{u,v\}} x_{uv}^2$ and using $36(n-1)^2 - 18n(n-1) = 18(n-1)(n-2)$ yields
$$Q_n = (n-1)^2(n-2)^2 \sum_{\{u, v\} \in \binom{[n]}{2}} d_F(u, v)^2 - 4(n-1)^2(n-2)\sum_{v \in [n]} \deg_F(v)^2 + 18(n-1)(n-2)m^2,$$
so dividing by $(n-1)^2(n-2) > 0$ gives the exact identity
$$(n-2) \sum_{\{u, v\} \in \binom{[n]}{2}} d_F(u, v)^2 = 4 \sum_{v \in [n]} \deg_F(v)^2 - \frac{18}{n-1} m^2 + \frac{Q_n}{(n-1)^2(n-2)}.$$
Substituting $\sum_{\{u, v\}} d_F(u, v)^2 = 2 P(F) - m^2 + m + \sum_{v \in [n]} \deg_F(v)^2$ from Lemma 2.2 yields
$$\begin{aligned}
2(n-2) P(F) &= (n-2) m^2 - (n-2) m - (n-2) \sum_{v \in [n]} \deg_F(v)^2 + (n-2) \sum_{\{u, v\} \in \binom{[n]}{2}} d_F(u, v)^2 \\
&= \left(n - 2 - \frac{18}{n-1}\right) m^2 - (n-2) m - (n-6) \sum_{v \in [n]} \deg_F(v)^2 + \frac{Q_n}{(n-1)^2(n-2)} \\
&\ge \left(n - 2 - \frac{18}{n-1}\right) m^2 - (n-2) m - (n-6) \sum_{v \in [n]} \deg_F(v)^2,
\end{aligned}$$
where the inequality drops the non-negative term $\frac{Q_n}{(n-1)^2(n-2)} \ge 0$. Multiplying the inequality by $(n-1)$ gives the cleared-denominator form. Setting $n = 6$ gives $8 P(F) \ge \frac{2}{5} m^2 - 4m$, i.e., $20 P(F) \ge m(m - 10)$. Setting $n = 7$ in the penultimate equality (where $(n-1)(n-2) = 30$, $2(n-1) = 12$, and $6m$ all share a factor of $6$, so $Q_7 = 36 Q$ and $\frac{Q_7}{(7-1)^2(7-2)} = \frac{36 Q}{36 \cdot 5} = \frac{1}{5} Q$) immediately yields
$$10 P(F) = 2m^2 - 5m - \sum_{v \in [7]} \deg_F(v)^2 + \frac{1}{5} Q \ge 2m^2 - 5m - \sum_{v \in [7]} \deg_F(v)^2. \quad \square$$

*(Remark: At $n = 6$ and $m = 12$, Lemma 2.3 gives $20 P(F) \ge 24$, so $P(F) \ge 2 > 1 = \binom{6}{6}$, independently reproving $g_3(6) \le 11$.)*

---

### Lemma 2.4 `(a)` (Degree-Square Bound at $n = 7$, $m = 18$)
Let $F \subseteq \binom{[7]}{3}$ be an avoiding family with $|F| = 18$. Then $\deg_F(v) \ge 7$ for every $v \in [7]$, $\sum_{v \in [7]} \deg_F(v) = 54$, and
$$\sum_{v \in [7]} \deg_F(v)^2 \le 438.$$

*Proof.* By `PROBLEM.md` Lemma 4 and the baseline $g_3(6) = 11$ (`PROBLEM.md` §2), every vertex $v \in [7]$ satisfies
$$\deg_F(v) = 18 - \bigl|F[[7] \setminus \{v\}]\bigr| \ge 18 - g_3(6) = 18 - 11 = 7.$$
Moreover, $\sum_{v \in [7]} \deg_F(v) = 3 \cdot 18 = 54$. Define the excess $x_v := \deg_F(v) - 7 \ge 0$ for each $v \in [7]$. Then $\sum_{v \in [7]} x_v = 54 - 7 \cdot 7 = 5$. Because all $x_v \ge 0$, every cross-product $2 x_u x_v \ge 0$, so
$$\sum_{v \in [7]} x_v^2 \le \left(\sum_{v \in [7]} x_v\right)^2 = 5^2 = 25.$$
Therefore,
$$\sum_{v \in [7]} \deg_F(v)^2 = \sum_{v \in [7]} (7 + x_v)^2 = 7 \cdot 49 + 14 \sum_{v \in [7]} x_v + \sum_{v \in [7]} x_v^2 = 343 + 70 + \sum_{v \in [7]} x_v^2 = 413 + \sum_{v \in [7]} x_v^2 \le 413 + 25 = 438.$$
(Equality in this degree-square bound holds if and only if one vertex has degree $12$ and the remaining six vertices have degree $7$ — which, as Theorem A shows, cannot be realized by an avoiding $18$-edge family.) $\square$

---

### Theorem A `(a)` ($g_3(7) = 17$)
The maximum number of edges of an avoiding $3$-uniform family on $[7]$ is $g_3(7) = 17$.

*Proof.*
1. **Lower bound:** By `PROBLEM.md` §3a (§1), the Star + Matching family $\mathcal{YE}(7)$ on $[7]$ is avoiding and has $|\mathcal{YE}(7)| = YE(7) = \binom{6}{2} + \lfloor 6/3 \rfloor = 17$ edges, so $g_3(7) \ge 17$.
2. **Upper bound:** Suppose for contradiction that there exists an avoiding $3$-uniform family $F_0$ on $[7]$ with $|F_0| \ge 18$. Deleting $|F_0| - 18$ arbitrary edges from $F_0$ yields, by `PROBLEM.md` Lemma 1, an avoiding subfamily $F \subseteq F_0$ on $[7]$ with $m = |F| = 18$.

   By Lemma 2.4, $\sum_{v \in [7]} \deg_F(v)^2 \le 438$. Applying Lemma 2.3 at $n = 7$ and $m = 18$ gives
   $$10 P(F) \ge 2 \cdot 18^2 - 5 \cdot 18 - \sum_{v \in [7]} \deg_F(v)^2 \ge 648 - 90 - 438 = 120,$$
   so $P(F) \ge 12$. On the other hand, since $F$ is avoiding on $[7]$, Lemma 2.1 yields $P(F) \le 7$. Thus $12 \le P(F) \le 7$, a contradiction.

Hence every avoiding $3$-uniform family on $[7]$ has at most $17$ edges, giving $g_3(7) \le 17$ and therefore $g_3(7) = 17$. $\square$

*(Remark on sharpness of the quadratic bound: Without the avoiding hypothesis, the lower bound $P(F) \ge 12$ at $m = 18$, $\deg \ge 7$ is sharp. Taking the $12$ star triples through $0$ omitting $\{0,1,2\}, \{0,3,4\}, \{0,5,6\}$ together with $\{1,2,3\}, \{1,2,4\}, \{3,4,5\}, \{3,4,6\}, \{5,6,1\}, \{5,6,2\}$ gives a non-avoiding $18$-edge family with degrees $(12, 7, 7, 7, 7, 7, 7)$, $Q = 0$, and $P(F) = 12$.)*

---

## 3. Bonus Corollary: Extremal Uniqueness at $m = 17$ `(a)`

The same quadratic method immediately forces any $17$-edge avoiding family on $[7]$ to have maximum degree at least $14$, and a short pigeonhole argument rules out degree $14$, proving uniqueness of the Star + Matching extremal family $\mathcal{YE}(7)$ without any computer search.

### Corollary (Extremal Uniqueness at $m = 17$) `(a)`
Every avoiding $3$-uniform family $F$ on $[7]$ with $|F| = 17$ is isomorphic to the Star + Matching family $\mathcal{YE}(7)$ (a full star at one vertex together with two disjoint triples partitioning the remaining six vertices).

*Proof.* Let $F \subseteq \binom{[7]}{3}$ be avoiding with $m = |F| = 17$. Let $\Delta(F) := \max_{v \in [7]} \deg_F(v)$.

**Step 1 ($\Delta(F) \ge 14$).** By `PROBLEM.md` Lemma 4 and $g_3(6) = 11$, every $v \in [7]$ satisfies
$$\deg_F(v) = 17 - \bigl|F[[7] \setminus \{v\}]\bigr| \ge 17 - 11 = 6,$$
and $\sum_{v \in [7]} \deg_F(v) = 3 \cdot 17 = 51$. By Lemma 2.1, $P(F) \le 7$, so Lemma 2.3 at $n = 7$, $m = 17$ gives
$$70 \ge 10 P(F) \ge 2 \cdot 17^2 - 5 \cdot 17 - \sum_{v \in [7]} \deg_F(v)^2 = 578 - 85 - \sum_{v \in [7]} \deg_F(v)^2 = 493 - \sum_{v \in [7]} \deg_F(v)^2,$$
whence $\sum_{v \in [7]} \deg_F(v)^2 \ge 493 - 70 = 423$.

Set $x_v := \deg_F(v) - 6 \ge 0$ for each $v \in [7]$, so $\sum_{v \in [7]} x_v = 51 - 7 \cdot 6 = 9$ and
$$\sum_{v \in [7]} \deg_F(v)^2 = \sum_{v \in [7]} (6 + x_v)^2 = 7 \cdot 36 + 12 \sum_{v \in [7]} x_v + \sum_{v \in [7]} x_v^2 = 360 + \sum_{v \in [7]} x_v^2,$$
which forces $\sum_{v \in [7]} x_v^2 \ge 423 - 360 = 63$. Suppose for contradiction that $\Delta(F) \le 13$, i.e., $0 \le x_v \le 7$ for all $v \in [7]$:
- If $\max_{v \in [7]} x_v \le 6$, then $\sum_{v \in [7]} x_v^2 \le 6 \sum_{v \in [7]} x_v = 54 < 63$.
- If $\max_{v \in [7]} x_v = 7$, say $x_{v_0} = 7$, then $\sum_{v \neq v_0} x_v = 9 - 7 = 2$, so $\sum_{v \in [7]} x_v^2 = 7^2 + \sum_{v \neq v_0} x_v^2 \le 49 + \bigl(\sum_{v \neq v_0} x_v\bigr)^2 = 49 + 4 = 53 < 63$.

Both cases contradict $\sum_{v \in [7]} x_v^2 \ge 63$. Hence $\Delta(F) \ge 14$.

**Step 2 ($\Delta(F) \neq 14$, forcing $\Delta(F) = 15$).** Since every vertex of $[7]$ lies in at most $\binom{6}{2} = 15$ triples, we have $\Delta(F) \le \binom{6}{2} = 15$; together with $\Delta(F) \ge 14$ from Step 1, ruling out $\Delta(F) = 14$ immediately forces $\Delta(F) = 15$.

Suppose for contradiction that $\Delta(F) = 14$. Relabelling vertices, let $\deg_F(0) = 14$, and let $\{0, 1, 2\}$ be the unique triple among the $\binom{6}{2} = 15$ triples containing $0$ that is absent from $F$. Let $H := F[\{1, 2, 3, 4, 5, 6\}]$ be the set of edges not containing $0$; then $|H| = 17 - 14 = 3$, say $H = \{A_1, A_2, A_3\}$.

For each $w \in \{1, 2, 3, 4, 5, 6\}$, set $S_w := [7] \setminus \{w\}$ (a $6$-subset containing $0$).
- First consider $w \in \{1, 2\}$. Since $\{0, 1, 2\} \not\subseteq S_w$, *every* triple of $S_w$ containing $0$ belongs to $F$. Thus for each $A_i \in H$ with $w \notin A_i$, its complement $B_i := S_w \setminus A_i$ contains $0$ and avoids $w$, so $B_i \in F$. Distinct edges $A_i, A_j \in H$ avoiding $w$ produce distinct complementary pairs $\{A_i, B_i\} \neq \{A_j, B_j\}$ in $F[S_w]$ (as $0 \notin A_i, A_j$ while $0 \in B_i, B_j$). Because $F$ is avoiding, $F[S_w]$ contains at most one complementary pair, so at most one edge of $H$ misses $w$. Equivalently, at least $2$ edges of $H$ contain $1$, and at least $2$ edges of $H$ contain $2$.
- Letting $c_i := |A_i \cap \{1, 2\}| \in \{0, 1, 2\}$ for $i = 1, 2, 3$, we therefore have
  $$c_1 + c_2 + c_3 \ge 2 + 2 = 4.$$
  Moreover, at most one $i \in \{1, 2, 3\}$ can satisfy $c_i = 0$ (if two had $c_i = 0$, at most one edge could contain $1$). Let $I := \{i \in \{1, 2, 3\} : c_i \ge 1\}$.
  - If $|I| = 3$, then $\sum_{i \in I} (c_i + 1) = c_1 + c_2 + c_3 + 3 \ge 4 + 3 = 7$.
  - If $|I| = 2$ (say $c_1 = 0$), then both $A_2$ and $A_3$ must contain both $1$ and $2$, so $c_2 = c_3 = 2$ and $\sum_{i \in I} (c_i + 1) = 3 + 3 = 6$.
  In either case, $\sum_{i \in I} (c_i + 1) \ge 6$.
- For each $i \in I$, we have $|A_i \cap \{3, 4, 5, 6\}| = 3 - c_i$, so $A_i$ misses $4 - (3 - c_i) = c_i + 1$ vertices in $\{3, 4, 5, 6\}$. Since $\sum_{i \in I} (c_i + 1) \ge 6$ across the $4$ vertices $\{3, 4, 5, 6\}$, by the Pigeonhole Principle there exists a vertex $w \in \{3, 4, 5, 6\}$ missed by at least $\lceil 6/4 \rceil = 2$ distinct edges $A_i, A_j$ with $i, j \in I$.
- For this $w$, both $A_i$ and $A_j$ lie in $S_w$. Because $i, j \in I$, each of $A_i, A_j$ intersects $\{1, 2\}$, so neither complement $S_w \setminus A_i$ nor $S_w \setminus A_j$ can equal $\{0, 1, 2\}$. As $\{0, 1, 2\}$ is the only triple containing $0$ absent from $F$, both $S_w \setminus A_i \in F$ and $S_w \setminus A_j \in F$. Again $0 \in (S_w \setminus A_i) \cap (S_w \setminus A_j)$ while $0 \notin A_i \cup A_j$, so $\{A_i, S_w \setminus A_i\}$ and $\{A_j, S_w \setminus A_j\}$ are two distinct complementary pairs in $F[S_w]$, contradicting that $F$ is avoiding.

Therefore $\Delta(F) = 15$, meaning some vertex $v \in [7]$ lies in all $\binom{6}{2} = 15$ triples containing $v$. By `PROBLEM.md` Lemma 6 (Full star), the remaining $17 - 15 = 2$ non-$v$ edges of $F$ are pairwise disjoint triples inside the $6$-element set $[7] \setminus \{v\}$, hence they partition $[7] \setminus \{v\}$ into two disjoint triples $T_1, T_2$. Consequently, any vertex bijection $[7] \to [7]$ sending $v \mapsto 0$ and mapping those two disjoint triples $T_1, T_2$ onto $\{1, 2, 3\}$ and $\{4, 5, 6\}$ gives an isomorphism $F \cong \mathcal{YE}(7)$. $\square$

---

## 4. Appendix A: Alternative Independent Proof (Vertex-Link Cross-Disjoint Bound) `(a)`

We present a completely independent elementary proof of $g_3(7) \le 17$ based on cross-disjoint pairs around a vertex of maximum degree (without invoking $g_3(6) = 11$).

For any $3$-uniform family $F \subseteq \binom{[7]}{3}$ and any vertex $v \in [7]$, let $S_v := [7] \setminus \{v\}$ (a $6$-set), let
$$L(v) := \bigl\{e \setminus \{v\} : v \in e \in F\bigr\} \subseteq \binom{S_v}{2}$$
be the **link graph** of $v$ on $S_v$ (so $|L(v)| = \deg_F(v)$), and let $F[S_v] := \{e \in F : v \notin e\}$ be the induced subfamily on $S_v$ (so $|F[S_v]| = |F| - \deg_F(v)$). Define the **cross-disjoint count** around $v$ by
$$X_v := \bigl|\bigl\{(A, p) \in F[S_v] \times L(v) : A \cap p = \emptyset\bigr\}\bigr|.$$

### Lemma A1 `(a)` (Avoiding Upper Bound $X_v \le 6$)
For every avoiding family $F \subseteq \binom{[7]}{3}$ and every $v \in [7]$, $X_v \le 6$.

*Proof.* If $(A, p) \in F[S_v] \times L(v)$ satisfies $A \cap p = \emptyset$, then $|A \cup p| = 3 + 2 = 5$, so there is a unique vertex $w \in S_v \setminus (A \cup p)$. Letting $U_w := [7] \setminus \{w\}$, both $A$ and $\{v\} \cup p$ belong to $F[U_w]$ and form a complementary partition of the $6$-set $U_w$. Distinct pairs $(A, p) \neq (A', p')$ with $A \cap p = A' \cap p' = \emptyset$ and missing vertex $w$ give distinct complementary pairs $\{A, \{v\} \cup p\} \neq \{A', \{v\} \cup p'\}$ in $F[U_w]$ (since $v \notin A, A'$ whereas $v \in \{v\} \cup p, \{v\} \cup p'$). Because $F$ is avoiding, $F[U_w]$ contains at most one complementary pair for each of the $6$ choices of $w \in S_v$, so $X_v \le 6$. $\square$

### Lemma A2 `(a)` (Missing-Link Cherry Bound)
Let $M$ be any simple graph on $6$ vertices with $k$ edges, where $3 \le k \le 8$, and let $d_M(i)$ denote the degree of vertex $i$ in $M$. Then the number of $2$-edge paths (cherries) in $M$ satisfies
$$C_2(M) := \sum_{i=1}^6 \binom{d_M(i)}{2} \le 3k - 4.$$

*Proof.* Let $\Delta := \max_{1 \le i \le 6} d_M(i) \le 5$.
- If $k = 3$, then $C_2(M)$ is at most the total number of edge pairs in $M$, so $C_2(M) \le \binom{3}{2} = 3 \le 3(3) - 4 = 5$.
- Assume $4 \le k \le 8$.
  - **Case $\Delta \le 3$:** For $d \in \{0, 1, 2, 3\}$, one checks directly that $\binom{d}{2} \le d$ (values $0, 0, 1, 3$ vs $0, 1, 2, 3$). Hence $C_2(M) \le \sum_{i=1}^6 d_M(i) = 2k \le 3k - 4$ (as $k \ge 4$).
  - **Case $\Delta = 4$:** Pick a vertex $u$ with $d_M(u) = 4$. Partition the edges of $M$ into the set $E_u$ of $4$ edges incident to $u$ and the set $E'$ of $k' := k - 4 \in \{0, 1, 2, 3, 4\}$ edges not incident to $u$. Counting intersecting edge pairs in $M$ (which equals $C_2(M)$): there are $\binom{4}{2} = 6$ pairs inside $E_u$, at most $\binom{k'}{2}$ pairs inside $E'$, and at most $2k'$ pairs between $E_u$ and $E'$ (each $e' \in E'$ has two endpoints not equal to $u$, hence intersects at most two edges of $E_u$). Thus
    $$(3k - 4) - C_2(M) \ge (3k' + 8) - \left(6 + 2k' + \frac{k'(k'-1)}{2}\right) = 2 + \frac{k'(3 - k')}{2} \ge 0 \quad \text{for } 0 \le k' \le 4.$$
  - **Case $\Delta = 5$:** Pick a vertex $u$ with $d_M(u) = 5$, and set $k' := k - 5 \in \{0, 1, 2, 3\}$. By the exact same edge partition into $E_u$ (size $5$) and $E'$ (size $k'$),
    $$(3k - 4) - C_2(M) \ge (3k' + 11) - \left(10 + 2k' + \frac{k'(k'-1)}{2}\right) = 1 + \frac{k'(3 - k')}{2} \ge 1 > 0 \quad \text{for } 0 \le k' \le 3.$$
In all cases $C_2(M) \le 3k - 4$. $\square$

### Lemma A3 `(a)` (Cross-Disjoint Lower Bound $X_v \ge 7$)
Let $F \subseteq \binom{[7]}{3}$ be any $3$-uniform family on $[7]$ with $|F| = 18$, and let $v \in [7]$ have maximum degree $d := \deg_F(v)$. Then $X_v \ge 7$.

*Proof.* Since $|F| = 18$, we have $|F[S_v]| = 18 - \deg_F(v) = 18 - d$, and since $\sum_{u \in [7]} \deg_F(u) = 3 \cdot 18 = 54$, the maximum degree satisfies $d \ge \lceil 54/7 \rceil = 8$ (and $d \le \binom{6}{2} = 15$). Let $M := \binom{S_v}{2} \setminus L(v)$ be the missing-edge graph of $L(v)$ on the $6$-set $S_v$, so $k := |M| = 15 - d$ satisfies $0 \le k \le 7$.

For each $A \in F[S_v]$, its complement $B := S_v \setminus A$ is a $3$-subset of $S_v$, and the pairs $p \in \binom{S_v}{2}$ disjoint from $A$ are precisely $\binom{B}{2}$. Setting $\mathcal{B} := \{S_v \setminus A : A \in F[S_v]\}$, we have $|\mathcal{B}| = |F[S_v]| = 18 - d = k + 3$. For each triple $B \in \mathcal{B}$, let $w_M(B) := \bigl|\binom{B}{2} \cap M\bigr| \in \{0, 1, 2, 3\}$ be the number of missing edges inside $B$; then the number of pairs $p \in L(v)$ disjoint from $A = S_v \setminus B$ is $3 - w_M(B)$. Summing over $\mathcal{B}$ gives
$$X_v = \sum_{B \in \mathcal{B}} \bigl(3 - w_M(B)\bigr) = 3(k + 3) - W, \qquad W := \sum_{B \in \mathcal{B}} w_M(B).$$
We prove $W \le 3k + 2$, which implies $X_v \ge (3k + 9) - (3k + 2) = 7$:
- **If $k \in \{0, 1, 2\}$:** Every edge of $M$ lies in $4$ triples of $\binom{S_v}{3}$, so $W \le \sum_{T \in \binom{S_v}{3}} w_M(T) = 4k \le 3k + 2$.
- **If $3 \le k \le 7$:** Let $t_j := |\{B \in \mathcal{B} : w_M(B) = j\}|$ for $j \in \{0, 1, 2, 3\}$, so $\sum_{j=0}^3 t_j = k + 3$ and $W = t_1 + 2t_2 + 3t_3$. Every triple $B \in \mathcal{B}$ with $w_M(B) = 2$ contains $1$ cherry of $M$, and every triple $B \in \mathcal{B}$ with $w_M(B) = 3$ contains $3$ cherries of $M$; since each cherry of $M$ spans a unique $3$-element subset of $S_v$, distinct triples $B \in \mathcal{B}$ contribute disjoint sets of cherries, giving
  $$t_2 + 3t_3 \le C_2(M).$$
  Comparing $W$ against $k + 3$ and $2(k + 3)$ gives two bounds:
  $$W \le (t_0 + t_1 + t_2 + t_3) + (t_2 + 2t_3) = (k + 3) + (t_2 + 3t_3) - t_3 \le k + 3 + C_2(M) - t_3,$$
  $$W \le 2(t_0 + t_1 + t_2 + t_3) + t_3 = 2(k + 3) + t_3.$$
  Adding these two inequalities and invoking Lemma A2 ($C_2(M) \le 3k - 4$) yields
  $$2W \le 3(k + 3) + C_2(M) \le 3k + 9 + (3k - 4) = 6k + 5.$$
  Since $W$ is an integer, $W \le 3k + 2$, and therefore $X_v \ge 7$. $\square$

### Alternative Proof of Theorem A ($g_3(7) \le 17$) `(a)`
The lower bound $g_3(7) \ge 17$ holds by $\mathcal{YE}(7)$ (§1). For the upper bound, suppose for contradiction that an avoiding $3$-uniform family $F_0 \subseteq \binom{[7]}{3}$ has $|F_0| \ge 18$. By `PROBLEM.md` Lemma 1, deleting $|F_0| - 18$ arbitrary edges yields an avoiding subfamily $F \subseteq F_0$ with $|F| = 18$. Choosing a vertex $v \in [7]$ of maximum degree in $F$ gives $X_v \le 6$ by Lemma A1 and $X_v \ge 7$ by Lemma A3, a contradiction. $\square$

*(Remark on related vertex-link variants: (i) is `(a)`; (ii) is a sketch only, labelled `(c)`, and is not used in any proof.)* Two closely related vertex-link variants also yield elementary contradictions at $|F| = 18$ without global quadratic bounds:
- **(i) Minimum-degree direct link-graph $G$ formulation:** Choosing a vertex $v \in [7]$ of *minimum* degree gives $\deg_F(v) \ge 18 - g_3(6) = 7$ (by `PROBLEM.md` Lemma 4 and $g_3(6) = 11$) alongside $\min_{u \in [7]} \deg_F(u) \le \lfloor 54/7 \rfloor = 7$, forcing $\deg_F(v) = 7$ and $|\mathcal{B}| = |F[S_v]| = 18 - 7 = 11$. Setting $G := L(v) \subseteq \binom{S_v}{2}$ (a $7$-edge graph on $S_v$) and defining
  $$w_G(T) := \left|\binom{T}{2} \cap G\right| \qquad \left(T \in \binom{S_v}{3}\right),$$
  each edge of $G$ lies in $4$ triples of $\binom{S_v}{3}$, so $\sum_{T \in \binom{S_v}{3}} w_G(T) = 4 \cdot 7 = 28$. Applying the cherry double-counting directly to $G$ yields $C_2(G) \le 15$ at $k = 7$ (a straightforward refinement of Lemma A2's $\Delta$-split — since $\Delta \le 3$ gives $C_2 \le 14$, $\Delta = 4, k' = 3$ gives $6 + 6 + 3 = 15$, and $\Delta = 5, k' = 2$ gives $10 + 4 + 1 = 15$ — which is not needed for Lemma A2 itself, as Lemma A2 only uses $C_2(M) \le 3k - 4 = 17$ at $k = 7$). Letting $c_G(T)$ denote the number of cherries of $G$ contained in $T$, every triple $T \in \binom{S_v}{3}$ satisfies $2 w_G(T) \le 3 + c_G(T)$ (checking $w_G(T) \in \{0, 1, 2, 3\}$ with $c_G(T) \in \{0, 0, 1, 3\}$ respectively: $0, 2 \le 3$, $4 = 3 + 1$, and $6 = 3 + 3$). Summing over the $9$ remaining triples $R \in \binom{S_v}{3} \setminus \mathcal{B}$ gives
  $$2 \sum_{R \in \binom{S_v}{3} \setminus \mathcal{B}} w_G(R) \le 3 \cdot 9 + \sum_{R \in \binom{S_v}{3} \setminus \mathcal{B}} c_G(R) \le 27 + C_2(G) \le 27 + 15 = 42,$$
  so $\sum_{R \in \binom{S_v}{3} \setminus \mathcal{B}} w_G(R) \le 21$, and hence
  $$X_v = \sum_{B \in \mathcal{B}} w_G(B) = 28 - \sum_{R \in \binom{S_v}{3} \setminus \mathcal{B}} w_G(R) \ge 28 - 21 = 7 > 6,$$
  contradicting Lemma A1.
- **(ii) Missing-edge triangle/$K_4$ sublemma formulation `(c)` (sketch, no proof given here):** At a maximum-degree vertex $v \in [7]$ with $d = \deg_F(v) \ge 8$ and $k = 15 - d \le 7$, one can also bound $W \le 3k + 2$ directly via $K_4$-free vs. $K_4$-containing triangle and $2$-edge-triple counts in $M$.

---

## 5. Appendix B: Independent Computational Sanity Checks `(d)`

**Classification Notice `(d)`.** All $16$ scripts in `teamwork/TW1/checks/` carry label **`(d)`** (*independent computational sanity checks, not relied upon in any `(a)` proof*). None of these scripts are cited or needed anywhere in the `(a)` pen-and-paper proofs of §§1–4. All $16$ scripts were executed via `./py` from the workspace root and exited with status `0`.

### 5.1 Script Inventory, Label Mapping, and Verification Summary `(d)`

Because the $16$ check scripts in `teamwork/TW1/checks/` were authored during exploratory Wave 1 and Wave 2 proof-development passes before final manuscript numbering was unified, several scripts print internal Wave 1/2 labels (`Lemma A–D`, `Lemma 1–5`, `Lemma A1–A4`). The table below maps every script and its internal labels to the final manuscript sections/lemmas, records two minor docstring/helper-name mismatches found upon inspection, and gives the execution status under `./py`.

| # | Script (`teamwork/TW1/checks/`) | Internal Script Labels / Scope | Final Manuscript Counterpart(s) | Notes & Discrepancies | Status (`./py`) |
|---|---|---|---|---|---|
| 1 | `check_133c532b_d8_d9.py` | `check_d_range(7, 10)`: $\max \sum c(T) < 3|H|-6$ for $d \in \{7, 8, 9, 10\}$ | §4 Lemma A3 & Remark (i)/(ii) | **Minor docstring mismatch:** module docstring says `"for d=9 and d=8"`, whereas `check_d_range(7, 10)` checks $d \in \{7, 8, 9, 10\}$. | `EXIT=0` |
| 2 | `check_133c532b_degree_bound.py` | $H$-bar complement identity on $\mathcal{YE}(7)$; exhaustive $d \in \{10, \dots, 15\}$ bound | §4 Lemma A1, Lemma A3 & Remark (ii) | Clean | `EXIT=0` |
| 3 | `check_133c532b_full_proof.py` | Script `Lemma 1` ($H$-bar identity); `Lemma 2, 3, 4` (Triangle Sublemma, $\sum g(T) \ge 8 > 6$ for $0 \le m \le 7$) | §4 Lemma A1 (`Lemma 1`); §4 Remark (ii) (`Lemma 2, 3, 4`) | Exhaustive over all $\sum_{m=0}^7 \binom{15}{m} = 16{,}384$ graphs | `EXIT=0` |
| 4 | `check_133c532b_triangle_bound.py` | Triangle / $P_3$ & $K_4$-free bounds on $6$-vertex $M$ ($0 \le m \le 7$, $d = 15 - m$) | §4 Remark (ii) | Clean | `EXIT=0` |
| 5 | `check_19d2952f_disj_spectra.py` | $\min \mathrm{sum}_7 = 7$ over all $\binom{20}{11} = 167{,}960$ size-$11$ families and $5{,}120$ avoiding $H$ spectra on $[6]$ | §4 Remark (i) | Clean | `EXIT=0` |
| 6 | `check_19d2952f_link_6set.py` | Min sum of $7$ smallest $\operatorname{disj}_H(e)$ over all $5{,}120$ avoiding $H$ ($|H| = 11$) on $[6]$ | §4 Lemma A1 & Remark (i) | Clean | `EXIT=0` |
| 7 | `check_19d2952f_theorem_a.py` | Script `Lemma A1` (min-deg bound); `Lemma A2` ($X_v \le 6$); `Lemma A3 & A4` ($C_2(G) \le 15$, $9$-triple sum $\le 21$, $11$-triple sum $\ge 7$) | §1 `PROBLEM.md` Lemma 4 (`Lemma A1`); §4 Lemma A1 (`Lemma A2`); §4 Remark (i) (`Lemma A3 & A4`) | Script's `Lemma A1–A4` use early Wave 1 numbering | `EXIT=0` |
| 8 | `check_3b0ff71c_audit_and_bounds.py` | General-$n$ identity & CS ($n=5,6,7$); witnesses ($P=7, Q=90$); continuous $\sum d_v^2 \le 438$; Family 2 $\Delta$-split $C_2(M) \le 3k-4$ | §2 Lemmas 2.2, 2.3, 2.4, Theorem A; §4 Lemma A2 | Clean | `EXIT=0` |
| 9 | `check_709001a1_quadratic_bound.py` | `n=6 baseline`; `Lemma A` ($e(F) \le 7$); `Lemma B` ($35\times 35$ kernel & $2e(F)$ id); `Lemma C` (SOS); `Lemma D` ($\sum \deg^2 \le 438$); `Theorem A` | §1 ($g_3(6)=11$); §2 Lemma 2.1 (`Lemma A`), Lemma 2.2 (`Lemma B`), Lemma 2.3 (`Lemma C`), Lemma 2.4 & Theorem A (`Lemma D`, `Theorem A`) | Script's `Lemma A–D` map to §2 Lemmas 2.1–2.4 | `EXIT=0` |
| 10 | `check_787c9944_audit_and_tightening.py` | $1$-line kernel ($n=5..8$); general-$n$ SOS ($n=5..8$, $n=6$ $m=12$); $n=7, m=18$ sharp SOS $=0$ at $P=12$; $m=17$ $\Delta \ge 14$; Family 2 ($0 \le k \le 8$) | §2 Lemmas 2.2, 2.3, 2.4, Theorem A (sharpness remark); §3 Step 1; §4 Lemma A2, Lemma A3 | Clean | `EXIT=0` |
| 11 | `check_92af2ae2_disjoint_pairs.py` | Identity & orthogonal codegree bound ($n=7$); $\max \sum d_v^2 = 438$; $\mathcal{YE}(7)$ $P=7$; $500$ greedy avoiding; $n=6$ exhaustive ($5{,}120$ families) | §1, §2 Lemmas 2.1, 2.2, 2.3, 2.4, Theorem A | Clean | `EXIT=0` |
| 12 | `check_92af2ae2_explore.py` | `check_kneser_min_edges_n7()`: degree spectra of $m=11$ ($5{,}120$ avoiding) and $m=10$ ($0$ disjoint pairs) on $[6]$ | §1 Baseline ($g_3(6) = 11$ background exploration) | **Minor helper-name mismatch:** function is named `check_kneser_min_edges_n7()`, whereas it enumerates $n = 6$ ($m = 11$ and $m = 10$). | `EXIT=0` |
| 13 | `check_92af2ae2_theorem_a.py` | Script `Lemma 1` ($P \le \binom{n}{6}$); `Lemma 2` ($\deg \ge 7$); `Lemma 3` ($2P$ id); `Lemma 4` (SOS); `Lemma 5` ($\sum \deg^2 \le 438$, $P \ge 12$, sharp $P=12$) | §2 Lemma 2.1 (`Lemma 1`), §1 `PROBLEM.md` Lemma 4 & §2 Lemma 2.4 (`Lemma 2`), Lemma 2.2 (`Lemma 3`), Lemma 2.3 (`Lemma 4`), Lemma 2.4 & Theorem A (`Lemma 5`) | Script's `Lemma 1–5` map to §1/§2 as shown | `EXIT=0` |
| 14 | `check_cff4a829_audit_and_tightening.py` | General-$n$ $N_k$ & SOS ($n=4..8$); $m=17$ ($\Delta \ge 14$ & $\deg(0)=14$ exhaustive $1{,}140$-triple pigeonhole); Family 2 $C_2(M) \le 3k-4$ ($3 \le k \le 8$) | §2 Lemmas 2.2, 2.3, Theorem A; §3 Step 1 & Step 2; §4 Lemma A2 & Remark (i) | Clean | `EXIT=0` |
| 15 | `check_db59362b_lemma_a1.py` | $X_v \le 1$ ($n=6$ exhaustive, $255{,}879$ families); $X_v \le 6$ ($n=7$ witnesses & $2{,}000$ random maximal avoiding) | §4 Lemma A1 | Clean | `EXIT=0` |
| 16 | `check_db59362b_lemma_a2_a3.py` | Exhaustive $C_2(M) \le 3k-4$, $W \le 3k+2$, $X_v \ge 7$ ($0 \le k \le 8$) + $5{,}000$ random $m=18$ samples | §4 Lemma A2, Lemma A3, §4 Alternative Proof | Clean (manuscript Lemma A3 restricts to $k \le 7$; script tests $0 \le k \le 8$) | `EXIT=0` |

**Summary of the Two Minor Script Mismatches (Audited):**
1. **`check_92af2ae2_explore.py`:** The helper function is named `check_kneser_min_edges_n7()`, whereas its active code exclusively enumerates $n = 6$ ($5{,}120$ avoiding $m = 11$ families and $1{,}024$ $0$-disjoint-pair $m = 10$ families on $[6]$, as noted in its inline comment because $\binom{35}{18}$ on $n = 7$ is too large for brute force).
2. **`check_133c532b_d8_d9.py`:** The module docstring says `"Sanity check for d=9 and d=8"`, whereas `__main__` invokes `check_d_range(7, 10)`, which checks the wider range $d \in \{7, 8, 9, 10\}$.

### 5.2 Full Verbatim `./py` Outputs `(d)`

All $16$ scripts were executed from the workspace root via:
```zsh
for f in teamwork/TW1/checks/*.py; do echo "=== $f ==="; ./py "$f"; echo "EXIT=$?"; done
```
Below is the complete, untruncated verbatim output:

```text
=== teamwork/TW1/checks/check_133c532b_d8_d9.py ===
[OK] d=7 (|H|=11, |M|=8): max sum c(T) = 26 < 27 = 3|H|-6, best_M=((0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3), (2, 3))
[OK] d=8 (|H|=10, |M|=7): max sum c(T) = 22 < 24 = 3|H|-6, best_M=((0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (1, 3))
[OK] d=9 (|H|=9, |M|=6): max sum c(T) = 19 < 21 = 3|H|-6, best_M=((0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 2))
[OK] d=10 (|H|=8, |M|=5): max sum c(T) = 16 < 18 = 3|H|-6, best_M=((0, 1), (0, 2), (0, 3), (0, 4), (0, 5))
EXIT=0
=== teamwork/TW1/checks/check_133c532b_degree_bound.py ===
[OK] Identity and upper bound verified on n=7 star+matching (17 edges).
[OK] d=10: max sum_{T} c(T) = 16 < 18 = 3|H|-6
[OK] d=11: max sum_{T} c(T) = 13 < 15 = 3|H|-6
[OK] d=12: max sum_{T} c(T) = 9 < 12 = 3|H|-6
[OK] d=13: max sum_{T} c(T) = 6 < 9 = 3|H|-6
[OK] d=14: max sum_{T} c(T) = 4 < 6 = 3|H|-6
[OK] d=15: max sum_{T} c(T) = 0 < 3 = 3|H|-6
EXIT=0
=== teamwork/TW1/checks/check_133c532b_full_proof.py ===
[OK] Lemma 1 identity verified on 103 avoiding families on n=7 (and n=6 witness).
[OK] m=0, h=3: Lemma 2, 3, 4 verified on all C(15,0) graphs; min sum g(T) = 9 >= 8 > 6.
[OK] m=1, h=4: Lemma 2, 3, 4 verified on all C(15,1) graphs; min sum g(T) = 8 >= 8 > 6.
[OK] m=2, h=5: Lemma 2, 3, 4 verified on all C(15,2) graphs; min sum g(T) = 9 >= 8 > 6.
[OK] m=3, h=6: Lemma 2, 3, 4 verified on all C(15,3) graphs; min sum g(T) = 9 >= 8 > 6.
[OK] m=4, h=7: Lemma 2, 3, 4 verified on all C(15,4) graphs; min sum g(T) = 8 >= 8 > 6.
[OK] m=5, h=8: Lemma 2, 3, 4 verified on all C(15,5) graphs; min sum g(T) = 8 >= 8 > 6.
[OK] m=6, h=9: Lemma 2, 3, 4 verified on all C(15,6) graphs; min sum g(T) = 8 >= 8 > 6.
[OK] m=7, h=10: Lemma 2, 3, 4 verified on all C(15,7) graphs; min sum g(T) = 8 >= 8 > 6.
[OK] Total 6-vertex graphs checked: 16384
EXIT=0
=== teamwork/TW1/checks/check_133c532b_triangle_bound.py ===
[OK] m=0 (d=15, h=3): min sum g(T) = 9 >= 8 > 6, max_t(M)=0, max_t_K4free=0
[OK] m=1 (d=14, h=4): min sum g(T) = 8 >= 8 > 6, max_t(M)=0, max_t_K4free=0
[OK] m=2 (d=13, h=5): min sum g(T) = 9 >= 8 > 6, max_t(M)=0, max_t_K4free=0
[OK] m=3 (d=12, h=6): min sum g(T) = 9 >= 8 > 6, max_t(M)=1, max_t_K4free=1
[OK] m=4 (d=11, h=7): min sum g(T) = 8 >= 8 > 6, max_t(M)=1, max_t_K4free=1
[OK] m=5 (d=10, h=8): min sum g(T) = 8 >= 8 > 6, max_t(M)=2, max_t_K4free=2
[OK] m=6 (d=9, h=9): min sum g(T) = 8 >= 8 > 6, max_t(M)=4, max_t_K4free=2
[OK] m=7 (d=8, h=10): min sum g(T) = 8 >= 8 > 6, max_t(M)=4, max_t_K4free=3
EXIT=0
=== teamwork/TW1/checks/check_19d2952f_disj_spectra.py ===
Over ALL C(20,11)=167960 families of size 11: min sum7 = 7, count <= 6: 0
Distinct sorted disj_H spectra for avoiding H of size 11: 16
  sum7=7 spectrum: (1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 4, 4, 4, 4, 4) (sum7=7)
EXIT=0
=== teamwork/TW1/checks/check_19d2952f_link_6set.py ===
Number of complementary pairs on 6 vertices: 10
Min sum of 7 smallest disj_H(e) over all 5120 H of size 11: 7
Count of H with sum7 <= 6: 0
EXIT=0
=== teamwork/TW1/checks/check_19d2952f_theorem_a.py ===
[Lemma A1 check] witnesses/t3_n7_construction.json: n=7, m=17, degs=[15, 6, 6, 6, 6, 6, 6], min_deg=6 <= 7, all degs >= 6
[Lemma A1 check] witnesses/t3_n7_A_17.json: n=7, m=17, degs=[6, 6, 6, 6, 15, 6, 6], min_deg=6 <= 7, all degs >= 6
[Lemma A1 check] witnesses/t3_n7_B_17.json: n=7, m=17, degs=[6, 6, 6, 6, 6, 15, 6], min_deg=6 <= 7, all degs >= 6
[Lemma A1 check] witnesses/t3_n6_construction.json: n=6, m=11, degs=[10, 5, 5, 5, 4, 4], min_deg=4 <= 5, all degs >= 1
[Lemma A2 check] Tested 63 (family, vertex) pairs on n=7: max LHS = 6 <= 6 (all passed)
[Lemma A3 & A4 check] Exhaustively checked all 6435 7-edge graphs on 6 vertices: max sum C(d_u,2) = 15 <= 15; max 9-triple weight sum = 21 <= 21; min 11-triple weight sum = 7 >= 7
ALL CHECKS PASSED
EXIT=0
=== teamwork/TW1/checks/check_3b0ff71c_audit_and_bounds.py ===
[PASS] General-n identity & Cauchy-Schwarz bound verified (n=5 exhaustive, n=6,7 x1500).
  [WITNESS] witnesses/t3_n7_A_17.json: m=17, P=7, degs=[6, 6, 6, 6, 6, 6, 15], sum(deg^2)=441, 10P=70 >= 52, Q=90
  [WITNESS] witnesses/t3_n7_B_17.json: m=17, P=7, degs=[6, 6, 6, 6, 6, 6, 15], sum(deg^2)=441, 10P=70 >= 52, Q=90
  [WITNESS] witnesses/t3_n7_construction.json: m=17, P=7, degs=[6, 6, 6, 6, 6, 6, 15], sum(deg^2)=441, 10P=70 >= 52, Q=90
[PASS] Continuous real bound sum(d_v^2) <= 438 verified (10000 samples, max=424.121332).
[INFO] 18-edge non-avoiding concentrated family achieves P=8; 5000 uniform random 18-edge 3-graphs min P=10.
[PASS] Family 2 elementary Delta-split bound verified for k=3 (all C(15,3) graphs, max C(d_i,2)=3 <= 5).
[PASS] Family 2 elementary Delta-split bound verified for k=4 (all C(15,4) graphs, max C(d_i,2)=6 <= 8).
[PASS] Family 2 elementary Delta-split bound verified for k=5 (all C(15,5) graphs, max C(d_i,2)=10 <= 11).
[PASS] Family 2 elementary Delta-split bound verified for k=6 (all C(15,6) graphs, max C(d_i,2)=12 <= 14).
[PASS] Family 2 elementary Delta-split bound verified for k=7 (all C(15,7) graphs, max C(d_i,2)=15 <= 17).
[PASS] Family 2 elementary Delta-split bound verified for k=8 (all C(15,8) graphs, max C(d_i,2)=19 <= 20).
[ALL 3b0ff71c AUDIT CHECKS PASSED]
EXIT=0
=== teamwork/TW1/checks/check_709001a1_quadratic_bound.py ===
[PASS] n=6 baseline: 10 complementary pairs, YE(6)=11 avoiding.
[PASS] Lemma B & Lemma C: 35x35 kernel and 342 random families across sizes 0..35 exact.
[PASS] Lemma A on n=7: YE(7) has 17 edges and e(F)=7; 50 greedy families had max |F|=15, max e(F)=7 <= 7.
[PASS] Lemma D & Theorem A: checked all 462 degree patterns; max sum(deg^2)=438, min 10*e(F) >= 120 > 70.
EXIT=0
=== teamwork/TW1/checks/check_787c9944_audit_and_tightening.py ===
[PASS] 1-line pointwise kernel identity verified exhaustively for n = 5, 6, 7, 8.
[PASS] General-n SOS identity verified (n=5 exhaustive; n=6,7,8 random); all 125,970 m=12 families on n=6 have P >= 2 >= 2.
  [Witness] witnesses/t3_n7_A_17.json: m=17, P=7, max_deg=15, sum_deg^2=441, SOS=90
  [Witness] witnesses/t3_n7_B_17.json: m=17, P=7, max_deg=15, sum_deg^2=441, SOS=90
  [Witness] witnesses/t3_n7_construction.json: m=17, P=7, max_deg=15, sum_deg^2=441, SOS=90
[PASS] n=7 m=18 bound (462 compositions, max sum_deg^2=438, sharp SOS=0 at P=12) and m=17 Delta>=14 corollary (max sum_deg^2 for Delta<=13 is 413 < 423) passed.
  [Family 2] k=0 (d=15): max c2=0, min disj_M=0, max W=0 <= 2
  [Family 2] k=1 (d=14): max c2=0, min disj_M=0, max W=4 <= 5
  [Family 2] k=2 (d=13): max c2=1, min disj_M=0, max W=6 <= 8
  [Family 2] k=3 (d=12): max c2=3, min disj_M=0, max W=9 <= 11
  [Family 2] k=4 (d=11): max c2=6, min disj_M=0, max W=13 <= 14
  [Family 2] k=5 (d=10): max c2=10, min disj_M=0, max W=16 <= 17
  [Family 2] k=6 (d=9): max c2=12, min disj_M=3, max W=19 <= 20
  [Family 2] k=7 (d=8): max c2=15, min disj_M=6, max W=22 <= 23
  [Family 2] k=8 (d=7): max c2=19, min disj_M=9, max W=26 <= 26
[PASS] Wave 1 Family 2 exhaustive check over all 6-vertex graphs with 0 <= k <= 8 passed.
[ALL WAVE 2 AUDIT & TIGHTENING CHECKS PASSED]
EXIT=0
=== teamwork/TW1/checks/check_92af2ae2_disjoint_pairs.py ===
[OK] Identity & orthogonal codegree bound passed on 2000 random n=7 3-graphs.
     Random m=18, min_deg>=7 samples tested: 30, min P observed: 17
[OK] Exhaustive check on degree sequences (d_v >= 7, sum = 54): max sum(d_v^2) = 438 at (7, 7, 7, 7, 7, 7, 12), giving 2P >= 24.0 (P >= 12).
[OK] Star+Matching on n=7: m=17, avoiding=True, P=7, degs=[15, 6, 6, 6, 6, 6, 6]
[OK] 500 maximal greedy avoiding families on n=7 all satisfy P <= 7 (max observed: 7).
[OK] n=6 exhaustive check on all 5120 avoiding m=11 families passed.
EXIT=0
=== teamwork/TW1/checks/check_92af2ae2_explore.py ===
n=6, m=11 avoiding families: 5120 total labeled
Distinct sorted degree sequences for m=11 on n=6: [(1, 6, 6, 6, 7, 7), (2, 5, 5, 6, 7, 8), (2, 5, 6, 6, 7, 7), (3, 4, 4, 7, 7, 8), (3, 4, 5, 6, 6, 9), (3, 4, 5, 6, 7, 8), (3, 4, 6, 6, 7, 7), (3, 5, 5, 6, 6, 8), (3, 5, 6, 6, 6, 7), (4, 4, 4, 7, 7, 7), (4, 4, 5, 5, 5, 10), (4, 4, 5, 5, 6, 9), (4, 4, 5, 5, 7, 8), (4, 4, 5, 6, 7, 7), (4, 5, 5, 5, 6, 8), (4, 5, 5, 6, 6, 7), (5, 5, 5, 6, 6, 6)]
Min degree in m=11 on n=6: 1, Max degree: 10
Distinct sorted degree sequences for m=10 (0 disjoint pairs) on n=6: [(0, 6, 6, 6, 6, 6), (1, 5, 5, 5, 7, 7), (2, 4, 4, 6, 6, 8), (2, 4, 6, 6, 6, 6), (3, 3, 3, 7, 7, 7), (3, 3, 5, 5, 5, 9), (3, 3, 5, 5, 7, 7), (3, 5, 5, 5, 5, 7), (4, 4, 4, 4, 4, 10), (4, 4, 4, 4, 6, 8), (4, 4, 4, 6, 6, 6), (5, 5, 5, 5, 5, 5)]
EXIT=0
=== teamwork/TW1/checks/check_92af2ae2_theorem_a.py ===
[PASS] Lemma 1 (P(F) <= C(n,6)): n=6 exhaustive (m=11 -> P=1); n=7 Star+Matching (m=17, P=7); 500 random maximal avoiding (max m=17, max P=7 <= 7).
[PASS] Lemma 2 (deg(v) = 18 - |F[S_v]| >= 7, sum=54): verified on 500 random m=18 families (41 had all |F[S_v]| <= 11, all satisfied 7 <= deg <= 12).
[PASS] Lemma 3 (local n0(e) formula & global 2P(F) identity): exhaustive on n=5 (1024 graphs), 1000 random on n=6, 1000 random on n=7.
[PASS] Lemma 4 (exact algebraic sum-of-squares identity): verified on 2000 random n=7 3-graphs and 1000 random n=6 3-graphs.
[PASS] Lemma 5 (max sum deg^2 = 438 over all 7 partitions, giving P >= 12): argmax=(7, 7, 7, 7, 7, 7, 12), sharp non-avoiding example achieves P=12.
[ALL CHECKS PASSED]
EXIT=0
=== teamwork/TW1/checks/check_cff4a829_audit_and_tightening.py ===
[PASS] General-n N_k counts & exact SOS identity verified for n=4..8 (1500 random 3-graphs); n=6 (m=12 -> P>=2) and n=7 (m=18 -> P>=12) checked.
[PASS] m=17 on n=7: max sum x_v^2=53<=57<63 for max deg<=13; deg(0)=14 yields 0 avoiding families (all 1140 triples) and pigeonhole witness >=2 in S_w confirmed.
[PASS] Family 2 C_2(M) audit at k=3: max C_2 = 3 <= 5
[PASS] Family 2 C_2(M) audit at k=4: max C_2 = 6 <= 8
[PASS] Family 2 C_2(M) audit at k=5: max C_2 = 10 <= 11
[PASS] Family 2 C_2(M) audit at k=6: max C_2 = 12 <= 14
[PASS] Family 2 C_2(M) audit at k=7: max C_2 = 15 <= 17
[PASS] Family 2 C_2(M) audit at k=8: max C_2 = 19 <= 20
[ALL AUDIT CHECKS PASSED]
EXIT=0
=== teamwork/TW1/checks/check_db59362b_lemma_a1.py ===
[PASS] n=6 exhaustive: 255879 avoiding families checked, max X_v = 1 <= 1
[PASS] n=7 witnesses (3 files): max X_v = 6 <= 6
[PASS] n=7 random maximal avoiding (2000 trials): max X_v = 6 <= 6
EXIT=0
=== teamwork/TW1/checks/check_db59362b_lemma_a2_a3.py ===
[PASS] k=0: max sum C(d_i,2) =  0 (<= N/A), max W =  0 <=  2, min X_v =  9 >= 7
[PASS] k=1: max sum C(d_i,2) =  0 (<= N/A), max W =  4 <=  5, min X_v =  8 >= 7
[PASS] k=2: max sum C(d_i,2) =  1 (<= N/A), max W =  6 <=  8, min X_v =  9 >= 7
[PASS] k=3: max sum C(d_i,2) =  3 (<=  5), max W =  9 <= 11, min X_v =  9 >= 7
[PASS] k=4: max sum C(d_i,2) =  6 (<=  8), max W = 13 <= 14, min X_v =  8 >= 7
[PASS] k=5: max sum C(d_i,2) = 10 (<= 11), max W = 16 <= 17, min X_v =  8 >= 7
[PASS] k=6: max sum C(d_i,2) = 12 (<= 14), max W = 19 <= 20, min X_v =  8 >= 7
[PASS] k=7: max sum C(d_i,2) = 15 (<= 17), max W = 22 <= 23, min X_v =  8 >= 7
[PASS] k=8: max sum C(d_i,2) = 19 (<= 20), max W = 26 <= 26, min X_v =  7 >= 7
[PASS] 5000 random 18-edge families on n=7: min X_{v_max} = 10 >= 7
EXIT=0
```

---

## 6. Remaining Gaps

None. All 16 sanity-check scripts in `teamwork/TW1/checks/` pass via `./py` (`EXIT=0`); they carry label `(d)` and are not relied upon in any `(a)` proof.

PROVED: Every avoiding 3-uniform family on [7] has at most 17 edges ($g_3(7) = 17$), and every avoiding 17-edge family on [7] is isomorphic to the Star + Matching family $\mathcal{YE}(7)$ (`(a)`).
