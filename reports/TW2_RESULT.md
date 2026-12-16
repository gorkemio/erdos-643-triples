# Elementary Proof of Theorem B for Erdős #643 ($n = 7$, $|F| = 17$)

## 1. Exact Statement of Theorem B

**Theorem B — Label `(a)`.** Let $F \subseteq \binom{[7]}{3}$ be an avoiding $3$-uniform family on the ground set $[7] = \{0, 1, 2, 3, 4, 5, 6\}$ with $|F| = 17$. Then there exists a vertex $v \in [7]$ such that $F$ consists of all $\binom{6}{2} = 15$ triples of $[7]$ containing $v$, together with two pairwise disjoint triples contained in $[7] \setminus \{v\}$.

---

## 2. Relied-Upon Premises and Policy Compliance

1. **Independence from `teamwork/TW1/RESULT.md`:** No result of `teamwork/TW1/RESULT.md` is cited or relied upon; the cardinality $|F| = 17$ is taken strictly as a hypothesis of Theorem B.
2. **Permitted Axioms and Results Used:** Every deduction in this proof rests solely on the following permitted material from `PROBLEM.md`:
   - `PROBLEM.md` §1: ground set $[n] = \{0, 1, \dots, n - 1\}$ with $t = 3$; a $3$-uniform family $F \subseteq \binom{[n]}{3}$; the forbidden configuration $A, B, C, D \in F$ with $A \cap B = \emptyset$, $C \cap D = \emptyset$, $A \cup B = C \cup D$, and $\{A, B\} \ne \{C, D\}$; and the equivalent **local form** stating that $F$ is avoiding if and only if for every $6$-element subset $S \subseteq [n]$, at most one of the $10$ partitions of $S$ into two disjoint triples has both triples in $F$.
   - `PROBLEM.md` §4, **Lemma 6 (Full Star)**: for $n \ge 6$, if an avoiding family $F$ on $[n]$ contains all $\binom{n-1}{2}$ triples containing a vertex $v \in [n]$, then the triples of $F$ not containing $v$ are pairwise disjoint.
   *(While `PROBLEM.md` §2 value $g_3(6) = 11$ and `PROBLEM.md` §4 Lemmas 1–4 are also permitted, the proof below uses only `PROBLEM.md` §1 and Lemma 6.)*
3. **Excluded Sources:** No appeal is made to `[HMY26]`, `[Z26]`, `PROBLEM.md` §8, `structure/extremal_n7.json`, or any SAT/DRAT classification or solver computation.
4. **Claim Labels (`AGENTS.md` §5):** Theorem B and every numbered lemma below carry label **`(a)`** (elementary and completely proved).
5. **Numerical Sanity Checks:** Each numbered lemma and the completion step of Theorem B have a dedicated verification script in `teamwork/TW2/checks/`, executed on $n = 7$ via `./py` from the workspace root with exit code `0`.

---

## 3. Numbered Lemmas and Numerical Sanity Checks

### Lemma 1 — Label `(a)` (Degree Pigeonhole Lower Bound)

**Statement.** Let $F \subseteq \binom{[7]}{3}$ be any $3$-uniform family on $[7]$ with $|F| = 17$, and for each vertex $v \in [7]$ denote its degree by $\deg_F(v) = |\{T \in F : v \in T\}|$. Then
$$\sum_{v \in [7]} \deg_F(v) = 51,$$
and therefore there exists a vertex $v \in [7]$ with $\deg_F(v) \ge 8$ (equivalently, $k := 15 - \deg_F(v) \in \{0, 1, \dots, 7\}$).

**Proof.** Double-counting incidences $(v, T)$ with $v \in T \in F$ yields
$$\sum_{v \in [7]} \deg_F(v) = \sum_{T \in F} |T| = 3|F| = 3 \cdot 17 = 51.$$
If $\deg_F(v) \le 7$ held for every $v \in [7]$, we would have $\sum_{v \in [7]} \deg_F(v) \le 7 \cdot 7 = 49 < 51$, a contradiction. Since any vertex $v \in [7]$ belongs to at most $\binom{6}{2} = 15$ triples of $[7]$, choosing $v \in [7]$ to maximize $\deg_F(v)$ gives $8 \le \deg_F(v) \le 15$, and hence $k = 15 - \deg_F(v) \in \{0, 1, \dots, 7\}$. $\square$

**Numerical Check (executed on $n = 7$ before invoking Lemma 1):**
- Command: `./py teamwork/TW2/checks/check_lemma1_deg_pigeonhole_d6ebb99c.py`
- Exit code: `0`
- Verbatim Output:
```text
[OK] Lemma 1 check passed on n=7: 4652 non-increasing degree sequences summing to 51 all have max_deg >= 8; star+matching degs=[15, 6, 6, 6, 6, 6, 6]; 500 random 17-edge families have sum(deg)=51 and min(max_deg)=8 >= 8
```

---

### Lemma 2 — Label `(a)` (Link-Complement Conflict and Local Degree Inequalities)

**Setup and Notation.** Let $F \subseteq \binom{[7]}{3}$ be an avoiding family with $|F| = 17$, and fix an arbitrary vertex $v \in [7]$. Set $S_v = [7] \setminus \{v\}$ (so $|S_v| = 6$) and $k = 15 - \deg_F(v) \ge 0$. Define:
- $L_v = \bigl\{\{x, y\} \in \binom{S_v}{2} : \{v, x, y\} \in F\bigr\}$, the link graph of $v$, of size $|L_v| = \deg_F(v) = 15 - k$;
- $M_v = \binom{S_v}{2} \setminus L_v$, the missing-link graph on $S_v$, of size $|M_v| = \binom{6}{2} - (15 - k) = k$;
- $H_v = \{T \in F : v \notin T\}$, the non-star sub-family, of size $|H_v| = |F| - \deg_F(v) = 17 - (15 - k) = k + 2$;
- $H_v^c = \{S_v \setminus T : T \in H_v\} \subseteq \binom{S_v}{3}$, the complement family inside $S_v$, of size $|H_v^c| = |H_v| = k + 2$.

For each vertex $w \in S_v$, define the conflict count
$$c(w) = \bigl|\{B \in H_v^c : w \in B \text{ and } B \setminus \{w\} \notin M_v\}\bigr|.$$
For each vertex $u \in S_v$, let $\deg_{M_v}(u) = |\{f \in M_v : u \in f\}|$ denote its degree in the graph $M_v$. For each triple $B \in H_v^c$, let $e_{M_v}(B) = |\{e \in M_v : e \subset B\}|$, and for each edge $e \in M_v$, let $\deg_{H_v^c}(e) = |\{B \in H_v^c : e \subset B\}|$.

**Statement.** For every $v \in [7]$:
- **(2a)** For every $w \in S_v$, $c(w) \le 1$.
- **(2b)** $\displaystyle\sum_{B \in H_v^c} \bigl(3 - e_{M_v}(B)\bigr) = \sum_{w \in S_v} c(w) \le 6$, and consequently $\displaystyle\sum_{e \in M_v} \deg_{H_v^c}(e) \ge 3k$.
- **(2c)** For every edge $e = \{a, b\} \in M_v$ with $r := \deg_{H_v^c}(e) \ge 1$, we have $\deg_{M_v}(a) \ge r$, $\deg_{M_v}(b) \ge r$, $k \ge 2r - 1$, and $M_v$ contains at least $2r - 1$ edges incident to $\{a, b\}$ (i.e., containing $a$ or $b$).

**Proof.**
- **(2a):** Fix $w \in S_v$. If $B \in H_v^c$ contributes to $c(w)$, then $w \in B$ and $p_B := B \setminus \{w\} \in \binom{S_v}{2} \setminus M_v = L_v$, so $E_B := \{v\} \cup p_B \in F$. Simultaneously, $T_B := S_v \setminus B \in H_v \subseteq F$ satisfies $v \notin T_B$. Because $v \notin S_v \supseteq T_B$ and $p_B \subset B = S_v \setminus T_B$, the triples $T_B$ and $E_B$ are disjoint, and their union is
  $$T_B \cup E_B = (S_v \setminus B) \cup (B \setminus \{w\}) \cup \{v\} = (S_v \setminus \{w\}) \cup \{v\} = [7] \setminus \{w\}.$$
  Suppose for contradiction that two distinct triples $B_1 \ne B_2$ in $H_v^c$ both contributed to $c(w)$. Then $T_{B_1} = S_v \setminus B_1 \ne S_v \setminus B_2 = T_{B_2}$, and $T_{B_1} \ne E_{B_2}$ since $v \notin T_{B_1}$ whereas $v \in E_{B_2}$. Thus $\{T_{B_1}, E_{B_1}\}$ and $\{T_{B_2}, E_{B_2}\}$ are two distinct partitions of the $6$-element set $[7] \setminus \{w\}$ into disjoint triples with all four triples in $F$, contradicting the local form of avoiding (`PROBLEM.md` §1). Hence $c(w) \le 1$.
- **(2b):** For each $B \in H_v^c$, its three $2$-element subsets are $\{B \setminus \{w\} : w \in B\}$, of which $e_{M_v}(B)$ lie in $M_v$ and $3 - e_{M_v}(B)$ lie outside $M_v$. Summing over $B \in H_v^c$, interchanging the order of summation, and applying (2a) across the $|S_v| = 6$ vertices gives
  $$\sum_{B \in H_v^c} \bigl(3 - e_{M_v}(B)\bigr) = \sum_{w \in S_v} c(w) \le \sum_{w \in S_v} 1 = 6.$$
  Using $|H_v^c| = k + 2$ and $\sum_{B \in H_v^c} e_{M_v}(B) = \sum_{e \in M_v} \deg_{H_v^c}(e)$, we obtain
  $$3(k + 2) - \sum_{e \in M_v} \deg_{H_v^c}(e) \le 6 \implies \sum_{e \in M_v} \deg_{H_v^c}(e) \ge 3k.$$
- **(2c):** Let $e = \{a, b\} \in M_v$ satisfy $r = \deg_{H_v^c}(e) \ge 1$, and write the $r$ triples of $H_v^c$ containing $e$ as $B_i = \{a, b, x_i\}$ ($1 \le i \le r$), where $x_1, \dots, x_r \in S_v \setminus \{a, b\}$ are pairwise distinct.
  - Applying (2a) at $w = a$, at most one index $i \in \{1, \dots, r\}$ has $B_i \setminus \{a\} = \{b, x_i\} \notin M_v$; hence at least $r - 1$ of the pairs $\{b, x_1\}, \dots, \{b, x_r\}$ lie in $M_v$.
  - Symmetrically, applying (2a) at $w = b$, at least $r - 1$ of the pairs $\{a, x_1\}, \dots, \{a, x_r\}$ lie in $M_v$.

  The edge $e = \{a, b\} \in M_v$ contains both $a$ and $b$, the edges $\{b, x_i\} \in M_v$ contain $b$ and not $a$, and the edges $\{a, x_i\} \in M_v$ contain $a$ and not $b$. These three collections of edges are pairwise disjoint and all incident to $\{a, b\}$. Therefore $\deg_{M_v}(a) \ge 1 + (r - 1) = r$, $\deg_{M_v}(b) \ge 1 + (r - 1) = r$, and $M_v$ contains at least $1 + (r - 1) + (r - 1) = 2r - 1$ edges incident to $\{a, b\}$, so $k = |M_v| \ge 2r - 1$. $\square$

**Numerical Check (executed on $n = 7$ before invoking Lemma 2):**
- Command: `./py teamwork/TW2/checks/check_lemma2_link_complement_d6ebb99c.py`
- Exit code: `0`
- Verbatim Output:
```text
[OK] Lemma 2 check passed on n=7: star+matching verified on all 7 vertices; 400 random maximal avoiding families checked (0 with |F|=17), total active edges verified=54; non-avoiding counterexample properly failed
```

---

### Lemma 3 — Label `(a)` (Eliminating $\max_{e \in M_v} \deg_{H_v^c}(e) \le 3$ for $1 \le k \le 7$)

**Statement.** Let $F \subseteq \binom{[7]}{3}$ be an avoiding family with $|F| = 17$, and suppose $v \in [7]$ satisfies $1 \le k := 15 - \deg_F(v) \le 7$. Then it is impossible that $\deg_{H_v^c}(e) \le 3$ for every $e \in M_v$.

**Proof.** Assume for contradiction that $1 \le k \le 7$ and $\deg_{H_v^c}(e) \le 3$ for every $e \in M_v$. We examine two ranges for $k$:

1. **Case $1 \le k \le 4$:** For each $e \in M_v$, either $\deg_{H_v^c}(e) = 0$ or Lemma 2(2c) gives $2\deg_{H_v^c}(e) - 1 \le k \le 4$; by integrality, $\deg_{H_v^c}(e) \le 2$ in all cases. Summing over the $k \ge 1$ edges of $M_v$ gives
   $$\sum_{e \in M_v} \deg_{H_v^c}(e) \le 2|M_v| = 2k < 3k,$$
   contradicting Lemma 2(2b).
2. **Case $k \in \{5, 6, 7\}$:** Combining Lemma 2(2b) with the hypothesis $\deg_{H_v^c}(e) \le 3$ yields
   $$3k \le \sum_{e \in M_v} \deg_{H_v^c}(e) \le 3|M_v| = 3k,$$
   forcing $\deg_{H_v^c}(e) = 3$ for every edge $e \in M_v$. By Lemma 2(2c) with $r = 3$, every endpoint $u$ of any edge of $M_v$ satisfies $\deg_{M_v}(u) \ge 3$. Setting $U = \{u \in S_v : \deg_{M_v}(u) \ge 1\}$ for the non-isolated vertices of $M_v$, the handshaking identity gives
   $$3|U| \le \sum_{u \in U} \deg_{M_v}(u) = 2|M_v| = 2k \implies |U| \le \left\lfloor \frac{2k}{3} \right\rfloor.$$
   Since $M_v$ is a simple graph on $U$, we also have $k = |M_v| \le \binom{|U|}{2}$:
   - If $k = 5$, then $|U| \le \lfloor 10/3 \rfloor = 3$, so $|M_v| \le \binom{3}{2} = 3 < 5$, a contradiction.
   - If $k = 7$, then $|U| \le \lfloor 14/3 \rfloor = 4$, so $|M_v| \le \binom{4}{2} = 6 < 7$, a contradiction.
   - If $k = 6$, then $|U| \le \lfloor 12/3 \rfloor = 4$ and $6 \le \binom{|U|}{2}$, forcing $|U| = 4$ and $M_v = \binom{U}{2} \cong K_4$ (all $6$ pairs in $U$ belong to $M_v$, while the two vertices in $S_v \setminus U$ are isolated). Consequently, for any triple $B \in H_v^c$, $e_{M_v}(B) = \binom{|B \cap U|}{2}$ equals $3$ if $B \subseteq U$ and at most $\binom{2}{2} = 1$ if $B \not\subseteq U$. Because $|H_v^c| = k + 2 = 8$ and at most $\binom{4}{3} = 4$ triples of $H_v^c$ are subsets of $U$, at least $8 - 4 = 4$ triples $B \in H_v^c$ have $e_{M_v}(B) \le 1$, whereas $3 - e_{M_v}(B) \ge 0$ for all $B \in H_v^c$. Thus
     $$\sum_{B \in H_v^c} \bigl(3 - e_{M_v}(B)\bigr) \ge 4(3 - 1) = 8 > 6,$$
     contradicting Lemma 2(2b). $\square$

**Numerical Check (executed on $n = 7$ before invoking Lemma 3):**
- Command: `./py teamwork/TW2/checks/check_lemma3_low_codeg_d6ebb99c.py`
- Exit code: `0`
- Verbatim Output:
```text
     k=1: checked all 15 graphs M; 0 admit |H^c|=3 with c<=1 and max_e deg<=3
     k=2: checked all 105 graphs M; 0 admit |H^c|=4 with c<=1 and max_e deg<=3
     k=3: checked all 455 graphs M; 0 admit |H^c|=5 with c<=1 and max_e deg<=3
     k=4: checked all 1365 graphs M; 0 admit |H^c|=6 with c<=1 and max_e deg<=3
     k=5: checked all 3003 graphs M; 0 admit |H^c|=7 with c<=1 and max_e deg<=3
     k=6: checked all 5005 graphs M; 0 admit |H^c|=8 with c<=1 and max_e deg<=3
     k=7: checked all 6435 graphs M; 0 admit |H^c|=9 with c<=1 and max_e deg<=3
[OK] Lemma 3 check passed on n=7: all k=1..7 with max_e deg<=3 ruled out; k=5,6,7 structural steps verified
```

---

### Lemma 4 — Label `(a)` (Eliminating $\max_{e \in M_v} \deg_{H_v^c}(e) \ge 4$ for $1 \le k \le 7$)

**Statement.** Let $F \subseteq \binom{[7]}{3}$ be an avoiding family with $|F| = 17$, and suppose $v \in [7]$ satisfies $1 \le k := 15 - \deg_F(v) \le 7$. Then no edge $e \in M_v$ can satisfy $\deg_{H_v^c}(e) \ge 4$.

**Proof.** Assume for contradiction that some edge $e = \{a, b\} \in M_v$ has $r := \deg_{H_v^c}(e) \ge 4$. By Lemma 2(2c),
$$7 \ge k \ge 2r - 1 \ge 7,$$
which forces $r = 4$ and $k = 7$. Furthermore, Lemma 2(2c) shows that $M_v$ contains at least $2r - 1 = 7$ edges incident to $\{a, b\}$. Since $|M_v| = k = 7$, every edge of $M_v$ meets $\{a, b\}$, and hence $S_v \setminus \{a, b\}$ spans no edges of $M_v$.

Now $|H_v^c| = k + 2 = 9$, and $r = 4$ of its triples contain $\{a, b\}$. Let $\mathcal{R} = \{B \in H_v^c : \{a, b\} \not\subset B\}$, so $|\mathcal{R}| = 9 - 4 = 5$. Because no triple in $\mathcal{R}$ contains both $a$ and $b$, $\mathcal{R}$ partitions into three pairwise disjoint subsets:
- $\mathcal{R}_a = \{B \in \mathcal{R} : a \in B\}$: since $b \notin B$, we have $B \setminus \{a\} \subset S_v \setminus \{a, b\}$, so $B \setminus \{a\} \notin M_v$; thus every $B \in \mathcal{R}_a$ is counted in $c(a)$, giving $|\mathcal{R}_a| \le c(a) \le 1$ by Lemma 2(2a).
- $\mathcal{R}_b = \{B \in \mathcal{R} : b \in B\}$: symmetrically, $a \notin B$ implies $B \setminus \{b\} \notin M_v$, giving $|\mathcal{R}_b| \le c(b) \le 1$ by Lemma 2(2a).
- $\mathcal{R}_0 = \{B \in \mathcal{R} : a \notin B,\; b \notin B\}$.

Consequently, $|\mathcal{R}_0| = 5 - |\mathcal{R}_a| - |\mathcal{R}_b| \ge 5 - 1 - 1 = 3$. Every triple $B \in \mathcal{R}_0$ lies inside $S_v \setminus \{a, b\}$ and therefore has $e_{M_v}(B) = 0$. Since $3 - e_{M_v}(B) \ge 0$ for all $B \in H_v^c$, summing over $H_v^c$ yields
$$\sum_{B \in H_v^c} \bigl(3 - e_{M_v}(B)\bigr) \ge \sum_{B \in \mathcal{R}_0} (3 - 0) = 3|\mathcal{R}_0| \ge 9 > 6,$$
contradicting Lemma 2(2b). $\square$

**Numerical Check (executed on $n = 7$ before invoking Lemma 4):**
- Command: `./py teamwork/TW2/checks/check_lemma4_high_codeg_d6ebb99c.py`
- Exit code: `0`
- Verbatim Output:
```text
[OK] Lemma 4 check passed on n=7: valid (r>=4, k<=7) pairs=[(4, 7)]; checked all 420 7-edge graphs incident to {a,b} (all 5-triple extensions fail c<=1 with cost >= 9 when c(a),c(b)<=1); scanned all 6435 7-edge graphs on 6 vertices
```

---

## 4. Proof of Theorem B — Label `(a)`

**Proof of Theorem B.** Let $F \subseteq \binom{[7]}{3}$ be an avoiding family on $[7]$ with $|F| = 17$.
1. By **Lemma 1**, there exists a vertex $v \in [7]$ with $\deg_F(v) \ge 8$, so $k := 15 - \deg_F(v) \in \{0, 1, \dots, 7\}$.
2. Suppose $1 \le k \le 7$, so $M_v$ is nonempty. Then either $\deg_{H_v^c}(e) \le 3$ for every $e \in M_v$, which is impossible by **Lemma 3**, or $\deg_{H_v^c}(e) \ge 4$ for some $e \in M_v$, which is impossible by **Lemma 4**.
3. Thus $k = 0$, meaning $\deg_F(v) = 15$. Because there are exactly $\binom{6}{2} = 15$ triples of $[7]$ containing $v$, $F$ contains all $15$ triples through $v$.
4. The remaining $|F| - 15 = 17 - 15 = 2$ triples of $F$ do not contain $v$ and therefore lie in $[7] \setminus \{v\}$. By **`PROBLEM.md` Lemma 6** (Full Star, applied with $n = 7 \ge 6$), all triples of $F$ not containing $v$ are pairwise disjoint.

Hence $F$ consists of all $15$ triples containing $v$ together with two pairwise disjoint triples contained in $[7] \setminus \{v\}$. $\square$

**Numerical Check for Theorem B Completion on $n = 7$:**
- Command: `./py teamwork/TW2/checks/check_theoremB_n7_d6ebb99c.py`
- Exit code: `0`
- Verbatim Output:
```text
[OK] Theorem B completion check passed on n=7: checked all 190 pairs of non-star triples with full star at v=0; disjoint & avoiding=10, intersecting & non-avoiding=180 (0 intersecting & avoiding); max pairwise disjoint triples in [7]\{0}=2; all 10 avoiding families have sorted degrees [6,6,6,6,6,6,15]
```

---

## 5. Remaining Gaps

None. Every claim, lemma, and theorem is elementary, self-contained, labeled `(a)`, relies strictly on `PROBLEM.md` §1 and Lemma 6, and has been numerically checked on $n = 7$ via `./py` scripts in `teamwork/TW2/checks/`.

PROVED: Every avoiding 3-uniform family F on [7] with |F| = 17 consists of all 15 triples through some vertex v together with two disjoint triples in [7] \ {v} (label (a)).
