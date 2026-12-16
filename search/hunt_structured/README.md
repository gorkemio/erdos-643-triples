# Structured Counterexample Hunt for [Z26] Theorem 1.3 (`search/hunt_structured/`)

Evaluates `V(H) = 2|E(H)| - |shadow(H)| - |D(H)|` over structured avoiding 3-uniform hypergraphs and scans their local neighborhoods for `n = 8..14` (plus design notes up to `n = 25`).

## Result Summary

- **Counterexamples (`V(H) > 0`) found:** **0** across all 391 existing workspace families (`witnesses/`, `structure/`, `search/{anneal,designs,extend,symmetric}`), 27,737 induced/trimmed PG(2,4)/AG(2,5) subhypergraphs, all star/partial-star/Lemma-5/intersecting/cyclic constructions, and **6,502,107** neighborhood evaluations (1-add, 1-del, 1-for-1, 2-add, 2-del, 1-del+2-add, 2-del+1-add, 2-for-2, 3-bridging-add, greedy trajectories, and ruin-and-rebuild kicks).
- **Non-empty `V(H) = 0` equality cases:** Discovered **three** atomic `V = 0` building blocks (`K_5` on 5 vertices, `T_{3,3}` on 6 vertices, `T_{3,4}` on 7 vertices) and **two** gluing mechanisms (standard Lemma 5 `<= 1`-vertex overlaps, AND non-Lemma-5 `BB <-> AB` 2-vertex overlaps between `T_{3,3}`/`T_{3,4}` blocks), yielding **146 distinct isomorphism classes** of non-empty `V = 0` avoiding families on `active_n <= 14`:
  - 3 atoms (`active_n = 5, 6, 7`)
  - 49 multi-block Lemma 5 unions (7 pure-`K_5` partial `S(2,5,n)` + 42 mixed `{K_5, T_{3,3}, T_{3,4}}`)
  - 94 non-Lemma-5 `BB <-> AB` 2-vertex-overlapping gluings (`active_n = 10..14`).

## Mathematical Explanations of `V(H)` Values

1. **Disjoint `D`-witness obstruction (elementary):** If a pair `{x, y}` lies in `D(H)` via two disjoint witness pairs `{a, b}` and `{c, d}`, then `{x,a,b} U {y,c,d} = {y,a,b} U {x,c,d}` is a forbidden configuration. Hence for every `{x, y} in D(H)`, the witness graph `L_H(x) ∩ L_H(y)` is intersecting (either a triangle `K_3` or a star `K_{1,r}`).
2. **Induced subhypergraphs of `S(2,5,n)` designs (PG(2,4), AG(2,5)):** Because distinct lines intersect in `<= 1` vertex, `shadow(H[S])` and `D(H[S])` decompose disjointly across lines, yielding the exact identity:
   `V(H[S]) = -4 * c_4(S) - c_3(S) <= 0`
   where `c_k(S)` is the number of lines meeting `S` in `k` vertices (verified on 27,737 subsets). Equality `V = 0` holds iff `c_4(S) = c_3(S) = 0` (e.g., full planes `n = 21, 25`, 2 lines `n = 9`, 2 parallel lines in AG(2,5) `n = 10`), or after trimming to 5-lines only.
3. **Stars and `YE(n)`:** For a star centered at `0` with link graph `G` on `v` non-isolated vertices and `m` edges, `|E| = m`, `|shadow| = m + v`, `|D| = |E(G^(2))|`, so `V = m - v - |E(G^(2))|`. For the full star on `n` vertices, `V = -(n-1)`. Adding `k` disjoint matching edges to the full star adds `+1` to `|E|`, `0` to `|shadow|`, and `+3` to `|D|` per edge, giving `V(YE(n)) = -(n-1) - floor((n-1)/3)`.
4. **`T_{3,k}` family:** All triples with 2 vertices in `A` (`|A| = 3`) and 1 in `B` (`|B| = k`) form an intersecting (hence avoiding) family with `|E| = 3k`, `|shadow| = 3 + 3k`, `|D| = 3 + C(k,2)`, so `V(T_{3,k}) = -(k-3)(k-4)/2`. This vanishes precisely at `k = 3` (`T_{3,3}`, `n=6, |E|=9, |sh|=12, |D|=6`) and `k = 4` (`T_{3,4}`, `n=7, |E|=12, |sh|=15, |D|=9`).
5. **Exact additivity for Lemma 5 and `BB <-> AB` gluings:** Whenever blocks have pairwise disjoint `shadow` AND pairwise disjoint `D` sets while remaining avoiding, `V(U_i H_i) = sum_i V(H_i)`. In `T_{3,k}`, pairs inside `B` lie in `D \ shadow` while pairs in `A x B` lie in `shadow \ D`; identifying a `BB` pair of one block with an `AB` pair of another keeps both `shadow` and `D` disjoint and preserves avoidance, producing 94 non-Lemma-5 `V = 0` classes on `n <= 14`.

## Files

- `core.py`: Independent evaluator, `FastHypergraph` incremental state, exact isomorphism checker, urgent `V > 0` handler.
- `step1_evaluate_existing.py`: Evaluates all files in `witnesses/`, `structure/`, and `search/{anneal,designs,extend,symmetric}`.
- `step2_structured_families.py`: PG(2,4)/AG(2,5) induced & trimmed subsets, stars/partial stars, pure `K_5` partial `S(2,5,n)`, mixed Lemma 5, intersecting families, STS, and overlap tests.
- `step2b_deep_constructions.py`: `T_{3,k}` sweep, complete Lemma 5 enumeration with `{K_5, T_{3,3}, T_{3,4}}`, overlap repair tests, exact `Z_n`-invariant cyclic search.
- `step3_perturbation_scan.py`: Generalized `V = 0` gluing enumeration and 5.62M-evaluation perturbation scan across 110 structured seeds.
- `step4_deep_perturb_and_analysis.py`: Exact Lemma-5 vs non-Lemma-5 classification, deep 2-for-2 & 3-bridging-add scans on 18 core seeds, and verified export of 41 representative JSONs in `results/`.
