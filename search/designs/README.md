# Combinatorial Designs & Exact Completion Search (`search/designs/`)

This directory contains the `@designs` worker's code, logs, seeds, and candidates for STEP H1 (Erdos #643, `t = 3`, target range `n = 10..19`).

## Scripts

- `common.py`: Explicit constructions of `PG(2,4)`, `AG(2,5)`, `AG(2,4)`, `PG(2,3)`, Lemma 5 block-to-edge builder, avoiding checker, and the HiGHS 0-1 exact completion / restricted-pool optimization engine (`exact_complete`, `threads=2`).
- `approach1_punctured.py`:
  - **1A**: Structurally distinct punctures of `PG(2,4)` (collinear sets, arcs, hyperoval, Baer subplane `PG(2,2)`, Hermitian unital, two lines, random subsets), `AG(2,5)` (lines, parallel/intersecting lines, grids, 6-arc), and `PG(2,3)` for `n = 10..19`, followed by exact HiGHS completion over all individually compatible triples.
  - **1B**: Drop-and-complete hybrid ILPs dropping truncated size-3 lines, size-4 lines, parallel classes, or subsets of size-5 lines, then solving exact completion over all remaining compatible triples.
- `approach2_packings.py`:
  - **2A**: Maximum `K5` and weighted `(K5, K4)` linear-space packings (`|B_i cap B_j| <= 1`) solved via HiGHS, followed by exact HiGHS completion beyond Lemma 5.
  - **2B**: Large-block (`k >= 6`, filled with star+matching `YE(k)`) plus optimal `(K5, K4)` external packing + exact HiGHS completion.
  - **2C**: Resolvable / GDD / KTS lifted designs (`AG(2,3)`, `TD(3,5)`, `KTS(15)` via `PG(3,2)` spreads, lifted by `r` points at infinity) + exact completion.
- `approach3_hybrids.py`:
  - **3A**: Explicit star-deficient 2-sunflower + matching non-star `YE(n)` construction for `n = 12, 15, 18` (`n = 0 mod 3`), plus exact near-star local replacement ILPs (`forbid_full_star=True`, freeing active neighborhoods of size `w = 6..10` around the star center) for all `n = 10..19`.
  - **3B**: Overlapping 5-block cyclic unions (explicitly breaking Lemma 5's `|B_i cap B_j| <= 1`) and double-star (`{0,1}`) + 5-blocks hybrid ILPs (`forbid_full_star=True`).
  - **3C**: Partial-unfreeze ILPs on `PG(2,4)` punctures (`n = 16..19`), unfreezing all lines incident to chosen infinity/affine vertices.
- `approach4_deep.py`:
  - **4A**: Randomized greedy + 1-out-2-in local search for `K5`-packings on `n = 16..19` + exact completion.
  - **4B**: Classical overlapping symmetric designs / biplanes: `(11,5,2)` Paley biplane, `(16,6,2)` `GF(2)^4` biplane, and cyclic overlapping 5-block pools on `n = 19`, solved via exact HiGHS subfamily extraction + full completion.
  - **4C**: Surgical vertex-unfreezing ILPs on `PG(2,4) - 2 pts` (`n = 19`), unfreezing all edges touching 1, 2, or 3 infinity points or 1..2 affine points.

## Summary Table (`n = 10..19`)

All reported families are verified `[ OK ]` via `./py tools/verify.py`. No family with `|F| > YE(n)` was found.

| `n` | `YE(n)` | Best pure design / Lemma 5 | Best after exact completion (low-deg design) | Best overlapping / biplane pool | Best non-star overall (near-star / sunflower) | Non-star `YE(n)` found? |
|---:|---:|---:|---:|---:|---:|:---:|
| 10 | 39 | 22 (`pg23_del3_tri`) | 29 (`k5k4_pack` +9 / `pg24_del11` +11) | 35 (`cyclic_overlap5`) | 38 (`near_star_w6..8`, `double_star`) | No |
| 11 | 48 | 30 (`ag23_lifted_r2`) | 35 (`k5_pack` +15 / `pg24_del10`) | 39 (`biplane_11_5_2` / `cyclic_overlap5`) | 47 (`near_star_w6..8`, `double_star`) | No |
| 12 | 58 | 40 (`pg23_del1_col`) | 42 (`k5_pack` +12 / `pg24_del9_two_lines` +14) | 40 (`cyclic_overlap5`) | **58** (`sunflower_nonstar`, `max_deg=54 < 55`) | **Yes** |
| 13 | 70 | 52 (`PG(2,3)`) | 52 (`PG(2,3)` +0; `k5k4_pack` 42 -> 51) | 50 (`cyclic_overlap5`) | 69 (`near_star_w6..8`, `double_star`) | No |
| 14 | 82 | 60 (`pg24_del7_ho+1`) | 64 (`pg24_del7_ho+1` +4 / `k5_pack` 40 -> 64) | 54 (`cyclic_overlap5`) | 81 (`near_star_w6..8`, `double_star`) | No |
| 15 | 95 | 75 (`pg24_del6_ho`) | 79 (`pg24_del6_ho` +4 / `k5_pack` 60 -> 79) | 65 (`cyclic_overlap5`) | **95** (`sunflower_nonstar`, `max_deg=90 < 91`) | **Yes** |
| 16 | 110 | 90 (`pg24_del5_5arc`) | 90 (`pg24_del5_5arc` +0 / `6xK5` 60 -> 90) | 86 (`biplane_16_6_2`) | 109 (`near_star_w6..8`) | No |
| 17 | 125 | 108 (`pg24_del4_4arc`) | 108 (`pg24_del4_4arc` +0 / `7xK5` 70 -> 108) | — | 124 (`near_star_w6..8`) | No |
| 18 | 141 | 129 (`pg24_del3_tri`) | 129 (`pg24_del3_tri` +0) | — | **141** (`sunflower_nonstar`, `max_deg=135 < 136`) | **Yes** |
| 19 | 159 | 153 (`PG(2,4)-2pts`) | 153 (`PG(2,4)-2pts` +0; surgical unfreeze = 153) | 130 (`cyc19_5blk_a/b`) | 158 (`near_star_w6..8`) | No |

## Structural Findings & Why Each Approach Hit a Wall

1. **Rigidity of intersecting 4/5-blocks (elementary)**: If an avoiding family contains all triples of two blocks `B_1, B_2` with `|B_1| >= 3`, `|B_2| >= 4`, and `B_1 cap B_2 = {d}`, then no triple `{a, b, c}` with `a, b in B_1 \ {d}` and `c in B_2 \ {d}` can be added (because `{a,b,d} + {c,u,v}` and `{a,b,c} + {d,u,v}` share the same 6-set for any `u, v in B_2 \ {c, d}`).
   - Consequently, punctured `PG(2,4)` for `n = 16..19` has `0` individually compatible external triples.
   - Even after unfreezing all 8 four-lines, the 3-line, and 4 of the 12 five-lines in `PG(2,4) - 2 pts` (`n = 19`, keeping only 80 edges fixed, 249 compatible candidates), HiGHS returned `OPTIMAL = 153 < 159`.
   - Unfreezing all 3 infinity points of `PG(2,4) - 2 pts` (keeping only the 80-edge `AG(2,4)` affine core, 409 candidates) yielded `153` with HiGHS dual bound `UB = 156 < 159` (45s `TIME_LIMIT`).
   - By contrast, when size-4 lines are absent (e.g. `PG(2,4)` minus a hyperoval at `n = 15`: 6 five-lines + 15 three-lines = 75 edges), exact completion genuinely beats Lemma 5 (`75 -> 79`, `OPTIMAL`), and `TD(3,5)` at `n = 15` improves from `55 -> 72`.
2. **Exact elementary bound `D(19, 5, 2) = 12` and `D(18, 5, 2) <= 10`**:
   - On `n = 19`, any point lies in at most `floor(18/4) = 4` five-blocks. If all points have degree `<= 3`, `5b <= 57 => b <= 11`. If some point has degree 4, its 4 blocks cover 17 points, leaving 2 vertices; every other 5-block must hit at least one of those 2 vertices, yielding at most `4 + 4 + 4 = 12` five-blocks total. Thus no `K5`-packing on `n = 19` can exceed the 12 five-blocks already present in `PG(2,4) - 2 pts`.
   - Similarly on `n = 18`, a degree-4 vertex forces `b <= 8`, so all degrees `<= 3` gives `b <= 10`.
3. **Non-star `YE(n)` families at `n = 12, 15, 18` (`n = 0 mod 3`)**:
   - Independently constructed via Approach 2B (`bigblock_k{n-2}` + completion) and Approach 3A (star minus `{0,4,5}` + 2-petal sunflower `{1,2,3}, {1,4,5}` + `(n-6)/3` disjoint triples), matching the verified witnesses in `witnesses/t3_n{12,15,18}_agent_*.json` (already promoted by `@anneal`/`@extend`). Exact completion verified `compat = 0` on all three.
   - For `n != 0 mod 3`, exact local-replacement ILPs around star+matching (`w = 6..8`, up to 10 active vertices, `forbid_full_star=True`) hit `OPTIMAL = YE(n) - 1`.

## Saved Seeds & Logs

- Seeds for `@anneal`: `search/designs/seeds/seed_n{10..19}_approach{1,2,3}_*.json` (all verified `[ OK ]`).
- Candidates: `search/designs/candidates/t3_n{12,15,18}_*.json` (all verified `[ OK ]`).
- JSON logs: `search/designs/logs/approach{1,2,3,4}_results.json`.
