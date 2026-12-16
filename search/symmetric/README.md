# Symmetry-Based Heuristic Search for Erdos #643 (t = 3, n = 10..19)

This directory contains the `@symmetric` worker code, intermediate results, seeds, and
verified candidates for STEP H1 (searching for avoiding 3-uniform hypergraphs on `[n]`
with `|F| > YE(n)` or non-isomorphic to star+matching at `|F| == YE(n)` for `n = 10..19`).

All runs used `./py` (HiGHS 1.16.0 via `highspy`, `threads=2` set explicitly on every
`Highs` instance). Every saved family was checked with `tools/verify.py` (`[ OK ]`).
All counts below are **lower bounds / symmetry-restricted observations only**; an
exact optimum of an orbit-union ILP is optimal ONLY among `G`-invariant families for
that specific group `G`, NEVER a proof of optimality for `g_3(n)`. Time-limited runs
are strictly unknown.

## Files

- `orbit_ilp.py`: Core exact orbit-union 0-1 ILP solver (`solve_orbit_ilp`) and
  asymmetric fixed-core sub-ILP solver (`solve_fixed_subset_ilp`). Eliminates
  self-conflicting orbits (`x_i = 0`), extracts exact minimal size-2/3/4 orbit nogoods,
  and adds shared continuous pair variables `p_{i,j} >= x_i + x_j - 1` with
  `sum p_{i,j} <= 1` for 6-set signatures with >= 3 distinct orbit pairs. Supports
  `forbid_full_star` (`deg(v) <= C(n-1, 2) - 1` per vertex orbit) and Hamming local
  branching around a `G`-invariant seed.
- `groups.py`: Permutation group catalog generator (`build_group_catalog`) covering:
  1. Cyclic `Z_m` and dihedral `D_m` with `0..4` fixed points (plus swaps/cycles/S_3/V_4 on fixed points).
  2. Multi-cycle small cyclic/dihedral/wreath actions (`Z_k`, `D_k`, `Z_k wr Z_2`, unequal `Z_a + Z_b`).
  3. Transitive direct products (`Z_a x Z_b`, `D_a x Z_b`, `D_a x D_b`) and elementary abelian
     groups (`Z_2^3`, `Z_2^2 x Z_3`, `Z_2^4`, `Z_2^2 x Z_4`, `Z_2 x Z_3^2`) with `0..3` fixed points.
  4. Affine/Frobenius groups `AGL(1, q)` and subgroups `Z_q : Z_d` (plus Frobenius `AGammaL(1, q)`)
     for primes `p in {5, 7, 11, 13, 17, 19}` and prime powers `q in {8, 9, 16}` (+ fixed points).
  5. Projective linear groups `PSL(2, q)`, `PGL(2, q)`, `PGammaL(2, q)` on `q + 1` points
     (`q in {7, 8, 9, 11, 13, 16, 17}`), plus `PSL(2, 11)` on 11 points, `A_5`/`S_5` on 10 pairs,
     icosahedral `A_5`/`A_5 x Z_2` on 12 vertices, and `A_6`/`S_6` on 15 pairs.
  6. Point/set stabilizers in `PGammaL(3, 4)` acting on `PG(2, 4) \ D` for `n = 19` (del 2 pts),
     `18` (del 3 collinear / triangle), `17` (del 4-arc / 4 collinear / 3+1), `16` (del line ->
     `AG(2, 4)` and `AGL(2, 4)` subgroups; del 5-arc -> `A_5`/`S_5`), `15` (del hyperoval -> `A_6`/`S_6`;
     del line+pt -> `GL(2, 4)`), `14` (del Baer subplane `PG(2, 2)` -> `GL(3, 2)`), `12` (del
     Hermitian unital -> `PGU(3, 2)`), together with automatically extracted cyclic, point-stabilizer,
     and 2-generated subgroups.
  7. `AG(2, 5)` 3-parallel-line stabilizer subgroups on `n = 15`.
- `run_sweep.py`: **Approach 1** driver (deduplicated exact orbit-union ILP sweep across `n = 10..19`).
- `run_pg24_relax.py`: **Approach 2A (Geometric)** driver (deeper 20-35s solves on `PG(2, 4)`/`Z_2^4`
  groups + explicit 2-step `G -> H < G` Hamming local branching around `PG(2, 4)-2pts` on `n = 19`
  and `PG(2, 4)-tri` on `n = 18`).
- `run_relax.py`: **Approach 2A (Small Cyclic/Klein) + Approach 2B (Asymmetric Core-Repair LNS)**
  driver across `n = 10..19`.
- `results/`: JSON checkpoints (`sweep_n10..19.json`, `relax_n10..19.json`, `pg24_relax.json`).
- `seeds/`: Verified non-star and low-degree symmetric/relaxed seeds (for downstream local search).
- `candidates/`: Verified non-star `YE(n)` candidates (all `[ OK ]` via `tools/verify.py`).

## Results Summary (n = 10..19)

No avoiding family with `|F| > YE(n)` was found. All 114 JSON files in `seeds/` and
`candidates/` passed `./py tools/verify.py` (`[ OK ]`).

| n | YE(n) | Unique groups | Solved (Opt / TL) | App.1 Best any | App.1 Best non-star | App.1 Best low-deg (max_deg, group) | App.2 Best non-star | App.2 Best low-deg (max_deg) | Non-star YE(n)? |
|---:|---:|---:|---:|---:|---:|---|---:|---|---|
| 10 | 39 | 78 | 72 / 6 | 39 | 38 | 30 (9, `Z_10`) | 38 | 31 (12) | No |
| 11 | 48 | 76 | 68 / 8 | 48 | 47 | 33 (17, `Z_8_x_Z3`; 9, `Z_11`) | 47 | 39 (12) | No |
| 12 | 58 | 114 | 98 / 16 | 58 | 58 | 48 (13, `D3_c4_f0`) | 58 | 49 (13) | Yes (max_deg=54, matches `witnesses/t3_n12_agent_58.json`) |
| 13 | 70 | 85 | 72 / 13 | 70 | 69 | 52 (12, `Frob_Z13_d12` = PG(2,3)) | 69 | 53 (15) | No |
| 14 | 82 | 105 | 78 / 25 | 82 | 81 | 65 (14, `Z_13_fix1_nostar`) | 81 | 65 (14) | No |
| 15 | 95 | 138 | 102 / 29 | 95 | 95 | 79 (16, `PG24_delHyperoval_A6_sub_ord24`) | 95 | 79 (16) | Yes (max_deg=90, matches `witnesses/t3_n15_agent_95.json`) |
| 16 | 110 | 152 | 108 / 29 | 110 | 109 | 84 (16, `Z_14_diag_Z2`) | 109 | 92 (19, `V4_on16_f0`) | No |
| 17 | 125 | 153 | 94 / 36 | 125 | 124 | 108 (20, `PG24_del4arc_frob48`) | 124 | 108 (20) | No |
| 18 | 141 | 169 | 99 / 35 | 141 | 141 | 129 (22, `PG24_del3tri_frob108`) | 141 | 129 (22) | Yes (max_deg=135, matches `witnesses/t3_n18_agent_141.json`) |
| 19 | 159 | 160 | 92 / 32 | 159 | 158 | 153 (25, `PG24_del2_sw288`) | 158 | 153 (25) | No |

Total unique orbit partitions cataloged in Approach 1: **1,230** (883 solved to exact
group-restricted optimality, 229 time-limited, 118 skipped at `num_alive > 240` and
explored via Approach 2A).

## Key Structural Findings

1. **Novel K_4^(3)-free V_4-symmetric family on n = 16 (`|E| = 92`)**:
   `seeds/seed_lowdeg_n16_V4_f0_m92.json` is invariant under a fixed-point-free Klein four-group
   `V_4 = Z_2 x Z_2` on 16 vertices, has balanced degrees `[19^4, 17^8, 16^4]`, `|shadow| = |D| = 118/120`,
   and contains **zero** `K_4^(3)` and **zero** `K_5^(3)` subhypergraphs. It strictly beats
   punctured `PG(2, 4)-5arc` (90) and `AG(2, 4)` (80) on `n = 16`, demonstrating that non-design
   balanced avoiding families can surpass Lemma-5 block unions even at `n = 16` (though still
   below `YE(16) = 110`).
2. **Other notable balanced symmetric families**:
   - `n = 12`: `D3_c4_f0` achieves 48 edges (`max_deg = 13`), breaking to 49 via Approach 2B LNS.
   - `n = 14`: `Z_13_fix1_nostar` achieves 65 edges with almost-regular degrees `[14^13, 13]`
     (52 edges of `PG(2, 3)` on 13 vertices plus a 13-edge orbit through the fixed point).
   - `n = 10`: Exact orbit-ILP optimum under a fixed-point-free involution (`Z_2`, five 2-cycles)
     is `30` (solved in 0.32s).
3. **Why large transitive / high-symmetry groups fell short**:
   - Large orbits frequently self-conflict (`x_i = 0`), collapsing the alive orbit space (e.g.,
     `Frob_Z11_d10`, `Frob_Z17_d16`, and `PG24_delBaer_frob336` have 0-1 alive orbits).
   - Under `PGammaL(3, 4)` stabilizers for `n = 16..19`, exact orbit-ILP optima match punctured
     `PG(2, 4)` (`AG24_trans16` -> 80 exact in 0.04s; `PG24_del4arc_S4` -> 108 exact in 0.01s;
     `PG24_del2_pw_sub_ord12/24` -> 153 exact in 0.02-0.04s).
   - In 2-step `G -> H < G` local branching on `n = 19`, relaxing `PG24_del2` to `Z_3 x Z_2^2`
     or `Z_3 : Z_2` proved exact local-basin optimum `153` within Hamming radius 12 (0.47-2.90s),
     jumping directly to the star+matching basin `159` at radius 24 (0.59s) with no intermediate
     family above 159.
4. **Non-star YE(n) at n = 12, 15, 18**:
   Independently rediscovered under multiple symmetry groups (`Z3wrZ2_f6`, `Z3_c3_shift_f6`,
   `Z6wrZ2_f6`, etc. with `forbid_full_star=True`), all matching the punctured-star + 2-sunflower
   + matching class already recorded in `witnesses/t3_n{12,15,18}_agent_*.json`.
