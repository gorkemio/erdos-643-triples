# Erdos #643 (t = 3) -- ILP Probes, Vertex Extension, and Exact LNS (`search/extend/`)

This directory contains the ILP-guided heuristic search and exact sub-ILP extension/LNS
work for STEP H1 targeting avoiding 3-uniform hypergraphs on `[n]` (`n = 10..19`) with
`|F| > YE(n)` or non-star families with `|F| = YE(n)`, where
`YE(n) = C(n-1, 2) + floor((n-1)/3)`.

All scripts use `./py` with HiGHS 1.16.0 (`threads=2`). Every solver run here is a
heuristic/exploratory run (NOT a ledger proof); timeouts mean status is unknown.

## Files

- `common.py`: Shared utilities (`ye_bound`, `star_degree`, fast avoidance check,
  HiGHS solver wrapper with safe global scheduler reset, witness schema writer and
  `tools/verify.py` verifier).
- `run_solve_exists.py`: **Approach 1a** -- Direct calls to `lineA_ilp.api.solve_exists`
  with certified `known_g = {6: 11, 7: 17, 8: 23, 9: 30}`, `threads=2`, `time_limit_s=300`
  for `(n=10, m=40)` and `(n=11, m=49)`. Logs in `logs/solve_exists_n*.log`; summary in
  `solve_exists_results.json`.
- `degree_bounded_ilp.py`: **Approach 1b** -- Custom HiGHS ILP with certified `G_k` bounds,
  vertex degree ordering `deg(0) >= ... >= deg(n-1)`, and explicit upper bounds
  `deg(v) <= max_deg` on `n = 9, 10, 11` (searching for non-star `YE(n)` families,
  near-regular beating families, and balanced non-star seeds). Summary in
  `degree_bounded_results.json`.
- `gen_nonstar_hypertree.py`: Generalizes the `n = 9, m = 30` non-star family discovered
  by Approach 1b (star minus 1 edge + 2-petal sunflower + disjoint matching) to
  `n = 12, 15, 18` (`n == 0 mod 3`) and verifies via `tools/verify.py`.
- `sub_ilp.py`: Exact sparse HiGHS sub-ILP engine for vertex extension and LNS. Given
  `Fixed1 <= F_cur` and disjoint `Free`, prunes all free triples conflicting with
  `Fixed1-Fixed1` 6-set unions, emits direct pairwise/clique cuts where possible, and
  creates auxiliary `y_p` variables only for active `Both-Free` 6-sets with `>= 2`
  potential partitions.
- `run_vertex_extend.py`: **Approach 2a** -- Exact ILP vertex-extension beam search
  (`n-1 -> n`, `n = 8..19`) with `d = 0` and `d = 3..4` allowed drops, both unconstrained
  and non-star capped (`max_deg <= C(n-1, 2) - 1` and `- 3`). Seeded from
  `structure/extremal_n{7,8}.json`, `witnesses/`, Approach 1b seeds, and peer seeds.
  Summary in `vertex_extend_results.json`.
- `run_ilp_lns.py`: **Approach 2b** -- Multi-neighborhood exact HiGHS ILP Large
  Neighborhood Search across `n = 10..19` using 5 neighborhoods (`full_augment`,
  `line_break`, `vertex_subset`, `star_block_trade`, `random_lns`) with plateau-walking
  tie-breaks and stagnation ruin/escape. Seeded from greedy vertex deletions of
  `PG(2,4)` and `AG(2,5)`, star-breaking starts, and best low-degree / non-star seeds
  from `search/designs/seeds/`, `search/symmetric/seeds/`, and `search/extend/seeds/`.
  Summary in `ilp_lns_results.json`.
- `probe_pg24_deep_lns.py`: Targeted deep 5-line-unfixing sub-ILP probe on punctured
  `PG(2,4)` (`n = 15..19`), unfixing `k = 2, 3, 4` complete `K_5^(3)` lines (20..40 edges)
  against all remaining triples in `C([n], 3)`. Summary in `pg24_deep_lns_results.json`.

## Summary of Results

1. **Approach 1a (`lineA_ilp.api.solve_exists`, 300s limit, `threads=2`)**:
   - `n=10, m=40`: `TIME_LIMIT` (unknown), `nodes=19502`, `dual_bound=None`, `300.018s`.
   - `n=11, m=49`: `TIME_LIMIT` (unknown), `nodes=1739`, `dual_bound=None`, `300.119s`.
2. **Approach 1b (Degree-bounded non-star ILPs, `n = 9, 10, 11`)**:
   - Discovered verified non-star extremal family at `n=9, m=30 = YE(9)` in 13.95s
     (`witnesses/t3_n9_agent_30.json`, `degs=[27, 9, 8, 8, 8, 8, 8, 7, 7]`,
     `max_deg=27 < C(8,2)=28`): star minus 1 edge + 2-petal sunflower + 1 disjoint triple.
   - Generalized and verified non-star `YE(n)` witnesses for `n=15`
     (`witnesses/t3_n15_agent_95.json`, `max_deg=90 < 91`) and `n=18`
     (`witnesses/t3_n18_agent_141.json`, `max_deg=135 < 136`), plus `n=12` candidate
     isomorphic to `witnesses/t3_n12_agent_58.json`.
   - Balanced/regular non-star seeds found (all `TIME_LIMIT`, lower bounds only):
     `n=9` 8-regular `m=24` (`max_deg<=10`), `m=25` (`max_deg<=18`);
     `n=10` `m=28` (`max_deg<=15`, `[10,10,9,9,8^5,6]`), `m=32` (`max_deg<=24`);
     `n=11` `m=35` (`max_deg<=16`, `[12,10^4,9^5,8]`).
   - All `n=10` (`m=39,40`) and `n=11` (`m=48,49`) degree-bounded feasibility probes
     reached `TIME_LIMIT` (unknown).
3. **Approach 2a (Exact ILP Vertex Extension, `n = 8..19`)**:
   - Reached `YE(n)` for every `n = 10..19`, non-star `YE(n)` for `n = 12, 15, 18`, and
     non-star `YE(n) - 1` for all `n != 0 mod 3` (`n = 10, 11, 13, 14, 16, 17, 19`).
     No family with `|F| > YE(n)` found.
4. **Approach 2b (Exact HiGHS ILP-LNS + Deep `PG(2,4)` 5-line Unfixing, `n = 10..19`)**:
   - For `n = 10, 11, 12`: LNS escaped punctured-`PG(2,4)` / design seeds all the way to
     `YE(n)` (`24->39`, `30->48`, `39->58` including non-star `58` at `n=12`).
   - For `n = 13`: LNS climbed `PG(2,3)` from `52 -> 54` and `PG(2,4)-8pts` from `48 -> 65`.
   - For `n = 14, 15`: LNS climbed `PG(2,4)` punctures (`60->64`, `75->79`), `AG(2,5)`
     punctures (`54->58`, `64->69`), and reached non-star `95 = YE(15)` from `star_break`.
   - For `n = 16..19`: LNS climbed `AG(2,5)` punctures slightly (`n=16: 77->80`,
     `n=17: 92->93`, `n=18: 109->110`, `n=19: 129->129`), while punctured `PG(2,4)`
     (`90, 108, 129, 153`) proved locally rigid: unfixing up to `k = 4` complete 5-lines
     (40 edges) against ALL remaining triples in `C([n], 3)` leaves only `43..97`
     conflict-free candidate triples, and HiGHS solves every restricted sub-ILP to exact
     restricted optimum `{90, 108, 129, 153}` in `0.003..0.05s`.
   - No family with `|F| > YE(n)` was found for any `n in 10..19`.
