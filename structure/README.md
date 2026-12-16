# Structural Analysis Scripts (`structure/`)

Read-only kit files (`extremal_n7.json`, `extremal_n8.json`) are never modified.

## Scripts and Generated Data

- `analyze_families.py`: Extracts exact structural invariants (edge count vs `YE(n)`, degree sequence, per-vertex link graph decomposition and triangle counts, exact automorphism group order `|Aut(F)|` via 1-WL refinement and orbit-stabilizer chain, `|shadow|`, `|D|`, `V = 2|E| - |shadow| - |D|`, full-star indicator, and Lemma 6 applicability) for:
  - elementary extremal families `K_n^(3)` (`n = 3, 4, 5`),
  - all `5,120` labelled `11`-edge avoiding families on `n = 6` partitioned into `18` `S_6` isomorphism classes (cross-checked against all `C(20, 11) = 167,960` subsets),
  - DRAT-certified extremal classifications in `extremal_n7.json` and `extremal_n8.json`,
  - all verified witness families in `witnesses/` (`n = 6..25`).
  Writes `extracted_invariants.json`.
- `test_conjectures.py`: Evaluates the three structural conjectures on small `n` (`n <= 8` only, using `<= 4` threads) and across all verified families in `witnesses/`, including degree-cap spectra for `n = 6, 7`, near-star feasibility queries for `n = 8`, `V(F) = 0` equality stratification for `n = 4..7`, and `p`-petal sunflower verification (`p = 2, 3`). Writes `conjecture_tests.json`.

## Usage

```sh
./py structure/analyze_families.py
./py structure/test_conjectures.py
```
