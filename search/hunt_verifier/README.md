# STEP H2 Independent Verifier (`search/hunt_verifier/`)

Independent verification suite for the STEP H2 counterexample hunt on [Z26] Theorem 1.3:
`V(H) = 2|E(H)| - |shadow(H)| - |D(H)| <= 0` over avoiding 3-uniform hypergraphs on `[n]`.

## Scripts

- `indep_check.py`: Standalone ~15-line core verifier implemented directly from `PROBLEM.md` §1 (avoidance on 6-element unions) and §8 (`shadow(H)`, `D(H)`, `V(H)`), with **zero imports** from `tools/verify.py`.
- `iso_check.py`: Independent Weisfeiler-Leman color refinement + connected-component backtracking isomorphism checker for 3-uniform hypergraphs on `[n]`.
- `dual_verify.py`: Batch runner invoking `./py tools/verify.py --stats` as an external subprocess and asserting 100% agreement on `(ok, |E|, |shadow|, |D|, V)` against `indep_check.py`.

## Verification Results Summary

- **`witnesses/*.json` (32 files):** 32/32 valid avoiding; 100% agreement with `tools/verify.py`; `max V = 0` (`PG(2,4)` at `n=21, |E|=210` and `AG(2,5)` at `n=25, |E|=300`), zero `V > 0`.
- **`@structured` (`search/hunt_structured/results/*.json`, 41 files):** 41/41 dual-verified (`failures=0, mismatches=0, V>0=0, V=0=39, V<0=2, max_V=0`); 0 isomorphic duplicates; full-support claims verified.
- **`@climb` (`search/hunt_climb/results/final/n*/*.json`, 159 files):** 159/159 dual-verified (`failures=0, mismatches=0, V>0=0, V=0=144, V<0=15, max_V=0`); 0 isomorphic duplicates among all 131 claimed `V = 0` classes (`n*_v0_c*.json`); full-support claims verified.
- **`@exact` (`search/hunt_exact/results/*.json`, 17 files):** 17/17 dual-verified (`failures=0, mismatches=0, V>0=0, V=0=10, V<0=7, max_V=0`); 0 isomorphic duplicates among `V = 0` class files; `n = 3..6` independently cross-checked by exhaustive bitwise brute force, and ILP model in `search/hunt_exact/exact_ilp.py` audited line-by-line against `PROBLEM.md` §§1, 8 and `ledger/LOGBOOK.md`.
