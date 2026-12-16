# How to reproduce

Requirements: Python >= 3.9; `pip install pyscipopt highspy`; the programs `cadical` and `drat-trim` on PATH.

```
python3 verify.py --selftest        # the verifier's own tests (includes exhaustive n = 6)
python3 reproduce.py verify          # every witness, with |shadow| and |D|
python3 reproduce.py sat 7 18        # UNSAT + DRAT: g_3(7) <= 17
python3 reproduce.py scip 7          # plain 0-1 model, maximum
python3 reproduce.py sat 8 24        # UNSAT + DRAT: g_3(8) <= 23
python3 reproduce.py scip 8          # plain 0-1 model, maximum
python3 reproduce.py scip 9 31       # 'at least 31 edges?' -> infeasible
python3 reproduce.py classify 7      # re-check the classification and its certificate
python3 reproduce.py classify 8      # re-check the classification and its certificate
python3 reproduce.py audit 5         # inequality audit
python3 reproduce.py audit 6         # inequality audit
python3 reproduce.py audit 7         # inequality audit
python3 reproduce.py audit 8         # inequality audit
```

The agent-written model (line A) is in `lineA_ilp/`; it is exercised by `tools/gate.py --line A` inside the original kit layout. Run times of the original runs are listed in RESULTS.md.
