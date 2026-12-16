# Verifier Utilities (`search/verifier/`)

Independent verification helper scripts owned by `@verifier` for Step H1.

- `check_candidate.py`: Runs `tools/verify.py` checks, validates `AGENTS.md` Section 6 JSON schema and `witnesses/` naming rules, computes vertex degree sequences and codegree histograms, checks full-star presence (`max_deg == C(n-1, 2)`, Lemma 6), and performs exact 3-uniform hypergraph isomorphism checking against `star+matching` and other submitted families.
