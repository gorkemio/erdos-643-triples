# Claims (machine-generated from the signed records, 2026-12-10 10:42:30)

Definition. A family F of 3-element subsets of [n] = {0, ..., n-1} is *avoiding* if there are no four members A, B, C, D of F with A∩B = C∩D = ∅, A∪B = C∪D and {A, B} ≠ {C, D}. g_3(n) is the maximum size of an avoiding family on [n]. (erdosproblems.com/643 uses the threshold f(n;3) = g_3(n) + 1.)

1. g_3(7) = 17. Lower bound: the family in `witnesses/t3_n7_construction.json`. Upper bound: computed and certified: DRAT proof checked by drat-trim; also two independent 0-1 models (HiGHS, SCIP).
2. g_3(8) = 23. Lower bound: the family in `witnesses/t3_n8_construction.json`. Upper bound: computed and certified: DRAT proof checked by drat-trim; also two independent 0-1 models (HiGHS, SCIP).
3. g_3(9) = 30. Lower bound: the family in `witnesses/t3_n9_construction.json`. Upper bound: computed, label (d): two independent 0-1 models and two solvers (HiGHS, SCIP); no proof certificate.
4. Every avoiding family on [7] with 17 edges is isomorphic to the single family listed in `classification/extremal_n7.json`. Evidence: SAT with orbit blocking; final formula UNSAT with a DRAT proof verified by drat-trim (computed and certified).
5. Every avoiding family on [8] with 23 edges is isomorphic to the single family listed in `classification/extremal_n8.json`. Evidence: SAT with orbit blocking; final formula UNSAT with a DRAT proof verified by drat-trim (computed and certified).
6. For n = 5: max over avoiding families of 2|E| - |shadow| - |D| equals 0 (two independent 0-1 models, label (d)). Definitions of shadow and D: PROBLEM_tr.md section 8 / arXiv:2610.34038.
7. For n = 6: max over avoiding families of 2|E| - |shadow| - |D| equals 0 (two independent 0-1 models, label (d)). Definitions of shadow and D: PROBLEM_tr.md section 8 / arXiv:2610.34038.
8. For n = 7: max over avoiding families of 2|E| - |shadow| - |D| equals 0 (two independent 0-1 models, label (d)). Definitions of shadow and D: PROBLEM_tr.md section 8 / arXiv:2610.34038.
9. For n = 8: max over avoiding families of 2|E| - |shadow| - |D| equals 0 (two independent 0-1 models, label (d)). Definitions of shadow and D: PROBLEM_tr.md section 8 / arXiv:2610.34038.
10. g_3(20) >= 180 > 177 = C(19,2) + floor(19/3): explicit family `witnesses/t3_n20_construction_180.json`, checked by `verify.py`.
11. g_3(21) >= 210 > 196 = C(20,2) + floor(20/3): explicit family `witnesses/t3_n21_construction_210.json`, checked by `verify.py`.
12. g_3(24) >= 264 > 260 = C(23,2) + floor(23/3): explicit family `witnesses/t3_n24_construction_264.json`, checked by `verify.py`.
13. g_3(25) >= 300 > 284 = C(24,2) + floor(24/3): explicit family `witnesses/t3_n25_construction_300.json`, checked by `verify.py`.

Not claimed: anything about the asymptotic question; anything that depends on the preprints arXiv:2609.37744 or arXiv:2610.34038; optimality of any family that is not listed in claim form above.
