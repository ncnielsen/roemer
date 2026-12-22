# 0.10 gate check on the 15 ms window (t = 6720)

Run on the H100 output copied at t = 6792 (`gate_t6720.h5`, built at 381255d), with `tools/gate_check.py --t-end 6720`.
Table in `gate.md`, plots `g1`–`g5`.

| Criterion | Overall |
|---|---|
| G1 stable, no horizon, constraints bounded | PASS |
| G2 merger 18.85 ms (17.6 ± 0.5), 6.8 orbits (5–6) | **FAIL** |
| G3 f₂ 2.820 kHz (2.84 ± 0.10) | PASS |
| G4 E_mag ×2.8 in 3 ms (≥ ×4), 1.2×10⁴⁹ erg at 4 ms (0.7–6×10⁵⁰) | **FAIL** |
| G5 total L_ν 3.5×10⁵³ erg/s at 10 ms, peak 4.3×10⁵³ (3–4×10⁵³ ×/÷ 2); 25 ms point and ordering in the 30 ms run | PASS so far |

0.10 is held (the Author, 20 Dec 05:32): a magnetised-star convergence test decides whether G4's inspiral loss of E_mag
(×6.6 before the merger) is resolution or a code error; G2's late merger is consistent in sign with the paper's own
LR–SR difference (LR merges later) but not yet shown to be resolution. The run continues to t = 9800.
