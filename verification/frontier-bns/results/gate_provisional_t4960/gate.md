| | Criterion | Value | Reference | Status |
|---|---|---|---|---|
| G1a | series reach the window's end | last t = 4968 (24.47 ms); constraints 4944, horizon 4896 | t_end = 4968 (24.47 ms) | **PASS** |
| G1b | no apparent horizon | none in 52 searches; min α_c = 0.442 | none (long-lived remnant) | **PASS** |
| G1c | H_rms (common region) bounded after the merger | max post/median pre = 1.19; last-half linear change = -3 % (12 samples) | finite, ≤ 10×, < +50 % | **PASS** |
| G2a | merger (largest \|h22\|, extrapolated, order 1) | 18.85 ms (t = 3828); per radius 18.84, 18.90, 18.96, 18.89 ms | 17.6 ± 0.5 ms | **FAIL** |
| G2b | orbits before the merger | 6.79 (tracks); 6.80 (h22 phase from u = 36) | 5–6 (4.5 ≤ N < 6.5) | **FAIL** |
| G3 | f2 (l = 2, 3, r = 100; u − t_m ∈ [0.5, 5.03] ms) | 2.884 kHz (resolution 1/T = 0.22 kHz); other radii 150: 2.893, 200: 2.902, 300: 2.914; extrapolated 2.913 | 2.84 ± 0.1 kHz | **PASS** |
| G4a | E_mag growth within 3 ms of the merger | ×2.81 (E(t_m) = 3.78e+48 erg, max 1.06e+49) | ≥ ×4 | **FAIL** |
| G4b | E_mag at 4 ms after the merger | 1.18e+49 erg | 0.7–6 × 10^50 erg | **FAIL** |
| G4c | E_mag keeps growing to 15 ms | — | growing | **NOT-IN-WINDOW** |
| G5a | total L_ν at 10 ms after the merger | so far: peak 2.40e+53 erg/s at 4.95 ms | [1.5, 8] × 10^53 | **NOT-IN-WINDOW** |
| G5b | total L_ν at 25 ms | — | 2.5 × 10^53 ×/÷ 2 | **NOT-IN-WINDOW** |
| G5c | ordering at the end (30 ms run) | at t = 4968: ν̄e 8.43e+52, νe 2.68e+52, νx/4 2.44e+52 (information) | L_ν̄e > L_νe > L_νx/4 | **NOT-IN-WINDOW** |

| Criterion | Overall |
|---|---|
| G1 | **PASS** |
| G2 | **FAIL** |
| G3 | **PASS** |
| G4 | **FAIL** |
| G5 | **INCOMPLETE** |

- File `gate_snapshot.h5`, version 0.9.3 (git 12d0e6d); data to t = 4968 (24.47 ms, 5.62 ms after the merger); window end t_end = 4968 (24.47 ms, 5.62 ms after the merger).
- Merger t_m = 3828 = 18.85 ms (largest |R h22| = 0.696, extrapolated, M = 2.67504, ω0 = 0.01).
- M1: 39 failures and 461 fallbacks (cumulative, last sample).
