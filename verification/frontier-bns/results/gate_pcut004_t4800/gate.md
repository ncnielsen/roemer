| | Criterion | Value | Reference | Status |
|---|---|---|---|---|
| G1a | series reach the window's end | last t = 4800 (23.64 ms); constraints 4800, horizon 4800 | t_end = 4800 (23.64 ms) | **PASS** |
| G1b | no apparent horizon | none in 51 searches; min α_c = 0.435 | none (long-lived remnant) | **PASS** |
| G1c | H_rms (common region) bounded after the merger | max post/median pre = 1.22; last-half linear change = -0 % (11 samples) | finite, ≤ 10×, < +50 % | **PASS** |
| G2a | merger (largest \|h22\|, extrapolated, order 1) | 18.89 ms (t = 3836); per radius 19.04, 19.02, 19.08, 18.89 ms | 17.6 ± 0.5 ms | **FAIL** |
| G2b | orbits before the merger | 6.76 (tracks); 6.76 (h22 phase from u = 36) | 5–6 (4.5 ≤ N < 6.5) | **FAIL** |
| G3 | f2 (l = 2, 3, r = 100; u − t_m ∈ [0.5, 4.17] ms) | 2.950 kHz (resolution 1/T = 0.27 kHz); other radii 150: 2.955, 200: 2.962, 300: 2.965; extrapolated 2.964 | 2.84 ± 0.1 kHz | **FAIL** |
| G4a | E_mag growth within 3 ms of the merger | ×3.29 (E(t_m) = 1.45e+49 erg, max 4.77e+49) | ≥ ×4 | **FAIL** |
| G4b | E_mag at 4 ms after the merger | 5.59e+49 erg | 0.7–6 × 10^50 erg | **FAIL** |
| G4c | E_mag keeps growing to 15 ms | — | growing | **NOT-IN-WINDOW** |
| G5a | total L_ν at 10 ms after the merger | so far: peak 2.06e+53 erg/s at 4.75 ms | [1.5, 8] × 10^53 | **NOT-IN-WINDOW** |
| G5b | total L_ν at 25 ms | — | 2.5 × 10^53 ×/÷ 2 | **NOT-IN-WINDOW** |
| G5c | ordering at the end (30 ms run) | at t = 4800: ν̄e 9.33e+52, νe 2.56e+52, νx/4 2.18e+52 (information) | L_ν̄e > L_νe > L_νx/4 | **NOT-IN-WINDOW** |

| Criterion | Overall |
|---|---|
| G1 | **PASS** |
| G2 | **FAIL** |
| G3 | **FAIL** |
| G4 | **FAIL** |
| G5 | **INCOMPLETE** |

- File `bns_apr_0000_coarse_pcut004.h5`, version 0.10.0 (git 9e8ee20); data to t = 4800 (23.64 ms, 4.75 ms after the merger); window end t_end = 4800 (23.64 ms, 4.75 ms after the merger).
- Merger t_m = 3836 = 18.89 ms (largest |R h22| = 0.718, extrapolated, M = 2.67504, ω0 = 0.01).
- M1: 42 failures and 351 fallbacks (cumulative, last sample).
