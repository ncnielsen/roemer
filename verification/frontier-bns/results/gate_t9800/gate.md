| | Criterion | Value | Reference | Status |
|---|---|---|---|---|
| G1a | series reach the window's end | last t = 9800 (48.27 ms); constraints 9792, horizon 9792 | t_end = 9800 (48.27 ms) | **PASS** |
| G1b | no apparent horizon | none in 103 searches; min α_c = 0.416 | none (long-lived remnant) | **PASS** |
| G1c | H_rms (common region) bounded after the merger | max post/median pre = 1.19; last-half linear change = -2 % (63 samples) | finite, ≤ 10×, < +50 % | **PASS** |
| G2a | merger (largest \|h22\|, extrapolated, order 1) | 18.85 ms (t = 3828); per radius 18.92, 18.90, 18.92, 18.89 ms | 17.6 ± 0.5 ms | **FAIL** |
| G2b | orbits before the merger | 6.79 (tracks); 6.81 (h22 phase from u = 36) | 5–6 (4.5 ≤ N < 6.5) | **FAIL** |
| G3 | f2 (l = 2, 3, r = 100; u − t_m ∈ [0.5, 28.83] ms) | 2.828 kHz (resolution 1/T = 0.04 kHz); other radii 150: 2.828, 200: 2.828, 300: 2.828; extrapolated 2.828 | 2.84 ± 0.1 kHz | **PASS** |
| G4a | E_mag growth within 3 ms of the merger | ×2.81 (E(t_m) = 3.78e+48 erg, max 1.06e+49) | ≥ ×4 | **FAIL** |
| G4b | E_mag at 4 ms after the merger | 1.18e+49 erg | 0.7–6 × 10^50 erg | **FAIL** |
| G4c | E_mag keeps growing to 15 ms | E(15 ms) = 3.87e+49 erg, ×3.27 on 4 ms; fit slope > 0 | growing (≈ 10^51 erg at 15 ms, not gating) | **PASS** |
| G5a | total L_ν through 501.1 at 10 ms after the merger | 3.52e+53 erg/s | 3–4 × 10^53 ×/÷ 2: [1.5, 8] × 10^53 | **PASS** |
| G5a' | peak of the total within 10 ms | 4.29e+53 erg/s at 7.43 ms | [1.5, 8] × 10^53 | **PASS** |
| G5b | total L_ν at 25 ms | 2.25e+53 erg/s | 2.5 × 10^53 ×/÷ 2 | **PASS** |
| G5c | ordering at the end | at t = 9800: ν̄e 5.98e+52, νe 5.50e+52, νx/4 1.86e+52 | L_ν̄e > L_νe > L_νx/4 | **PASS** |

| Criterion | Overall |
|---|---|
| G1 | **PASS** |
| G2 | **FAIL** |
| G3 | **PASS** |
| G4 | **FAIL** |
| G5 | **PASS** |

- File `bns_apr_0000_coarse.h5`, version 0.9.3 (git 12d0e6d); data to t = 9800 (48.27 ms, 29.42 ms after the merger); window end t_end = 9800 (48.27 ms, 29.42 ms after the merger).
- Merger t_m = 3828 = 18.85 ms (largest |R h22| = 0.692, extrapolated, M = 2.67504, ω0 = 0.01).
- M1: 39 failures and 461 fallbacks (cumulative, last sample).
