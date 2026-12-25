# Gate check on a snapshot of the coarse run: PROVISIONAL (t = 4968, 5.6 ms after the merger)

**Provisional.** These numbers come from a snapshot of the coarse run's output file taken at t = 4968
(24.47 ms after t = 0, 5.6 ms after the merger), copied on 20 Dec 2026 (`gate_snapshot.h5`, version 0.9.3,
git 12d0e6d, resumed at t = 2744 and t = 4312; sha256 d089c9de…59100581). The 0.10 gate is judged on the window to
t ≈ 6720 (about 15 ms after the merger; the Author's decision of 19 Dec 2026, `../../README.md`, "Coarse run window"),
and the run continues to t = 9800 for the full results. This table is **not** the gate's verdict: it is the check run
on the part of the window that exists, with the window's end set to the snapshot's end (`--t-end 4968`), so the parts
that need later times are NOT-IN-WINDOW. Run on the same file with the default `--t-end 6720`, G1a fails because the
series end at 4968.

Made with

```sh
python3 verification/frontier-bns/tools/gate_check.py gate_snapshot.h5 --t-end 4968 --out verification/frontier-bns/results/gate_provisional_t4960
```

(h5py, numpy, scipy, matplotlib). The criteria's concrete readings are in the script's docstring. Units: one time
unit G M☉/c³ = 4.9255 × 10⁻³ ms; E_mag in M☉c² = 1.78709 × 10⁵⁴ erg; luminosities as written by the run, erg/s.

## The table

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

## Plots

| | |
|---|---|
| G1: H_rms on the common region, the central lapse and ρ_max | ![G1](g1_constraints.png) |
| G2: \|R h₂₂\| at each radius and extrapolated (order 1) against retarded time; the tracks' separation | ![G2](g2_merger.png) |
| G3: characteristic strain 2f\|h̃(f)\| of the l = 2, 3 modes over u − t_m ∈ [0.5, 5.03] ms | ![G3](g3_spectrum.png) |
| G4: E_mag (erg) against t − t_m | ![G4](g4_emag.png) |
| G5: luminosities through r = 501.1 (740 km) against t − t_m | ![G5](g5_neutrinos.png) |

## What stands out (provisional)

- **G2, the merger is 1.25 ms late:** 18.85 ms (t = 3828) against 17.6 ± 0.5 ms, after 6.8 orbits (tracks and h₂₂
  phase agree) instead of 5–6. The four radii agree within 0.12 ms, and `roemer waves` (order 2) gives the same
  peak (u = 3828), so the time is not an extraction artefact. The paper's LR merges only 0.13 ms after SR; the coarse
  grid (369 m) is 1.7 times coarser than LR. A late merger at low resolution is the usual sign of too little resolution
  across the stars (or of the initial data's eccentricity reduction not matching the paper's); the medium run would
  tell, but D23 says the cause is looked for before anything finer runs.
- **G4, the field is far too weak:** E_mag falls from 2.5 × 10⁴⁹ erg at t = 0 to 3.8 × 10⁴⁸ erg at the merger
  (×1/6.6 during the inspiral), grows only ×2.8 in the first 3 ms and is 1.2 × 10⁴⁹ erg at 4 ms, against
  0.7–6 × 10⁵⁰. The loss during the inspiral, where the paper's field is kept, is most likely numerical dissipation
  of the confined field on the coarse grid (the field lives in the stars' outer layers, a few cells at 369 m); the
  Kelvin–Helmholtz amplification is resolution-limited as well. This criterion fails regardless of the remaining
  window.
- **G3 passes:** f₂ = 2.88 kHz at r = 100 (2.89–2.91 at the other radii and extrapolated), within 2.84 ± 0.10 kHz,
  but over a 4.6 ms segment, so the resolution is about 0.22 kHz; the 15 ms window will narrow it.
- **G1 passes so far:** no horizon, H_rms after the merger at most 1.19 times its inspiral median and falling. But
  the remnant is still contracting: ρ_max is 1.31 times its initial value at the end and rising, α at the centre
  0.44–0.46; worth watching to 15 ms (the paper's ρ_max/ρ_max(0) peaks at about 1.3 just after the merger).
- **G5 so far:** the total luminosity reached 2.4 × 10⁵³ erg/s at 4.95 ms after the merger and is still rising,
  already inside the band [1.5, 8] × 10⁵³ that applies at 10 ms. During the inspiral the total through 740 km is
  a steady ≈ 2.5 × 10⁵² erg/s from about 3 ms on, which cold (T = 0.01 MeV) stars should not emit: probably heating
  of the stars' surfaces or of the atmosphere; worth a look. M1 reports 39 failures (all in the first 250 M) and 461
  fallbacks (cumulative).
