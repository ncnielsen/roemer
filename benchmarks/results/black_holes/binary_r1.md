# The R1 binary through merger and ringdown: coarse resolution (roadmap 2g, 13 Dec 2026)

> **Superseded:** this run used the faulty initial data on refined boxes (each box solved with far-field boundary
> values of its own source; fixed 13 Dec, evening). The corrected series replaces it; the old files are kept on the
> GPU machine as binary_r1_before_byfix.

Run file `runs/black_holes/binary_r1.toml`: the R1 configuration of Brügmann et al. 2008 (Phys. Rev. D 77, 024027,
Sec. VI.A, checked against the paper): Bowen–York punctures m = 0.483 at x = ±3.257, momenta ±0.133 along y
(M₁ = M₂ = 0.505, E_ADM = 0.996). 7 levels, outer boundary 80, finest spacing M/32 (h = 1/32), one chain of 45³
boxes per black hole from level 5; on the RTX 4090 next to the production runs: 8221 s. Total mass for the
analysis M = M₁ + M₂ = 1.01. The finer runs of the series (spacings /1.2 and /1.5) run on rented H100s; their results
and the convergence follow below when they are in.

## Inspiral and merger

| | this run (M/32) | Brügmann et al. 2008 (4th order, finest) |
|---|---|---|
| orbits before the common horizon | ≈ 1.3 (separation 6.51 → 1.49 by t = 100) | ≈ 1.8 |
| common horizon | from t = 102 | merger "at roughly 160 M" |
| peak of Ψ₄ (2,2) at r = 40 | t = 154 | t = 203.9 ± 0.2 |

At this resolution the black holes merge about 50 M early: the orbit decays faster than in the reference, as is
typical when the resolution is low (numerical dissipation of the orbital energy). The finer runs test this.

## The remnant (common horizon, t = 200–250)

| | this run | reference |
|---|---|---|
| dimensionless spin χ | 0.6914 | 0.6864 (SXS:BBH:1132, low-eccentricity equal-mass inspiral) |
| Christodoulou mass M_H / M | 0.9561 (M_H = 0.9657) | 0.9516 |
| irreducible mass | 0.8963 | |

## Radiation (`nr-run waves binary_r1.h5 --mass 1.01 --order 1`, Ψ₄ modes l ≤ 4 at r = 30, 40, 50)

| r | E_rad | J_z,rad |
|---|---|---|
| 30 | 4.09·10⁻² | 0.244 |
| 40 | 3.80·10⁻² | 0.230 |
| 50 | 3.64·10⁻² | 0.221 |
| extrapolated (order 1) | 3.15·10⁻² | 0.200 |

Balance: M_H + E_rad = 0.9657 + 0.0315 = 0.997 against E_ADM = 0.996.

## The (2,2) strain against the catalogue (`benchmarks/tools/compare_catalogue.py`, SXS:BBH:1132)

Aligned at the peak of |h22|:

| | this run | SXS:BBH:1132 |
|---|---|---|
| peak \|r h22\| / M | 0.3932 | 0.3934 |
| frequency at the peak (1/M) | 0.3652 | 0.3635 |
| ringdown frequency, median over 10–30 M after the peak | 0.530 | 0.537 |
| mismatch over [−80, 80] M | 3.2·10⁻² | |

The merger and ringdown agree with the catalogue to 0.1% in the peak amplitude, 0.5% in the frequency at the peak
and 1.5% in the ringdown frequency. The mismatch over the window is dominated by the late inspiral, where R1 (a
short, slightly eccentric start) and the catalogue's long quasi-circular inspiral differ, and by this run's early
merger.

Files: `binary_r1.h5` (all series), `binary_r1_waves.csv` (u, R ψ_lm and R h_lm at infinity).
