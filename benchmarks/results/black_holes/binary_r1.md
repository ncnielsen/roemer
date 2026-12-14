# The R1 binary through merger and ringdown at three resolutions (roadmap 2g, 13 Dec 2026)

Run files `runs/black_holes/binary_r1.toml`, `binary_r1m.toml`, `binary_r1f.toml`: the R1 configuration of Brügmann et
al. 2008 (Phys. Rev. D 77, 024027, Sec. VI.A): Bowen–York punctures m = 0.483 at ±3.257, momenta ±0.133 (M₁ = M₂ =
0.505, E_ADM = 0.996). 7 levels, outer boundary 80, one chain of boxes per black hole from level 5; finest spacing
M/32, M/38, M/48. Initial data solved level by level (the fix of 13 Dec, evening; the runs before it are kept on the GPU
machine as `*_before_byfix`). Coarse on the RTX 4090 next to production (6728 s), the finer two on rented H100s (5313 s,
10124 s). M = M₁ + M₂ = 1.01. The website's Study 3 (studies/orbiting-binary) presents these results.

| | M/32 | M/38 | M/48 | converged | reference |
|---|---|---|---|---|---|
| χ (common horizon, AKV, t ≥ 220) | 0.68744 | 0.68759 | 0.68751 | 0.6875 ± 0.0001 | 0.68643 SXS:BBH:1132; a/M 0.688 paper |
| M_H / M | 0.95058 | 0.95107 | 0.95128 | 0.9515 (order ≈ 5) | 0.9516 SXS |
| J_akv | 0.63366 | 0.63445 | 0.63466 | | |
| M_2 (horizon mass quadrupole) | −0.3785 | −0.3798 | −0.3802 | | |
| E_rad / M (l ≤ 4, extrapolated, order 1) | 3.38% | 3.53% | 3.59% | ≈ 3.62% | ≈ 3.5% paper |
| J_z,rad | 0.2459 | 0.2527 | 0.2554 | | |
| Ψ₄ (2,2) peak at r = 40 | 213.6 | 213.0 | 213.6 | 213.4 ± 0.3 | 203.9 ± 0.2 paper |
| common horizon from | 162.0 | 162.1 | 162.0 | | merger ≈ 160 paper |
| H_rms at the end | 2.0e-4 | 1.0e-4 | 6.6e-5 | | |
| peak \|r h22\|/M | 0.3876 | 0.3881 | 0.3944 | | 0.3934 SXS |
| mismatch (2,2) vs SXS, [−150, 80] M | 2.3e-2 | 2.4e-2 | 2.5e-2 | | |

Balances: M_H + E_rad = 0.9608 + 0.0362 = 0.997 against E_ADM 0.996 (0.1%). J_akv + J_rad = 0.635 + 0.255 = 0.890
against J_ADM = 2 × 3.257 × 0.133 = 0.866 (2.8% over: the radiated J, extrapolated from r = 30–50, is suspect).

Open (roadmap 2g-b): the merger comes about 10 M later than in the paper at every resolution; the ringdown frequency
needs runs to t ≈ 300 (the waveform extrapolated from r = 50 ends ~25 M after the peak). A wide-box run to t = 300 is
under way on the 4090.

Files: `binary_r1*.h5` (all series), `binary_r1*_waves.csv` (u, R ψ_lm and R h_lm at infinity).

## The merger time against the paper (2g-b, 14 Dec 2026)

The time of the maximum of |r Ψ₄| (2,2) at r = 40, in code units (parabola through the three samples around the peak):

| Run | r = 30 | r = 40 | r = 50 | common horizon from |
|---|---|---|---|---|
| coarse | 202.5 | 213.6 | 223.7 | 162 |
| 1.2× | 202.0 | 213.1 | 224.4 | 162 |
| 1.5× | 202.6 | 213.6 | 223.9 | 162 |
| wider boxes (binary_r1_wide, finest boxes 1.5× wider, outer boundary 96; to t = 250) | 203.0 | 213.2 | 223.2 | 162 |

Neither resolution nor the size of the refinement boxes moves the peak: it is at 213.2–213.6 in every run.

Brügmann et al. 2008 (PRD 77, 024027, Sec. VI.B, read in the paper 14 Dec 2026): "the time of the maximum amplitude
in rΨ4 (extracted at 40M) … tmax = 203.9 ± 0.2M for the fourth-order accurate results", in units of the total
black-hole mass M = M₁ + M₂ = 1.010. In those units our peak is at 213.2 / 1.010 = 211.1 M (extraction at
40.4 code units would move it by under 1 M), so the difference is about 7 M, not 10. Remaining differences between the
two set-ups: their BSSN (χ) with the Gamma-driver in its B form with advection ("000"), η = 2/M, against our Z4c
(κ₁ = 0.02) with the integrated Gamma-driver; in moving-puncture gauges the coordinate time of the merger depends on
such choices by a few M. Open: runs with κ₁ = 0 and with the paper's form of the shift condition.
