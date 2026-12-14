# The R1 binary through merger and ringdown at three resolutions (roadmap 2g, 13 Dec 2026)

Run files `studies/orbiting-binary/runs/binary_r1.toml`, `binary_r1m.toml`, `binary_r1f.toml`: the R1 configuration of Brügmann et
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

## The waveform against the catalogue (2g-c, 14 Dec 2026)

The (2,2) mode of the three runs (`binary_r1*_waves.csv`: extrapolated to infinity from r = 30, 40, 50 at order 2;
strain by fixed-frequency integration, ω₀ ≈ 0.067) against SXS:BBH:1132 (equal mass, no spins; catalogue v3.0,
Lev4, extrapolated N = 2; reference mass ratio 1.000, spins < 2·10⁻⁷, eccentricity 2.7·10⁻⁵, 53.4 orbits, remnant
0.95161 M, χ = 0.68643). Units: M = M₁ + M₂ = 1.010 (our individual horizon masses at t = 10–100 are 0.5048, 0.5050,
0.5050 coarse to fine). Each quantity is aligned at its own peak; the mismatch (flat noise) is minimised over a time
shift (±5 M) and a phase, over [−150, +30] M about the peak (our records end 26 M after the Ψ₄ peak, so the window
is cut there). The catalogue's Ψ₄ is d²h/dt² of its strain. Tools: `benchmarks/tools/compare_catalogue.py`,
`benchmarks/tools/plot_r1_vs_catalogue.py`; numbers in `r1_vs_sxs1132.csv`.

| | M/32 | M/38 | M/48 | SXS:BBH:1132 |
|---|---|---|---|---|
| mismatch Ψ₄ (2,2) | 3.5e-3 | 1.7e-3 | 8.5e-4 | |
| peak \|r M Ψ₄\| | 0.0671 | 0.0724 | 0.0736 | 0.0732 |
| Ψ₄ peak at u / M | 164.7 | 165.0 | 164.8 | |
| Ψ₄ ringdown ω (10–26 M after the peak) | 0.549 | 0.547 | 0.550 | 0.551 |
| Ψ₄ ringdown damping rate (same window) | 0.077 | 0.077 | 0.079 | 0.081 |
| peak \|r h₂₂\| / M | 0.3875 | 0.3882 | 0.3943 | 0.3934 |
| strain frequency at its peak | 0.335 | 0.337 | 0.340 | 0.360 |
| h peak before the Ψ₄ peak (M) | 11.4 | 12.0 | 10.9 | 9.2 |
| mismatch strain | 1.7e-2 | 1.7e-2 | 1.7e-2 | |

![The finest run against SXS:BBH:1132](r1_vs_sxs1132.png)

![Convergence over the three resolutions](r1_vs_sxs1132_convergence.png)

**Ψ₄ converges to the catalogue.** The mismatch halves with each refinement (3.5e-3 → 1.7e-3 → 8.5e-4), close to
Δx⁴, i.e. a waveform error falling as Δx²; the peak amplitude goes from 8% low to 0.5% high; the merger time (Ψ₄
peak at u = 164.8 ± 0.2 M) does not move with resolution. The ringdown frequency agrees with SXS to 0.1–0.6% and the
damping rate to 1.5–5% at every resolution (a 16 M fit window: rough). The phase against SXS stays within 0.1 rad over
the last 100 M at the two finer resolutions (0.16 rad coarse); a common bump of ~0.05 rad 60 M before the peak, the same at all three resolutions, is a difference
of the binaries (Bowen–York data with its eccentricity and junk, against SXS's quasi-circular inspiral), not of
resolution.

**The strain does not converge, and should not be read as a test of the evolution.** Its mismatch is 1.7e-2 at all
three resolutions and its frequency at the peak 6% low: our strain is the double time integral of about 225 M of Ψ₄ that
starts with junk radiation and stops 26 M after the peak, while Ψ₄ is still at 20% of its maximum. The integration's
end effects show in the figure (|h| oscillating after +15 M) and shift the strain peak by ~2 M against Ψ₄; with
other cut-offs (ω₀ = 0.04–0.08) or a tapered start and a fitted ringdown tail the peak |h| moves by 1–2%. The
agreement of the finest peak |h| with SXS to 0.2% is therefore partly luck. A clean strain needs longer runs (the
wide-box run to t = 300) or Ψ₄ extrapolated from closer radii. These numbers replace the strain mismatch row of the
first table (2.3–2.5e-2 over [−150, 80] M with the peak taken at a sample).

Limits: about 1.8 orbits before the merger, so the comparison covers the late inspiral, merger and ringdown only;
extrapolation from three radii at r ≤ 50 and our Ψ₄ noisy at the 10⁻³ level where it is small (the early
inspiral); the time shift and phase are free (the catalogue's start is unrelated to ours).

Data: SXS:BBH:1132 v3.0, doi:10.26138/SXS:BBH:1132v3.0, downloaded with the `sxs` Python package (2026.0.8),
licensed CC BY 4.0; the catalogue: M. A. Scheel et al., "The SXS Collaboration's third catalog of binary black hole
simulations", Class. Quantum Grav. 42, 195017 (2025), arXiv:2505.13378. The catalogue data is not stored in this repository.

## BSSN, the paper's formulation (2g-b, 14 Dec 2026)

R1 evolved with BSSN as in Brügmann et al. 2008 (`scheme = "bssn"`, η = 2; `runs/binary_r1_bssn.toml`,
`runs/binary_r1f_bssn.toml`), on the RTX 4090:

| Run | Ψ₄ (2,2) peak at r = 30 | at r = 40 | common horizon from |
|---|---|---|---|
| Z4c, coarse / 1.5× | 202.5 / 202.6 | 213.6 / 213.6 | 162 / 162 |
| BSSN, coarse | 199.8 | 210.3 | 158 |
| BSSN, 1.5× | 201.7 | 212.2 | 160 |

BSSN at coarse resolution merges 3.3 M earlier than Z4c, but at 1.5× resolution only 1.4 M earlier: it converges
towards Z4c's merger time. The formulation therefore does not explain the ~7 M to the paper's 203.9 M (≈ 206 code
units); neither do resolution, box size, constraint damping, the initial data, the form of the shift condition or the
initial lapse (the paper's α = ψ₀⁻² with ψ₀ = ψ_BL + u, as ours). Open.
