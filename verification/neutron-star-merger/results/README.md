# Binary neutron-star merger, results: the inspiral and the merger

Analysis of 16 December 2026 of the three runs' outputs (`n64.h5`, `n96.h5`, `n128.h5`: the runs' own HDF5 files, kept on
the GPU machine and, for citable data, on Zenodo later; decision D22). Scripts in `../tools/` (`analysis.py`,
`figures.py`; `BNS_DATA=folder python3 analysis.py`), numbers in `results.json`, the published curves digitised from
Cook et al. 2023, Fig. 19, in `cook_fig19_digitized.json`. The collapse and the black hole are not part of this
comparison (see the reproduction's README).

## Method
- The strain h₂₂ from Ψ₄ by fixed-frequency integration (Reisswig & Pollney 2011) with the cut-off ω₀ = 0.75 ω₂₂(0),
  ω₂₂(0) = 0.055/M the initial frequency of the data set (CoRe BAM:0027).
- Retarded time u = t − r* with M_ADM = 2.998; extraction at r = 400 (and a first-order extrapolation in 1/R); every
  record cut at t = 3500, so the three are of equal length.
- The merger: the peak of |h₂₂|. Frequencies M ω with M = 3.0297, the binary's mass as in CoRe (× 0.9897 for M_ADM).
- Systematics, from varying the cut-off (0.5–1.0 ω₂₂(0)), the end of the record and the radius (300/400): up to about
  15 M in the merger time and ± 0.004 in M ω.

## Results

| | N = 64 | N = 96 | N = 128 | published |
|---|---|---|---|---|
| merger time, r = 400 | 8.014 ms | 8.077 ms | 7.922 ms | GR-Athena++ 7.28 / 7.64 / 7.73 ms at N = 64 / 96 / 128, continuum estimate 7.80 ms; BAM (WENOZ) 7.83 ms (Cook et al. 2023, Fig. 19, read to ± 0.02 ms) |
| frequency at the merger | 1.309 kHz (M ω 0.1228) | 1.311 kHz (0.1229) | 1.338 kHz (0.1255) | ≈ 1.34 kHz (Cook et al. 2023, sec. 6.1: GR-Athena++ and BAM WENOZ) |
| peak R \|h₂₂\| / M | 0.230 | 0.231 | 0.233 | 0.221–0.236 (Cook et al. 2023, Fig. 19). Ours are about 1.5 % too large (the length of the angular vectors of Ψ₄ at r = 400, mended since 0.15; these runs are older) and stay inside |
| orbits / GW cycles to the merger | 2.90 / 5.96 | 2.90 / 6.00 | 2.89 / 5.94 | "about three orbits" |
| rest mass, change at the merger | −8.1·10⁻⁴ | −8.3·10⁻⁴ | −1.27·10⁻³ | GR-Athena++ ~10⁻⁷ (Cook et al. 2023, Fig. 17); BAM 0.8–2 % to the collapse (Bernuzzi et al. 2014, app. C) |
| H_rms at t = 0 / at the merger | 9.9·10⁻⁵ / 9.8·10⁻⁵ | 5.2·10⁻⁵ / 6.3·10⁻⁵ | 3.2·10⁻⁵ / 5.3·10⁻⁵ | |

The quasi-universal relation of Bernuzzi, Dietrich & Nagar 2015 (PRL 114, 161103, Table II) with κ₂ᵀ = 183.2 (CoRe)
gives M ω = 0.1292: ours are 3–5 % below it, the published runs about 3 % below.

![The strain at three resolutions with the published amplitudes and merger times](figures/h22_amp_re_zoom.png)

## What it shows
- **Agreement to a few per cent.** The merger time lies within 0.1–0.2 ms of the published runs (N = 128: 0.12 ms from
  GR-Athena++'s continuum estimate, 0.10 ms from BAM), the frequency at the merger within 0.1–2 %, the peak amplitude
  inside the published range, and the number of orbits is the same.
- **No convergence.** Merger time (1627, 1640, 1608 M: not monotonic), frequency and phase do not converge with
  resolution; the medium run is the outlier (its phase lies below both others through the inspiral,
  `figures/dphi.png`). GR-Athena++'s three runs converge at about third order. A likely reason is our own set-up: the
  three run files differ in more than the finest spacing (7 / 8 / 8 levels, coarsest spacing 24 / 32 / 24, outer
  boundary 1056 / 1024 / 1056, different box sizes), and the runs were made by different builds on different cards.
  A clean series, three run files that differ only in the spacing and one build, is the first task of 0.9.1.
- **Rest mass.** About 10⁻³ is lost by the merger, growing steadily from about 10⁻⁴ at t = 100, and most at the
  finest resolution (`figures/restmass_constraints.png`). That is about 10⁴ times GR-Athena++'s, whose mesh refinement
  conserves mass exactly, and of the order of BAM's. The cause is not yet separated: the atmosphere, the fluid's
  uncounted resets (the review of 16 Dec 2026, finding 1.9) and the moving finest boxes are the candidates.
  *16 Dec 2026, 0.9.1 (not yet the benchmark itself):* the outputs now carry the rest-mass budget (series
  `fluid_interventions`, guide: fluids, "Interventions"). A small CPU analogue with the benchmark's `[fluid]` settings
  (`runs/budget_analogue_cpu.toml`: two TOV stars on an orbit, chains of boxes following them, finest spacing 1, to
  t = 300) lost 3.06·10⁻⁴ of its rest mass; the budget closes to 5·10⁻¹⁴. Of the loss, 2.59·10⁻⁴ (85 %) are failed
  recoveries below `reset_below` = 10⁻⁶ reset to the atmosphere (the stars' surface layers; 1.4·10⁵ cell resets, most
  of the loss between t = 40 and 60), 4.6·10⁻⁵ left through the outer boundary (from t ≈ 200), τ ≤ 0 7·10⁻⁷, the
  floor +2·10⁻⁸; the moving boxes changed nothing measurable. So the first candidate is the `reset_below` resets;
  the benchmark's own runs will say whether that holds there.
  *17 Dec 2026, 0.9.3:* the option `[fluid.atmosphere] failed_recovery = "keep_density"` keeps D in these failures,
  correcting the state the way RePrimAnd does (cold ε, velocity from S and D, S and τ recomputed). On the same
  analogue it removes 4.3·10⁻⁷ through interventions, against 2.6·10⁻⁴. The total ΔM/M becomes −6.1·10⁻⁵, almost
  all of it outflow through the outer boundary. `reset_below = 1e-15` (the cold recovery for every failure) gives
  −7.2·10⁻⁵, of which −1.2·10⁻⁵ comes from τ ≤ 0 resets. The stars' maximum density and the constraints are unchanged
  to 4 digits and 0.2 %. Not yet the default (guide: fluids, "Interventions").

## Caveats
- The three runs report older version numbers (0.7.0–0.9.0) with `git_commit = unknown` (built from copies without git); their
  physics settings are the same (dissipation 0.5, WENO-Z, HLLC and the limiter, Z4c κ₁ = 0.02, η = 0.25).
- The set-up differs from Cook et al.'s: no bitant symmetry, finest boxes that follow each star, the outer boundary
  at about 1530 km against 2268 km.
- The CoRe waveform BAM:0027 could not be downloaded (the server didn't answer on 16 Dec), so the comparison rests on
  the published figure, digitised; near the merger that is accurate to about 0.1 ms.

## Where the rest mass goes (17 Dec 2026, release 0.9.2's budget)
The coarse run (n64) with 0.9.2's rest-mass budget, from t = 0. The budget closes: what the interventions, the outflow and the
regrid account for equals the change of the rest mass to about 10⁻¹² of it.

| | to the merger (t = 1600) | to t = 3400 |
|---|---|---|
| rest mass change | −7.86·10⁻⁴ | −9.83·10⁻⁴ |
| failed recoveries below `reset_below`, reset to atmosphere | **−7.79·10⁻⁴ (99 %)** | **−9.69·10⁻⁴ (99 %)** |
| the atmosphere floor | −1.5·10⁻⁶ | −1.4·10⁻⁵ |
| outflow through the outer boundary | ~0 | ~0 |
| regrid (moving boxes) | −2·10⁻¹⁰ | −2·10⁻¹⁰ |
| remainder | 2·10⁻¹² | 8·10⁻¹³ |

**Almost all of the loss is surface cells whose recovery fails and which are reset to atmosphere** — the same mechanism the
CPU analogue found, here at 99 %. The mesh refinement and the moving boxes lose nothing. After the collapse the matter
swallowed by the black hole is counted as `excised`, as it should be. Release 0.9.3's `failed_recovery = "keep_density"`
(used by the benchmark's run files from now on) keeps the rest mass of these cells.

## With `keep_density` (18 Dec 2026, release 0.9.3)
The same coarse run (n64) from t = 0 with release 0.9.3 and `failed_recovery = "keep_density"`, the benchmark's run
file as published. Fractions of the initial rest mass (3.248013):

| | 0.9.2 (reset to atmosphere) | 0.9.3 (`keep_density`) |
|---|---|---|
| rest mass change to the merger (t = 1600) | −7.86·10⁻⁴ | **−2.86·10⁻⁶** |
| of which failed recoveries reset to atmosphere | −7.84·10⁻⁴ | 0 |
| of which the atmosphere floor | −1.6·10⁻⁶ | −2.8·10⁻⁶ |
| rest mass change to t = 3400 | −9.83·10⁻⁴ | **−1.49·10⁻⁵** |
| rest mass change to t = 4800 | −1.02·10⁻³ | **−4.76·10⁻⁵** |
| collapse (first horizon) | t = 4806 | t = 4806 |

**The loss to the merger is 275 times smaller.** What remains is the atmosphere floor, which grows slowly as the
remnant sheds low-density matter (2.8·10⁻⁶ to the merger, 4.8·10⁻⁵ to t = 4800), and τ ≤ 0 resets (4·10⁻⁸).
The collapse comes at the same time, so at this resolution the lost mass did not decide when the remnant collapses.
`keep_density` becomes the default in 0.10.

