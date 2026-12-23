# Where do the short unresolved waves on the binary grids come from? Plan (23 December 2026)

Written and committed before any new run. Starting point: [results/cce/high_modes.md](../results/cce/high_modes.md).

## What was looked at before this plan (so not a prediction)
- The scheme, read in the source: centred fourth-order differences, second derivatives with the five-point stencil (`Z4cGrid::d2`), Kreiss–Oliger
  dissipation ε/(64h) Σ h⁶∂⁶ with ε = 0.1, RK4 at Courant 0.25, 2:1 levels with Berger–Oliger steps, the child's three-point band by fourth-order
  Lagrange interpolation in space and quadratic in time, injection back, and a Sommerfeld band of three points.
- The grid of `binary_r1_cce_long.toml`: level 0 h = 2 to ±80, level 1 h = 1 to ±40, neither ever moved. So r = 30 lies on h = 1 and r = 50 on **h = 2**.
- Fine spectra of the existing record (`lines.py`): the l = 6 to 12 modes at t = 220 to 320 are **two lines**, ω = 1.08 to 1.11 at both radii and 2.11 at r = 30 only.

## Calculation
A wave of speed c on a grid of spacing h obeys ω² = c² k̂₂(k), whose largest value along an axis, at kh = π, is ωh = 4/√3 = 2.309 c; the group velocity vanishes
there. (ωh = 1.372 is the limit for operators made of first derivatives.) For h = 2 this is ω = 1.155 c, for h = 1 it is 2.309 c; the coordinate speed of
light, about 1 − 2M/r, brings them to 1.10 at r = 40 and 2.15 at r = 30. Dissipation takes the amplitude down at ε/h sin⁶(kh/2) for a wave along an axis:

| ω | on h = 1: kh, lifetime at ε = 0.1 / 0.5 | on h = 2: kh, lifetime at ε = 0.1 / 0.5 |
|---|---|---|
| 0.30 | 0.30, 9·10⁵ / 2·10⁵ | 0.60, 3·10⁴ / 6·10³ |
| 0.55 | 0.55, 2.5·10⁴ / 5·10³ | 1.11, 940 / 190 |
| 0.80 | 0.80, 2800 / 570 | 1.66, 126 / 25 |
| 1.10 | 1.11, 470 / 94 | 2.59, 25 / 5 |
| 1.20 | 1.21, 290 / 58 | cannot travel along an axis |
| 1.50 | 1.54, 88 / 18 | cannot |
| 2.00 | 2.19, 20 / 4 | cannot |

To be completed by the 22 × 22 symbol of the whole linearised system, taken from the program's own right-hand side, in many directions.

## Hypotheses, predictions, what refutes them
- **H1, a trap.** Short waves in level 1 with ω above level 0's limit (2.309 c/h₀) cannot enter level 0, are reflected at level 1's face, and live there for as long as level 1's weak
  dissipation lets them; the line sits at the limit because lower waves leave and higher ones are damped. Predictions: (a) the line lies at ω = 1.10 ± 0.08 for h₀ = 2 and at
  1.47 ± 0.1 for h₀ = 1.5; (b) without the h = 2 level (h = 1 to the outer boundary) the band 0.8 < ω < 1.6 falls at least fivefold at late times; (c) ε = 0.5 lowers it at least
  fivefold by t = 150; (d) without a new source its amplitude falls with a lifetime of 200 to 500 at ε = 0.1. Refuted if (b) fails, or the line does not follow h₀.
- **H2, a steady source** (refinement edges, interpolation in time, motion of the boxes). Prediction: a run held clean with ε = 0.5 to t = 60 and continued with ε = 0.1 fills
  the band again to at least half of the plain run's level by t = 150. Refuted if it stays under a fifth.
- **H3, box motion.** With boxes that follow two moving punctures the band is at least twice that of the same data in resting boxes. Refuted if within a factor 1.5.
- **H4, the outer boundary.** With it at ±112 instead of ±80 the band changes at least twofold. Refuted if within 1.5.
- **H5, junk and the first gauge pulse as the source.** The band is at its largest within t < 80 and never grows later; with H1 this is trapped junk.
- **Lapse or metric:** on flat space the lapse travels at √2, so a line of the lapse alone would sit at √2 × 1.10 = 1.55. A line at 1.10 in γ_ij and α alike is not the 1+log wave.

## Runs (processor, one change at a time)
Base **A**: two resting punctures, masses 0.5, at z = ±1.5 (head-on); h₀ = 2, 81 points, 5 levels; levels 2 to 4 with 41 points, merged from the start, so nothing moves;
ε = 0.1; `cce_worldtube` at r = 30 and 50 (l_max 12, every 0.5), `waves` at 30 and 50; to t = 150.
**B** ε = 0.5. **C** h = 1 to the outer boundary (as far out as the time allows, ±80 wanted). **D** outer boundary ±112. **E** level 1 of another size. **F** all spacings × 0.75.
**G** A's checkpoint continued, or B's, with the other ε from t = 60. **H** punctures farther apart, boxes following, against the same data in resting boxes. **I**, if the scheme can be told so by
a local change: ε = 0.5 on level 1 only.

**Measure.** For each record: the root of the summed variance of the modes l = 6 to 12 (all m, γ_xx and α) in 0.8 < ωh < 2.5 with h = 1 (the spacing at r = 30), Hann window, t = 90 to 150; the same in
0.8 to 1.6 (the 1.10 line); a second window 40 to 100. **Harm to the waves:** r Ψ₄ (2,0): the largest relative difference from A, set against A − F (the truncation error).

**A setting is recommended** if it lowers the band at least fivefold and changes (2,0) by less than A − F does. Between two and five it is reported, not recommended.

## Stopping rules
Every hypothesis is judged by the runs above once; no mark is moved. A run that fails or takes more than 4 h is reported and replaced at most once by a smaller one. No card. If after these runs
the source is not found, that is the result. Defaults are not changed.
