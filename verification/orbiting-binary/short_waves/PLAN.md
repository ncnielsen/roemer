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

## Amendment 1 (committed after timing two steps of A, before any result was seen)
Run A needs about 10 processor hours on this shared machine, so the set above cannot be afforded. Replaced by two cheaper sets; hypotheses, marks and measures stay.

**Set 1, flat space** (`solver/examples/short_waves_flat.rs`): the full Z4c system on flat space with a burst of short pulses near the centre (amplitude 10⁻⁴, width 1, in γ_ij, K_ij, lapse and shift, so of
every kind and not solving the constraints), h₀ = 2 to ±40, h₁ = 1 to ±20, the program's own `RefinedTree`. Nothing here is a steady source and no hole bends the lines, so H1 says: a line at
ω = 1.155 (h₀ = 2), decaying with the lifetime of the table. Fields at 24 points outside r = 12 in level 1 and 24 in level 0, every 0.5, to t = 200; the band 0.8 < ω < 1.6 in the window 120 to 200
is set against the same in the uniform grid.
Variants: **f1** base; **f2** ε = 0.5; **f3** no level 1 edge (h = 1 to ±40); **f4** outer boundary at ±60; **f5** level 1 to ±28; **f6** h₀ = 1.5, h₁ = 0.75 in the same boxes (burst unchanged);
**f7** ε = 0.5 on level 1 only (local change).
**Set 2, a black hole at rest** (roemer run files): one Bowen–York puncture, mass 0.8, spin (0.25, 0, 0.25), at the centre, so it rings down in l = 2 and nothing moves; h₀ = 2, 49 points (±48, level 1 ±24), 5 levels, 33 points
from level 2 on; `cce_worldtube` and `waves` at r = 18 (h = 1) and 36 (h = 2); to t = 150, windows as above.
**A** ε = 0.1; **B** ε = 0.5; **C** h = 1 to ±48; **D** boundary at ±64; **G** B's checkpoint of t = 60 continued with ε = 0.1 (the test for a steady source); **I** ε = 0.5 on level 1 only;
**F** spacings × 0.75, for the truncation error, if time allows; **H** the same hole with momentum 0.2 along x and boxes following from level 2 on, against A (another source, so only an increase above twofold in the late window would count for H3).
In f3 and C the outer boundary stays but the h = 2 level goes, so they test the trap and nothing else.

## Amendment 2 (after set 1's first runs and further looks at finished runs, before any result of set 2)
- **A fault in set 1's output:** γ̃_xx, α and χ were written as 1 + small with six digits, a floor of 3·10⁻⁷. Only γ̃_xy, β, Γ̃ and Θ of f1, f2, f3, f7 are valid; the example now writes the difference from
  flat space, and all runs are repeated (f1 to t = 600).
- **Seen in finished runs:** in the z = 0 plane of `binary_r1_movie` (`plane.py`) the 1.1 line stands in level 1 and inside, and runs outwards in level 0; the 2.1 line stands in level 2 and runs outwards in level 1.
  So every level traps the waves above its parent's limit. And in the long record the line does more than persist: single modes keep their phase from t = 160 to 320 while
  their amplitude grows (α (6,0), ω = 1.073: 5·10⁻⁵ to 1.8·10⁻⁴), near e-fold per 110 to 160.
- **H6, a growing trapped mode** (an instability of the trap on the hole's background) against **H2, a steady source**. In G, from its release at t = 60 at a low level, H6 predicts growth in proportion to the amplitude
  (at t = 150 at most e^(90/100) = 2.5 times the level at release), H2 growth from the start towards A's level (the mark of H2: half of A's by t = 150). In A, H6 predicts modes with a steady phase and
  growing amplitude late in the run. f1 to 600 shows whether flat space alone has a growing mode.

## Amendment 3 (after f1 to t = 600; before set 3)
- **Seen:** f1's band falls until t = 250 and then grows slowly at every frequency of the trap (about +0.001 per M): flat space, linear amplitudes, no source. The slab model of the
  whole linear system (`model3d.py`: faces, no edges or corners) has no growing mode at the wavenumbers tried. So H6 is refined: **the growth is a property of the refined box itself**, and needs its edges or corners, or waves along the face too
  short for the parent (the slab model has neither).
- **Set 3:** the same program in small boxes (level 0 25 points to ±24, level 1 25 points to ±12; points measured at scaled by 0.6), to t = 400, one change at a time: **g1** as it is; **g2** linear in time at the band; **g3** injection margin 2 and **g4** 10
  instead of 6; **g5** κ₁ = 0; **g6** η = 0; **g7** ε = 0.2; **g8** ε = 0.3; **g9** ε = 0.5; **g10** no refined box.
  Measured: the exponential rate of the band's rms (γ̃_xy, β, Γ̃, Θ; 0.8 < ω < 2.5) over t = 200 to 400. A part is held to matter if changing it moves the rate by more than 0.003. The rate must be negative for a setting to be called stable.
- **Runs I and D of set 2 are dropped** to make room (I after a third of its time): f7 and f4 answer them on flat space, `binary_r1_wide` for the boundary on the binary.
- **Added:** pGL, the run G continued to t = 300.

## Amendment 4 (09:30, the processor is needed for a release suite)
Set 3 is halted after g1, g2, g3, g9 (finished) and g5, g6 (running, allowed to finish); g4, g7, g8, g10 wait. The rates of g1, g2, g3, g9 were read before this amendment.

## Withdrawn, 11:30: the hole drifted in the runs with ε = 0.5
Found when pGL stopped at t = 166.5 (a box would have left its parent). The puncture has no momentum. Its distance from its starting place, in M (`track.py`):

| run | t = 20 | 40 | 60 | 80 | 100 | 120 | 140 | 150 |
|---|---|---|---|---|---|---|---|---|
| A, ε = 0.1 | 0.01 | 0.01 | 0.06 | 0.11 | 0.17 | 0.22 | 0.28 | 0.31 |
| C, ε = 0.1, h = 1 to the boundary | 0.01 | 0.02 | 0.01 | 0.01 | 0.01 | 0.02 | 0.04 | 0.04 |
| B60, then B, ε = 0.5 | 0.33 | 1.78 | 3.75 | 5.90 | 8.16 | 10.51 | 12.93 | 14.15 |
| B60, then G and pGL, ε = 0.1 from t = 60 | 0.33 | 1.78 | 3.75 | 5.89 | 8.16 | 10.51 | 12.91 | 14.13 |

The old text stands above; these statements, which were reported from it on 23 December at 09:30, are **withdrawn**:
1. "ε = 0.5 lowers the band 16 times (γ_xx) and 28 times (α) on the hole at r = 18, t = 120 to 150." The hole was then 10 to 14 M off the centre of that sphere. What stands for ε = 0.5 is f2, on flat space: 15 to 20 times.
2. "A steady source (H2) is refuted by G." G and pGL start from the drifting hole of t = 60. **H2 is open on a hole.** What stands: flat space grows with no source.
3. "Nothing moves in the runs with a hole" (Amendment 1, set 2). In B60, B, G and pGL the boxes followed the hole; in A the finest boxes may have moved by single cells. Only the flat runs are free of motion, so H3 is decided by nothing but them.

From here on the track is looked at before any number of a run with a hole is judged.

**One run on the drift (Bf), prediction written before it.** B60 with all spacings × 0.75 (finest 3/32 instead of 1/8), box sizes kept within 5 %, same position and spin, ε = 0.5, to t = 40; about 1.5 h on 2 threads. If the drift is truncation error of order 2 to 4,
the distance at t = 40 falls from 1.78 to between 0.56 and 0.32 of it: **0.6 to 1.0**. At or above 1.5 it does not shrink with h in this range. Between: not decided. The cause is not looked for.

**Result of Bf (14:20; 2.9 h on 2 threads, not 1.5 h).** Distance from the starting place in M (Bf's outputs lie up to 0.25 later than the times given):

| t | 10 | 20 | 30 | 40 | place at t = 40 |
|---|---|---|---|---|---|
| B60, finest 1/8 | 0.073 | 0.328 | 0.934 | 1.775 | (−0.67, −0.84, −1.35) |
| Bf, finest 3/32 | 0.006 | 0.053 | 0.119 | **0.195** | (+0.12, +0.14, +0.16) |

The drift **shrinks with h**, 9 times at t = 40. That is less than the 0.6 to 1.0 predicted: the prediction (one truncation error of order 2 to 4) missed on the low side, and the finer hole moves the opposite way. So two spacings give no order, and
nothing is said about still finer ones. The hole still moves: 0.19 M in 40 M, against 0.01 M at ε = 0.1 and the coarser spacing. The cause was not looked for; the question goes on in the branch `diag/runaway-hole-0.15`.
