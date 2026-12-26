# The spike at the ends of the boxes in the first step: where it was made

26 December 2026. After one step of the coarsest level (1.5M) Roemer had an error in γ̃_xx next to the end of every box, 7 to 23 times that of the Einstein Toolkit on the same grid with the same interpolation at the joins, and an error
at the outer edge where the Toolkit had none (`verification/side-by-side/trumpet`, section 11 of its plan). No cause was named beforehand: every operation of that step was compared with the exact slice, which is at rest, so
that every right-hand side should be 0. Nothing here is judged as a check.

## Where it enters

`gpu/examples/first_step.rs` takes the step apart, on the processor. Two boxes of the check's grid (spacings 6 and 3) are enough, and its step gives the same numbers as the program's own. The largest deviation on the axis from the middle's
26th point to the end (the 32nd), × 10⁻⁶, with the point; "–" is below 10⁻⁸ (all lines, all variables: `results/first_step_operations.txt`):

| Operation, before the repair | Spacing | γ̃ | Ã | Θ | Γ̃ |
|---|---|---|---|---|---|
| **initial data** | 6 | – | – | – | **79 @31** |
| **initial data** | 3 | – | – | – | **312 @31** |
| 1st stage, right-hand side | 6 | 0.10 @32 | 0.73 @29 | 0.54 @29 | 25 @32 |
| 1st stage, right-hand side | 3 | – | 5.8 @29 | 4.3 @29 | 0.83 @29 |
| its band filled from the parent | 3 | 0.13 @31 | 2.2 @29 | 1.6 @29 | 0.31 @29 |
| 2nd stage, right-hand side | 3 | 4.3 @29 | 0.07 @28 | 0.08 @29 | 0.22 @28 |
| first half step done | 3 | 1.0 @29 | 0.65 @29 | 0.46 @29 | 0.09 @29 |
| second half step done | 3 | 1.8 @29 | 0.47 @29 | 0.32 @29 | 0.11 @28 |
| whole step done | 6 | 2.1 @29 | 1.6 @30 | 1.2 @30 | 96 @32 |

The first deviation is in the initial data, before any step: **Γ̃ⁱ on the 31st and 32nd points.** Everything else follows from it. The right-hand side of the last interior point (the 29th; the band is the last three) takes derivatives of Γ̃ⁱ
over two points, three in the advection and the dissipation. These go into the Ricci tensor, so into Ã and Θ, and from Ã into γ̃ one stage later. The band is filled from the second stage on, so a finer box
gets the error once, in its first stage, and later steps carry it inwards: one point on the large boxes, more on the small ones, which take more steps. The coarsest box has no parent, so there it stayed. Its edge
takes the rate at the 29th point besides the outgoing-wave condition, which is why its last four points were wrong by the same amount.
Restriction, the filling of the band and its interpolation in time add nothing to the spike. What they leave is the 0.13 and 0.23 at the 31st point, which the Toolkit with cubic interpolation has too.

## The cause

`Z4cGrid::fill_from_adm` sets Γ̃ⁱ = −∂ⱼγ̃ⁱʲ by centred differences, which need two points on each side. On the outer two layers of an open box it left Γ̃ⁱ = 0. Its own comment said so, but gave no reason, and 0 is the value for flat space only.

- The variable is defined by Γ̃ⁱ = −∂ⱼγ̃ⁱʲ, and that is a constraint of the system (Brügmann et al. 2008, arXiv:gr-qc/0610128, where the evolution equations and their constraints are given). Data with 0 there break it.
- The papers on refinement in time with Runge–Kutta steps ask that a step reads no boundary points that are not valid: either enough extra points for all stages (Schnetter, Hawley and Hawke 2004, arXiv:gr-qc/0310042, "buffer zones"; Brügmann et al.: 12
  for four stages with three-point reach, 6 in their practice), or points filled anew. Roemer fills three points, the reach of its widest stencil, before the second, third and fourth stage and after the last. The first stage of the first step is the only one
  that reads the band as the initial data left it.

So this is a mistake, not a choice of method. **Shown**, not only likely: with Γ̃ⁱ on the two layers taken from a wider box and nothing else changed (`exact-ends`), the spike is gone.

## The repair

The outer two layers take one-sided differences of fourth order, the ones the outer edge uses already. All other points keep their values to the last bit. The cards get their initial data from the processor, so no kernel changes.
The test `initial_gamma_is_right_up_to_the_faces` compares the two layers with a wider box. It fails without the repair (the error is as large as Γ̃ⁱ itself) and finds fourth order with it.

γ̃_xx after one coarsest step, largest error from the 20th point to the end, × 10⁻⁶, on seven boxes (`search/first-step.toml`, `search/first_step_ends.py`; the Toolkit's column is from the comparison, on eight):

| Spacing | Before | Repaired | Toolkit, cubic |
|---|---|---|---|
| 0.1875 | 20.1 @24 | 2.1 @24 | 3.0 |
| 0.375 | 13.0 @26 | 1.7 @28 | 1.7 |
| 0.75 | 8.9 @28 | 1.1 @29 | 1.1 |
| 1.5 | 4.85 @29 | 0.23 @31 | 0.21 |
| 3 | 1.83 @29 | 0.13 @31 | 0.13 |
| 6, the outer edge | 2.13 @29 | 0.15 @32 | 0.00 |

What is left at the outer edge comes from the outgoing-wave condition itself: the rate at the last interior point is now right, and the slice is not a wave. It is a choice (`outer_edge`), not part of this mistake.

## The slow error

The same seven boxes to 9M, before and after the repair (`search/compare_first_step.py`; `results/first_step_runs.txt`): rms of the smooth error of γ̃_xx on the axis, × 10⁻⁶.

| Time | 1.13–2M | 2–6M | 6–12M | 12–24M | 24–48M | 2–24M |
|---|---|---|---|---|---|---|
| 1.5M | 9.6 → 6.3 | 6.5 → 1.4 | 4.3 → 0.6 | 2.4 → 0.2 | 1.1 → 0.02 | 5.1 → 1.0 |
| 4.5M | 22 → 25 | 8.1 → 4.9 | 10.0 → 3.4 | 4.2 → 2.0 | 1.4 → 0.6 | 7.9 → 3.9 |
| 9M | 42 → 37 | 9.3 → 8.6 | 6.7 → 2.1 | 7.1 → 3.1 | 2.9 → 1.6 | 8.1 → 6.1 |

- **Outside 6M the error at 9M falls to a third to a half.** So a good part of it there was this mistake, still on its way.
- **Inside 6M it hardly changes by 9M** (0.92 from 2M to 6M, 0.87 nearer the hole), and the repaired run's error is still growing from 2M to 24M at 9M. So the mistake is **not the whole** of the slow error, and near the hole not the main part.
- **Not known:** what is left at 51M, where the check reads it. That needs the check's own runs again, on a card. The run stopped at 9M, not at 10.5M where `SEARCH.md` reads its first output, so the numbers are not to be set beside those.

## What else it touches

**Recorded reference values that change. They are recorded anew, allowed by the Author on 26 December 2026:**

- `solver/tests/golden/digests`: `bl_single`, `chains_common`, `fx_vacuum`, `failure_snapshot`, `branch_courant`, `refined_tov`, `refined_collapse`, `tov_collapse`, `tov_tracers_fields`. `adaptive`, `bssn`, `spectral`, `xcts_bh`, `refined_stars` and `cosmology` keep theirs.
  The cards are compared with the same digests, and `failure_snapshot.gpu` is one of their own.
- `solver/tests/golden/fluid_options.txt`: 42 states of stars on refined boxes (all of the kind `tree:`).
- Runs resumed from old checkpoints still give the old digests, as they should. So where a test compares a resumed run with a fresh one, the two now differ in rounding, and the resumed one has a digest of its own, the old one:
  `refined_collapse.fixture` and `branch_courant.fixture`. `psi4_vectors_resumed` has a digest of the resumed rows, the same with the start data of before, and compares them with a fresh run to 10⁻¹² of the row's largest value (measured: 1.4·10⁻¹³).
- **How much they change:** rounding only. All these runs start from conformally flat data, where Γ̃ⁱ is 0; one-sided differences of γ̃, which is 1 up to 4·10⁻¹⁶ from point to point, give up to 1.5·10⁻¹⁴ on the two layers instead of 0. Before against after, at
  the end of each run: evolved fields and states at most 2.4·10⁻¹⁵, the relative change of what is measured from them below 4·10⁻¹³ (but for the Hamiltonian constraint of `tov_tracers_fields`, 5·10⁻¹² of a small field). The horizon search shows more: masses up to
  3·10⁻⁸, radii up to 8·10⁻⁸. That is the search, not the repair: with the old zeros and a change of 2·10⁻¹⁵ in the inner points instead, the same numbers move by as much. It stops at a tolerance, 10⁻⁶ when not given.
- Differences written as sums of u(k) − u(i), exactly 0 for a constant, do not keep these digests either (tried on `bl_single`), because γ̃ is not a constant to the last bit.
- None of the recorded runs shows the real effect of the repair, because none evolves the metric of data that are not conformally flat. The one with such data, `refined_stars` (two moving stars), holds the metric fixed, and its digest is the same as before.
- The release integration test (`benchmarks/regression`) was not run.

- Every run with open boxes from curved initial data given as metric and extrinsic curvature changes a little from its first step on: holes, stars, imported data, waves. Flat space, periodic boxes and checkpoints that are resumed do not.
- `gpu/src/linear.cu` sets Γ̃ⁱ on the same inner points only, when it turns linear fields into Z4c variables to measure waves. Those are never evolved, so it was left as it is.

## How to repeat it

```sh
cargo build --release -p numerical-relativity-gpu --example first_step --example stationary_trumpet
target/release/examples/first_step operations 2 zero-ends      # the table above; without zero-ends: with the repair
target/release/examples/first_step step 3 zero-ends            # γ̃_xx on three boxes; results/first_step.txt
target/release/examples/stationary_trumpet run verification/stationary-trumpet/search/first-step.toml FOLDER    # to 9M, over an hour with two threads
```
