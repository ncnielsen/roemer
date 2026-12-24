# The published Ricci term of Z4c as an option: results

The plan, its marks and predictions: [PLAN.md](PLAN.md), committed before the code and the runs. The option: `[evolution] ricci_gamma = "from-metric"`, off by default. *Evolved* below is the default,
*from the metric* the published form. Which form becomes the default is not decided here.

## The code

| | what | result |
|---|---|---|
| P1 | off: digests of the regression tests (`golden_runs`) and identities | passed for the 13 regression tests tried on the laptop (one and two holes, BSSN, stars, cosmology, old checkpoints); the rest waits for the full suite |
| P2 | on: one point | passed (`z4c.rs`, `the_metrics_gamma_in_the_ricci_tensor_changes_only_that_term`) |
| P3 | on: only ∂ₜÃ_ij and ∂ₜΘ change | passed. Θ changes only where det γ̃ = 1 is violated |
| P4 | on: processor and one emulated card | passed, 0 values differ: right-hand side and steps on one grid with both boundaries, a refined tree, Maxwell, holes, a boson star, stars (one level, two levels, magnetised, RAM expansion), cosmology |
| P5 | on: several emulated cards, two processes | passed, 0 values differ: the same run files on two cards in small blocks; two holes in moving boxes on two processes |
| P6 | gauge wave (G12) | passed: 1.7606413e-2 and 1.1006097e-3 at T = 50; 1.2350e-1 and 8.0894e-3 at T = 100 |
| P6b | `roemer testbed`, root mean square at T = 50 | passed: 5.9 times the default's at ρ = 1 and at ρ = 2 |
| P7 | the same with Γ̃ᵏ undamped (G10) | passed: 1.0396688e-2 and 5.6000789e-4 at T = 50 |
| P8 | order | passed: 3.95 to 3.99 on the gauge waves and the Gowdy spacetimes, 3.89 on the Teukolsky wave (mark 3.5) |
| P9 | stop and resume | passed: the resumed run equals the straight one, also from the card to the processor; the other form is refused by name |
| P10 | refusals | passed: BSSN, CCZ4, Z4cc, `cowling`, `"gh"`, `"sgb"` |

Emulated cards only; no real card has run the option yet.

## The three tests

Judged by `judge.py`, written before the runs it judges had ended.

*Stopped runs:* the four trial runs were started on one thread of a laptop on 23 December and stopped from outside to move them to a faster computer: `pair_evolved` at about t = 5 of 60, the others before they began. They are repeated unchanged.

**Trial pair, 24 December 2026** (`results/trial_pair.txt`): both forms reach t = 60 and find the common horizon from t = 18, so mark A1 is met by both and the pair R1 is run.
The constraint H_rms does not separate the forms (mean 1.119·10⁻³ evolved, 1.102·10⁻³ from the metric). At the end the mass of the horizon is 0.99931 and 0.99933, its spin
0.5456 and 0.5503; there is no reference to say which is nearer.

**Trial star, 24 December 2026** (`results/trial_star.txt`, no mark: the grid is coarse and the box small): the two forms agree to 1·10⁻⁴ of the deviation in all three
quantities (to t = 20: 0.647 % for both; to 4.9 ms: 30.8 %). At this resolution the term does not matter for the star.

### (c) Noise on flat space

**The prediction is missed.** PLAN.md predicted that the two forms agree to 1 % because the exchanged term is of second order in the noise. Without the constraints imposed they do not: at ρ = 1 the error at T = 1000 is 1.62e-6 (evolved)
and 1.45e-6 (from the metric), 11 % apart; at T = 10 it is 4e-5 apart in relative terms. Almost all of the late error is one number, the mean of γ_xx over the line, and the difference is there too.

*Hypothesis, written before the runs that test it.* The late growth is itself of second order in the noise. The modes of short wavelength grow about as T (weak hyperbolicity, `../algebraic-constraints/PLAN.md`), their products drive ∂ₜK of the
mean as T², and the mean grows as T⁴. The argument of the plan compared the exchanged term with first-order terms only; for the mean the first-order terms vanish, so a second-order term counts.
*Test:* the same run (ρ = 1, T = 1000) with the noise ten times smaller (`NOISE=0.1`), both forms. *Prediction:* the mean of γ_xx − 1 at T = 1000 falls by a factor of 80 to 120 and the relative difference between the forms *in the mean* stays between 8 and 15 %.
*Refuted* if the mean falls by a factor near 10.

*Result: the hypothesis holds.* With a tenth of the noise the mean of γ_xx − 1 at T = 1000 is 1.83e-8 instead of 1.54e-6 (a factor of 84; from the metric 82), and the forms differ in the mean by 9.1 % (11.5 % with the full noise). `results/noise_tenth/`.
The argument that the exchanged term is negligible here was mine and was wrong for the mean. A side result for check 1: the growth that fails mark 1d without the constraints imposed (E(1000)/E(500) = 10.7) is a quadratic effect of the
linearly growing short waves; with a tenth of the noise the ratio is 4.0.

*A second question, written before its runs.* At ρ = 4 with the constraints imposed the forms differ by up to a factor of 1.9 (specified gauge) and 4.2 (puncture gauge) in the error, although nothing grows there. The noise is 6e-12 at ρ = 4, near what the rounding of 200 000 steps may add.
*Hypothesis:* this is the scatter from rounding, not the term. *Test:* the evolved form once more with the initial values changed in their last digit only (`NOISE=1`, which adds and subtracts the flat values). *Supported* if two runs of the same form differ by a similar factor (more than half of the difference
between the forms); *refuted* if they agree to a tenth of it.

*The test as written was void:* with `NOISE=1` the subtraction and addition are exact, the initial values do not change, and the runs repeat the first ones in every digit. It is repeated with `NOISE=1.00001` (a relative change of 1e-5 in the noise, in the last digits of the values near 1), with the same criterion.

*Result.* Largest factor between two errors at the same time, ρ = 4, constraints imposed (`results/rounding/`):

| gauge | two runs of the evolved form | the two forms | |
|---|---|---|---|
| specified (harmonic) | 1.93 | 1.92 | supported: rounding |
| puncture | 1.48 | 4.21 | **undecided**: more than a tenth, less than half |

**Verdicts by the marks of check 1** (`results/noise.txt`). Both forms pass and fail the same marks in all four sets:

| E(1000)/E(500), mark ≤ 3 | ρ = 1 | ρ = 2 | ρ = 4 |
|---|---|---|---|
| evolved | 10.7 | 11.5 | 10.6 |
| from the metric | 10.3 | 10.8 | 9.4 |
| evolved, constraints imposed | 1.99 | 1.95 | 0.78 |
| from the metric, constraints imposed | 1.99 | 1.97 | 1.72 |

Beside it both miss 1c at ρ = 1 without the constraints imposed (1.63, mark 1.5) and pass every other mark. **The noise favours neither form.** Without the constraints imposed the error at T = 1000 is 11 % (ρ = 1) to 24 % (ρ = 4) smaller from the metric, less than the factor of 1.5 that counts.

### (a) and (b)

Not run yet.

