# The published Ricci term of Z4c as an option: results

The plan, its marks and predictions: [PLAN.md](PLAN.md), committed before the code and the runs. The option: `[evolution] ricci_gamma = "from-metric"`, off by default. *Evolved* below is the default,
*from the metric* the published form. Which form becomes the default is not decided here.

## The code

| | what | result |
|---|---|---|
| P1 | off: golden digests and identities | passed for the 13 golden runs tried on the laptop (one and two holes, BSSN, stars, cosmology, old checkpoints); the rest waits for the full suite |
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

### (c) Noise on flat space

**The prediction is missed.** PLAN.md predicted that the two forms agree to 1 % because the exchanged term is of second order in the noise. Without the constraints imposed they do not: at ρ = 1 the error at T = 1000 is 1.62e-6 (evolved)
and 1.45e-6 (from the metric), 11 % apart; at T = 10 it is 4e-5 apart in relative terms. Almost all of the late error is one number, the mean of γ_xx over the line, and the difference is there too.

*Hypothesis, written before the runs that test it.* The late growth is itself of second order in the noise. The modes of short wavelength grow about as T (weak hyperbolicity, `../algebraic-constraints/PLAN.md`), their products drive ∂ₜK of the
mean as T², and the mean grows as T⁴. The argument of the plan compared the exchanged term with first-order terms only; for the mean the first-order terms vanish, so a second-order term counts.
*Test:* the same run (ρ = 1, T = 1000) with the noise ten times smaller (`NOISE=0.1`), both forms. *Prediction:* the mean of γ_xx − 1 at T = 1000 falls by a factor of 80 to 120 and the relative difference between the forms *in the mean* stays between 8 and 15 %.
*Refuted* if the mean falls by a factor near 10.

