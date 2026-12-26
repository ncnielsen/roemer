# New checks for 0.16, third part: plan and criteria, written before the runs

Written 24 December 2026 (decision D97). It continues `../new-checks-0.16/PLAN.md` (checks 1, 2, 8, 9) and `../new-checks-0.16b/PLAN.md` (3, 4, 7, 10) with checks 5 and 6 of part B of `plan_verification_coverage.md`.
Criteria are committed before a run is made and are not moved afterwards; a missed one is reported as missed.

## In short, for the Author

| | Question | Compared with | Our number seen before? | Expected | Time |
|---|---|---|---|---|---|
| 5 | Does a spinning hole stay as it is for a long time? | A published run | Not at this spin. At spin 0.7M the error grows | **A miss is likely** | 1 to 6 h, graphics card |
| 6 | Does a moving boson star keep its number, height and speed? | Exact solution | Not for one star alone. Two others moved in our collision | Pass | about 1 h, graphics card |

1. Both are kept.
2. **Check 5 asks for what the paper shows,** an error that does not grow, although we know that ours grows at a higher spin.
3. **Three tolerances of check 6 are ours** and have no source: 0.1 % for the boson number, 1 % for the height of the field, 1 % for the speed. They are marked.
4. The earlier plan said that all our boson stars stand still. That is not right: the two stars of the head-on collision move at 0.1 each before they meet.
5. No question to answer.

## How it is run

`run.sh CHECK FOLDER`, as in the first two parts: it refuses if the plan, the judge, the run files or the solver differ from the last commit, and calls `judge.py` at the end. Check 6 uses the released program (`ROEMER=/path/to/roemer`). The program `gpu/examples/new_checks_spin.rs` prints numbers and judges nothing. `test_judge.py` tests the judge on invented data.
A run that breaks down before its end misses its criterion in both checks: lasting is part of the question.

**What was run while this was written,** to see that the programs work. None of it is a judged value:

- check 5: the start data on the three grids. The constraint error is 1.31·10⁻⁴, 2.31·10⁻⁵ and 6.90·10⁻⁶, which falls at order 4.3 and 4.2, so the tilted hole solves the equations; the horizon found has the irreducible mass 0.98168M on the finest. Then the coarsest grid to 0.8M of 1000M, on the processor;
- check 6: the star's mass and number, and the coarsest run for one time step, to 1.6 of 384, on the processor. Its number was 0.0015 % from the exact one. In that step the star moved 0.136 instead of 0.160. We think that this is the change of coordinates named under 6d; it is not proved. The criteria had been written before this and were not changed.

Not run: either program on a graphics card, and `run.sh` from start to end.

---

## 5. A spinning hole for a long time

**Question.** A spinning hole that is left alone does not change. Does ours stay so when its inside is cut out of the grid, in the generalized harmonic formulation?

**Source.** Lindblom et al. 2006, [arXiv:gr-qc/0512093](https://arxiv.org/abs/gr-qc/0512093), section "Numerical Results", second test, and the figure with label `f:fig2`: a Kerr hole in Kerr–Schild coordinates with spin (0.1, 0.2, 0.3)M, 0.374M in all, between r = 1.8M and 21.8M. They write that these evolutions "are stable and numerically convergent to t=10,000M (and forever, we presume)".
Their curves, read from the drawing commands of the figure's own file:

| Their resolution | Constraint error at the start | At 900M to 1000M | At 10 000M | Change in all |
|---|---|---|---|---|
| lowest {11, 7} | 5.467·10⁻⁴ | 5.480·10⁻⁴ | 5.505·10⁻⁴ | +0.7 % |
| {13, 9} | 2.680·10⁻⁵ | 2.680·10⁻⁵ | 2.686·10⁻⁵ | +0.2 % |
| {15, 11} | 1.403·10⁻⁶ | 1.403·10⁻⁶ | 1.403·10⁻⁶ | none that the figure shows |
| {17, 13} | 7.33·10⁻⁸ | 7.33·10⁻⁸ | 7.33·10⁻⁸ | none that the figure shows |
| highest {19, 15} | 3.77·10⁻⁹ | 3.77·10⁻⁹ | 3.77·10⁻⁹ | none that the figure shows |

**Seen before?** Not this hole. What is known and leads to the prediction: at spin 0.7M along z, with 0.1M, the constraint error rose from 2.0·10⁻⁵ at 100M to 2.6·10⁻⁵ at 300M, about linearly, and the cause has not been found (guide, "Limits of excision"). A hole without spin is stable to 100M. No spin off the axis of the grid was evolved.
A different row from those (D94): a published comparison, for a time ten times longer, with a spin along no axis of the grid.

**Run.** Generalized harmonic with the settings of a run file: constraint damping γ₀ = 1/M, dissipation 0.1, simple excision at r = 1.5M, the shift term on, time step a quarter of the spacing. Four nested cubes of 41, 61 and 81 points a side; the finest spacing is 0.2M, 0.133M and 0.1M; the outer face is at 32M. T = 1000M.
New is only the start data: a run file has the spin along z, and the program writes the same solution for any direction.

What differs from the paper:

- Their method converges exponentially, ours at fourth order. So the sizes of the errors are not compared, only their behaviour.
- **The outer boundary.** They use conditions that preserve the constraints. Ours holds the exact values. The radiative one of our run files assumes a field that falls exactly as 1/r, which is not true with spin and would leave an error that no resolution removes.
- **The measure.** Theirs contains the further constraints of a system of first order, which ours does not have. Ours is √∫|C_a|² divided by √∫(∂_i g_ab)², over the points outside r = 2.1M, outside the horizon (which ends at 1.97M at the widest). Theirs begins at 1.8M.
- T = 1000M, theirs 10 000M. A pass here is a pass to 1000M and is to be written so.

**Criteria.**

| | Criterion | Reason |
|---|---|---|
| 5a | all three runs reach 1000M | theirs reach 10 000M at every resolution |
| 5b | in each run the mean constraint error over 900M to 1000M is at most 1 % above the mean over 100M to 200M | the largest change of any of their curves over the whole run is 0.7 %, rounded up |
| 5c | order of the constraint error at 900M to 1000M, from 0.133M to 0.1M: at least 3.5 | "numerically convergent"; the scheme is of fourth order |

The first 100M are left out: the error that comes from the first steps needs time to leave the grid, whose face is at 32M. Reported and not judged: the error of the metric against the exact one, and the horizon's irreducible mass (exact 0.98167M).

**Prediction.** 5a pass. **5b missed:** the growth at spin 0.7M was about 30 % in 200M, and nothing has been changed since. At half the spin it may be much smaller, but 1 % is little. 5c pass if the growth is small, otherwise open.

**A miss would mean**: 5b alone, that the slow growth at spin 0.7M is ours and not a matter of high spin; the candidates are the outer boundary and the copied points at the cut. 5c, that the growing part is not an error of the interior scheme. 5a, that excision here is not fit for long runs.

**Files.** `judge.py 5`. Time: 1 to 6 h on the RTX 4090, an estimate; the upper end is from the measured speed of the scalar–Gauss–Bonnet kernel, which does more work per point.

## 6. A moving boson star

**Question.** A boson star at rest is an exact solution; seen from a moving frame it is one too. Does it cross the grid without losing anything?

**Source.** An exact solution: the star's equations and the boost as in Helfer et al. 2021, [arXiv:2108.11995](https://arxiv.org/abs/2108.11995) (Secs. 2.3 and 2.4, "Stationary boson stars and initial data" and "Boosted boson stars"). The solver's own guide cites them for its start data. Three things do not depend on the coordinates or, far away, only on the frame:

- the boson number, which is conserved: 0.627267 for this star;
- the largest value of |φ|, a scalar: 0.05. In a family of stars it fixes the star, so it stands for the size. The radius itself depends on the coordinates and is not judged;
- the speed: 0.1.

These numbers come from the start data's solver. That solver has its own comparisons with published stars and with an independent program.

**Seen before?** Not for this star, and no single moving star was evolved for longer than a time of 0.6. **What is known:** in the head-on collision two heavier stars of another family moved at 0.1; their number fell by 0.12 % up to t = 110, with dissipation 0.5 and a finest spacing of 0.125. A star of central value 0.07 at rest was tested to t = 12.
A different row from the collision (D94): there no exact solution exists and nothing about the motion was judged.

**Run.** A mini boson star of central value 0.05 (mass 0.610, radius holding 99 % of the mass 10.2, frequency 0.895), on the stable branch. Velocity (0.08, 0.06, 0), so along no axis. T = 384: a path of 38.4, almost four of its radii. Five levels of 61, 81 and 101 points a side, finest spacing 0.4, 0.3 and 0.24; the two finest boxes follow the star; outer face at 192. Z4c, the solver's usual gauge, η = 0.7, κ₁ = 0.1 as in the collision, default dissipation 0.1.

**Criteria.** 6b to 6d are for the finest run; the others are reported.

| | Criterion | Reason |
|---|---|---|
| 6a | all three runs reach 384 | the solution exists for ever |
| 6b | boson number within 0.1 % of the exact one at every output | exactly conserved. **The tolerance is ours, without a source** |
| 6c | largest \|φ\| within 1 % of 0.05 at every output | **ours, without a source.** Up to 0.22 % is only the grid: the largest value is read at grid points, and the star's middle can lie 0.17 from the nearest one, where the exact field is 0.22 % lower |
| 6d | velocity, from a straight line through the second half of the path, within 1 % of 0.1, direction included | **ours, without a source.** 1 % is 0.19 over that half, less than one cell. The first half is left out because the coordinates adjust to the solver's gauge, which can move the star by a fixed distance |
| 6e | the error of the boson number falls at order 3 or more from 0.3 to 0.24, unless it is below 10⁻⁵ in both | fourth order inside; time interpolation at the faces of the boxes is of third order |

6c is not asked to converge, because of the reading at grid points.

**Prediction.** Pass. The least certain is 6b: the star's outer part crosses the faces of the finest boxes, which end at 12 and move with it in steps.

**A miss would mean**: 6b, a loss at the faces of moving boxes or by dissipation, which also touches the collision of two stars. 6c, that the start data or the coupling of field and gravity disturb the star. 6d, a mistake in the shift terms of the field.

**Files.** `runs/moving_star_low.toml`, `moving_star_medium.toml`, `moving_star_high.toml`; `judge.py 6`. Memory on the card 9 GB at the start for the finest run (`roemer check`). Time: about 1 h in all on the RTX 4090, an estimate from the collision's 18.7 s per unit of time for twice as many points.
