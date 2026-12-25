# New checks for 0.16, second part: plan and criteria, written before the runs

Written 24 December 2026 (decision D97). It continues `../new-checks-0.16/PLAN.md` (checks 1, 2, 8 and 9) with checks 3, 4, 7 and 10 of part B of `plan_verification_coverage.md`; checks 5 and 6 follow in a later commit.
Criteria are committed before a run is made and are not moved afterwards; a missed one is reported as missed.

## In short, for the Author

| | Question | Compared with | Our number seen before? | Expected | Time |
|---|---|---|---|---|---|
| 3 | Is a wave right that runs along the diagonal of the grid? | Exact solution | No; only waves along an axis | Pass at A = 0.01, uncertain at 0.1 | 2 h, workstation processor |
| 4 | Does a magnetic field leave the fall of gas into a hole unchanged, as it must? | Published errors of another code, and the exact flow | No | Uncertain | 1 h, graphics card |
| 7 | Does a single hole settle to the known final shape? | Published values | No | Pass | 1 h, graphics card |
| 10 | Are strong waves right at infinity? | Exact solution | No | Pass | 0.5 h, workstation processor |

1. All four are kept.
2. **A misprint in a paper, check 10.** The equation for the change of the Robinson–Trautman scalar in Moxon et al. 2021 lacks a factor 1/12. With the printed form the metric does not solve Einstein's equations; with 1/12 it does. We use the correct one. Their results need not be affected: this says something about the printed text, not about their program.
3. Check 3 has one tolerance that is ours and has no source (1 %). It is marked.
4. No question to answer.

## How it is run

`run.sh CHECK FOLDER`, as in the first part: it refuses if the plan, the judge, the run files or the solver differ from the last commit, and calls `judge.py` at the end. The programs `solver/examples/new_checks_b.rs` and `gpu/examples/new_checks_flow.rs` print numbers and judge nothing. `test_judge.py` tests the judge on invented data.
A run that ends early misses its criterion in checks 3 and 4, where that is part of the question. In checks 7 and 10 it gives no verdict.

**What was run while this was written**, to see that the programs work. None of it is a judged value:

- check 3: the diagonal wave at A = 0.1, ρ = 1 to T = 0.2 of 100 (error of g_xx 8·10⁻⁷);
- check 4: a grid of half the coarsest resolution (0.22M) to 0.5M of 100M, on the processor. Largest error of the density 0.3 % without field, 0.3 % with B₀ = 1, 1.2 % with B₀ = 11.39. With 0.46M the strongest field stopped at the first step;
- check 7: a hole on a tiny grid (0.25M) to t = 0.5M; the start data read back agree with the exact ones to 10⁻¹³;
- check 10: the solution's data on the sphere at the first moment, which agree with the exact Bondi values (to 5·10⁻¹⁰ at A = 0.1, l ≤ 16), and an evolution with A = 0, a hole at rest (news 10⁻¹²).

---

## 3. A gauge wave along the diagonal

**Question.** Flat space in moving coordinates looks like a strong wave. When it runs along an axis, all mixed derivatives vanish. Are they right when it runs along the diagonal?

**Source.** An exact solution: Babiuc et al. 2008, [arXiv:0709.3559](https://arxiv.org/abs/0709.3559), appendix "Gauge wave testbed", the metric with label `eq:gwmet`, turned by 45 degrees with their label `eq:flatgaugewave1to2d` so that one period fits the box along x and along y. They ask for the diagonal run to T = 100.
Their figure of the turned wave (Fig. 8, label `fig:Abigel.gw2D.err`) has the amplitude 0.5 and another formulation, and they write that no code of our kind (BSSN) had passed the test along the axis. So their figure is not used: we compare with the exact solution.

**Seen before?** No diagonal wave was found in the repository. Along the axis the results are known. This is a different row from those (D94): γ_xy, K_xy and every mixed derivative are zero there.

**Run.** Z4c, harmonic slicing, no shift, A = 0.01 and 0.1, ρ = 1, 2 and 3 (50ρ × 50ρ points), time step a quarter of the spacing, dissipation 1 and damping κ₁ = 1: the values that our guide gives for gauge waves. ρ = 4, which the paper asks for, would take about 70 core hours for the two amplitudes; ρ = 3 takes 30. The same wave along x is run beside it and only reported.

**Criteria**, at T = 100:

| | Criterion | Reason |
|---|---|---|
| 3a | all six runs reach T = 100 | the solution exists for ever |
| 3b | order from ρ = 2 to 3 of the errors of g_xx, g_xy and g_yy: 3.5 to 4.5 | a scheme of fourth order |
| 3c | errors (root mean square) at ρ = 3 at most 1 % of the wave's amplitude in g_xx, which is A/2 | **a tolerance of ours without a source.** The difference in phase that the scheme alone makes is about 10⁻⁴ radians; 1 % leaves room for the growing mode named below |

**Prediction.** A = 0.01: pass. A = 0.1: the harmonic wave has a mode that grows by itself, H → e^{λt}H (Babiuc et al., Sec. 5); along the axis it dominates our error at this amplitude. On the diagonal the wave number is √2 larger, so it may grow faster. 3c could be missed there.

**A miss would mean**, at both amplitudes: a mistake in a mixed derivative, which every binary uses. At 0.1 alone and with order 4: the growing mode, a property of the equations.

**Files.** `judge.py 3`. Time: about 40 core hours, 2 h on the workstation. Not for the laptop.

## 4. Magnetised gas falling into a black hole

**Question.** Gas falls steadily and evenly into a hole. A radial magnetic field, however strong, must not change that. Does it stay so?

**Source.** Mösta et al. 2014, [arXiv:1304.5544](https://arxiv.org/abs/1304.5544), Sec. 5.7, "Bondi Accretion", with the table labelled `tab:magn_bondi_pars`: the largest relative error of the density outside r = 2M at t = 100M. The exact flow has its sonic point at 8M, Γ = 4/3 and accretion rate 12.57 = 4π; the field is √γ Bⁱ = B₀ M² xⁱ/r³.

| Run | B₀ | b²/ρ on the horizon | Spacing | Their error |
|---|---|---|---|---|
| A | 0 | 0 | 0.11M | 9.70·10⁻⁵ |
| C | 11.39 | 25.0 | 0.11M | 7.42·10⁻² |
| D | 11.39 | 25.0 | 0.073M | 3.92·10⁻² |
| F | 5.7 | 6.26 | 0.11M | 2.21·10⁻² |

A check on the reading: the exact flow and b = B₀/r² give 25.02 and 6.26 for the fourth of these numbers.

**Seen before?** The flow without a field is a test of ours (another measure and grid, to 20M). With a field it was never run; an audit of 19 December lists it as "not done".

**Run.** The existing test of the flow with a field added. New are the start data and the measure only. A box of 11M a side with 100 or 150 cells, t = 100M, time step a quarter of the spacing as in the paper; reconstruction MC and fluxes HLLE.
What differs from the paper, and could help us:

- The box reaches 5.5M sideways and from −1.1M to 9.9M in z; theirs 11M from the centre on every side. The exact flow is held at the outer edge in both.
- The solver evolves the vector potential, and that of a radial field is singular on a line from the centre. The box is placed so that this line leaves it at once, inside the region held at the atmosphere (r < 1.5M; theirs: r < 1M).
- MC is less diffusive than their minmod.

A failed recovery inside 1.8M is reset to the atmosphere by an existing rule of the solver. That is inside the horizon; the number of such cells is reported.

**Criteria.**

| | Criterion | Reason |
|---|---|---|
| 4a | runs C, D and F reach 100M | theirs do |
| 4b | the largest error of the density at 100M is at most theirs, in C, D and F | same measure, same spacing |
| 4c | order from C to D at least 1.5 | second order is expected; theirs, from the table, is 1.6 |

Run A is reported and not judged: the flow without field is another row.

**Prediction.** Uncertain. The errors should be below theirs if the runs reach the end. The danger is the recovery of the gas variables where the field holds 25 times the energy of the gas; on a grid that was much too coarse it failed at once.

**A miss would mean**: 4a, a limit of the recovery in strong fields, close to what a magnetised star meets at its surface and in a collapse. 4b, more error than a comparable code in the terms that couple field and curvature.

**Files.** `judge.py 4`. Time: an estimate of 1 h on the graphics card; not measured.

## 7. The final shape of a single hole

**Question.** In the coordinates that all our binaries use, a hole without spin settles to one definite slice, a "trumpet". Is it the right one?

**Source.** Hannam et al. 2008, [arXiv:0804.0628](https://arxiv.org/abs/0804.0628), Sec. II D 1 (after label `eqn:Csoln`): throat at areal radius **1.31241M**, lapse on the horizon **0.376179**; and Fig. `fig:KatHErrorCvg`: trace of the extrinsic curvature on the horizon **0.066811**. The values hold for (∂_t − βⁱ∂_i)α = −2αK, which is our default slicing; the shift condition does not matter.
Checked by a second hand (`reference/trumpet.py`): 1.312408, 0.376179, 0.066811.

**Seen before?** No. The repository says that a hole "settles to the trumpet" and gives its mass and coordinate radius. No throat, lapse or curvature on the horizon was found.

**Run.** The paper's own three grids (Sec. IV A), `runs/trumpet_low.toml`, `_medium`, `_high`: eight boxes, outer boundary at 192M, finest spacing M/21.3, M/32 and M/42.7, to t = 100M. What differs: Z4c instead of BSSN, and shift damping η = 1, because the solver refuses 2 with a coarsest spacing of 6M.

**Measure.** From the points of the finest box in the plane of the hole, at every 10M: the areal radius R from the part of the metric across the radius; lapse and K at R = 2M from a cubic through the points with R within 0.15M of it; the throat from a cubic of R against the lapse between 0.05 and 0.30, continued to lapse 0. No coordinate enters. On the exact slice this gives the throat to 0.1 %.

**Criteria.**

| | Criterion | Reason |
|---|---|---|
| 7a | run "high" at 100M: lapse within 0.2 %, K within 1 %, throat within 1 % | the paper's figure shows K about 0.2 % off at this spacing if its logarithm is the natural one, which it does not say; the lapse varies less than K; the throat lies among the points at the puncture, where the paper too finds no clean convergence |
| 7b | the errors of lapse and K fall from "low" to "high" with at least order 2, unless they are below a tenth of the tolerance | the interfaces between boxes are of second order in time; the paper finds four |

**Prediction.** Pass; lapse within 0.05 %.

**A miss would mean** that the hole of every binary has a slightly wrong mass or gauge at the horizon. All three numbers off in the same sense points at the mass; the lapse alone, at the gauge.

**The run "high" is repeated (25 December 2026, 16:18).** The judge gave no verdict, as this plan says for a run that ends early: a step of "high" is 0.75M, 100M is not a whole number of steps, and
the run ended at 99.75M with its last fields at 90M. That was a mistake in the run file, not a result. No value of it has been looked at. `runs/trumpet_high_100.toml` is the same run to 100.5M, so its last
fields are at the first step after 100M. Criteria, judge, program and the runs "low" and "medium" stay as they are, and the check is judged once, with the new run in place of the old.

**Files.** `judge.py 7`. Time: an estimate of 1 h on the RTX 4090. Run "high" needs 20.9 of its 24 GB, so nothing else may use the card.

## 10. Robinson–Trautman waves at infinity

**Question.** A deformed hole that sheds its deformation as waves, not weak ones, and with a known answer at infinity. Does the method that carries waves to infinity find it?

**Source.** Moxon et al. 2021, [arXiv:2110.08635](https://arxiv.org/abs/2110.08635), Sec. V B, Eqs. 53 to 56, and Fig. 13. The metric follows from one function ω on the sphere, whose change in time is an equation on the sphere. The news at infinity is ð̄ð̄ω/ω.

**Two things were checked before use.**

- *The equation for ω, Eq. 55, lacks a factor 1/12 as printed.* `reference/robinson_trautman.py` puts their metric (Eqs. 53, 54) into Einstein's equations with an unknown factor: they hold for 1/12 = 0.083333 and for no other value. With it the slowest part of the deformation dies out as e^{−2t/M}. This program uses 1/12.
- *The news, Eq. 56,* was derived again: the slices of constant u carry no shear, and inertial time at infinity runs as ∫ω du, which gives the strain ð̄ð̄∫ω du and its derivative ð̄ð̄ω/ω. It agrees.

**Seen before?** No; nothing on these solutions was found in the repository. Different from the two rows on known waves (D94): there the waves are linear, and in the strong-field cases the answer is zero.

**Run.** Hole of mass 1, worldtube at r = 15M, 2.5M long (the l = 2 part falls to 0.7 %), time step 0.01M, 12 radial points, l_max = 8, 10, 12, 14, 16.
The start values of ω are ours: 1 plus parts with l = 1, 2, 3, real, without symmetry. The paper's own list of modes gives a complex function as printed and is not used. Two sizes: A = 0.01 (ω between 0.993 and 1.007) and A = 0.1 (between 0.92 and 1.07, largest news about 0.27, several times that of the paper's strongest case). At about twice this size the slices of constant t would no longer be spacelike at the worldtube.

**Criteria.** Errors are the largest over all modes 2 ≤ l ≤ l_max − 2 and all times, divided by the largest mode of the exact wave:

| | Criterion | Reason |
|---|---|---|
| 10a | news at l_max = 16: 10⁻⁸ for A = 0.01, 10⁻⁶ for A = 0.1 | what a grid cuts off falls as A^{l/2}; about 10⁻⁷ at l = 14 for A = 0.1. The paper reaches 10⁻¹² in absolute terms at smaller amplitudes |
| 10b | strain at l_max = 16: 10⁻⁵ | the inertial time is integrated with a fourth-order step of 0.01M; the fastest parts change by 10 to 30 per M |
| 10c | the news error falls at least tenfold from l_max = 8 to 12 and from 12 to 16, unless it is below 10⁻⁹ | exponential convergence, as in Fig. 13 |

**Prediction.** Pass.

**A miss would mean** an error in the terms with β, U and W, which carry the hole's own field in every binary. The part J, which carries the waves near the worldtube, is zero in this solution; the check says nothing about it.

**Files.** `judge.py 10`. Time: an estimate of 0.5 h on the workstation, a few hours on the laptop.
