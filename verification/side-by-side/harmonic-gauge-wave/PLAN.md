# The gauge wave over 1000 crossings, beside SpECTRE: plan and criteria, before any run

30 December 2026 (decisions D109 and D121). Nothing has been run for this yet. Row "A gauge wave over 1000 crossings" of the generalized-harmonic area; ours is [check 8](https://github.com/ncnielsen/roemer/blob/ac928132/verification/new-checks-0.16/PLAN.md).

**1. Question.** Flat space in wavy coordinates runs around a periodic box 1000 times. For the strong wave (A = 0.1) on the coarsest grid our error at the end is 3.25, which is 22.7 times the published one. Does another code with the same equations stay below the published error there?
- *It does:* the miss is ours alone, and the next plan asks where the two part.
- *It does not:* both codes miss. The Author decides what the row should say.

No cause is named here.

**2. The other code.** SpECTRE, release v2026.11.17 (commit be70623a), MIT licence, program `EvolveGhNoBlackHole1D`. It is not in the release's ready-built set: it must be built in the project's `deploy` image, as `EvolveGhSingleBlackHole` was for the [spinning hole](../spinning-hole/PLAN.md) (7 minutes on 12 threads there).

**3. The common problem.** The metric of Babiuc et al., ds² = (1 − H)(−dt² + dx²) + dy² + dz², H = A sin(2π(x − t)), A = 0.01 and 0.1, one wavelength, periodic, harmonic gauge, 1000 crossings, output every 10. Both codes evolve the first-order generalized-harmonic equations with γ₀ = 1.

**4. Every difference that remains**

| | Ours | Theirs | What it can do |
|---|---|---|---|
| derivatives | finite differences, 50ρ points | discontinuous Galerkin, 8ρ elements | the main difference; two sets of points per element show its effect |
| points in a wavelength | 50ρ | 32ρ (set of order 4) or 48ρ (order 6) | theirs is never finer than ours |
| dissipation | 0.1 | from the flux between elements | not matched |
| step | 0.005/ρ, Runge–Kutta of order 4 | the same | none. The step is within the limit of a scalar wave for both sets (computed: 0.0075 is stable, 0.01 is not, for 6 points) |
| γ₁, γ₂ | ours | −1, 1, its example's | acts on constraints only |
| error | largest \|g_xx − exact\| on the points | the same, on its own points | a peak can fall between points: below 1 % |

**5. What has been seen.** Ours: everything in check 8; `ours/` holds copies of its six tables and of the paper's curve. In ours the error grows like t² between 500 and 1000 (A = 0.01, and A = 0.1 at ρ = 2 and 4) and like t^2.85 for A = 0.1 at ρ = 1. Theirs: nothing.

**6. The gate.** `inputs.py EXAMPLE FOLDER 10` makes the same inputs for 10 crossings, in a folder of their own. The error at t = 0 is below 10⁻¹², and at t = 10 the error for A = 0.01 falls from ρ = 1 to ρ = 2. If not, the input is wrong.

**7. The runs** (`tools/run.sh`), coarse first: ρ = 1, 2, 4; both amplitudes; two sets.
- *Matched:* 4 points an element, so order 4 in space as ours.
- *Its own habit:* 6 points an element. It normally takes more points rather than more elements.

**8. Criteria** (`tools/judge.py`, tested by `test_judge.py` on made-up data and on our own six tables, for which it returns check 8's own verdict).

| | Criterion of check 8, unchanged |
|---|---|
| 8a | all six runs reach 1000 crossings with finite values |
| 8b | the error of g_xx is at most the paper's at every output from 100 on |
| 8c | order between 3.5 and 4.5 at the end; from ρ = 1 to 2 only if the wave is still in step at ρ = 1 |

For 6 points an element an order above 4.5 is expected; it is printed as missed with that remark and does not count against the other code.

The answer is read from A = 0.1, ρ = 1:
- **Alike:** theirs misses 8a or 8b there too.
- **Ours alone:** theirs meets both, and its error grows no faster than t^1.5 between 500 and 1000.
- **Same kind of growth, smaller:** theirs meets both, but its error grows faster than t^1.5.
- The two sets give different words: no conclusion.

*Not concluded:* which part of either code makes the difference. The two methods differ in more than one thing.

**9. Stopping rules, time, prediction.** The gate. A setting the program refuses stops that run. Six hours a run at most. No criterion moves after the first run.
*Time and memory:* 200 000 steps at ρ = 1, 800 000 at ρ = 4, with 8 to 32 small elements on one core. **About 0.2 core-hours a run at ρ = 1 and 3 at ρ = 4; about 15 core-hours for all twelve; below 2 GB a run.** A guess from the counts, not a measurement: the gate measures it, and the runs start only if the measured time gives less than 60 core-hours. Machine: the one with the `deploy` image; no graphics card.
*Prediction:* ours alone (45 %), same kind of growth but smaller (30 %), alike (15 %), the sets differ (10 %).

## Results, 31 December 2026
All twelve runs reached 1000 crossings (`tools/judge.py`). For the strong wave on the coarsest grid, the case of the question:

| A = 0.1, ρ = 1 | Error at 1000 | Largest error over the paper's | Growth from 500 to 1000 |
|---|---|---|---|
| Roemer | 3.25 | 22.7 at the end | t^2.85 |
| SpECTRE, 4 points an element | 0.0032 | 0.023 | t^2.47 |
| SpECTRE, 6 points an element | 0.000015 | 0.00011 | t^1.48 |

- **8a and 8b:** SpECTRE meets both in all twelve runs. The paper's error can therefore be reached with these equations, on fewer points than ours.
- **8c:** met with 6 points an element (orders 4.01 to 4.10). With 4 points it is missed in all four pairs: 6.87 and 6.95 from ρ = 1 to 2, then 2.99 and 2.91 from 2 to 4.
- **The word by section 8 is "no conclusion":** the set with 4 points gives "same kind of growth, smaller" and the set with 6 points "ours alone". The two differ on how the error grows, not on whether the paper's limit is met.

The row "A gauge wave over 1000 crossings" stays failed. No cause is named. Section 1 asks for a next plan on where the two part; it is written before anything runs, with its criteria.

## Reading the same outputs further, 1 January 2027. No new run
The tables hold the largest and the rms error of g_xx. Both together tell the shape of the error (`tools/growth.py`).

**Ours is one common factor.** If g_xx is the exact wave times a factor s(t), then the ratio of rms to largest error is √(1 + A²/2)/(1 + A), which is 0.9114 for A = 0.1. Ours is 0.9113 to 0.9115 on all three grids from t = 100 to 1000. The factor follows one formula:

ln s = a t², with

| A | ρ | a, at t = 100 | at 500 | at 1000 |
|---|---|---|---|---|
| 0.1 | 1 | 1.37·10⁻⁶ | 1.37·10⁻⁶ | 1.37·10⁻⁶ |
| 0.1 | 2 | 8.61·10⁻⁸ | 8.61·10⁻⁸ | 8.61·10⁻⁸ |
| 0.1 | 4 | 5.38·10⁻⁹ | 5.38·10⁻⁹ | 5.38·10⁻⁹ |
| 0.01 | 1 | 1.44·10⁻⁸ | 1.37·10⁻⁸ | 1.37·10⁻⁸ |

- a falls 15.9 and 16.0 times from grid to grid: it is an error of fourth order in the spacing, and it goes away as the grid is refined.
- a is 100 times smaller for a tenth of the amplitude: it goes as A². So the weak wave has the same growth. Check 8's page says that nothing of the kind is seen there; that is corrected.
- "No order to be read" at A = 0.1 came from the exponential, not from a lack of convergence: read from a, the order is 4.0.

**What it is.** A wave with a common factor e^{λt} in front solves the harmonic equations exactly too, for any constant λ. This is the false solution that [the paper](https://arxiv.org/abs/0709.3559) describes, and check 8 said before its runs that "a smooth, growing offset" would mean it. Here λ itself grows evenly with time, so something of order h⁴A² feeds it at every step.
**In SpECTRE** the error at A = 0.1, ρ = 1 with 4 points an element also becomes an offset: at t = 1000 between 0.0027 and 0.0032 over the whole box, in the ratio 1.20 where a pure factor gives 1.22. The same false solution is there, a thousand times weaker. With 6 points it is not pure at t = 1000 (4.7·10⁻⁶ to 1.5·10⁻⁵).
The word "no conclusion" of section 8 stays: these are readings, made after the results were known.

## Next plan: which part of our scheme feeds it. 1 January 2027, before any of these runs
**Question.** Our scheme has four parts that leave an error at each step: the time step (Runge–Kutta 4), the dissipation (0.1), the constraint damping (γ₀ = 1) and the differences in space. Which of them makes a? SpECTRE has run this problem on three grids, so the question is ours.
**Runs.** A = 0.1, ρ = 1 and 2, to t = 100, by `new_checks gauge A ρ 100 10 STEP DISSIPATION GAMMA0` (the last three are new on `next/0.19`; without them nothing changes): *as check 8* (1 0.1 1); *half the time step* (2 0.1 1); *no dissipation* (1 0 1); *no damping* (1 0.1 0); *all three* (2 0 0).
**Check first:** "as check 8" gives check 8's digits at t = 100. The shape is within 1 % of a pure factor in every run that is read, otherwise that run tells nothing.
**The word,** for each part, if both grids agree, from a at t = 100 over that of "as check 8":
- at most 0.25: this part feeds it. (Half the time step would give 1/16 if the step alone did.)
- 0.75 to 1.33: this part does not.
- anything else: it takes part.

If "all three" gives 0.75 to 1.33, the differences in space feed it.

**What follows.** The paper's own cure is another way of writing the differences (flux-conservative), which would change every value of every generalized-harmonic run; a higher order of the differences is another. Either goes to the Author with its cost and is not begun here. A cause in one of the three settings is a matter for the guide and for new criteria.
**A second run in another formulation (D166): no.** The false solution belongs to the harmonic equations; our runs of this wave with Z4c are in the [standard tests](../../README.md).
**Time:** under a minute a run at ρ = 1 and about three at ρ = 2, on one core each. **Prediction:** the differences in space 75 %, the time step 15 %, several 10 %.

## The answer, 1 January 2027, 06:18
All ten runs reached t = 100 (tables in `results/parts`, program of `next/0.19`). "As check 8" gives check 8's digits at t = 100 on both grids, and the shape is a pure factor within 0.01 % in every run.

| Run | a, ρ = 1 | a, ρ = 2 | Over "as check 8" |
|---|---|---|---|
| as check 8 | 1.375·10⁻⁶ | 8.606·10⁻⁸ | |
| half the time step | 1.375·10⁻⁶ | 8.606·10⁻⁸ | 1.00, 1.00 |
| no dissipation | 1.375·10⁻⁶ | 8.607·10⁻⁸ | 1.00, 1.00 |
| no damping | 1.375·10⁻⁶ | 8.606·10⁻⁸ | 1.00, 1.00 |
| all three | 1.375·10⁻⁶ | 8.607·10⁻⁸ | 1.00, 1.00 |

**The differences in space feed the false solution.** The time step, the dissipation and the constraint damping do not. This is the outcome predicted at 75 %.
**What it means for the row.** It stays failed: on the coarsest grid the strong wave grows more than the paper's. The error is of fourth order in the spacing, as the scheme's order says, so this is a limit of our form of the differences on a coarse grid and not a wrong equation: a wrong equation would not go away with the spacing.
**What could be done** (for the Author; nothing is begun): write the differences in the paper's flux-conservative form, or use differences of sixth order for these equations. Both change every value of every generalized-harmonic run.
