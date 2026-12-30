# Waves extrapolated to infinity, beside kuibit: plan and criteria, before any run

30 December 2026 (decisions D109 and D121). kuibit has not been run on these data. Row "Waveforms extrapolated to infinity" of the Waves page; ours is section 8 of the [soft checks](../../soft-checks/plan_marks.md).

**1. Question.** From the spheres r = 30, 40 and 50 of our binary R1 our extrapolation gives a radiated energy and angular momentum that miss the published values. Does another tool, given the *same spheres*, find the published values?
- *It does:* the miss is in our extrapolation.
- *It finds the same as ours:* the extrapolation does what others' does. Then the miss lies in the spheres, in their radii, or in this method for them. Which of these is not said by this test.

**2. The other code.** kuibit 1.6.1 (commit f755bcc0, 23 October 2026), a Python tool for analysing simulations, `extrapolate_strain_lm_to_infinity`. **Licence GPL-3.0-or-later: it is only called, in an environment of its own; nothing of it may enter our software.** Its documentation says of this function: "This function has not been thoroughly tested". So a difference is not by itself a fault of ours. It is a witness for the analysis, not a second simulation.

**3. The common problem.** The recorded Ψ₄ of R1 with M/32 (`binary_r1.h5`) and M/48 (`binary_r1f.h5`) on origin/main: l = 2 to 4, every 1M to 250M, mass 1.01. No simulation is run.

**4. Every difference that remains** (matched set)

| | Ours | Theirs | What it can do |
|---|---|---|---|
| radius | areal, r(1 + M/2r)² | takes the radius it is given: we give the areal one | none |
| Ψ₄ of this old record | divided by (1 + M/2r)⁴ | the same, done by `tools/record.py` | none |
| retarded time | tortoise radius of the areal one | the same formula | none |
| order of work | Ψ₄ to infinity, then integrated twice | integrated twice on each sphere, then to infinity | the interpolation in time acts on another quantity |
| integration | fixed-frequency, ω₀ = 0.0674 and 0.0659 | the same, same ω₀ | none |
| energy, angular momentum | here from the strain, by one function for both (`common.py`) | the same | our program's own numbers differ from this function's by at most 1.2 % |

**5. What has been seen.** Ours: the row's numbers (M/48: energy 0.0362 and 0.0371 at orders 1 and 2, angular momentum 0.2554 and 0.2367; published 0.03506 and 0.232). For this plan our release 0.15 was run once more on both records: 0.0364, 0.0370, 0.2552, 0.2374 at M/48; `common.py` gives 0.0363, 0.0368, 0.2551, 0.2372 from its tables. Also known: with the formula for one sphere, instead of a polynomial, ours gives 0.0345 and 0.2318 from r = 50. Theirs: nothing.

**6. The gate.** A made-up wave, exactly a polynomial of order 2 in 1/R with a known limit, goes through the same input format and the other tool. Its strain, energy and angular momentum must come back to 5·10⁻³. (A stand-in for its order of work, in `test_judge.py`, is off by 9·10⁻⁴.) If not, the format, a sign or a unit is wrong and nothing is concluded.

**7. The runs** (`tools/run.sh`), coarse first: M/32, then M/48.
- *Matched:* orders 1 and 2, no window.
- *Its own recommended settings:* the window of its tutorial (Tukey, 0.1), order 2. Reported, not judged. Cutting off the ends, its tutorial's other choice, would take 95M from each side of a 250M record, so it is off.

**8. Criteria** (`tools/judge.py`, tested on made-up data by `test_judge.py`). The row's own, unchanged: energy 0.03506 ± 2 %, angular momentum 0.232 ± 0.0063, at both orders. Judged on M/48; M/32 is reported beside it.
- **Ours alone:** theirs meets all four.
- **Alike:** theirs misses, and each of the four numbers agrees with ours within the criterion's own width (0.0007 and 0.0063).
- **Both miss, but not alike:** otherwise. Then the two strains are compared mode by mode in a new plan.

*Not concluded:* whether the published values, the resolution or the radii are at fault.

**9. Stopping rules, time, prediction.** The gate. No criterion moves after the first run. *Time and memory:* minutes on one core for everything, below 1 GB; our half took under a second a run here. Machine: any with Python; kuibit must be installed (`pip install kuibit==1.6.1` in a fresh environment).
*Prediction:* alike (80 %), ours alone (5 %), both miss but not alike (15 %).

**Added 30 December 2026, 23:23, after a first start that gave no numbers.** The other tool refuses a cut-off whose period is longer than half the record. The made-up wave of the gate was given 0.02 (a period of 314M in a record of 250M); it now has 0.0674, that of the M/32 record. Nothing else is changed.

## Result, 30 December 2026, 23:23
The gate passed (strain 9·10⁻⁴, energy 2·10⁻³). **Both miss, but not alike** (M/48; `results/judge.txt`):

| | Published | Ours, order 1 and 2 | kuibit, order 1 and 2 |
|---|---|---|---|
| energy | 0.0351 ± 0.0007 | 0.0363, 0.0368 | 0.0367, 0.0451 |
| angular momentum | 0.232 ± 0.006 | 0.255, 0.237 | 0.261, 0.312 |

At order 1 the two agree within the criterion's own width. At order 2 kuibit lies further from the published values than ours, and with its own recommended window further still (0.081 and 0.630). So another tool, given the same spheres, does not find the published values. The row stays failed. By section 8 the two strains are compared mode by mode next, in a new plan.
