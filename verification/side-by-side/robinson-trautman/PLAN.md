# Robinson–Trautman waves at infinity, beside SpECTRE: plan and criteria, before any run

30 December 2026 (decisions D109 and D121). Nothing of SpECTRE's has been run for this yet. Row "Robinson–Trautman waves at infinity" of the Waves page; ours is [check 10](https://github.com/ncnielsen/roemer/blob/f0196c9c/verification/new-checks-0.16b/PLAN.md).

**1. Question.** Our errors are tiny, but for the weak wave (A = 0.01) they do not fall when the angular grid is made finer, as was asked: 1.8, 2.8 and 6.4·10⁻⁹ of the news at l = 8, 12 and 16. Does the other code's error fall there?
- *It falls:* the miss is ours alone. The next plan asks where the two part. No cause is named here.
- *It does not fall either, and is about as large:* both codes stop at the same level. The check stays failed; the Author is told that its criterion 10c is not met by the reference code of this method either.

**2. The other code.** SpECTRE, release v2026.11.17 (commit be70623a), MIT licence, `PreprocessCceWorldtube` and `CharacteristicExtract` as the project ships them ready-built: the same folder as in [waves-at-infinity](../waves-at-infinity/PLAN.md). Nothing has to be built.
*It has this solution built in too* (`AnalyticTestCharacteristicExtract`, `tests/InputFiles/Cce/AnalyticTestRobinsonTrautman.yaml`), but that program is not in the release and would have to be built, and its solution keeps fewer angular modes when its grid is coarser. We hand both codes the same wave instead. Its documentation prints the equation for the scalar without the factor 1/12, as the paper does; its program has the factor, so there is no disagreement about the solution.

**3. The common problem.** That of check 10: hole of mass 1, sphere at r = 15, 2.4M long, the same start values of the scalar, A = 0.01 and 0.1, l = 8, 12 and 16, 12 radial points, first hypersurface J = 0 (exact here). The wave is computed by `tools/rt.py`, written from the paper's equations ([who read what](../CLEAN_ROOM.md)); at the start its scalar has the coefficients of check 10. `tools/record.py` writes it as a record: Cartesian metric, lapse and shift with their radial and time derivatives, l ≤ 24, every 0.01M from −0.1M.

**4. Every difference that remains**

| | Ours (check 10) | Theirs | What it can do |
|---|---|---|---|
| data on the sphere | exact values at the points of the grid | modes l ≤ 24 of a record; its converter works on a grid three times finer | at A = 0.1 the record's highest two l hold 4·10⁻⁷, at 0.01 6·10⁻¹⁵ |
| time | exact at every stage | a polynomial through 10 samples | below 10⁻¹⁰ by the estimate `record.py` prints |
| step | 0.01, Runge–Kutta of order 4 | 0.0025, Adams–Bashforth of order 5, fixed | the half step in section 7 shows it |
| what is compared | news and strain at the slices' own time | the same at inertial time, which is what the program writes | each is compared with the exact wave *in its own frame*; theirs adds one interpolation in time |
| modes judged | 2 ≤ l ≤ l_max − 2 | the same | none |

**5. What has been seen.** Ours: all numbers of check 10. Theirs: none. `rt.py`: its spherical harmonics are orthonormal to 2·10⁻¹⁴, its derivatives of the metric agree with differences to 3·10⁻¹¹, half its time step changes 4·10⁻¹⁵, its news is the time derivative of its strain.
A trial fed the record, not the exact values, to our own release 0.15 (l = 8 and 12, A = 0.1, to 0.3M and 0.12M): the modes l = 2 and 3 agree with the exact wave to 10⁻⁶ at l = 12, but the highest modes are wrong by up to 10⁻³ of the wave, because our program cuts the *Cartesian* record at its own l. So ours is not run on the record: its numbers stay those of check 10. Theirs is cut only after its converter.

**6. The gate.** The first run (A = 0.1, l = 8): its modes l = 2 agree with the exact wave to 10⁻³ in news and strain (`tools/gate.py`). If not, a sign, a frame or a unit is wrong; the runs stop and the mistake is looked for in our tools.

**7. The runs** (`tools/run.sh`), coarse first, for A = 0.1 and then 0.01: l = 8, 12, 16, and l = 16 with half the step.
*Its own recommended settings* are not run as a second set: they are for binaries, with an error control of 10⁻⁸, larger than what is measured here.

**8. Criteria** (`tools/judge.py`, tested on made-up data by `test_judge.py`). Those of check 10, unchanged, applied to the other code:

| | Criterion |
|---|---|
| 10a | news at l = 16: 10⁻⁸ (A = 0.01), 10⁻⁶ (0.1) |
| 10b | strain at l = 16: 10⁻⁵ |
| 10c | the error of the news falls at least tenfold from l = 8 to 12 and from 12 to 16, unless it is below 10⁻⁹ |

Errors are the largest over modes and times, divided by the largest exact mode.
**Alike** (A = 0.01): neither code meets 10c, and at l = 12 and 16 the two errors are within a factor 5. **Ours alone:** theirs meets 10c. **Both miss, not alike:** the factor is larger than 5; then nothing is concluded but that.
If half the step changes the error at l = 16 by more than half of itself, there is no answer until the step is smaller.
*Not concluded:* that our program is right because both are alike; ours was written from the papers on this code's method.

**9. Stopping rules, time, prediction.** The gate. A setting the program refuses (`--check-options` before each run) stops all. Two hours a run at most. No criterion moves after the first run.
*Time and memory:* 8 runs of one core with 1040 or 2080 steps each. **About 0.5 core-hours in all, below 4 GB.** An estimate from the size of the grids; nothing is measured. The records take 90 MB each and under two minutes. Machine: any with the release's folder.
*Prediction:* alike (55 %), ours alone (25 %), both miss but not alike (20 %).

## Result, 30 December 2026, 23:33
The gate passed (news 2·10⁻¹⁰, strain 2·10⁻¹¹; 10⁻³ allowed). **Ours alone** (`results/judge.txt`): SpECTRE meets all three criteria for both waves.

| Error of the news | l = 8 | l = 12 | l = 16 |
|---|---|---|---|
| A = 0.01, theirs | 1.5·10⁻¹⁰ | 3.8·10⁻¹¹ | 6.1·10⁻¹⁰ |
| A = 0.01, ours | 1.8·10⁻⁹ | 2.8·10⁻⁹ | 6.4·10⁻⁹ |
| A = 0.1, theirs | 1.1·10⁻⁶ | 2.9·10⁻⁹ | 6.1·10⁻¹¹ |
| A = 0.1, ours | 3.6·10⁻⁶ | 1.4·10⁻⁷ | 1.6·10⁻⁹ |

For the weak wave SpECTRE's error does not fall steadily either: it meets the last criterion because all three errors lie below 10⁻⁹, where the criterion asks for no fall. Ours lie 10 to 70 times higher and grow with l. Half the time step changes theirs by 8 and 25 per cent. The next plan asks where the two part; no cause is named here.

## The number of steps: rules written 1 January 2027, 12:10, before these runs
[LISTS.md](../waves-at-infinity/LISTS.md) gives one difference that is untested and can act here: Roemer filters the angular coordinates and J again after every step, SpECTRE only ∂ᵤJ. A model says that the rounding of the transform then adds up with the number of steps. An error of truncation would fall with a smaller step; this one would rise.

**Runs:** the weak wave, l = 16, to t = 2.5, with steps 0.02, 0.01 and 0.005 (`new_checks_b robinson 0.01 16 STEP 2.5`), one setting changed, nothing else.
**Read:** the error of the news at t = 2.5, E(0.02), E(0.01), E(0.005).

| Word | If |
|---|---|
| **with the number of steps** | E(0.01)/E(0.02) and E(0.005)/E(0.01) both lie between 1.6 and 2.4 |
| **not with it** | both are below 1.2 |
| **not decided** | else |

**What follows from the first word:** the filters on the state are switched off in the example, one at a time, by somebody who has not read SpECTRE; if the error then no longer rises, a repair is planned by the same writer, and the check is run again by its old criteria. Whether the filter is needed elsewhere (it was brought in on 21 December because a strain ran away without it) is part of that plan.
**Known beforehand:** E(0.01) = 2.05·10⁻¹⁰ from the failed check. **Prediction:** the first word, 85 %; 1.0·10⁻¹⁰ and 4.1·10⁻¹⁰.
**A second run in the generalized harmonic formulation?** No: nothing is evolved inside the sphere.

**Judged, 1 January 2027, 12:14:** E(0.02) = 1.04·10⁻¹⁰, E(0.01) = 2.05·10⁻¹⁰, E(0.005) = 4.07·10⁻¹⁰; the ratios are 1.97 and 1.98. The word is **with the number of steps**: half the step, twice the error. The prediction was 1.0 and 4.1·10⁻¹⁰. So the error that fails the check is rounding added up step by step, and not an error of the method. That the filters on the state are what adds it is the model's answer and is still to be shown by switching them off. (`results/steps/`)
