# Six test waves beside the Einstein Toolkit: plan and criteria

30 December 2026, committed before the runs. Six of Roemer's standard tests of the equations fail against a paper or an exact solution. Here another public code runs the same tests with the same points and the same time step. No cause is named.

## 1. Question
Does the other code meet the criterion that Roemer misses?

| Case | Failed check it serves | What Roemer misses |
|---|---|---|
| `noise`, `noise_short` | Robust stability | without damping the noise grows 10.9 and 11.9 times from T = 500 to 1000 (3 allowed), and 1.6 times from T = 1 to 10 at ρ = 1 (1.5 allowed) |
| `strong` | Gauge wave, A = 0.1 | CCZ4 at ρ = 1: the error of g_xx passes 1 at T = 677, before 1000 |
| `shifted` | Shifted gauge wave, A = 0.1 | the same at T = 463 |
| `weak_punct` | Gauge wave, A = 0.01, puncture gauge | the lapse wave is still 1.34 and 1.17 times its first size at T = 1000 (0.1 allowed) |
| `shift_punct` | Shifted gauge wave, A = 0.1, puncture gauge | the lapse falls to zero everywhere, at T = 126 and 131 |
| `diagonal` | A gauge wave along the diagonal | the error at T = 100 is 2.8 % of the wave at ρ = 3 (1 % allowed); 141 and 14 % at ρ = 1 and 2 |

The wave of A = 0.1 without a shift in the puncture gauge was run already (`../gauge-wave/PLAN_collapse.md`): it collapses in both codes.
**Not here:** the expanding Gowdy universe (the paper prescribes a lapse, α = √g_xx, that the Toolkit has no setting for) and the wave in the generalized harmonic formulation (the Toolkit has no such code).

## 2. The other code
Einstein Toolkit ET_2026_05, used as released: `ML_CCZ4` and `ML_BSSN` (McLachlan), start data from `Exact`, random numbers from `Noise`. Only its settings change.

## 3. The common problem
50ρ points to a wavelength, periodic, fourth-order differences, RK4, the time step, dissipation and damping of our runs (`tools/inputs.py`), ρ = 1 first, then 2.

## 4. Differences that remain
- Five points across the line; ours has one. For the noise this gives waves across the line too.
- Our failed runs of `weak_punct`, `shift_punct` and `diagonal` are Z4c. The Toolkit has none: BSSN for the first two, CCZ4 for the third.
- The noise is in the metric, the extrinsic curvature and the lapse, not in every evolved field, and its random numbers differ. Its first size is the same.
  **Correction, 1 January 2027:** this was not so. The noise lay in the lapse only. The module refused the names `ADMBase::g..` and `ADMBase::k..`, warned, and went on; all four logs say "to alp" and nothing else (LISTS.md, section 0). Its size was probably half of ours.
- W in place of χ; the Toolkit takes the trace out of Ã. Θ's damping may differ in form.

## 5. Seen already
Each case for one crossing time at ρ = 1, to see that the settings are accepted; only the largest g_xx at T = 1 was looked at. The diagonal wave was started three times: its length and its frequency are set as the Toolkit's guide says, and after one crossing time its error is 0.006 % of the wave.

## 6. Gate
`strong` and `shifted` at ρ = 2, T = 10: the error of g_xx within a factor 3 of ours (1.53·10⁻⁵ and 2.65·10⁻⁵). Outside it the settings are looked at first, and nothing is judged.

## 7. Runs
Seven cases at ρ = 1 and 2, processor, two threads each. `tools/run.sh`. Each saves its state every hour, and `run.sh` started again goes on from there.

## 8. Criteria and what each answer means
The failed rows' own criteria, unchanged, at ρ = 1 and 2 (`tools/judge.py`):

| Answer | If |
|---|---|
| **alike** | the other code misses the same criterion at the same ρ |
| **only Roemer** | the other code meets it at every ρ at which Roemer misses it. Then the fault is looked for in Roemer |
| **mixed** | anything else |

For `diagonal`, whose criterion is set at ρ = 3: *alike* if its error at ρ = 2 is at least half of ours (7.03·10⁻³ / 2), *only Roemer* if at most a tenth, else mixed.
No verdict on the website turns from failed to passed by this. *Alike* is told beside the failed check.
**Not concluded:** that the exact solution does the same, or that either code is right.

## 9. Stopping rules
A run ends at its last time, or at 30 hours. No case is run again with other settings unless the gate fails.

## 10. The gate, 31 December 2026, 20:15: missed for `shifted`, by a little
At ρ = 2 and T = 10 the error of g_xx is 1.60·10⁻⁵ for `strong` (ours 1.53·10⁻⁵: inside) and 8.52·10⁻⁵ for `shifted` (ours 2.65·10⁻⁵: 3.2 times, where 3 is allowed). By section 6 the settings are looked at first, and nothing is judged. The runs `weak_punct` and `diagonal` at ρ = 2 go on to their end.

**The settings, looked at on 31 December, 20:45.** Start data exact for metric, lapse, shift and their rates; harmonic slicing and harmonic shift, both carried along the shift; dissipation 1, κ₁ = 1, as in our run. At T = 10 the error falls from 1.292·10⁻³ (ρ = 1) to 8.52·10⁻⁵ (ρ = 2): order 3.9. A wrong gauge or wrong start data would leave an error that does not shrink like this. So no setting is found wrong and none is changed; the error here is simply 3.2 times ours at this spacing.
**How the case is read:** its numbers are told with this remark, and it gets no word by section 8, because its gate was missed. The other cases are judged when all runs have ended.

## 11. All runs have ended, 1 January 2027, 00:59: judged by section 8
Output of `tools/judge.py`: `results/judged.txt`.

| Case | Criterion | Einstein Toolkit, ρ = 1 and 2 | Roemer, ρ = 1 and 2 | Word |
|---|---|---|---|---|
| `strong` | error of g_xx below 1 to T = 1000 | passes 1 at T = **767**; stays below | 677; stays below | **alike** |
| `weak_punct` | lapse wave at most 0.1 of its first size at T = 1000 | **1.31** and **1.30** | 1.34 and 1.17 | **alike** |
| `shift_punct` | the lapse does not fall to zero | falls, T = **116.75** and **135.25** | 126 and 131 | **alike** |
| `noise` | growth from T = 500 to 1000 at most 3 times | 1.93; **3.68** | 10.9 and 11.9 | **mixed** – withdrawn, see below |
| `noise_short` | growth from T = 1 to 10 at most 1.5 times | 0.91; 1.11 | 1.6 at ρ = 1 | **only Roemer** – withdrawn, see below |
| `diagonal` | error at T = 100, ρ = 2, beside ours | 2.12·10⁻³, 0.30 of ours | 7.03·10⁻³ | **mixed** |
| `shifted` | error of g_xx below 1 to T = 1000 | passes 1 at T = 360; stays below | 463; stays below | none (section 10) |

- **Three waves fail in both programs.** They stay failed on the website; the Toolkit's numbers are told beside them.
**Correction, 1 January 2027:** the words for `noise` and `noise_short` are withdrawn. The Toolkit's noise lay in the lapse only, so the two programs were given different problems. Its numbers in these two rows say nothing about Roemer's check. They are judged anew in section 14. The next point falls with them.
- **The noise is where ours stands alone:** over the short time only Roemer misses, and over the long time it grows three to six times as much. The noise is not put on the same fields in both programs (section 4), so the first step is a common start. That gets its own plan.
- **The diagonal wave:** the Toolkit's error is smaller, 0.56 and 0.30 of ours at ρ = 1 and 2. It misses 1 % too, but ρ = 3 was not run.
  **Added, 1 January 2027:** the two programs ran different formulations here, CCZ4 and Z4c (section 4). Section 14 runs Roemer in CCZ4.

## 12. The noise from a common start: rules written 1 January 2027, before these runs
Section 11 leaves the noise as the case where Roemer stands alone. Two differences are known from section 4: the Toolkit's noise lies in g_ij, K_ij and α only, so its evolved fields begin with det γ̃ = 1 and tr Ã = 0, while ours lies in every evolved field and breaks both; and the Toolkit takes the trace out of Ã at every step, which Roemer does only with `impose_algebraic_constraints`. Which of the two makes the difference?

**Correction, 1 January 2027:** the first of the two differences is described wrongly. The Toolkit's noise lay in α only. `NOISE_ADM` puts it where the Toolkit was *meant* to have it, not where it had it.

**Runs:** Roemer, CCZ4 without damping and dissipation, noise placed as the Toolkit places it (`NOISE_ADM`), three samples, ρ = 1 and 2, the option off and on, both lengths: 24 runs of some minutes on a processor (`tools/noise_ours.sh`). E is the Toolkit's measure, the largest error of the six components of g_ij.
**Seen before:** nothing of these runs. Known: with noise in every field the option makes the check pass (`../../algebraic-constraints/README.md`).

**Read** by the median of the three samples' growth (`tools/noise_judge.py`), for each length, with the check's own limits, 3 and 1.5:

| Word | If | What follows |
|---|---|---|
| **the start** | with the option off it is within the limit at both ρ | from the Toolkit's start Roemer does as well; the two programs were given different problems, and section 11's "only Roemer" is taken back for this case. The check itself stays failed |
| **the step** | off it is outside at one ρ or both, on it is within at both | the missing correction makes the difference, and whether the option becomes the usual setting is a question for the Author |
| **not decided** | else | |

**A second run in the generalized harmonic formulation?** No: it has neither of the two conditions.
**Prediction:** the start, 75 %.

## 13. The noise from a common start: judged, 1 January 2027, 03:11
All 24 runs ended (`results/noise_start.txt`). **The start**, for both lengths: with the noise placed as the Toolkit places it, and the option off, Roemer's growth is within the limits at both spacings.

**Correction, 1 January 2027:** what this section says of Roemer alone stands: with noise in g_ij, K_ij and α, and the option off, its growth is within the limits at both spacings. Every comparison with the Toolkit falls: the words "as the Toolkit places it", the last column of the table, and "Not explained" below. The Toolkit had no noise in K_ij, and it is the mean of K_ij that makes the metric grow in step with time (LISTS.md, section 4). That "only Roemer" is taken back stays right, for another reason than the one given here.

| Median of three samples | Allowed | Roemer, ρ = 1 and 2 | Einstein Toolkit |
|---|---|---|---|
| E(1000)/E(500) | 3 | 1.99 and 1.99 | 1.93 and 3.68 |
| E(10)/E(1) | 1.5 | 1.11 and 1.20 | 0.91 and 1.11 |

The option changes none of the ratios by more than 0.02 here. So the strong growth of the failed check needs noise that breaks det γ̃ = 1 and tr Ã = 0 from the start; "only Roemer" of section 11 is taken back for `noise_short`. The check, which asks for noise in every evolved field, stays failed without the option.
**Not explained:** the error itself is larger in Roemer. At T = 1000 it is 2.1 to 3.6·10⁻⁸ and 4.3 to 5.9·10⁻⁹, in the Toolkit 1.8·10⁻¹⁰ and 3.2·10⁻¹⁰. It grows in step with time, as the theory allows. No rule was written for the size. One difference is known: the Toolkit's grid has five points across the line in both directions, so 25 times as many random numbers.

## 14. Second round: rules written 1 January 2027, before these runs
[LISTS.md](LISTS.md) leaves two questions. Everything is run by `tools/second_round.sh` and judged by `tools/second_judge.py`.

**Seen before:** nothing of these runs. Known: all numbers above; Roemer's CCZ4 wave along x; a calculation to first order of the noise (LISTS.md, section 4, and 60 samples more for the limits below). To see that the programs run, and how fast, Roemer's 5 × 5 points were tried for at most 0.2 crossing times and the diagonal wave in CCZ4 for at most 0.1. The Toolkit's new inputs have not been tried with the Toolkit, only with a stand-in that writes files of the same form.

### 14.1 The diagonal wave in CCZ4
**Question:** is the Toolkit's smaller error that of its formulation?
**Runs:** Roemer, CCZ4, A = 0.1, ρ = 1 and 2, to T = 100, all else as in check 3. The wave lies in the plane of x and z (`diagonal-xz`) instead of x and y, because the solver is faster along z; after 0.05 crossing times at ρ = 1 all printed numbers were the same. The root mean square of the error of g_xx is divided by the Toolkit's, 3.94·10⁻² and 2.12·10⁻³. With Z4c that ratio is 1.78 and 3.33.

| Word | If | What follows |
|---|---|---|
| **the formulation** | the ratio is between 0.8 and 1.25 at both ρ. Along x the two CCZ4 programs are within about 10 % | the two programs agree, and (a) is closed. The failed check is one of Z4c and stays failed. CCZ4's number is told beside it. Whether the guide should say something about waves at an angle goes to the Author |
| **the programs** | the ratio is at least 1.5 at both ρ | the same equations give different errors: one step from the same state (D177, step 3), and a run with the algebraic constraints imposed |
| **not decided** | else | the numbers are told. The next step is the same as for "the programs" |

A run that stops early counts as an infinite error.
**Prediction:** the formulation, 75 %.

**Result, 1 January 2027: the formulation.**

| ρ | Roemer, CCZ4 | Toolkit, CCZ4 | Ratio | Roemer, Z4c | Ratio |
|---|---|---|---|---|---|
| 1 | 4.506·10⁻² | 3.942·10⁻² | 1.14 | 7.027·10⁻² | 1.78 |
| 2 | 2.463·10⁻³ | 2.115·10⁻³ | 1.16 | 7.033·10⁻³ | 3.33 |

With the same equations the two programs agree within the 25 % asked. (a) is closed, and **mixed** in section 11 is explained by the choice of equations. What is left, 14 and 16 %, is a little more than the 10 % along x and is not explained. With CCZ4 Roemer's own error is 1.6 and 2.9 times smaller than with Z4c. Check 3 was made with Z4c and stays failed; section 15 runs it with CCZ4.

### 14.2 The noise, the same problem in both programs
**Question:** does Roemer do as the Toolkit does when both have noise in g_ij, K_ij and α on 50ρ × 5 × 5 points?
**Runs:** the Toolkit, `noise_short` and `noise`, ρ = 1 and 2, one sample each. Roemer, the same with `ACROSS=5`, three samples each. CCZ4, no damping, no dissipation, the option for the algebraic constraints off. The long axis of Roemer's grid is z, which only renames the axes.

**The Toolkit's start** is made by settings, in three inputs. The first adds the noise and takes no step; the Toolkit then fills its periodic edge and writes the 13 fields. The second reads them, computes Γ̂ and takes no step. The third is the run, with the same reading. So Γ̂ is computed from fields whose edge is filled already. `tools/check_start.py` refuses the start, and the run is not made, unless
- the log says for each of the 13 fields that noise was added, and has no warning of the noise module;
- the largest noise of every field is between 0.35 and 1.01 of the number in the input, and the 13 differ by less than a factor 1.3;
- after the reading the fields are the same, and the evolved Γ̂ differs from that of the metric by at most 10⁻¹². With an edge that is not filled it would be some 10⁻⁹.

A refused start gives no verdict. Its cause is looked for, and nothing else is changed.

**Growth,** by the check's own limits: E(10)/E(1) at most 1.5, E(1000)/E(500) at most 3. For Roemer the median of the three samples counts.

| Word, for each length | If | What follows |
|---|---|---|
| **alike, both within the limit** | at both ρ in both programs | Roemer does on this start what the Toolkit does. The check, with noise in every field, stays failed without the option, and the Toolkit says nothing about it |
| **alike, both outside the limit** | each program is outside at one ρ or both | the limit is not kept by either on this grid; told beside the check |
| **only Roemer outside** | the Toolkit is within at both ρ | the fault is looked for in Roemer, first by one step from the same state |
| **only the Toolkit outside** | Roemer is within at both ρ | told; no work on Roemer |

**Size,** so that different samples and amplitudes can be compared. Every sample of both programs has to fit:
- *short:* E(10) is between 5 and 10 times E(0). In the calculation, 60 samples lie between 5.8 and 8.4;
- *long:* E(1000) is 2000 times the largest mean of K_ij at the start, within 15 %, with 1.8·10⁻¹⁰ (ρ = 1) and 3.2·10⁻¹⁰ (ρ = 2) more allowed for rounding. Those are the Toolkit's errors with noise in the lapse alone. In the calculation the ratio is 1.01 to 1.06.

| Word | If | What follows |
|---|---|---|
| **explained in both** | every sample fits | "Not explained" of section 13 is closed: the size of the error is that of the mean of K_ij, and the number of points across sets that mean |
| **not explained in …** | a sample of that program does not fit | the first-order equations do not describe that program's run; one step from the same state |

**Not concluded:** that either program is right about the noise of the published test, which lies in every evolved field.
**Prediction:** alike and within the limit for both lengths, 85 %; explained in both, 80 %. The Toolkit's long run at ρ = 2 is the likeliest exception, since rounding is largest there.

**After the first start, 1 January 2027; no criterion is changed.** All 13 fields have noise, the largest half the number in the input, as section 4 supposed. So the module spreads it over ± half that number. The size tests divide by E(0) or by the mean of K_ij, so they hold as they stand. But the Toolkit's error grows from half as much as Roemer's. At ρ = 2 some 5·10⁻¹⁰ are expected at T = 1000, and 3.2·10⁻¹⁰ are allowed for rounding, so that test says little there.
The second input stopped in all four cases while it read g_xx. `ML_CCZ4` keeps three time levels of the metric, the curvature and the lapse. Carpet's clock holds `prolongation_order_time` + 1 = 2. The reader of files exchanges the edges of every level and asks the clock for the third. Nothing was evolved and nothing judged. Now `ML_CCZ4::timelevels = 2`. Only the newest two levels are used in a run with one grid and RK4, so the equations and the step are the same. This is concluded from the source and not yet tried.

### 14.3 Order, cost, stopping
Cheapest first: the diagonal wave, then the noise in the order of its length. From short timings on the laptop, in core hours: the diagonal wave 0.7 (ρ = 1) and 4 (ρ = 2); each sample of Roemer's noise 0.06 and 0.2 (short), 1.1 and 4 (long). The Toolkit at two threads took 4 and 13 minutes (short), 1.7 and 7 hours (long) in the first round. With 32 threads all noise runs go side by side, so the round lasts about as long as the Toolkit's longest run: 8 hours. A run that is stopped goes on from its saved state, except the diagonal wave, which begins again.
A run ends at its last time, the Toolkit's at 30 hours at the latest. No run is made again with other settings, unless its start was refused.
**A second run in the generalized harmonic formulation?** No, as in LISTS.md: the Toolkit has no such code.

## 15. Check 3 with CCZ4: rules written 1 January 2027, before these runs
**Question:** does a strong gauge wave along the diagonal meet the old check if Roemer uses CCZ4? It is the row `benchmarks-16` of the website, **failed** with Z4c, the default.

**Criteria:** those of check 3 in `../../new-checks-0.16b/PLAN.md`, unchanged, judged by its `judge.py`, unchanged. For A = 0.01 **and** 0.1, with 50ρ points a side, at T = 100:
- 3a: all six runs, ρ = 1, 2 and 3, reach T = 100;
- 3b: the order from ρ = 2 to 3 of the errors of g_xx, g_xy and g_yy is 3.5 to 4.5;
- 3c: these errors at ρ = 3 are at most 1 % of the wave, which is A/2. This tolerance is our own and has no source.

**Runs:** `tools/diagonal_ccz4.sh`. As then, with two differences: CCZ4 in place of Z4c, and the wave in the plane of x and z (section 14.1). The same waves along x are run beside them and only reported.

**Not blind.** Known are the strong wave at ρ = 1 and 2 (section 14.1): 90 and 4.9 % of the wave. Not known: the strong wave at ρ = 3, and the weak one with CCZ4 at any ρ. From 5.01 % in g_xy at ρ = 2, an order of at least 3.98 is needed to meet 1 %. From ρ = 1 to 2 it was 4.19; with Z4c it was 3.97 from 2 to 3. So it will be close.

| Verdict | What the row says |
|---|---|
| all criteria met | **passed with CCZ4**, in the same row as the failure with the default equations and its 2.8 %. It says that the criteria are the old ones, that the 1 % is our own, and that the numbers at ρ = 1 and 2 were known |
| any criterion missed | the row stays **failed**; the numbers with CCZ4 are told beside it, however close they are |

**Prediction:** passed, 60 %. The weak wave passes; 3c for g_xy at A = 0.1 decides.
**Stopping:** each run once; no finer grid and no other setting is tried to meet the 1 %. A run that is not finite is a miss of 3a.
**Cost:** the two runs at ρ = 3 are most of it. Each costs 3.4 to 5 times the run at ρ = 2, which took 23 minutes in the second round. `new_checks_b` saves no state, so give it enough threads that a run stays below an hour.

**Film (D40): none.** The checks compare the size of an error between programs and orders, over 1000 crossings; the wave itself looks the same throughout. A graph of the error against time says more.

### 15.1 Judged, 1 January 2027, 20:02: passed with CCZ4
All six runs reached T = 100 and every criterion is met (`results/check3_ccz4/verdict.txt`). Strong wave: order 4.03, error at ρ = 3 at most 0.977 % of the wave, where 1 % is asked; **narrow**, and as close as section 15 expected. Weak wave: order 4.01, at most 0.0197 %. Along x the strong wave has 1.02 %. With Z4c, the default, the same check has 2.8 % and fails.

### 14.3 The noise judged, 2 January 2027, 01:33: alike, both within the limit
All runs of section 14.2 ended (`results/second_round_verdicts.txt`). Both programs start with noise in g_ij, K_ij and α, so that det γ̃ = 1 and tr Ã = 0 hold at first; the option is off.

| Growth | Toolkit, ρ = 1, 2 | Roemer, three samples, ρ = 1 | ρ = 2 | Allowed |
|---|---|---|---|---|
| T = 1 to 10 | 0.94, 0.97 | 0.98, 0.89, 1.05 | 0.98, 1.08, 1.08 | 1.5 |
| T = 500 to 1000 | 1.97, 2.04 | 1.96, 1.97, 1.97 | 1.98, 1.95, 1.89 | 3 |

The sizes agree with the calculation to first order in both programs. Both grow in step with time, as the theory says without damping.
**By the table of 14.2:** Roemer does on this start what the Toolkit does. The published test puts noise into every evolved field; there Roemer needs the option, and the Toolkit says nothing about it. This closes the repetition that section 11's mistake made necessary.
