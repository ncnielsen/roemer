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
| `noise` | growth from T = 500 to 1000 at most 3 times | 1.93; **3.68** | 10.9 and 11.9 | **mixed** |
| `noise_short` | growth from T = 1 to 10 at most 1.5 times | 0.91; 1.11 | 1.6 at ρ = 1 | **only Roemer** |
| `diagonal` | error at T = 100, ρ = 2, beside ours | 2.12·10⁻³, 0.30 of ours | 7.03·10⁻³ | **mixed** |
| `shifted` | error of g_xx below 1 to T = 1000 | passes 1 at T = 360; stays below | 463; stays below | none (section 10) |

- **Three waves fail in both programs.** They stay failed on the website; the Toolkit's numbers are told beside them.
- **The noise is where ours stands alone:** over the short time only Roemer misses, and over the long time it grows three to six times as much. The noise is not put on the same fields in both programs (section 4), so the first step is a common start. That gets its own plan.
- **The diagonal wave:** the Toolkit's error is smaller, 0.56 and 0.30 of ours at ρ = 1 and 2. It misses 1 % too, but ρ = 3 was not run.

## 12. The noise from a common start: rules written 1 January 2027, before these runs
Section 11 leaves the noise as the case where Roemer stands alone. Two differences are known from section 4: the Toolkit's noise lies in g_ij, K_ij and α only, so its evolved fields begin with det γ̃ = 1 and tr Ã = 0, while ours lies in every evolved field and breaks both; and the Toolkit takes the trace out of Ã at every step, which Roemer does only with `impose_algebraic_constraints`. Which of the two makes the difference?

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

| Median of three samples | Allowed | Roemer, ρ = 1 and 2 | Einstein Toolkit |
|---|---|---|---|
| E(1000)/E(500) | 3 | 1.99 and 1.99 | 1.93 and 3.68 |
| E(10)/E(1) | 1.5 | 1.11 and 1.20 | 0.91 and 1.11 |

The option changes none of the ratios by more than 0.02 here. So the strong growth of the failed check needs noise that breaks det γ̃ = 1 and tr Ã = 0 from the start; "only Roemer" of section 11 is taken back for `noise_short`. The check, which asks for noise in every evolved field, stays failed without the option.
**Not explained:** the error itself is larger in Roemer. At T = 1000 it is 2.1 to 3.6·10⁻⁸ and 4.3 to 5.9·10⁻⁹, in the Toolkit 1.8·10⁻¹⁰ and 3.2·10⁻¹⁰. It grows in step with time, as the theory allows. No rule was written for the size. One difference is known: the Toolkit's grid has five points across the line in both directions, so 25 times as many random numbers.
