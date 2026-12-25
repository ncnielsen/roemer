# Blind run: gravitational waves from density waves, at two amplitudes nobody here has computed

Written 24 December 2026, before any of the runs (D90). Paper: Ning, Zeng, Cai & Wang 2026, arXiv:2612.13329, "the Letter".

## In short, for the Author

**Question.** At large amplitudes full relativity makes these waves weaker than the simple theory says. Does Roemer find the same weakening as the paper?

**Why again.** The earlier comparison counts as "not judged yet": its criterion was changed after a miss, with the results known. These two amplitudes are new to us.

| Judged run | Must hold | Allowed range |
|---|---|---|
| amplitude 0.01 | peak, as a fraction of the simple theory: 0.54 within 7.5 % | 0.500 to 0.580 |
| | total strength, same fraction: 0.84 within 7 % | 0.781 to 0.899 |
| amplitude 0.004 | peak: 0.662 within 7.5 % | 0.613 to 0.712 |
| both | reach the end time with finite numbers | |

All must hold. Each run is made once and judged once.

**I expect a miss at 0.01**, most likely in the total strength, and a narrow pass at 0.004. All three together: about one chance in five. The reason is probably our grid: the paper used 512 points a side, we use 256.
**A miss is a miss all the same.** It is shown as failed and stays. It would not tell whether the grid or the code is at fault; a run with 512 points would, and that needs a rented card (121 GB).

**Two more runs are reported and never judged.** They cannot change the verdict. One repeats 0.01 on a coarser grid, to see how much the grid does. One takes 0.002, to see whether the gap grows steadily.

| Time on the RTX 4090, one after the other | |
|---|---|
| amplitude 0.01, judged | about 65 min |
| amplitude 0.004, judged | about 65 min |
| amplitude 0.01 with 192 points, reported | about 25 min |
| amplitude 0.002, reported | about 65 min |
| **Together** | **about 3 h 40 min**; the verdict is possible after 2 h 10 min |

Beside it the processor needs about 2 hours on 4 threads (estimate) for the simple theory at 192 points.

## What is measured

Settings of the paper's Supplemental Material, Eq. S17, as in `../scalar-induced-gw/runs/sigw_n256_a1e-3.toml` (seed 1): L = 2π, k⋆ = 20, H₀ = 100, σ = 0.05, Courant 0.25, C_H = 0.01, no dissipation, end at k⋆τ = 40π. Only a_zeta differs, and N in one run. Two settings are not the paper's: N = 256 instead of 512, and our own random field.

- **R_p**, Eq. 6: the largest Ω_GW over the shells k/k⋆ < 3, divided by the largest Ω_GW of second-order theory, each taken by itself.
- **R_E**, Eq. 8: the same for ∫Ω_GW d ln k from the first shell (0.05 k⋆) to 3 k⋆, trapezoid in ln k.
- Ω_GW is the metric estimator (Eq. 4), the last row of the series `gw_spectrum`.
- **Second-order theory** is `../scalar-induced-gw/reference/second_order_n256.csv`: seed 1, 256³, computed on 19 December. Peak 2.612, integral 0.879 (divided by A²).

**Is it right to divide by the reference of our own grid?** Yes. The Letter's second-order run matches "the initial curvature realization, numerical grid, final time, and spectral analysis", and "at each resolution" both runs use the same field. Fig. 4 is N = 512 divided by N = 512; ours is 256 divided by 256.
The division removes the grid's error only as far as both runs share it. At 10⁻⁶ the ratio should be 1 and is 0.984 and 1.033 with us, 1.014 and 1.014 in the paper.

**The paper's values** are read from the vector graphics of Fig. 4 (`reference/extract_fig_4.py`, `fig_4.csv`):

| A | R_p | R_E |
|---|---|---|
| 0.01 | 0.5431 (text: 0.54) | 0.8372 (text: 0.84) |
| 0.004 | 0.6624 | 0.9247 |
| 0.002 | 0.7908 | 0.9635 |
| 0.001 | 0.8911 | 0.9875 |

The printed 0.54, 0.40, 0.84 and 0.78 all agree with the points. At 0.01 the printed numbers are the target.

## Criteria (D90; agreed by the Author before this plan)

1. `sigw_n256_a1e-2`: R_p = 0.54 within 7.5 % (0.4995 to 0.5805).
2. `sigw_n256_a1e-2`: R_E = 0.84 within 7 % (0.7812 to 0.8988).
3. `sigw_n256_a4e-3`: R_p = 0.6624 within 7.5 % (0.6127 to 0.7121).
4. Both runs reach k⋆τ = 40π and every shell up to 3 k⋆ is finite. **A run that stops by itself, or a value that is not finite, is a miss.**

All must be met. `judge.py FOLDER` decides from these two runs alone, once. R_E at 0.004 is reported; it is not a criterion.
A run ended from outside (power, driver, the limit of 4 hours) has no verdict: the judge refuses it, and the Author decides what happens. Nothing is repeated without that.

**Where the tolerances come from, and what they are worth.** They are the paper's own change between N = 256 and 1024 at 10⁻³ (Fig. S2): 7.5 % for the peak (2.490, 2.316), 7 % for the integral (0.927, 0.867). A critical reader will object, rightly:
- They are changes of the spectrum, not of the ratio, and at an amplitude ten times smaller.
- At 0.015 the paper's own run at N = 256 "did not reach the final epoch". From 512 to 1024 its R_p still rises by about 3 points on 0.40, and R_E by about 4 on 0.78. So the paper's values at 0.01 carry a grid error of a few per cent themselves.
- So 7.5 and 7 % are strict for N = 256 at 0.01. They are kept: easier amplitudes chosen now, when a miss is expected, would be what D81 forbids.

## Blind or not

- **Not known:** every number of the four runs. The only runs here at 0.01 are small tests of the expansion on 10 to 12 points a side; no spectrum was taken.
- **Known:** the paper's values, the second-order reference, and our runs with seed 1 at N = 256 of 20 December:

| A | Our R_p | Gap to Fig. 4 | Our R_E | Gap |
|---|---|---|---|---|
| 10⁻⁶ | 0.984 | −2.9 % | 1.033 | +1.9 % |
| 10⁻³ | 0.857 | −3.8 % | 0.933 | −5.5 % |

(The runs before the change of the face values gave 1.096 and 0.946 for R_p, 1.132 and 1.003 for R_E. They are of an older code.)

## Predictions

| | Predicted | Limit | |
|---|---|---|---|
| R_p at 0.01 | 0.47 to 0.52, middle 0.50 | 0.4995 | even chance |
| R_E at 0.01 | 0.74 to 0.79, middle 0.765 | 0.7812 | **probably missed** |
| R_p at 0.004 | 0.61 to 0.64, middle 0.63 | 0.6127 | probably met |
| both reach the end | yes; less sure at 0.01 | | the paper's run at 0.015 did not |

Reasons:
- We lie below Fig. 4 already at 10⁻³, and in R_E the gap has grown by 7.4 points from 10⁻⁶. Only 1.5 points are left.
- The paper's own grids show the same direction. The integral at 10⁻³ divided by that at 10⁻⁶ is 0.935 at N = 256, 0.975 at 512, 0.977 at 1024 (Fig. S2); with us it is 0.903.
- At N = 256 a wave of 3 k⋆ has 4.3 points. The stronger the density waves, the more they steepen, and the more a coarse grid takes from them.
- The field hardly matters: the peak at 10⁻³ divided by that at 10⁻⁶ is 0.871 for seed 1 and 0.870 for seed 2.

## Two runs that are reported, never judged

They cannot change the verdict, whatever they show. `judge.py FOLDER --report` prints them and refuses to run before the verdict is written.

**(1) 0.01 at N = 192: how much does the grid do?** Divided by its own second-order reference at 192³.
*The same field?* Yes. Each mode is drawn from the seed and its wave numbers alone (`random_field.rs`), so common modes are equal. The modes that only 256³ has begin at 96, where the spectrum is e⁻⁴⁹² of its peak at 20. *Resolved?* k⋆ has 9.6 points a wave, the waves' peak 8.3, 3 k⋆ 3.2.

Let "change" be the ratio at 256 minus that at 192, and "gap" Fig. 4 minus that at 256. For an error that falls as the spacing to the power p, the step from 256 to 512 is 1.5 times the change for p = 1, 0.96 for p = 2, 0.43 for p = 4. For R_p and R_E each:

| gap / change | Meaning |
|---|---|
| 0.43 to 1.5 | **the grid can explain the gap.** Not a proof: two grids do not show the order |
| above 1.5, or change and gap of opposite sign, or a change below 0.005 with a larger gap | **the grid does not explain it.** Then we look for a fault or a difference of method |
| 0 to 0.43; or change and gap both below 0.005; or a run that did not reach the end | **cannot tell** |

*Predicted:* the ratios at 192 are 3 to 8 points lower than at 256, and the grid can explain the gap in R_E. The run may stop before its end.

**(2) 0.002 at N = 256: does the gap grow steadily with the amplitude?** The gap to Fig. 4 in per cent at 0.001, 0.002, 0.004, 0.01:

| Result | Meaning |
|---|---|
| each gap at least as large as the one before, to within 0.5 points, and 2 points or more in all | **grows steadily:** an effect of the strength of the waves, from the grid or from the method; (1) helps to separate them |
| 2 points or more in all, but not in order | **does not grow steadily:** one of the runs is odd, and is looked into |
| less than 2 points in all | **cannot tell;** the gap is then about the same everywhere |

*Predicted:* steadily; at 0.002 R_p = 0.75 and R_E = 0.89.

## What the result may be called

- **All met:** "passed: the weakening at amplitudes 0.01 and 0.004 agrees with Ning et al. 2026 within 7.5 and 7 %, at N = 256, by a blind run". It says nothing of N = 512 or of 0.015.
- **Anything missed:** "failed", with every number. Parts that were met are listed but are no pass. If (1) says so, one sentence may be added: "the grid can explain the gap". The word stays "failed".
- The earlier results stay beside it. The two misses and passes of December are not judged again.
- The next step after a miss would be N = 512, if the Author approves a rented card, with a plan of its own.

## The time step

`roemer check` gives no warning of the time step for any of the four files. With C_H = 0.01 the expansion is followed to 1.4·10⁻⁴ at a = 628 (`../cosmology-step/PLAN.md`). The paper's settings are kept. The check says 1338 steps and 15.68 GB on the card at N = 256; 1111 steps and 6.77 GB at N = 192.
That estimate does not see the error of the grid, and `../cosmology-step` found that a coarse grid lets the expansion lag. The judge records the attribute `background_error`, if there is one.

The times: 3680 to 4351 s for the four known runs at N = 256; at 192 points × steps are 0.35 of that. The second-order reference took about 6 hours at 256³, so about 2 at 192³; the number of threads then is not recorded.

## How it is run

- **Program:** a94cb007, `roemer_015rc`, for all four runs. The judge refuses any other, a resumed run, and a run file that differs from the committed one.
- **`blind_sigw.sh check`** first, at any time: it uses no card and says whether program, files and commit are in order.
- **`blind_sigw.sh`** when the card is free: 0.01, 0.004, then (1) and (2). Folder `~/runs/blind_sigw`, a line for each run in `status`, 4 hours at most each. It does not judge.
- **Then** `judge.py ~/runs/blind_sigw`, once, and after it `judge.py ~/runs/blind_sigw --report`.
- `test_judge.py` tests the judge on invented data and on the known runs, whose ratios it reproduces.

## Result of the two reported runs (25 December 2026, 14:48)

`judge.py ~/runs/blind_sigw --report`, once; output in [`report.txt`](report.txt). The verdict stays **failed**.

**(1) The grid can explain the gap at 0.01.** Not a proof: two grids do not show the order.

| | N = 192 | N = 256 | Fig. 4 | gap / change |
|---|---|---|---|---|
| R_p | 0.262 | 0.411 | 0.543 | 0.88 |
| R_E | 0.415 | 0.669 | 0.837 | 0.66 |

Predicted were ratios 3 to 8 points lower at 192; they are 15 and 25 points lower. **That prediction was wrong:** the grid does far more than we thought. A grid of 256 points is too coarse for this amplitude.

**(2) The gap grows steadily with the amplitude**, as predicted, in R_p and in R_E. At 0.002, R_p was predicted at 0.75 and R_E at 0.89.

Seen on the way: the second-order reference hardly depends on the grid (192 against 256: 0.3 % at k⋆, 1.0 % at the peak), so the one at 256 can serve a finer run to about 1 %.
