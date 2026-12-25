# Stage S3, first part: one black hole at rest with Einstein's equations on the shell

Plan, marks, stopping rules, predictions: `docs/plan_shells_s3_rest.md` (committed before any code). Code `src/gh_shell.rs`, runner `examples/shells_gh.rs`,
1D model `tools/shell_s3_1d.py`, runs in `runs/`.

## Fixed after the plan, before the long runs

- *Metric error* sums the squares of the ten stored components g_ab (g_xy once, not twice). The noise of E4's kick is random on the whole sphere; with a box it is mirror-symmetric, as the box is.
- E4 runs the kicked and the unkicked hole side by side in one program; the unkicked one is E3's run. The difference is taken over the whole shell, inside the horizon too.
- E1's mark is applied to the root mean square between the coarsest and the finest grid. The largest value is shown beside it.

## E0, one dimension: passed

Growth per step, dissipation 0.3, largest of 64, 128 and 256 points (mark: at most 1.0001):

| shift / light speed | W0, no cure | W1, shift term | W2, change of variable |
|---|---|---|---|
| 1.05 | 1.061 | 0.99986 | 0.99977 |
| 1.2 | 1.274 | 0.99903 | 0.99853 |
| 1.5 | 1.627 | 0.99725 | 0.99602 |
| 1.75 | 1.926 | 0.99604 | 0.99434 |
| 2.0 | 2.261 | 0.99508 | 0.99300 |

Without dissipation W1 and W2 still do not grow (at most 1.000000 to six digits).

## E1, right-hand side of the exact data beyond 1.8M: passed

Order between M/12 and M/20, root mean square of ∂_tQ (the largest value of all fields in brackets; it is not the mark):

| | shell, spin 0 | shell, spin 0.7 | box, spin 0 | box, spin 0.7 |
|---|---|---|---|---|
| W1 | 3.93 (3.65) | 3.87 (3.68) | 4.00 (3.15) | 4.04 (3.86) |
| W2 | 3.96 (3.68) | 3.88 (3.63) | 4.00 (2.94) | 4.02 (2.92) |

The largest value on the box falls unevenly, down to order 0.1 between M/16 and M/20: it probably sits at the cut, whose steps differ from grid to grid. That was not checked.

## E2, shell alone, spin 0: M/12 stable; finer grids running

W1 on M/12: from 40M to 100M both errors agree to six digits or better (metric 2.915×10⁻⁵, constraint 2.397×10⁻⁴); ratios 1.000. No signal enters at the inner edge (least inward speed 0.212 of the speed of light).

### W0, the illustration without a cure: also steady on M/12, against E0

W0 on M/12 settles too, with errors 2.2 and 1.4 times W1's (6.334×10⁻⁵, 3.320×10⁻⁴). E0's first table had it growing by up to 2.3 per step. That table uses constant speeds on 64 or more points. On the shell the shift beats light only between
1.3M and 2M, 8 spacings at M/12. The same model along the shell's radius, with the true speeds (added after the run; `growth_profile` in `tools/shell_s3_1d.py`), gives per step:

| | M/12 | M/16 | M/20 | M/24 | M/32 | M/48 |
|---|---|---|---|---|---|---|
| W0, dissipation 0.3 | 0.99999 | 1.011 | 1.020 | 1.026 | 1.034 | 1.044 |
| W1, dissipation 0.3 | 1.00000 | 1.00000 | 1.00000 | 1.00000 | 1.00000 | 1.00000 |
| W2, dissipation 0.3 | 0.99864 | 0.99898 | 0.99919 | 0.99932 | 0.99949 | 0.99966 |

So M/12 alone does not show that the cure is needed or that it works; M/16 and finer do. **Prediction, before any such run:** W0 blows up on M/16, at a rate of about 0.7 per M or somewhat less, within 15 to 40M. It is not in the plan, which has one run
of W0, and would decide nothing.

### Verdict on E2 (24 Dec 2026, 00:42): passed with W1, all marks met. Odd grid: M/16, in the constraint

Shell alone, spin 0, 100M, on M/12, 16, 20, 24. Judged by `tools/shell_s3_judge.py`.

| | mark | metric error | constraint |
|---|---|---|---|
| ratio 80–100M to 30–50M, every grid | at most 2 | 1.000 | 1.000 |
| errors on M/12, 16, 20, 24 | | 2.91×10⁻⁵, 6.38×10⁻⁶, 1.98×10⁻⁶, 1.21×10⁻⁶ | 2.40×10⁻⁴, 2.87×10⁻⁵, 1.53×10⁻⁵, 7.38×10⁻⁶ |
| order, least squares | at least 3 | 4.71 | 4.90 |
| order, coarsest to finest | at least 3 | 4.59 | 5.02 |
| order of neighbouring grids (reported only) | – | 5.28, 5.24, **2.72** | 7.38, **2.80**, 4.01 |
| factor from the fitted line | named beyond 1.25 or below 0.8 | 1.10, 0.93, 0.83, 1.19 | 1.30, **0.64**, 1.02, 1.19 |

- **M/16 is the odd grid in the constraint**, by being too accurate; M/12 also lies beyond the limit (1.30). Without M/16 the order is 5.10. In the metric error no grid is beyond the limits; M/20 lies furthest off.
- The error does not fall evenly, as in S2, and orders above 4 are not to be trusted as the scheme's own: its differences are of fourth order. Metric, M/20 to M/24: 2.72. On finer grids the order may be lower than the fit says.
- On every grid the errors no longer change after 40M (six digits). No signal enters at the inner edge.

**W0 without a cure, M/16 (outside the plan): blew up, as predicted.** Not finite at 17M (predicted 15 to 40M). From 10M to 16M its error grows at 0.76 per M; the 1D model with the true speeds gives 0.70. So the shift term is needed from M/16 on, and it works to M/24.

**Predictions.** W1 stable in E2 (50 %): right. That M/12 alone does not tell the cure from no cure was not foreseen.

## Verdict on E3 and E4 (24 Dec 2026, 02:56): E3 MISSES ITS ORDER MARK. Metric error, coarsest to finest: order 2.67, asked 3. Odd grids: M/20 in the metric error, M/16 in the constraint

Shell alone, spin 0.7, W1, 100M. **Rule H4: stable, but an order between 2.5 and 3: no further rounds, the Author decides.** E5, E6 and E7 are not started.

| | mark | metric error | constraint |
|---|---|---|---|
| ratio 80–100M to 30–50M, M/12, 16, 20, 24 | at most 2 | 0.994, 1.002, 0.990, 1.002 | 1.000, 1.001, 1.000, 1.001 |
| errors | | 1.00×10⁻⁴, 9.25×10⁻⁵, 9.98×10⁻⁶, 1.58×10⁻⁵ | 2.51×10⁻⁴, 1.24×10⁻⁴, 2.90×10⁻⁵, 1.98×10⁻⁵ |
| order, least squares | at least 3 | 3.37 | 3.93 |
| order, coarsest to finest | at least 3 | **2.67, missed** | 3.67 |
| order of neighbouring grids (reported) | – | 0.29, 9.98, −2.53 | 2.47, 6.50, 2.09 |
| factor from the fitted line | named beyond 1.25 or below 0.8 | 0.82, **1.99**, **0.46**, **1.34** | 0.90, **1.36**, **0.77**, 1.07 |
| order without the odd grid | – | 2.78 (without M/20) | 3.79 (without M/16) |

- **Stable on every grid**: no growth, and no signal enters at the inner edge (least inward speed 0.0872).
- **The metric error is larger on M/24 than on M/20.** With such an uneven fall no order can be trusted, neither the 3.37 nor the 2.67.
- **E4 passed:** the kick of 10⁻⁶ dies away. Its largest trace falls from 3.8×10⁻⁸ (30–50M) to 1.2×10⁻⁸ (80–100M) on M/12, and from 3.2×10⁻⁸ to 0.9×10⁻⁸ on M/16.

### Why the metric error falls unevenly (24 Dec 2026, 02:57 to 03:18, laptop, 2 threads): narrowed down, not explained

The decision paper is [`docs/decision_s3_e3.md`](../../docs/decision_s3_e3.md). Tools: `tools/shell_s3_slow.py` (from the runs' files), `examples/shells_gh_dump.rs` with `tools/shell_s3_mode.py` and `tools/shell_s3_compare.py` (new short runs, M/12 to 30M and M/16 to 20M; M/20 was stopped for time, so shapes are known on two grids only).

| Metric error, order | 1M | 3M | 5M | 7M | 10M | 20M | 40M | 100M |
|---|---|---|---|---|---|---|---|---|
| least squares | 4.23 | 4.30 | 4.11 | 4.00 | 3.85 | 3.43 | 3.38 | 3.37 |
| coarsest to finest | 4.24 | 4.28 | 3.97 | 3.73 | 3.45 | 2.78 | 2.68 | 2.67 |

- The largest error on the shell is 1.16×10⁻³, 4.99×10⁻⁴, 1.87×10⁻⁴, 8.81×10⁻⁵ on M/12, 16, 20, 24 (least squares 3.75, ends 3.72), always exactly two layers from the inner edge.
- Part of the error that varies round the axis: 5.3×10⁻⁶ and 2.6×10⁻⁶ at 5M on M/12 and M/16, 3.7×10⁻⁶ and 1.8×10⁻⁶ late, against totals of 7.5×10⁻⁵, 3.0×10⁻⁵, 1.0×10⁻⁴ and 8.4×10⁻⁵.

On the same points on both grids (symmetric part, M/12 against M/16; "late" is 30M on M/12 and 20M on M/16; "likeness" is 1 for the same shape and sign, −1 for the opposite sign):

| | order at 5M | order late | likeness of the errors at 5M, late | order, likeness of what was added after 5M |
|---|---|---|---|---|
| whole shell | 4.15 | 3.16 | 0.67, 0.48 | 1.77, −0.45 |
| inside 1.7M | 4.22 | 3.37 | 0.70, 0.56 | 1.85, −0.38 |
| outside 1.9M | 4.90 | 1.37 | 0.54, 0.21 | 1.72, −0.59 |

## E3 on two finer grids (24 Dec 2026): missed on four grids, met on six

Step B of [`docs/decision_s3_e3.md`](../../docs/decision_s3_e3.md): M/28 and M/32, nothing else changed, 100M, on the 32-thread machine, from commit a448e561 (solver and program the same as in 7aa179a2). The miss on four grids stands. Judged by `tools/shell_s3_judge.py`.

| | mark of B | metric error | constraint |
|---|---|---|---|
| ratio 80–100M to 30–50M, M/28 and M/32 | at most 2 | 0.981, 1.002 | 1.000, 1.001 |
| errors on M/28, M/32 | metric on M/32 at most 5.3×10⁻⁶ | 2.22×10⁻⁶, 3.88×10⁻⁶ | 6.35×10⁻⁶, 4.48×10⁻⁶ |
| order, least squares, M/12 to M/32 | at least 3 | 3.97 | 4.31 |
| order, coarsest to finest | at least 3 | 3.32 | 4.11 |
| order of neighbouring grids (reported) | – | 0.29, 9.98, −2.53, 12.73, −4.17 | 2.47, 6.50, 2.09, 7.37, 2.61 |
| factor from the fitted line | named beyond 1.25 or below 0.8 | 0.73, 2.11, 0.55, 1.81, **0.47**, 1.39 | 0.82, **1.39**, 0.85, 1.28, 0.80, 1.00 |
| order without the furthest grid | – | 3.50 (without M/28) | 4.13 (without M/16) |

- **In the metric error every one of the six grids lies beyond the limits**, by turns below and above the line. The odd/even pattern was predicted before the runs (M/28 near 2×10⁻⁶, M/32 near 4.5×10⁻⁶) and is now seen over three pairs. Its cause is not known.
- The order is right only when grids of the same kind are compared: 4.5 and 4.5 (M/12, 20, 28), 4.4 and 4.9 (M/16, 24, 32). An order taken from a few mixed grids depends on which ones are taken.

## Verdict on E5 and E6 (25 Dec 2026, 11:47): E5 fails, as it must; E6 meets every mark

Step C of [`docs/decision_s3_e3.md`](../../docs/decision_s3_e3.md), by `run_C.sh` from commit d6fbf85e. Judged by `tools/shell_s3_judge.py`; the picture is made by `tools/plot_shells_s3_box.py`.

**E5, the control:** its kick grows, 2.9 times on M/12 and 2.8 times on M/16 from 30–50M to 80–100M. Its error, 1.5×10⁻² and 1.4×10⁻², hardly falls (order 0.22).

**E6, shell and box, spin 0.7, 100M:**

| | mark | metric error | constraint |
|---|---|---|---|
| ratio 80–100M to 30–50M, M/12, 16, 20, 24 | at most 2 | 1.25, 1.28, 1.23, 1.31 | 1.01, 1.02, 1.01, 1.03 |
| errors | | 6.19×10⁻⁵, 2.58×10⁻⁵, 5.71×10⁻⁶, 5.36×10⁻⁶ | 3.67×10⁻⁵, 1.73×10⁻⁵, 4.15×10⁻⁶, 2.93×10⁻⁶ |
| order, least squares | at least 3 | 3.87 | 3.90 |
| order, coarsest to finest | at least 3 | 3.53 | 3.65 |
| order of neighbouring grids (reported) | – | 3.05, 6.76, **0.35** | 2.63, 6.38, 1.91 |
| order without the furthest grid | – | 3.55 (without M/20) | 3.78 (without M/16) |

- The kick on M/12: 5.86×10⁻⁸ in 30–50M, 5.14×10⁻⁸ in 80–100M. It does not grow; it hardly fades. Spin 0 on M/12: stable (1.03, 1.00).
- **The unevenness of E3 lives on, weaker.** From M/20 to M/24 the metric error falls by 6 % only. Its cause is still not known.
- **The metric error still rises slowly**, by a quarter to a third between the two windows. The mark allows a factor of 2. E7 (500M on M/12) would show where it goes.
- Predictions: E5 fails on both grids (80 %): right. E6 stable on all four (75 %): right. Metric error on M/12 between 0.7 and 3×10⁻⁵: wrong, it is 6.2×10⁻⁵.
