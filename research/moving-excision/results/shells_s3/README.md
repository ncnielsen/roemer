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
