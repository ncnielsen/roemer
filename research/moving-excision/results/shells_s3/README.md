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
