# Results

**With 0.16.1 the check passes** (27 December 2026, RTX 4090; the same program, run files, judge and criteria as below; `0.16.1/check.txt`, `0.16.1/status`).

| | Criterion | 25 December, before the repair | 0.16.1 |
|---|---|---|---|
| a | run low, 50M: largest error of γ̃_xx on the axis, horizon to 100M, at most 0.12 % | 0.00266 % | 0.00244 %, **met** |
| b | the same number falls from low to high at order 3 or more | order 1.21, missed (0.00266, 0.00171, 0.00115 %) | order 4.13, **met** (0.00244, 0.00049, 0.00014 %) |

Between the two lies the repair of the start data (617e4018: Γ̃ⁱ on the outer two layers of every open box from one-sided differences, not 0; `../FIRST_STEP.md`). The smooth error that `../SEARCH.md` found at 2 to 18·10⁻⁶ on every grid now shrinks at every output from 10M to 50M: at order 2.6 to 4.2 between neighbouring grids, to 0.2 to 0.7·10⁻⁶ on the grid high (rms from 2M to 24M, measured as in `../search/times.py`).
**That repair alone does it.** The runs low and medium were made with the version just before it and with the repair itself, one commit apart:

| Version | low | medium | order from low to medium |
|---|---|---|---|
| 30587513, just before | 0.00266 % | 0.00171 % | 1.09 |
| 617e4018, the repair | 0.00244 % | 0.00049 % | 3.97 |
| 0.16.1 | 0.00244 % | 0.00049 % | 3.97 |

The runs `coarse` and the two long ones were not repeated.

## The runs of 25 and 26 December, before the repair

Six runs on an RTX 4090 on 25 and 26 December 2026, judged once on 26 December at 01:18 (`check.txt`, `edges.txt`; `status` has the times).

**The check failed: a was met, b was missed.**

| | Criterion | Result |
|---|---|---|
| a | run low, 50M: largest error of γ̃_xx on the axis, horizon to 100M, at most 0.12 % | 0.0027 %, **met** |
| b | the same number falls from low to high at order 3 or more | order 1.21, **missed** (0.00266 %, 0.00171 %, 0.00115 %) |

So the hole stays on its slice 45 times better than was allowed, but what is left shrinks far too slowly on finer grids.

**What is left, looked at afterwards (changes nothing in the verdict).** It is a smooth error of 1 to 3 · 10⁻⁵. On the two finer grids its largest value at 50M lies at 8.3M and 9.4M, between the ends of two boxes at 6M and 12M; on the coarsest there are two about equal ones, at the horizon (1.15M) and at 6.4M.
That points to the joins between the boxes, which are second order in time, as the plan feared. It is not shown: a run without joins, or with other box sizes, has to decide.

**The two outer edges (no pass or fail).** Mean change from the exact value, 300M to 400M:

| | default (`"interior-rate"`) | plain Sommerfeld |
|---|---|---|
| lapse at r = 40M | 1.6 · 10⁻² | 9.6 · 10⁻⁵ |
| lapse where R = 2M | 7.4 · 10⁻³ | 3.8 · 10⁻⁴ |
| K there | 5.4 · 10⁻⁴ | 1.4 · 10⁻⁴ |
| coordinate radius of R = 2M | 1.9 · 10⁻² | 7.2 · 10⁻³ |
| largest error of γ̃_xx, horizon to 40M | 5.1 · 10⁻³ | 4.6 · 10⁻³ |

By the plan's rule plain Sommerfeld is **better for one hole** (four of five count for it, none against). One hole at rest does not radiate, so this says nothing about waves; the default stays until an orbiting pair has run with both.
