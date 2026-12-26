# Results

Six runs on an RTX 4090 on 25 and 26 December 2026, judged once on 26 December at 01:18 (`check.txt`, `edges.txt`; `status` has the times).

**The check failed: a was met, b was missed.**

| | Criterion | Result |
|---|---|---|
| a | run low, 50M: largest error of γ̃_xx on the axis, horizon to 100M, at most 0.12 % | 0.0027 %, **met** |
| b | the same number falls from low to high at order 3 or more | order 1.21, **missed** (0.00266 %, 0.00171 %, 0.00115 %) |

So the hole stays on its slice 45 times better than was allowed, but what is left shrinks far too slowly on finer grids.

**What is left, looked at afterwards (changes nothing in the verdict).** On all three grids it is a smooth error of some 10⁻⁵ whose largest values at 50M lie between 5M and 10M, outside the horizon, where boxes end at 6M and 12M.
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
