# Result: passed on the paper's own grid

25 December 2026, on a rented computer with four A100 (80 GB), version 0.15.0 (development), commit d5c39714a768. Plan and criteria: [`../PLAN.md`](../PLAN.md), committed before either run and unchanged
from the blind check that failed on 256 points. The run with 512 points was judged once; the one with 384 is only reported.

| A = 0.01, as a part of second-order theory | 192 | 256 | 384 (reported) | **512 (judged)** | Paper | Difference | Allowed |
|---|---|---|---|---|---|---|---|
| R_p, peak | 0.262 | 0.411 | 0.542 | **0.563** | 0.54 | +4.2 % | 7.5 % |
| R_E, total strength | 0.415 | 0.669 | 0.818 | **0.848** | 0.84 | +0.9 % | 7 % |

- **All criteria met:** the run reaches k⋆τ = 40π with finite values, and both numbers lie inside.
- **Settled**, by the rule of the plan: from 384 to 512 points R_p moves by 3.9 % and R_E by 3.6 % of the paper's value.
- **Order of convergence** from 256, 384 and 512 points: 4.1 for the peak, 3.5 for the total. Carried on to an infinitely fine grid they give 0.572 and 0.866: 6.0 % and 3.1 % above the paper, still inside, by an estimate and not a run.
- So the failure on 256 points came from the grid. The prediction was an even chance for both together; at 4th order 0.48 and 0.78 had been expected from 192 and 256 points, at 2nd order 0.56 and 0.91.
- Time: 512 points 6628 s, of which 3929 s evolution; both runs and the timing of the black-hole pair cost 29.41 dollars together.

**Limits.** One random field, ours and not the paper's. A = 0.004 was run on 256 points only. Since 0.18 `roemer check` warns when a grid is too coarse for strong waves.
