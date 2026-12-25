# φ in the place of χ: what came out

**In short, for the Author.** Roemer stores the size of space as χ, the other code as φ. This choice, and the trace of Ã that the other code takes out after every step, explain the difference between the two codes after one step: with both, at most 3.3 % of it is left. It makes no difference to when the gauge wave collapses. So the collapse does not come from χ.

An investigation, not a check: rows 3, 4 and 6 of the ten checks stay *failed* in the puncture gauge. The question and the limits are in [PLAN.md](PLAN.md), committed before the runs. 25 December 2026.

| Part | Limit | Result |
|---|---|---|
| With χ the program is the solver | the same tables | **the same**, 3 crossings and four whole runs |
| With φ it is right to fourth order | order at least 3.5 | **passed**: 4.00 (Z4c), 3.99 (BSSN) |
| One step from the other code's start | at most 5 % left in four fields | **explained**: at most 3.3 % |
| The same after 20 steps | at most 5 % | **explained**: at most 3.9 % |
| Time of the collapse, Z4c and BSSN | [table](../algebraic/PLAN.md) | **no effect** |
| Size and growth of the error, range of the lapse | the same table | **no effect** |
| BSSN with φ and the trace out, lapse to t = 60 against the other code, 200 points | at most half of the difference with χ | **nearer**: 6.2e-6 for 7.0e-5, 0.09 of it |

**One step** ([step.txt](step.txt)); largest difference from the other code:

| | Ã_xx | Ã_yy | K | Γ̃ˣ |
|---|---|---|---|---|
| χ, as the solver | 1.60e-10 | 8.71e-11 | 1.03e-11 | 4.07e-11 |
| φ | 2.79e-12 (1.8 %) | 2.84e-12 (3.3 %) | 3.35e-13 (3.3 %) | 4.31e-13 (1.1 %) |
| φ, trace out | 1.06e-13 (0.07 %) | 5.66e-14 (0.06 %) | 3.35e-13 (3.3 %) | 4.31e-13 (1.1 %) |

What was left of Ã was the trace. What is left of K and Γ̃ˣ has not been looked into.

**Collapse** ([table.txt](table.txt), where "on" is φ and "off" is χ): time at which the largest lapse falls below 0.5.

| | Z4c, 100 | Z4c, 200 | BSSN, 100 | BSSN, 200 |
|---|---|---|---|---|
| χ | 160.00 | 146.25 | 144.25 | 142.50 |
| φ | 156.25 | 144.50 | 143.25 | 141.75 |
| φ, trace out | not run | not run | 141.75 | 141.25 |

With φ the collapse comes a little earlier in all four pairs, but by less than the change between 100 and 200 points; by the limits fixed beforehand that is no effect.

**A fault on the way.** The first run of `step.py` had Θ in the wrong place among the fields; its numbers (differences of 1e-3, the same in all four lines, "not explained") were meaningless. The order was corrected and is now compared with the solver's own; the limits and the program were not touched. The first line then gave the numbers already on record.

**Not told by this.** Black holes, where φ is singular and χ is not; other amplitudes; the other code's own collapse, whose stored lapse ends at t = 60; a graphics card. The solver evolves χ and has no setting for φ.

**Again:** `run.sh FOLDER_OF_PROGRAMS FOLDER KNOWN`; about 13 minutes on two threads. KNOWN is the folder of states that `read_einstein_toolkit.py` writes. The runs with χ are those of [../algebraic/results](../algebraic/results).
