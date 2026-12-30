# Four checks of boson and Proca stars: results of 30 December 2026

Plan and criteria: [PLAN.md](PLAN.md) (8fa13bac, before the runs). A unit is one step of the last printed digit.

| | Check | Verdict | What was found |
|---|---|---|---|
| T1 | solitonic S-170 | **stays failed** | The independent solver, another author's public code and Roemer all give M = 0.71306; printed 0.7134 |
| T2 | solitonic I and II, thin wall | **stays failed** | Star II is 0.59 units off in Roemer, 0.97 in the independent solver, 0.60 in another author's code; 0.5 allowed |
| T3 | ultra-compact Proca stars | **passed at the second attempt** | With central amplitudes to 1000 instead of 30, Roemer finds PS2 and PS3 at 62.8 and 127.5; see below |
| T4 | light Proca PS00 and PS0 | **stays failed** | The independent solver gives Roemer's numbers. The printed central potentials fit the potential without division by the lapse (within 0.32 units), but the other stars of that table fit with the division. The charge of PS0 is 0.6994 in both solvers and 0.702 in the table |

**T3, Roemer** ([roemer/](roemer/), `blind_stars compact-PSn 0.001 1000`), largest of the differences in frequency, mass and charge; 0.5 units allowed:

| Star | Now | With half the radial step | First attempt, 24 December (amplitudes to 30) |
|---|---|---|---|
| PS1 | 0.34 | 0.34 | 0.34 |
| PS2 | 0.09 | 0.09 | 10 to 28 |
| PS3 | 0.35 | 0.35 | 10 to 28 |

Half the step moves no number by 0.001 units. The limits come from the paper's last digits and were not changed; the published numbers and the first failure were known; the wider range was fixed in the plan before the run.

What the printed numbers of T1 and T4 come from is not known. No erratum has been looked for in the journals yet.
