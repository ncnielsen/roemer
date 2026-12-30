# Four checks of boson and Proca stars: which numbers are right? Plan and criteria

Written on 30 December 2026, before any run of this plan (D162: these checks are part of 0.19). Four rows of the website compare the numbers of stars with papers and fail. This plan asks two solvers that are not Roemer's. No cause is assumed.

## What is known before the runs

| Row | Star | Missed | Known already |
|---|---|---|---|
| T1 | solitonic S-170 (2108.11995, 2212.08023) | M: ours 0.713056, printed 0.7134 and, in the other paper, 0.713 | a second solution of our own (`../ten-checks/scripts/independent_stars.py`) agrees with ours to 2·10⁻⁶ |
| T1 | Proca PS1 (1702.04532), ω = 0.95 | Q: ours 0.862250, printed 0.864 | the same |
| T2 | solitonic I and II, σ₀ = 0.05 (1307.4812) | II: 0.59 units; I: the search of the check does not reach the star | another author's code fitted both within 0.81 and 0.60 units (`../blind-stars-0.16/OTHER_CODE.md`); there these stars tested that code |
| T3 | ultra-compact Proca PS2, PS3 (1709.06118) | 10 to 28 units; the best star lies at the end of the range searched | PS1 of the table agrees in both codes |
| T4 | light Proca PS00, PS0 (1806.07779) | central potential 2.0 and 4.6 units, Q of PS0 2.6 units | nothing from another code |

So for T1 and T2 much is known, and their outcome is no surprise. For T3 and T4 no other solver has been asked.

## The solvers

- **R** and **S**: the public codes of `OTHER_CODE.md`, same commits, run and not copied. R (relaxation) for the solitonic stars, S (shooting, branch `proca-stars`) for the Proca stars. Both are by one author.
- **N**: a new solver, written for this plan from the papers' equations alone. Its writer has not read Roemer's star solver, the two public codes, `independent_stars.py` or any of our numbers for the disputed stars, and gives its numbers before the comparison. It shares the author of this project with Roemer, and that is said wherever it is named.
- **Roemer** 0.18.0 (281681df), unchanged.

Every solver on two resolutions; its error is the change from the coarse to the fine one. A number decides only if this error is at most a quarter of the difference between the printed number and Roemer's.

## Fit for use

R and S were shown to be fit in `OTHER_CODE.md`. N is fit if it meets the printed numbers of these stars, which nobody disputes, within one unit of the last digit: the mini star of maximum mass and massive I and II (1307.4812), PS1 of 1709.06118 and the mass of PS3 of 1702.04532. If it is not, it decides nothing.

## Which star

- T1: at the printed input (central amplitude 0.17 with σ₀ = 0.2; ω = 0.95 on the first branch). T4: at the printed ω = 0.98 and 0.97 on the first branch.
- T2, T3: the star of the solver's family whose largest difference to the printed numbers, in units of their last digits, is smallest. The family is followed from small central values to at least 1000 times (T3) the central value of the star of maximum mass, or as far as the solver converges, in steps that move no printed number by more than 5 units; near the best star they are refined until none moves by more than 0.05.
- To compare solvers with one another: the star at Roemer's ω, or at Roemer's central value where ω changes by less than one unit along the family.

## Criteria

1. **A solver agrees with the paper** if every printed number of the star is within 0.5 units of its last digit; up to 1.5 units is undecided. These are the criteria of the failed rows, unchanged.
2. **A solver agrees with Roemer** if for the same star every number is within 0.1 printed units of Roemer's.
3. **T3 is judged again** with Roemer itself, with the wider search above and otherwise the criteria of `../blind-checks-0.15/PLAN.md`, C4: 0.5 units, and half the radial step moves no number by more than 0.25. The numbers are known by now; a pass is told together with the first failure.
4. T1, T2 and T4 are not judged again: nothing about them has changed. They stay failed against the papers.

| Outcome for a star | What the website says |
|---|---|
| the public code and N both agree with Roemer, not with the paper | the row stays failed; beside it stands that two other solvers give Roemer's number |
| either agrees with the paper, not with Roemer | the fault is most likely ours; it is searched for |
| anything else, or a solver finds no star | not decided |

## Predicted

T1: both agree with Roemer. T2: both agree with Roemer, star II about 0.6 units from the paper. T3: PS2 and PS3 are found beyond the old range and agree with the paper; less safe for PS3. T4: both agree with Roemer; this is the least safe.

Processor only, one or two threads each, an hour or two in all.
