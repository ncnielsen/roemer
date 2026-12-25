# The new check of a magnetised star at rest: plan and marks (D68, for 0.15)

Written and committed on 23 December 2026, before either of its two new runs was started. The old check ("a star at rest keeps its
field", order ≥ 1.5 of the whole loss at 1 B) **stays failed on record**; this one does not repair it, it replaces its false
assumption (`README.md`). Decided by the Author (D68).

## Cost

| run | where | memory | time |
|---|---|---|---|
| `runs/emag_star_fine_weak.toml`, h = 0.12 (177 m), to t = 568.32 | one RTX 4090 | 18.8 GB (`roemer check`) | **about 3.5 h**: 6658 s for h = 0.15 on this card, × 1.48 points × 1.25 steps = 12 300 s |
| A at h = 0.20, one level, fixed spacetime, to t = 560 | processor, 8 threads | under 3 GB | 10 to 25 h, by how busy the machine is |

The card run waits behind the release tests, the queue already standing and the laptop's four short star runs. The processor run waits for the release's suite.

## What is run

1. **The scheme's own loss, on the check's grids.** The field 100 times weaker (B/100), so that its work on the star, ∝ B², is 10⁴ times smaller as
   a fraction and a loss of zero is the right answer. The new run is `emag_star_fine.toml` with two keys changed (`e_mag`, `t_end`), with the
   binary that made the pair at 0.25 and 0.15 (e64eb170), so that the spacing is the only difference.
2. **The force, at full strength (1 B).** Run A (the check's star and field, one level, fixed spacetime, `magnetised_star::experiment`), new at h = 0.20, half-width 8.4 (85³ points,
   active to 7.6; the star ends at 7.05), otherwise the program (ems5) and settings of A at 0.25. The work is integrated from an independently computed J × B; loss − work must vanish with the
   spacing. A wrong force, or a wrong exchange of energy, leaves a rest that does not.
   This part uses a processor run because no card run writes the work.

## Marks

Each quantity is the mean over t = 507 ± 0.25 ms, as in the old check, as a fraction of the initial energy. Judged by `tools/judge_new_check.py`, committed with this plan.

| | mark |
|---|---|
| 1 | order of the loss of E_mag from h = 0.15 to 0.12 **≥ 1.5** |
| 2 | order of (loss of E_α − work) from h = 0.25 to 0.20 **≥ 1.5**; energy outside the star < 10⁻⁴ of E_α; no intervention |

**The check passes only if both are met.** 1.5 is the old check's number.

## What was known when the marks were set

- Part 1: the pair 0.25 → 0.15 gave order 3.7 (0.113, 0.017). Nothing at h = 0.12 has been run with this field.
- Part 2: loss − work at h = 0.35 to the end (0.373 at t = 507); at h = 0.25 to t = 290 (0.087); order 3.4 between them at t = 211. A at h = 0.25 is still running and has not reached the window. Nothing at 0.20.
- So a pass is expected; what is new is that both pairs are finer and one member of each has not been seen.

## Predictions

| | t = 507 |
|---|---|
| 1 | loss at h = 0.12 of 0.0075 (0.0060 to 0.0090), order 2.8 to 4.6 |
| 2 | loss − work 0.11 ± 0.02 at h = 0.25 and 0.053 ± 0.015 at h = 0.20, order 2.5 to 4 |

## Stopping rules

- Each run is made once. One that stops with an error, or is not finite, is a failure of its part; it is not repeated with other settings.
- A run ended from outside (time limit, shutdown) goes on from its checkpoint, or is repeated unchanged, and that is said.
- No mark is moved. If a part fails: which term does not converge is looked for before anything finer is run.

## What a pass would not say

Nothing about moving stars, the merger, the growth of the field there (**G4 stays failed**), times after 2.5 ms, a fluid on a live spacetime at 1 B (part 2 has a fixed one), or `a_outer` (both runs keep `extrapolate`; light does not
return from the boundary of the card runs before t = 507, and A has shown no growth at its edge).

## Amendment (24 December 2026, 09:00, before any run of it): the judgement of 0.15

**The runs below are the judgement of 0.15** (D81: a replacement check counts only with a new run by the code that is judged). Marks, window, judge and stopping rules above are unchanged; so are the four set-ups.
Until both parts are judged the check stays failed for 0.15. The passes of 24 December belong to a development version shortly before 0.14.0 and are not used.

- Part 1: `emag_star_medium_weak.toml` (h = 0.15) and `emag_star_fine_weak.toml` (h = 0.12), both again, on the graphics card with the program built from the release candidate. About 5 h.
- Part 2: run A at h = 0.25 and at h = 0.20, both again, on the processor with `magnetised_star::experiment` built from the same commit.
- The commit is written beside each result. If 0.15 is released from another commit, what lies between the two is looked at, and it is said whether it can change these runs.
- Prediction: the numbers of 24 December to within a hundredth of each loss (0.01669, 0.00640; 0.11443, 0.05954), since no change of 0.15 is meant to change these set-ups. A larger difference is not a failure of the check, but its cause is looked for and reported.
