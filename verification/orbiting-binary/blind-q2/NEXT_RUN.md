# What the judged blind run needs changed after the head-on collisions

26 December 2026. A proposal, not a plan: no criterion is changed here and nothing is started. It follows from `soft-checks/head-on-third` (on `plan/head-on-0.16`), where both collisions passed.

## 1. The changes

| | Now in `runs/binary_q2.toml` | Proposed | Why |
|---|---|---|---|
| rings of the spheres | 16 (l to 6) | **48** | with too few, short waves of high order are counted as l = 2 and 4 (head-on: 2 to 3 % of the energy) |
| spheres for Ψ₄ | r = 30, 40, 50 | **40 to 75, every 5** | head-on: near spheres gave 3.5 % more energy than far ones on the same run |
| record for infinity | r = 30 and 50, l to 16, 17 rings | **r = 50 and 75, l to 32** (at least 33 rings; 48 from 0.16) | 17 rings move l = 2 by 3.2 % and fill l = 3 to 8 with noise |
| spacing where the waves are read | 4/3 | **1** | see section 2 |
| outer edge | 80 | **160** | at 80 the edge is felt at r = 50 after 30 M |
| end | t = 310 | **370** | the wave reaches r = 75 at about 300 and has to be seen for 50 after its peak |

## 2. Spheres farther out need a finer grid there
A wave of frequency ω on spacing h runs at a wrong speed by about (ωh)⁴/30. For ω = 0.55 that is 1.0 % at h = 4/3 and 0.3 % at h = 1. The error grows with the way: at 4/3, over 50 M, about 0.26 radians.
A mismatch grows with its square. The equal binary R1 has 4.7·10⁻⁴ from r = 50 at 4/3; **the same grid read at r = 75 could reach 10⁻³, the criterion itself.** That is an estimate, not a measurement.
So either the spacing goes to 1, or the judged sphere stays at 50 to 60. I propose the spacing.

## 3. Grids, memory and hours
Memory by `roemer check` (0.15). Hours are **estimated** from the speed measured for R1 on 25 December (60 M in 286 s on an RTX 4090) and may be wrong by a factor of 1.5; an A100 was as fast as an RTX 4090 on grid A of `black_holes_0004`.

| | Coarsest spacing, points, levels | Finest | Edge | Memory at the start / at most | One card, 370 M |
|---|---|---|---|---|---|
| A, only the edge moved | 8/3, 121, 9 | 1/96 | 160 | 14.5 / 34 GB | about 7 h |
| **B, proposed** | 2, 161, 9 | 1/128 | 160 | 30 / 49 GB | about 18 h |
| B coarse, 1.5 times wider | 3, 161, 9 | 1/85 | 240 | 30 / 49 GB | about 12 h |

- **B needs a card of 80 GB.** 49 GB is an upper bound; a card of 48 GB is too close to it. On four A100, three to four times as fast: about 5 and 3.5 h.
- B and its coarse partner together: about **30 hours on one A100, or 8 to 9 hours on four.**
- A sits in 48 GB, but by section 2 it is not advised as the judged run.
- The extraction to infinity runs on the processor, some minutes for each sphere.

## 4. What should come first, on our own card (D108, D109)
1. **The search with the resting hole** has to end: its smooth error between the boxes would be in this run, too.
2. **R1 again on coarse grids, on the RTX 4090,** with everything of section 1, at M/21 and M/32: about 1 and 3 hours, estimated. Its answer is known, so it tests the way of reading, not the blind run. Questions: does the mismatch hold between r = 50 and 75; do l = 3 to 8 at infinity fall; one run with the edge at 80 and one with it at 160, which says what the edge does.
3. **A trial of B** for a few steps, on the rented card before the run, for the true hours.
4. Then a fourth amendment of `PLAN.md` with the grid, the judged sphere and the rule for disagreement, committed before the run. The criteria a to h stay.

**No rental before 1 and 2.** If 2 shows that r = 50 to 60 is enough, A or something between A and B may do, at less than half the price.

## 5. Corrections, 26 December, 07:50

1. **Section 2 is wrong in its size.** Tried on R1's old runs, the mismatch by the formula is 4.3, 4.7 and 4.7·10⁻⁴ from r = 30, 40 and 50 at spacing 4/3, and 5.4 to 7.4·10⁻⁴ even at spacing 2. Most of the error in the speed is a shift in time and phase, which a mismatch takes out. So nothing on record says that r = 70 needs the finer spacing. **Grid A is again the first choice,** until `../far-spheres/PLAN.md` has been run.
2. **r = 75 is too far for the level with its edge at 80:** a sphere has to lie six cells inside. The spheres end at 70 (at 4/3: 72 at most), the record for infinity at 70.
3. **Hours.** Section 3 took the merged boxes as large as they can be. With one box after the merger, and the measured speeds of two R1 runs (6.5 and 13 million points a second): A **4 to 7 h**, B 6 to 12 h, B coarse 4 to 8 h on one card.
4. **Memory.** The "at most" of `roemer check` takes the largest merged box on every level at once. R1 at M/48 has 26 GB by it and ran on 24 GB. A (14.5 GB at the start, 34 at most) fits a card of 48 GB; whether it fits our own RTX 4090 a trial can tell.

So the judged run may cost **one card of 48 GB for 4 to 7 hours, or no rental at all.**
