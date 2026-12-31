# A FUKA black hole of spin 0.84, evolved: the results of 26 December 2026

**Passed at the second reading** ([verdict-2.txt](verdict-2.txt)); the first was **failed** ([verdict-1.txt](verdict-1.txt)), because our search for the horizon gave up after the start. Both judged once,
criteria set before the runs ([PLAN.md](../PLAN.md), sections 3 and 6). What is different at the second reading is only where the horizon is read; no number of mass or spin after t = 3.072 (6.144 on the coarse grid) had
been seen before.

| | Criterion | Coarse, 0.024 | Fine, 0.016 | |
|---|---|---|---|---|
| a | M_irr at the start within 0.05 % of 0.878233; J within 0.1 % of 0.84 | 0.0025 %, 0.0030 % | 0.0002 %, 0.0007 % | met |
| b | J within 0.5 % of 0.84 at every output, and closer than on the coarse grid | 0.089 % | 0.033 % | met |
| c | M_irr never falls by more than 0.05 % | (0.03 %) | 0.003 % | met |
| c | the hole's mass at most 1.00717 | (1.0057) | 1.0058 | met |
| d | filling of order 5 against 6: M_irr 0.02 %, J 0.05 %, wave 1 %, H_rms 10 % | 0.003 %, 0.001 %, 0.36 %, 2.7 % | | met |

To t = 98.3 (in units of the hole's mass at the start). The numbers in brackets are reported, not judged.

**The hole gains 0.6 % of mass in the first 20 units.** FUKA's data hold a total mass of 1.00616, that is 0.6 % more than the hole itself; the hole takes most of it up as the data settle. From t = 25 on the mass stands
still to 0.005 % on the fine grid, and at the end J is 0.839981.

**Four times as long, a look and not judged** (`../runs-3/`, the same program and grids, to t = 399.4, horizon on level 8; the fine run took 4.9 hours, 27 December):

| At t = 399 (the largest values are those of t = 22 to 52) | Coarse, 0.024 | Fine, 0.016 |
|---|---|---|
| Mass of the hole, against its largest value | −0.22 % | −0.008 % |
| M_irr, against its largest value | −0.18 % | −0.024 % |
| J at the end, against 0.84 | −0.59 % | +0.02 % |
| H_rms in the shell 1.5 < r < 2.4 at t = 49, 249, 399 | 2.0, 2.4, 5.2 · 10⁻⁴ | 0.4, 0.6, 2.9 · 10⁻⁴ |

The slow loss of mass and spin on the coarse grid is nearly gone on the fine one. The constraint error rises on both grids after t = 250 to 300; why has not been looked into.

**The fault that made the first reading fail.** The next search for a horizon starts from a sphere 1.3 times as large as the last horizon. That sphere did not fit into the finest box, and the search gave up without a word, though the
horizon itself lies well inside. The repair comes with 0.16; until then: read the horizon on a level whose box is at least 1.5 times as large as it.

## With CCZ4, 30 December 2026: kept with κ₃ = 0.5, lost with κ₃ = 1

Criteria before the runs ([PLAN.md](../PLAN.md), sections 9 and 10); all were met.

| CCZ4, κ₁ = 0.02 | Largest fall of M_irr | M_irr at t = 98.3 | J at t = 98.3 |
|---|---|---|---|
| κ₃ = 0.5, spacing 0.024 | 0.018 % | 0.88689 | 0.83915 |
| the Einstein Toolkit, the same | 0.016 % | 0.88720 | 0.83919 |
| κ₃ = 0.5, spacing 0.016 | 0.0003 % | 0.88761 | 0.84033 |
| κ₃ = 0.5, spacing 0.024, to t = 399 | 0.073 % | 0.88689 | 0.83915 |
| κ₃ = 1, spacing 0.024, to t = 101 | 3.38 % | | |

In the long run J is at most 0.46 % too large, near the end. With κ₃ = 1 the Toolkit loses 1.07 %; why ours loses three times as much is not known. Numbers: [verdict-4.txt](verdict-4.txt), [verdict-5.txt](verdict-5.txt).

## The same hole at a finest spacing of 0.006, 29 December 2026: failed, narrowly

Criteria set on 27 December, before the run ([PLAN.md](../PLAN.md), section 7), judged once by [judge3.py](../judge3.py) ([verdict-3.txt](verdict-3.txt)). Three of the four are met, one is missed.

| | Criterion | Spacing 0.006 | |
|---|---|---|---|
| e | M_irr at the start within 0.05 % of 0.878233; J within 0.1 % of 0.84 | 0.00004 %, 0.00001 % | met |
| f | J within 0.033 % of 0.84, the largest error of the fine run | **0.0331 %** (the fine run: 0.0326 %) | **missed** |
| g | M_irr never falls by more than 0.003 % | 0.0006 % | met |
| h | H_rms in the shell 1.5 < r < 2.4 smaller than in the fine run, at t = 49 and 98 | 2.0 against 4.2 · 10⁻⁵; 1.8 against 4.2 · 10⁻⁵ | met |

**Where the miss comes from in time.** J is furthest from 0.84 at t = 9.2, while the data settle, on this grid and on the fine one, and by nearly the same amount: −0.0331 % and −0.0326 % (coarse: −0.043 %). It does not shrink
with the spacing. Three units later it is −0.019 %. It comes from the description of the horizon (below).

**It is in one of our two readings of the spin only.** The criterion names J from the approximate Killing vector (`J_akv`). The angular momentum about the z axis on the same surface (`J_z`) stays within 0.0007 % of 0.84
to t = 98.3 at 0.006, and does not have the dip. The Einstein Toolkit, read in the same way about z, is off by 0.007 % at t = 9.2 (finest spacing 0.024 only; ours there 0.010 %). So the hole keeps its spin, and the departure is in how
it is read. The verdict stays: the criterion named that reading. The numbers: branch `verify/side-by-side-0.16`, `verification/side-by-side/fuka-hole/results/early_spin.txt` (c599ad35).

**The dip comes from the description of the horizon.** Criteria set on 29 December, before the run ([PLAN.md](../PLAN.md), section 8): the fine run (0.016) again to t = 12.288, the same surface described by spherical harmonics up to four values of l_max.

| l_max | J_akv at t = 9.2 | J_z | residual of the surface |
|---|---|---|---|
| 6, as in every run above | −0.0326 % | +0.0004 % | 1.0 · 10⁻² |
| 8 | −0.0040 % | −0.0019 % | 1.4 · 10⁻³ |
| 10 | −0.0005 % | −0.0003 % | 5.1 · 10⁻⁵ |
| 12 | +0.0009 % | +0.0008 % | 5.6 · 10⁻⁵ |

The control is met (3.26 · 10⁻⁴) and the answer is **yes**: with l_max = 12 the departure is 37 times smaller than with 6. While the data settle, the horizon has more shape than six orders can describe. All rows: [horizon-shape.txt](horizon-shape.txt).
Check f stays missed, as its criterion named the reading with l_max = 6. Not shown: the same at a spacing of 0.006, or the small standing departure from t = 65 on. Version 0.16.1, one RTX 4090, 6 minutes.

**Later, J stands still:** from t = 65 to 98 it stays at −0.0072 to −0.0075 %. On the fine grid it moves from −0.005 to −0.002 %, on the coarse one from −0.05 to −0.09 %. The mass M_irr ends at 0.887502 (fine 0.887467, coarse 0.887148).

Version 0.16.1 (80a57b2f), one RTX 4090, 30.7 million points, 19.8 GB. The run stopped once at a checkpoint and went on from it.

**What the first two readings do not show:** a spacing of 0.006, a run longer than 98 units by any criterion, a hole that moves, or gravitational waves far away. One hole, FUKA 3.0.0's data at 17 points.
Run on one AMD RX 9070 XT, version 0.15.0 with the reader for FUKA's holes (commit 028c8f8c), 16 minutes for the coarse run and 72 for the fine one.
