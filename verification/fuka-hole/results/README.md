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

**What this does not show:** a spacing of 0.006, a run longer than 98 units by any criterion, a hole that moves, or gravitational waves far away. One hole, FUKA 3.0.0's data at 17 points.
Run on one AMD RX 9070 XT, version 0.15.0 with the reader for FUKA's holes (commit 028c8f8c), 16 minutes for the coarse run and 72 for the fine one.
