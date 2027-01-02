# A fast-spinning black hole from FUKA: plan

Written and committed before any of these runs. The hole has a dimensionless spin of 0.84, is computed by FUKA 3.0 outside its horizon only, and is
evolved by `roemer` with `kind = "fuka_hole"`, which fills the inside. **Question: does the hole keep its mass and its spin, and does the filling stay
invisible outside?**

## 1. What is known without a run

- FUKA's data: Christodoulou mass 1, spin parameter 0.84, so angular momentum J = 0.84, irreducible mass 0.878233 (its `.info` file, and
  M_irr² = (1 + √(1 − χ²)) / 2). Its mass at infinity is 1.00616.
- **J is constant.** The data are symmetric about the axis of the spin, and waves with that symmetry carry no angular momentum.
- **The horizon's area cannot shrink,** so M_irr cannot fall.
- **The hole's mass cannot pass the mass at infinity,** 1.00616. The data are conformally flat, which a spinning hole at rest is not: there is a small burst
  at the start, part of which falls in. So M_irr may grow a little.
- The lapse, the shift and radii in coordinates say nothing here: they change with the slicing, and gauge waves pass the horizon.

## 2. The runs

Nine boxes about the hole, outer edge at 196.6, to t = 98.304; the files are in `runs/`. Nothing from the edge reaches the hole in that
time: light would need 197, a gauge wave (about √2 times as fast) 139. All five on one card.

| run | finest spacing | cells to the horizon's radius at the start | FUKA's points | order of the filling |
|---|---|---|---|---|
| coarse | 0.024 | 22.6 | 17 | 6 |
| fine | 0.016 | 33.9 | 17 | 6 |
| filling-5 | 0.024 | 22.6 | 17 | 5 |
| filling-3 | 0.024 | 22.6 | 17 | 3 |
| data-13 | 0.024 | 22.6 | 13 | 6 |

Order: coarse, filling-5, data-13, filling-3, fine. The coarse run may be looked at before the fine one starts; the criteria do not change.

## 3. Criteria

M_irr and J (`J_akv`, from the approximate Killing vector) are those of the `horizon` observer, every 3.072 (two coarsest steps of the coarse grid, three of the fine).

- **a. The start.** At t = 0, in coarse and fine: M_irr within 0.05 % of 0.878233 and J within 0.1 % of 0.84.
- **b. The spin.** In the fine run J stays within 0.5 % of 0.84 at every output, and its largest departure is smaller than in the coarse run, or both are below 0.05 %.
- **c. The mass.** In the fine run M_irr never lies more than 0.05 % below its largest value so far, and the hole's Christodoulou mass (from M_irr and J) never
  passes 1.00616 by more than 0.1 %.
- **d. The filling.** Between coarse and filling-5, at every output, M_irr differs by at most 0.02 % and J by at most 0.05 %; the (l = 2, m = 0) wave at r = 30 differs by at most 1 % of
  its largest value; H_rms in the shell 1.5 < r < 2.4 differs by at most 10 % from t = 5 on.

**Passed** if all four are met; a horizon missing at any output is a miss of the point that needs it. **Reported, not judged:** filling-3 against coarse (its error next to the horizon is known to be larger than
the scheme's), data-13 against coarse, the wave's largest value, H_rms at both spacings.

The limits come from what is known: the finder's own error at more than 10 cells is below 0.05 % for a spin of 0.9 (measured on known holes), and a repeat with a finer grid is planned if b or c fails by
the grid alone. A miss stays on record.

## 4. Before the judged runs

One trial of the coarse file to t = 3.072, for the memory, the time a step takes and whether every output is written. Its numbers for a to d are not looked at.

## 5. Later, not part of this plan

A finest spacing of 0.012 on a 24 GB card, and 0.006 on larger ones, with the edge as here.

## 6. The verdict of 26 December 2026, and a second reading

**Failed** (`results/verdict-1.txt`): a met; b, c and the first two points of d missed, because the `horizon` observer found no horizon after t = 0 (coarse) and t = 3.072 (fine).
The wave and H_rms of d were met, and all five runs reached t = 98.304.

**The cause, as we take it, before any new run.** The observer searches on the finest level only, and that box reaches 0.768 from the centre. In this gauge a horizon grows in coordinate
size while the slices settle: its mean radius was 0.542 at the start and 0.600 at t = 3.072 in the fine run. So it leaves the box. The plan should have asked for a wider level. That
the software then writes "no horizon" without saying why is a fault of its own.

**What is done.** The evolutions of coarse, filling-5 and fine again, by the same program, with the horizon read on level 7 (box to 1.536, spacing 0.048 and 0.032), and on levels 8 and 6 beside it: `runs-2/`.
Nothing in the evolution changes. **Criteria as in section 3, word for word**, with a read on level 8 and b to d on level 7 at every output. `judge2.py` judges, once.

**What is known now:** a, and the wave and H_rms of d, which will come out as before; and M_irr = 0.88200, J = 0.84000 at t = 3.072 in the fine run. The mass and spin after that have been seen by nobody.

**Prediction.** The horizon is found on level 7 at every output. If it is not, the cause above is wrong or incomplete, and the check fails again.
The first verdict stays on record beside the second.

### 6.1 Two mistakes in this section, found on 26 December at about 04:20, before the fine run

The coarse run had ended and been looked at: whether a horizon was found, its radius at some outputs, and mass and residual at the first two or three. It is found at all 33 outputs, on all three levels.

1. **The levels in a run file count from 1, and the text above counted from 0.** `level = 7, 8, 6` are the spacings 0.096, 0.048 and 0.192 (fine: two thirds of that), not 0.048, 0.024 and 0.096.
   What the text promised, "box to 1.536, spacing 0.048 and 0.032", is `level = 8`. So `judge2.py` now reads **every point a to d from `level = 8`**. The criteria stay.
2. **The cause given above is wrong.** The horizon does not leave the finest box: its mean radius stays near 0.6. What leaves the box is the *start* of the next search: the observer
   starts from a sphere 1.3 times as large as the horizon found last, 0.704, and with the four points that the search needs beyond it that does not fit into 0.768 (coarse grid). It then gives up
   instead of starting from a smaller sphere. In the fine run the same happens one output later. So it is a fault of the software, in the search only: the wave and H_rms of the two coarse runs are
   equal to the last digit.

## 7. The hole at a finest spacing of 0.006, written on 27 December 2026 before any run

**The run** (`runs-4/fine006.toml`): the same data (17 points) with the same filling, gauge and outer edge as the fine run. Ten levels, not nine: spacing 3.072 to 0.006. Levels 1 to 9 have boxes of 129 points per side, and
the finest one has 225. It reaches 0.672 from the centre, so that the horizon, whose mean radius grows to 0.60, stays inside it. Every point has at least the resolution it had in the fine run (0.016).

**What it takes.** Calculated by `roemer check` with the saved numbers of an RTX 4090: 30.7 million points, in blocks 19.5 of 24 GB; a coarsest step 414 s, that is 14.7 hours to t = 98.304 and 60 hours to
t = 399.36. All boxes as fine as this one would need about 81 GB in blocks.

**Before the judged run:** one trial to t = 0.768, for the memory, the time of a step and whether every output is written; its numbers for the criteria are not looked at.

**Criteria**, for every output to t = 98.304, the horizon read on level 9 (levels count from 1; spacing 0.012, the box reaches 0.768), beside it on levels 10 and 8:

- **e.** At the start M_irr within 0.05 % of 0.878233 and J within 0.1 % of 0.84.
- **f.** J stays within 0.033 % of 0.84, the largest error of the fine run.
- **g.** M_irr never falls by more than 0.003 %, as in the fine run, or by the finder's own scatter if that is larger: the difference between levels 9 and 10 at the same output.
- **h.** H_rms in the shell 1.5 < r < 2.4 at t = 49.152 and 98.304 is smaller than in the fine run.

**Passed** if all four are met. A horizon missing on level 9 is a miss. The fine run's numbers are known, this run's are not.

**From t = 98.304 to 399.36: reported, not judged.** The constraint error rose there on both grids, and the reason is not known. Before this longer part, another code runs the same hole at two spacings
(`verification/side-by-side`), and what it shows decides how far this run goes on. The run keeps its last checkpoint at t = 98.304 and can be continued from it.

## 8. Does the dip of J_akv shrink with a finer description of the horizon? Written on 29 December 2026, before the run

**Known:** at t = 9.216 J from the approximate Killing vector (J_akv) is 0.0331 % below 0.84 at a spacing of 0.006 and 0.0326 % at 0.016; J_z on the same surface has no dip, and the Einstein Toolkit, read about z at 0.024, has none
([results](results/README.md)). The residual of the surface is largest in the same row. All surfaces were described by spherical harmonics to l_max = 6. The Author allowed this run on 29 December, although the Toolkit has the hole on one
spacing only (D121): it tests our reading, not the physics.

**The run** (`runs-5/shape.toml`): the fine run's evolution (0.016), the same program (0.16.1, 80a57b2f) to t = 12.288; the surface on level 8 is read four times, with l_max = 6, 8, 10 and 12. Nothing else differs. About 10 minutes of an RTX 4090.

**Read:** d(l) = |J_akv/0.84 − 1| at t = 9.216.

- **Control:** d(6) is 3.26 · 10⁻⁴ to within 0.05 · 10⁻⁴, as in the fine run. If not, nothing is concluded.
- **Yes**, the dip comes from the description of the surface: d(12) is at most half of d(6), and d(8), d(10), d(12) do not grow from one to the next by more than 0.1 · 10⁻⁴.
- **No:** d(12) is at least 0.9 of d(6).
- **Not decided:** anything else, or a horizon that is not found.

Beside it, reported and not judged: J_z, M_irr and the residual for each l_max, and the row at t = 12.288. **No verdict changes:** check f of section 7 stays missed, as its criterion named the reading with l_max = 6. Whatever comes out, no default is changed by this run.

## 9. CCZ4 with κ₃ = 0.5: does Roemer keep the hole? Written on 29 December 2026, 22:50, before the runs

**Known:** with CCZ4 this hole loses mass in Roemer. M_irr has fallen by 3.4 % at t = 101.4 with κ₃ = 1 and κ₁ = 0.02, and by 0.95 % with κ₁/α. The Einstein Toolkit loses it too as soon as κ₃ is 1 (1.07 %), and keeps it with κ₃ = 0.5 (0.016 %).
Alic et al. 2012 (arXiv:1106.2254, section III B) and 2013 (arXiv:1307.7391) say that black holes need κ₃ < 1, or κ₁/α. Roemer had only κ₃ = 1. The key `[evolution.damping] kappa3` is new, written from the 2012 paper.

**The runs**, with the program of the branch that has the key: `runs-6/k3_half.toml` (κ₃ = 0.5), and the control `runs-6/k3_one.toml` (κ₃ = 1). Finest spacing 0.024, data, filling, gauge and edge as in the earlier CCZ4 runs. About 20 minutes each on an RTX 4090.

**Criteria**, for every output to t = 101.376, the horizon read on level 7:

- **Control:** with κ₃ = 1 M_irr falls by 3.4 % from its largest value, to within 0.1 %. If not, nothing is concluded.
- **a.** With κ₃ = 0.5 M_irr never falls by more than 0.1 % below its largest earlier value.
- **b.** At t = 98.304 M_irr is within 0.1 % of the Toolkit's 0.88720, and J within 0.2 % of its 0.83919.

**Passed** if a and b are met. A horizon that is not found is a miss. **What follows:** passed, then Roemer's CCZ4 agrees with the Toolkit's at this spacing, the guide recommends κ₃ = 0.5 for CCZ4 with a black hole, and `roemer check` warns
without it. The default stays 1 either way. Missed: the loss is looked for in our program, beside the Toolkit and at a second spacing, and the warning says to use Z4c.
**Result, 30 December 2026, 00:35: PASSED** ([verdict-4.txt](results/verdict-4.txt), judged once by `judge4.py`, written before the numbers were read). With κ₃ = 0.5 M_irr falls by at most 0.018 %; at t = 98.304 it is 0.88689, 0.035 % below the Toolkit's, and J is 0.83915,
0.005 % below. The control loses 3.38 %. On level 8 the largest fall is 0.021 %, on the coarser level 6 0.88 %. Program: commit 31db9b5c, one RTX 4090, 11 minutes each, the Toolkit's fine run on the processor beside them.

Not answered by these runs: whether it holds at another spacing and for longer times, and why ours loses three times as much as the Toolkit with κ₃ = 1.

## 10. CCZ4 with κ₃ = 0.5 on a finer grid and four times as long. Written on 30 December 2026, 02:41, before the runs

Section 9 was one grid (0.024) and t = 101. Two runs with the same program and κ₃ = 0.5: `runs-6/k3_fine.toml`, finest spacing 0.016, to t = 101.376, and `runs-6/k3_long.toml`, 0.024, to t = 399.36. Horizon on level 7 (boxes of the same size on both grids).
The numbers to compare with are those of Z4c on the same grids (sections 6 and results/README.md).

**Criteria**, for every output; a horizon that is not found is a miss:

- **c. Fine:** M_irr never falls by more than 0.018 % below its largest earlier value (as much as on the coarse grid); at t = 98.304 it is within 0.05 % of Z4c's 0.887467, and J within 0.1 % of 0.84.
- **d. Long:** M_irr never falls by more than 0.3 % below its largest earlier value (Z4c: 0.18 %), and J stays within 0.9 % of 0.84 from t = 25 on (Z4c: 0.59 % at the end).

**What follows:** met, then the guide says so and names the longer time and the second grid. Missed, then the guide names what was lost, `kappa3 = 0.5` stays the advice only up to t = 100M, and the same run is made with the Toolkit before any cause is looked for.

**Result, 30 December 2026, 03:59: c and d met** ([verdict-5.txt](results/verdict-5.txt), judged once). Fine: M_irr falls by at most 0.0003 %, and at t = 98.304 it is 0.887606, 0.016 % above Z4c's; J is 0.84033, 0.039 % above 0.84.
Long: M_irr falls by at most 0.073 %, less than Z4c's 0.18 % on this grid. J rises slowly after t = 150 and is 0.46 % too large at most, near the end, where Z4c's was 0.59 % too small. The constraint error grows after t = 290, as it does with Z4c.
One RTX 4090, 40 minutes for the fine run and 37 for the long one, the Toolkit's run on the processor beside them.

## 11. The hole at 0.006 again, to t = 399, with both faults repaired. Written on 2 January 2027, 12:35, before any run of it

**Why again.** The run of section 7 missed its criterion f: J at t = 9.216 is 0.0331 % off, and 0.033 % was allowed. Two causes are known since:

- **The reading of the spin.** The surface was described by spherical harmonics to l_max = 6, too few while the hole settles. On the fine run (0.016) the same dip is 0.0326 % with 6 and 0.0009 % with 12 (section 8).
- **The constraint error that grows after t = 200** on the two coarser grids. Coarse points next to the edge of a finer box were not given its values. With `join_uncopied = 0` the error stays level at 0.024 and at 0.016
  ([side by side](https://github.com/ncnielsen/roemer/blob/25c1fee9/verification/side-by-side/fuka-hole/PLAN.md), section 28). This run, at 0.006, has not been that far.

**The run** (`runs-7/`): data, filling, gauge, grid, edge and time step of section 7, from the start to t = 399.36. Two things differ: the judged horizon is read with l_max = 12 (beside it with 10 and, as before, 6), and the joins.
The joins take all three of the other program's choices (`hole006_three.toml`) if the run R19 at 0.016 meets its criterion, and the one change (`hole006_one.toml`) if it does not. R19 ends about 13:05 and is not read at the time of writing.
The grid fits the card only in blocks, where the new switches are refused today. They are made to work there first, with the same bits as in one piece; no run begins before that is tested.
**Changed before the run, 2 January 2027, 13:31:** a rented RTX 5090 has 32 GB and holds the grid in one piece (25.3 GB), so the run does not wait for the blocks. The run files lose `block_points`, which changes no number. Program: 79cc1710, that of R19, built on the rented computer.

**Before the judged run:** the trial to t = 0.768, as in section 7.

**Criteria**, the horizon read on level 9 with l_max = 12:

- **e.** At the start M_irr within 0.05 % of 0.878233 and J within 0.1 % of 0.84, as in section 7.
- **f.** J stays within 0.033 % of 0.84 at every output **to t = 399.36**. The limit is that of section 7; there it held to 98.
- **g.** To t = 98.304 M_irr never falls by more than 0.003 %, or the finder's own scatter between levels 9 and 10 if that is larger, as in section 7. To the end it never falls by more than in the run at 0.016 with the same joins; that number is written here before this run begins.
  **Written in on 2 January 2027, before the run:** R19 (0.016, all three joins) met its criterion, g = −0.004, so this run takes all three. In R19 the largest fall of M_irr over the whole run, read on level 7 as in that check, is **0.013 %**, and that is the limit.
- **h.** H_rms in the shell 1.5 < r < 2.4 at t = 49.152 and 98.304 is smaller than in the fine run of section 7 (4.2 · 10⁻⁵ at both).
- **i.** The constraint error does not grow late: g = ln(mean H_rms over t = 350–400 / mean over 200–250) is below 0.22, the limit of the side-by-side plan.

**Passed** if all five are met; a horizon missing on level 9 is a miss. By then it is passed with options, and the row tells the miss of section 7 and what the defaults give.
**What is known beforehand, told openly:** the dip at 0.016 with l_max = 12, the level constraint error at 0.016 and 0.024, and everything of section 7's run. Neither change was tuned on this grid, and no limit is looser than before.
**Stopped early** if the horizon is lost, or if e or f is missed in the first 15M: then the run cannot pass, and the rest would only cost money. A miss later does not stop it, as i is wanted in any case. No second run with other settings is made to save a miss.
**A second run in the generalized harmonic formulation (D166)?** No: the question is about this formulation's reading and joins, and the data's gauge is that of moving punctures.
**Where:** a rented RTX 5090 at $0.69 an hour, 35 to 41 hours, at most $30 (allowed by the Author on 2 January 2027). Saved every 30 minutes. Film: |H| in the plane that contains the spin.
**Prediction:** e 97 %, f 75 %, g 80 %, h 90 %, i 70 %; all 50 %.

**Trial, 2 January 2027, 14:30:** to t = 0.768 in 362 s, 25.6 GB on the card. Horizon found on levels 8, 9 and 10, spin 0.83990 on level 9. One coarse step took at most 289 s, so the whole run would take about 43 hours, about $30. The rented computer stops at 08:30 on 4 January, 42 hours after the start. If the run has not ended by then, its last part is run from the saved state in blocks on the RTX 4090, where the same bits are expected and checked on a stretch that both have computed.
**Begun:** 2 January 2027, 14:31:50, with all three changes.
