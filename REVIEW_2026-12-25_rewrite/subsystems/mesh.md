# Mesh (refinement, moving boxes, regridding)

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.

Commit reviewed: `343083a0`. Paths are relative to the repository root. Probes, logs and tables: `evidence/mesh/` (`probe1` interface accuracy, `probe2` boxes, `probe3` timing; `out_*.txt` the outputs).

**In short.** The box arithmetic is right: no broken nesting, overlap or misplaced value in thousands of random moves, merges and regrids. Three things around it are not: boxes that merged never part again (MSH-1), an adaptive run can start without its finest level (MSH-2), both without a message; and the interface is not fourth order in time (MSH-3, MSH-4). The last one is a cap on convergence, **not** a likely cause of the failed checks: at the resolutions the runs use it costs at most a factor 2 of an error that is itself about 20 times below the coarse grid's own. Curing it has a second use: it makes the smaller restriction margin affordable that stops the trapped short waves (MSH-10). On the processor a third to a half of a refined step is a serial band fill that can be 12 times faster to the same bits (MSH-5).

## Read

**In full:** `solver/src/mesh/{mod.rs, refinement.rs, refinement_tree.rs}`, `solver/src/mesh/refinement_tree/adaptive.rs`, `solver/src/convergence.rs`, `solver/src/analysis/sphere.rs`, `solver/src/run/systems/{tree.rs, vacuum_tree.rs, single_grid.rs}`, `solver/src/run/runner/reach.rs`, `gpu/src/{refine.rs, refine_tree.rs, refine.cu, band.cu}`, `gpu/src/refine_tree/parts.rs`, `solver/src/hydro/fluid_tree.rs`, `solver/src/hydro/prolong_fallback.rs`.

**In part:** `solver/src/run/runner.rs` (layout, regrid, checks), `solver/src/run/runfile.rs` (`[grid.adaptive]`, `[grid.chains]`), `solver/src/spacetime/z4c_grid.rs` (right-hand side driver, step), the earlier reviews (science review: cause (c), S-4; code review: C-18 to C-42), the project's own study of trapped short waves (branch `diag/short-waves-0.14`).

**Not read:** `solver/src/spacetime/gh/tree.rs` (its own copy of the band fill), `gpu/src/multi/*`.

## Findings

### MSH-1. Boxes that merged never part again: two holes that move apart after a close passage lose their fine levels without a message

- Severity: high (wrong run in a supported but less common case: eccentric orbits, fly-bys, grazing collisions)
- Evidence: RUN. `probe2`, `out_boxes.txt` and `out_boxes2.txt`
- Where: `solver/src/mesh/refinement_tree.rs:93` (`mean_inside`), `:461-490` (`plan_follow`), `:643-700` (`merge_overlaps`, `merge`). There is no function that splits a box. Also on `main`: yes.
- What happens. Input: `puncture_layout(41, 21, 1.0, 5 levels, chains from level 2)`, holes at x = -3 and +3, half separation 3.0 to 0.4 and back to 4.2 in steps of 0.2, `follow(2, ..)` after each. Expected: finest level 4 at each hole all the time, or an error. Actual: level 4 down to 0.4 and back to 1.2, level 3 at 2.0, level 2 from 2.8 on; one box per level, `Ok` every time. The spacing at the holes is then four times too coarse.
- Random walks reproduce it: 3 holes lost their finest box silently in 47 random layouts (2820 updates).
- Why it matters: the merged box follows the mean of the holes inside it (`mean_inside`). When both leave, it stays where it is. The track goes on, on the coarser level, and nothing in the output says so.
- Proposed change: (a) now: an error, or at least a note and an output column, when a followed object is not on the finest level it started on. (b) in a rewrite: derive the boxes from the objects at every coarse step (each object asks for its cube on each level; overlapping cubes are joined for this step only), as `[grid.adaptive] puncture_points` already does. That parts boxes by itself. (a) changes no result, effort S; (b) changes refined golden cases with a merger, effort M.

### MSH-2. An adaptive run with many levels starts without its finest level at the holes, and neither `roemer check` nor the run says so

- Severity: medium
- Evidence: RUN with the runner's own `runfile::parse`, `check_layout` and `build`. `probe2`, `out_last.txt`
- Where: `solver/src/run/runner.rs:171-193`: the loop `for _ in 0..4 { regrid_run(..) }` before the data are set. One pass can add at most one level where no box was (tags are looked for only on boxes that exist, `adaptive.rs:379-430`). Also on `main`: yes.
- What happens. Input: spacing 2, 41 points, 8 levels, `adaptive = true`, `criterion = "none"`, `puncture_points = 17`, holes at x = -10.03 and +10.03. Expected: level 7 at both holes. Actual: `check` says Ok; level 6 at both holes; the only box of level 7 is an empty one left at the origin (boxes per level 1, 1, 1, 3, 3, 3, 3, 1). With 6 or 7 levels the layout is complete. With the holes nearer to the edge fewer levels are enough to miss it: 7 levels, 41 points, hole at 45 % of the half-width needs five passes.
- Why it matters: the first regrid of the run (4 coarse steps later) then makes the finest box by interpolating coarse data across a puncture, where the initial data could have been evaluated exactly.
- Proposed change: loop until a pass changes nothing, with the number of levels as the limit, and an error if a tagged object is not covered on the finest level. No golden case changes unless it needed a fifth pass. Effort S.

### MSH-3. The refinement interface is not fourth order: the signal it reflects falls at order 2 to 3 when the grid is refined

- Severity: medium (accuracy cap, no wrong run at today's resolutions)
- Evidence: MEASURED. `probe1`; `out_1d_in.txt`, `out_1d_out.txt`, `out_2d_round.txt`, `out_2d_30.txt`, `out_1d_gauge.txt`
- Where: `solver/src/mesh/refinement.rs:104-134` (4-point interpolation in space, quadratic in time), used at every Runge-Kutta stage (`:156-180`, `solver/src/mesh/refinement_tree.rs:323`). Also on `main`: yes.
- How measured: own Berger-Oliger driver with the program's stencils (dissipation 0.1, Courant number 0.25, ratio 2, restriction margin 6). A pulse of width w starts in a fine box and leaves it; what stays in the box is the reflected signal, in units of the pulse. H is the parent's spacing. w/H = 4, 8, 16, 32 is about 18, 36, 71, 142 parent points per wavelength.

  | band filled by | w/H = 4 | 8 | 16 | 32 | order at the end |
  |---|---|---|---|---|---|
  | quadratic in time, 4 points (now) | 2.4e-4 | 1.5e-5 | 2.0e-6 | 3.7e-7 | 2.4, falling |
  | quadratic in time, 6 points | 2.3e-4 | 1.4e-5 | 1.9e-6 | 3.7e-7 | 2.3, falling |
  | dense output of the parent's RK4, 4 points | 2.1e-4 | 9.4e-6 | 6.7e-7 | 6.4e-8 | 3.4 |
  | dense output of the parent's RK4, 6 points | 2.0e-4 | 8.4e-6 | 4.9e-7 | 3.0e-8 | 4.0 |
  | cubic Hermite, 6 points | 2.0e-4 | 8.4e-6 | 4.9e-7 | 3.0e-8 | 4.0 |
  | 24 more points per side, nothing interpolated in time, 6 points | 8.4e-4 | 1.1e-5 | 5.2e-7 | 3.1e-8 | 4.1 |
  | for scale: the coarse grid's own error over 16 widths | 5.5e-3 | 3.7e-4 | 2.3e-5 | 1.5e-6 | 4.0 |

  Other tests, today against dense output with 6 points, columns 4, 8, 16: round pulse in two dimensions 2.5e-5, 1.8e-6, 2.3e-7 (order 3.0) against 2.1e-5, 9.2e-7, 5.4e-8 (4.1); lapse pulse of height 0.1 with the program's full right-hand side (`Z4cGrid::rhs`, all 22 fields, one dimension), error of the lapse 3.0e-5, 2.5e-6, 4.6e-7 (2.4) against 2.7e-5, 1.2e-6, 6.3e-8 (4.2).
- **Gain at the resolutions the runs use: small.** Waves in the outer levels have 6 to 20 points per wavelength (w/H of 1.5 to 4.5): gain 1.2 at most. Next to the finest boxes of the R1 binary the fields vary over about 10 parent cells: gain about 2. In two dimensions (pulse at 30 degrees through a square box, w/H = 2, 4, 8) the error in the box is the same for all schemes within 5 % (4.7e-5 now, 4.9e-5 with the better one, 7.1e-5 for the coarse grid alone). So cause (c) and S-4 of the science review of 24 December, the interface as a reason for failed checks, are **not supported** by this measurement. Not measured: a hole, three dimensions, many faces for a long time.
- **Feeding the solution instead of the Runge-Kutta stage values costs nothing measurable.** Dense output (solution values at the stage times) and true stage values made from k1..k4 (the construction of McCorquodale and Colella 2011 and of Mongwane, arXiv:1504.07609) give the same reflection to 1 %. The mismatch shows only when the band is given exact data: order 2 instead of 5 beside the face (2.5e-8 against 1.4e-9 at w/H = 32). The loss of order comes from the quadratic in time.
- Proposed change, the smallest one: keep k1..k4 of the parent step and fill the band with old + dt (b1 k1 + b2 (k2 + k3) + b4 k4), b1 = c - 3c²/2 + 2c³/3, b2 = c² - 2c³/3, b4 = -c²/2 + 2c³/3, c the fraction of the parent step (0, 1/4, 1/2, 3/4, 1). The same kernel sums five states instead of three; 4 points in space give nine tenths of the gain, 6 points the full order. It needs no older state, so MSH-4 goes away with it. Memory: only the parent points that the bands read are needed, for a child of 45 points 12 % of a parent box of the same size (18 % with 6 points), so four slopes there cost less than the whole older state per child kept today. All digests of refined runs change. Effort M (processor, card, several cards, the generalized harmonic copy).

### MSH-4. Every move of a box drops the time history of the boxes inside it; with that the interface converges at first order

- Severity: medium (same scale as MSH-3; it affects every run with moving boxes)
- Evidence: MEASURED. `probe1`, `out_1d_out_reset.txt`; how often: `probe2`, `out_boxes.txt`
- Where: `solver/src/mesh/refinement_tree.rs:594-611` (move), `:661` (merge), `solver/src/mesh/refinement_tree/adaptive.rs:561` (every box a regrid makes or moves, even when its parent did not change). Without the oldest state the next parent step falls back to a straight line in time (`solver/src/mesh/refinement.rs:108-111`). Also on `main`: yes.
- What happens (same test and units as MSH-3):

  | history dropped every | w/H = 4 | 8 | 16 | 32 | order at the end |
  |---|---|---|---|---|---|
  | never (fixed boxes) | 2.4e-4 | 1.5e-5 | 2.0e-6 | 3.7e-7 | 2.4 |
  | 32 parent steps | 2.3e-4 | 1.8e-5 | 5.9e-6 | 3.1e-6 | 1.0 |
  | 16 parent steps | 2.3e-4 | 2.3e-5 | 1.3e-5 | 6.0e-6 | 1.1 |
  | 4 parent steps | 2.5e-4 | 4.1e-5 | 1.9e-5 | 9.2e-6 | 1.0 |
  | every step | 4.4e-4 | 1.5e-4 | 7.4e-5 | 3.7e-5 | 1.0 |
  | dense output, 6 points (needs no history) | 2.0e-4 | 8.4e-6 | 4.9e-7 | 3.0e-8 | 4.0 |

- How often in a binary (layout of `binary_r1.toml`, 200 coarse steps on a circle): the boxes of level 5 (counted from 0) move in 148 of 200 coarse steps at speed 0.18 and in all 200 at speed 0.33. That makes 2.3 % and 3.1 % of the parent steps linear for level 6: one in 43 and one in 32, the second row of the table.
- Why it matters: one linear step in 32 costs 1.2 times at w/H = 8, 3 times at 16 and 8 times at 32. At w/H = 32 the reflection is then twice the coarse grid's own error (1.5e-6): refining such a run further stops paying at the interfaces.
- Proposed change: MSH-3's scheme. As a stopgap keep the history: a move shifts the parent by whole cells, so the older state of the overlap is still right and only the new layer needs interpolation; a regrid that leaves the parent alone need not drop it.

### MSH-10. Dense output in time would also remove the accuracy price for which the cure of the trapped short waves (restriction margin 4) was dropped

- Severity: medium (a known limitation of 0.15 that has a likely remedy)
- Evidence: MEASURED on the linear wave equation. `probe1`, `out_1d_out.txt`, `out_1d_in.txt`, `out_3d_trap.txt`. Not shown on the full equations.
- Where: `solver/src/mesh/refinement.rs:22` (`RESTRICT_MARGIN = 6`) together with `:104-134`. Also on `main`: yes. Related: the study on branch `diag/short-waves-0.14`, which found that margin 4 stops the growth in a flat box but raises two of eight errors by 15 and 16 % (its mark was 10 %).
- What happens. (a) Price of margin 4 against margin 6, reflected signal at w/H = 4, 8, 16, 32: with today's quadratic -16 %, +43 %, +80 %, +100 %; with the parent's k1..k4 and 6 points -34 %, -7 %, -2 %, 0 %. With margin 4 the band reads a parent point that restriction has just replaced; the quadratic runs through that jump, the slopes do not.
  (b) Long run in three dimensions, noise in a box of 25 points inside 25 points twice as coarse, dissipation 0.1, plain scalar wave, rate of the short waves per unit time over t = 160 to 320:

  | | margin 4 | margin 6 | margin 10 |
  |---|---|---|---|
  | quadratic (now) | -0.0116 | -0.0027 | **+0.0010** |
  | dense output, 4 points | not run | -0.0029 | not run |
  | stage values from k1..k4, 6 points | -0.0112 | not run (dense output, 6 points: -0.0024) | not run |

- Why it matters: the order of the margins is the one the project found with all 22 fields (-0.014, +0.005, +0.015). So the trap that keeps or feeds these waves is a property of the box and its copy back, not of Z4c, and can be studied with two fields in a minute. The better interpolation in time neither helps nor harms it (same rates), so it is safe in this respect; and it makes margin 4 affordable.
- Proposed change: judge dense output and margin 4 **together**, with the project's own flat-box test and its eight errors. Effort S after MSH-3.

### MSH-5. On the processor the band fill is serial and takes a third to a half of a refined step; the same bits come 12 times cheaper

- Severity: medium (speed only)
- Evidence: MEASURED, processor time of one thread, best of 5 (the 4th of 5 within 11 %, at 81 points 33 %), because the machine was shared. `probe3`, `out_perf.txt`
- Where: `solver/src/mesh/refinement.rs:104-134` (three nested serial loops; the weights are computed again for every point, field and time level). C-23 of the code review of 24 December named it; here are the numbers. Also on `main`: yes.
- What happens, milliseconds per call for a box of n points:

  | n | right-hand side | band fill now | weights once per axis, all fields together | serial share of a step, 1 thread | the same on 4 threads (computed) |
  |---|---|---|---|---|---|
  | 33 | 53 | 48 | 4.0 | 47 % | 78 % |
  | 45 | 165 | 102 | 8.0 | 38 % | 71 % |
  | 65 | 574 | 221 | 17 | 29 % | 62 % |
  | 81 | 1190 | 444 | 36 | 30 % | 63 % |

  The last column assumes that the right-hand side scales perfectly and the rest not at all. Restriction (a vector per point) is below 0.2 % of a step and does not matter. Updates and copies are 0 to 8 %.
- Whole coarse step, three levels of 33 points, `RefinedTree::step` against the same scheme with a parallel fill, updates and copies: 5.07 s against 2.99 s of processor time on one thread, 1.70 times faster, **identical bits** after seven steps.
- Proposed change: replace the loop body (about 40 lines). No result changes. By the same model a step on 4 threads gets 2.2 (81 points) to 4.3 times (33 points) faster. Effort S.

### MSH-6. With the default settings an adaptive run lets a moving object out of its fine levels between two regrids

- Severity: medium (adaptive runs with 4 levels or more)
- Evidence: RUN. `probe2`, `out_boxes.txt`
- Where: `solver/src/mesh/refinement_tree/adaptive.rs:146` (buffer 2, counted in parent cells of each level), `solver/src/run/systems/vacuum_tree.rs:628` (regrids only at coarse steps), `solver/src/run/runfile.rs:1619` (`every = 4`). Also on `main`: yes.
- What happens: between two regrids an object at speed v crosses v·every·C·h0 = v·h0 at the defaults. The buffer on level l is 2 h0/2^(l-1). A region of ±3 cells about a centre moving at speed v was tagged on each level. Expected: it stays covered until the next regrid. Actual share of the coarse steps in which it sticks out of its boxes:

  | speed | level 1 | 2 | 3 | 4 |
  |---|---|---|---|---|
  | 0.1 | 0 | 0 | 0 | 0 |
  | 0.3 | 0 | 0 | 4 % | 48 % |
  | 0.5 | 0 | 0 | 0 | 50 % |
  | 1.0 | 0 | 0 | 50 % | 98 % |

- Proposed change: regrid each level at its own steps (as Berger and Oliger do), or at least let `roemer check` compare v·every·C·h0 (v = 1 for waves, a typical 0.5 for holes) with the buffer of the finest level and say what to raise. Effort S for the check, M for the regrid per level.
- Related: an object that appears outside the existing boxes gets one more level per regrid, so 6 levels take 24 coarse steps. In 720 random regrids 39 tagged centres had no finest box and the report of the regrid (`clipped`) did not count them.

### MSH-7. A refined box of 9 points, the default smallest size, has no effect on the solution of its parent

- Severity: low
- Evidence: RUN. `probe2`, `out_boxes.txt`. Input: 25 points with a box of 9 points inside, 4 steps of a lapse pulse. Expected: the coarse values under the box improve. Actual: not one coarse value differs from the run without the box (0 of 343750). With 13 points 278233 values differ.
- Where: `solver/src/mesh/refinement.rs:22` and `:142`: copied back are the points 6 to n - 7, none for n = 9, one for n = 13. Default `min_box = 9` in `solver/src/mesh/refinement_tree/adaptive.rs:146`, smallest allowed 9 in `solver/src/run/runfile.rs:1590` and `:1631`. Also on `main`: yes.
- Why it matters: such a box costs time and improves nothing except what is read directly from it.
- Proposed change: smallest size 17, or a warning. Changes the golden case `adaptive` if it makes such boxes. Effort S.

### MSH-8. Tolerances in the box tests are absolute (1e-12): exact fits are refused at random once coordinates exceed about 10^4

- Severity: low (no run in the repository is that large)
- Evidence: RUN of the same arithmetic. `probe2`, `out_boxes.txt`: a child exactly at the allowed margin was never refused up to a half-width of 10^4, in 67 of 400 cases at 3·10^4 and in 31 of 400 at 10^5.
- Where: `solver/src/mesh/refinement.rs:99`, `solver/src/mesh/refinement_tree.rs:54`, `:112`, `:173`. Also on `main`: yes.
- Proposed change: count boxes in integers (see the rewrite notes). As a stopgap a tolerance of 1e-6 cells. Effort S.

### MSH-9. When boxes merge, a point in the interpolated edge of box a and inside box b takes a's value

- Severity: low
- Evidence: READ. `solver/src/mesh/refinement_tree.rs:697`
- It can only happen when the boxes overlap by more than 3 fine cells at the first check, which the finest levels allow (they move several cells per coarse step). The value is then the parent's cubic interpolation instead of the evolved one: once, on a few planes.
- Proposed change: take the box in which the point lies deeper. Effort S.

## Checked and found right (a rewrite must keep these)

- **Box arithmetic.** 47 random chain layouts with 2 to 4 holes, 2820 updates, 22 merges, and 720 random regrids, spacings 2, 1, 0.8, 1/3, 0.3 and grid centres off the origin: every box stays 4 parent cells inside its parent, on its points, and no two boxes of a level overlap. All fields were a tri-cubic polynomial; after every move, merge and regrid each point still had its value to 1.1e-14. (Coverage: most random layouts, 253 of 300, were refused by the program because a joined box did not fit; merges of three boxes at once were rare.)
- **Regridding does not depend on the number of threads**: 1 against 2 threads, same boxes, same bits, 60 cases.
- **A hole faster than its box is not lost in silence**: with 8 to 10 levels and speeds of 0.3 and 0.5 `follow` stops with "a box of level .. would leave its parent" and names the level to enlarge. (Suspicion refuted.)
- **With smooth fields the interface keeps order 4 up to w/H = 8**, in one and two dimensions and with the full equations.
- **The restriction margin.** My numbers agree with the project's own study: margin 4 reflects less at w/H = 4 (2.0e-4 against 2.4e-4) and more at 16 (3.5e-6 against 2.0e-6). With dense output the margin makes no difference above w/H = 16 (4.8e-7, 4.9e-7, 5.3e-7 for 4, 6, 10), so MSH-3's scheme would make the smaller margin, which stops the growth of trapped short waves on flat space, free of its price there. See MSH-10.
- Quadratic weights are the Lagrange weights for the nodes -1, 0, 1; with margin 4 cells to the parent's edge and restriction from point 6 a band never reads the parent's own band nor a restricted point (READ).
- The order move, reset, restrict and the arithmetic are the same in the processor and card versions; checkpoints keep the older states and give them the parent's size (READ).
- The step, band fill and restriction of the program were rebuilt from their text in `probe3`: same bits as `RefinedTree::step`.

- **Quasi-circular inspirals are not touched by MSH-1.** On the inner levels of the R1 layout (45-point chains) circular orbits with separation 8.4 to 7.2 and 6.51 to 5.4 (1.5 turns, mass ratio 1) and 8.4 to 7.2 (mass ratio 2) merge the level-4 boxes, go on without an error and keep both holes on the finest level: the program makes the joined box large enough for the whole rotation (`out_spiral.txt`). What that costs: see Performance.
- The project's ignored test `pulse_through_the_interface_converges`, repeated in `probe2`, gives its recorded numbers (1.59e-4 to 6.52e-6, order 4.60).

## Tests: what they would not catch

Run by default in `solver/src/mesh/`: 14 tests, all of bookkeeping (cubics stay exact, nesting, one chain equals `Refined` bit for bit, planned moves equal `follow`, merged boxes still fit after a rotation, clustering). They are good and should be kept. All four tests of accuracy are ignored by default (`moving_box_converges`, `pulse_through_the_interface_converges`, `two_boxes_converge_to_a_uniform_grid`, `moving_feature_converges`; VER-11 and VER-14).

| change to the program | what the tests say |
|---|---|
| drop the older state before **every** step (linear in time everywhere) | MUTANT |
| holes that merge and part (MSH-1) | no test moves followed objects apart again |
| a layout that needs five passes (MSH-2) | no test found; the adaptive run-file test has 3 levels |
| regrid interval too long for the speed (MSH-6) | `boxes_follow_a_moving_feature_by_regridding` regrids often enough for its speed (read) |

The golden digests notice every change of a bit, but they record today's scheme, right or wrong. All convergence tests measure at w/H of 2 to 4 with a threshold of order 3, where even a straight line in time shows order 4 (table of MSH-4: the difference begins at w/H = 8).

Worth adding: the one-dimensional reflection test of `probe1` (w/H = 16 and 32, about 10 seconds, no dependency on the full equations); approach and part with the finest level asserted at every object after every `follow`; tagged region covered at every coarse step for given speed, interval and buffer.

## Rewrite notes

**What is there now.** Two trees on the processor (`Refined`, one box per level, 521 lines, no run uses it; `RefinedTree`, 1059 lines, plus 948 lines of regridding), a third for the fluid (1602 lines) and a fourth with its own band fill for the generalized harmonic system; two more on the card (631 and 1053 lines) and one for several cards. Each has its own band fill, restriction and recursion (C-24, C-28, C-29). Boxes are cubes with a centre in floating point.

**What today's shape costs**
- Cubes only: two boxes that touch become one cube around both. In R1 the level-4 boxes join after a twelfth of an orbit; one box of 97 points replaces two of 45, 5.0 times the points on that level and, by counting points and steps, 1.4 times the work of the whole coarse step for the rest of the run (`out_spiral.txt`).
- Floating-point centres: tolerances (MSH-8), exact comparisons of centres (`refinement_tree.rs:536`, `fluid_tree.rs:1466`, `reach.rs`), sums that accumulate at every move. No fault found from them, but every new function has to think about it.
- Boxes with a history (which boxes joined, which moved): MSH-1 and MSH-4 are both faults of state that could be computed from the objects' positions.
- Boxes move by one parent cell, so on fine levels at every coarse step.

**What I would build**
1. *One mesh, separate from the physics.* Levels, blocks, neighbours, parents, who fills what from where. A field group says: number of components, centring (points, cells, faces), interpolation operator, restriction operator, flux registers or not. Vacuum, fluid, generalized harmonic, scalar-Gauss-Bonnet and scalar fields then differ only in field groups and right-hand sides.
2. *Fixed-size blocks per level, with time steps per level* (say 16 cubed points), in place of one array per box. A level is a sorted list of integer block coordinates; a block's place is integer times spacing, so there are no tolerances. The refined region is the union of the blocks that some object or criterion asks for: boxes part by themselves, no cube around two holes, moves happen every 8 parent cells and touch only new blocks, a block that stays keeps its history. The block is also the unit for memory, for several cards, for streaming from main memory and for checkpoints, which today are four different cuts of the same boxes.
3. *Not a pure octree with one time step for all.* R1 has 28 million point updates per coarse step with steps per level; with the finest step everywhere it would be 171 million (counted).
4. *Bit-for-bit rule.* A point's value must depend only on its integer place and level: ghost points are copies, sums (fluxes, norms) go per block and then over blocks in list order. This is what makes one card, many cards and the processor equal without extra tests per combination.
5. *Interface in time from the parent's k1..k4* (MSH-3), stored only for the blocks that border finer ones; no older state anywhere, so nothing to drop, save or restore.
6. *Layout as a pure function*: positions, radii per level, tags, old layout (only for hysteresis: refine inside R, coarsen outside 1.2 R) to new layout. Initial layout: the same function, until nothing changes (MSH-2). Each level at its own steps (MSH-6).
7. *Ghosts*: gather 22 cubed points into a scratch block for the right-hand side instead of storing ghosts (stored ghosts would cost 2.6 times the memory at 16 cubed). The gather needs measuring on a card.

**Smallest change that makes the interface fourth order in time**: the formula in MSH-3, 5 states in the kernel that sums 3 today, and deleting `older`. Nothing else in the recursion changes.

**Rules to keep**: ratio 2; 4 parent cells between a box and its parent's edge; the parent's step first, then two child steps, then restriction, then (at coarse steps) moves; restriction never into points the next band reads; values at coinciding points copied, not averaged (metric) and volume means with flux registers (fluid).

## Performance

- MSH-5 has the numbers. For the R1 layout on 4 threads they add up (computed from the per-box times, perfect scaling of the right-hand side) to a coarse step 2.9 times faster with a parallel band fill.
- Joined cubes: 1.4 times the work of a coarse step in R1 (counted, see the rewrite notes).
- MSH-3's scheme sums 5 states instead of 3, about 1.7 times the fast fill (4 points), so 5 to 13 % of a right-hand side at 81 to 33 points per box. With 6 points about 4.5 times: 14 to 34 %. Computed from the measured fast fill, not run.
- On the card nothing was measured (no card). Boxes move through the processor in star trees (C-27); by the count of MSH-4 that is at nearly every coarse step for the two finest levels of a binary.

## Not checked, open questions

- **The tree on the card against the processor (task 4) was read, not run.** Same for the flux registers of the fluid tree and for restoring a checkpoint in the middle of a history.
- `solver/src/spacetime/gh/tree.rs`, `gpu/src/multi/*`: not read.
- The interface with a hole near it, in three dimensions, over long times. MSH-3 was measured with smooth pulses.
- MSH-10 was shown for a scalar wave, one box size and one set of random numbers; the flat-box test with all 22 fields was not repeated with the new scheme (11 minutes per run on an idle machine).
- Three boxes joining in one update, and boxes of different parents, were rare in the random runs.
- Timings with 2 and 4 threads: the machine was too busy (load 17 to 20 on 4 cores); the shares for 4 threads are computed.
