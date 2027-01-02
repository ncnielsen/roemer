# Stage S3, second part: one moving black hole with Einstein's equations on shell and box (criterion C1)

Plan, written 1 January 2027 by an AI assistant for the Author, **before any code for it**. The part at rest met its criteria on four grids ([`results/shells_s3/README.md`](../results/shells_s3/README.md)).
Research crate only; the solver is called, not changed. **[guess]** marks an expectation. Nothing in the sections on criteria, controls and stopping rules is changed after a judged run.

## The question

Does the shell carry a hole through the box at speeds 0.1, 0.3 and 0.5 when the spacetime itself is evolved? This is criterion C1 of [`plan.md`](plan.md), Section 2. The model problem of stage S2 moved a hole at up to 0.3, but that hole was prescribed, was not contracted, and its equation on the shell was the one at rest.

## The exact solution

Both holes are stationary in their own rest frame, with coordinates X = (γ(x − vt), y, z) and γ = 1/√(1 − v²). The metric in the box's frame is the Lorentz transform of the one at rest. The motion is along x; the spin is along z; the plane z = 0 stays a mirror.

| | Hole | Gauge source H_a | Used for |
|---|---|---|---|
| K | Kerr–Schild, mass 1, spin 0.7 (as E6 at rest; the harder case) | −Γ_a of the exact solution, carried along with the hole: H_a = −(2M/Σ) l_a with Σ = r² + a²z²/r² | C1 |
| H | Schwarzschild in harmonic coordinates (Cook & Scheel 1997, PRD 56, 4775): with s = 2M/(r + M), g_tt = −(1 − s), g_ti = s² n_i, g_ij = (1 + M/r)² (δ_ij − n_i n_j) + (1 + s)(1 + s²) n_i n_j; horizon at r = M | exactly 0; the boosted solution is harmonic too | the repeat of our failed check, speed 0.1 |

Metric, first derivatives and H_a with its first derivatives are computed from formulas, not from differences, because the box needs them anew at every stage. The formula for H_a was derived for this plan; a test compares it with the solver's own `gh::data::fields` before it is used.

## The motion

- **Shell.** Its points are fixed in X: six patches at R = |X| from the inner to the outer edge. In the box they lie at x = vt + X/γ, Y, Z, so cut-out, edges and horizon are contracted along the motion exactly as the hole is. On the shell the exact solution does not depend on time. The velocity is prescribed; the shell is not steered.
- **Advection.** The fields stay g_ab and Q_ab = ∂_t g_ab at fixed x, with inertial Cartesian components. At a fixed point of the shell the time derivative is ∂_t + v ∂_x, so **v ∂_x g and v ∂_x Q are added** to the right-hand side, with the same centred differences. First and second derivatives get the factor γ from ∂X/∂x.
- **The shift term** (variant W1) keeps the box's shift β, not β + v: for short waves the advection only adds an imaginary part to the growth rate, and the term must cancel (β·∂)²g taken once as a second difference and once as two first ones. Test F0 checks this.
- **Inner edge.** As at rest: three extrapolated layers, no condition. The speed of the slowest signal relative to the moving, contracted edge, inwards, by `tools/shell_design.py` and the same formula for H:

| Inner edge | v = 0 | 0.1 | 0.3 | 0.5 | a round edge at 0.5 |
|---|---|---|---|---|---|
| K, spin 0.7, R = 1.3 | 0.087 | 0.085 | 0.076 | 0.064 | 0.004 |
| H, R = 0.6 | 0.098 | 0.096 | 0.086 | 0.070 | – |
| K, R = 3.0 (control) | −0.225 | −0.225 | −0.222 | −0.211 | – |

- **Radii.** K: inner edge 1.3, cut 2.0, outer edge 2.55, as at rest. H: 0.6, 1.3, 1.85, the same thicknesses. The ring between 1.5 and 2.4 in which H is judged then lies wholly in the box.
- **Box points.** At the start of a step a point is *evolved* if R ≥ cut, a *ghost* filled from the shell if cut − 3γh ≤ R < cut (γ because a stencil along x reaches 3h in x and so 3γh in X), else *unused*. This division is kept for the whole step; ghosts on both grids are interpolated at every Runge–Kutta stage at the positions of that stage.
- **Release.** After the step all ghosts are filled at the new time under the old division; then the new division is made. A released point was a ghost (the cut moves at most h/8 per step; the layer is 3γh thick), so it starts from the shell's value at the new time. The program stops if a released point was not a ghost. Then all ghosts are filled again under the new division.
- **The box follows.** The lattice stands still in space; the hole crosses it. The window of 10 × 10 × 5 M that is evolved moves on by one whole cell whenever the hole is more than half a cell ahead of its middle. The plane that becomes evolved was the innermost boundary layer and holds the exact solution. Values are copied unchanged. Boundary values and sponge as at rest (exact, outer 1.5M), now at the current time. This is how the finest level of a refined grid would behave. **Test F6 repeats one run in a long box that does not move.**
- Everything else is E6's: fourth-order centred differences, six-point interpolation, dissipation 0.3, RK4 with 0.25h, γ₀ = 1/M, 2M/h cells per 90°.

## Tests before any long run

| | Test | Criterion |
|---|---|---|
| F0 | One dimension: growth per step of the shifted wave equation with advection at −0.5 to 0.5, shift 1.05 to 2, shift term, outflow edge (only cases where both signals still leave) | at most 1.0001, as E0 |
| F1a | the formulas against `gh::data` (metric, Q, H_a) and Γ_a = 0 for H | agreement to 10⁻⁹ |
| F1b | the program with all its motion at speed 0 against the program at rest, and the new program at rest against the old one | **every bit equal** |
| F1c | right-hand side on the exact moving solution (v = 0.5 and 0.1), away from the inner edge: on the shell ∂_t + v∂_x gives 0, in the box ∂_tg = Q, ∂_tQ = −v∂_xQ | RMS falls at order ≥ 3.5, as E1; also for box points whose stencils read ghosts, order ≥ 3 |
| F1d | released points | equal to the shell's interpolated value at that time, to the last bit, and within the truncation error of the exact solution |
| F1e | a run stopped and resumed from its saved state | every bit equal |

## Judged runs

Coarse first. Readings are taken every 2n + 1 steps (n = M/h), about 0.5M, and not at whole M: at v = 0.5 the hole would otherwise stand at the same place in its cell at every reading.

**F2. Shell alone, moving**, exact values at its outer ghosts, K, v = 0.1, 0.3, 0.5, 100M, M/12, M/16, M/24. Cheap; it separates the edge and the advection from the joining. *Criterion:* stable as at rest (finite; for both measures the maximum over 80–100M at most twice that over 30–50M). The order is reported only: at rest it was uneven here (E3) and the cause is unknown.

**F3. Controls.** Each must fail on both M/12 and M/16, v = 0.5:

| | What is wrong on purpose | Must fail |
|---|---|---|
| a | F2 with the advection 1 % too slow | order of the metric error from M/12 to M/16 below 3, and error on M/16 at least twice F2's (100M) |
| b | F2 with the edge at R = 3.0 (cut 3.7, outer 4.25), where signals enter, with a kicked twin | "stable", or the kick of 10⁻⁶ grows from 30–50M to 80–100M |
| c | shell and box, each released point gets the shell's value of one step earlier (50M) | order of the constraint error over 25–50M below 3, and on M/16 at least twice that of the sound run over the same time |

**F4. The harmonic hole H**, shell and box, v = 0.1, M = 1, to t = 50, on M/12, M/16 and M/24. *These are the criteria of our failed check, unchanged:*

1. finite to t = 50;
2. mass within 1 % at every reading from 40 to 50. Mass: irreducible mass of the apparent horizon, found by the solver's finder from values interpolated from the shell;
3. place within 0.1M of vt at every reading: the centroid of that horizon;
4. the mean error over 40–50 at most 3 times that over 15–25, for the gauge constraint and for the metric against the exact solution, both between 1.5 and 2.4 from the hole's centre;
5. the late metric error (40–50) falls at least 4 times when the spacing is halved, M/12 to M/24.

1 to 4 are asked on **each** grid. The check as handed over does not define its "mean error"; here it is the root mean square over the points of the ring, averaged over the readings. 5 asks for order 2; the order is reported.

**F5. C1**, K, shell and box, v = 0.1, 0.3, 0.5, 100M, on M/12, M/16, M/24. *C1 as it stands in `plan.md`, for each speed:*

1. the error against the exact solution converges at order ≥ 3 on three grids. Error: E6's metric measure, root mean square over 50–100M. Order: least squares **and** M/12 to M/24, each ≥ 3, as at rest;
2. the constraints are bounded: over 50–100M on no grid above 2 times the value at 50M (the reading nearest to it).

C1 names v = 0.5; **C1 is met only if 0.5 is met.** 0.1 and 0.3 alone would be reported as what they are. On M/12 and v = 0.5 a twin with a kick of 10⁻⁶ runs along, under the rule at rest (no larger over 80–100M than over 30–50M): an extra criterion, not in C1, and named separately.

**F6. The long box**, only if F5 has met C1 at 0.5: the M/12 run at v = 0.5 in a fixed box long enough for the whole 50M of travel. *Criterion:* C1's second point, and both errors over 50–100M at most 1.5 times those with the moving window. Reason: the sponge at the window's rear could hide a disturbance that the hole leaves behind.

**Reported beside, moving no criterion:** neighbouring orders, odd grids (departure from the fitted line beyond 1.25 or below 0.8), order of the constraint, growth of the metric error from 30–50M to 80–100M (named in the verdict's first lines if above 2), mass and place for F5, least inward speed at the edge.

**Why these numbers.** Order 3, factor 2 and 100M are C1's; the two ways of taking the order and the windows are those fixed for the hole at rest, so that the two parts can be compared. M/12, 16, 24 contain the pair of unlike grids (M/12 low, M/16 and M/24 high) that made E3 miss its criterion: the choice does not favour a pass. On these three grids E6 at rest has order 3.5 from end to end.

## Stopping rules

- **G1.** F0 or F1 fails after errors in the code are excluded: stop and report.
- **G2.** A run ends early, and counts as unstable, when an error exceeds 1, a value is not finite, or signals enter at the inner edge (not applied to control b).
- **G3.** F2 unstable at a speed on two grids: that speed and the higher ones are not run with the box. At 0.1: stop.
- **G4.** A control does not fail: no verdict on what it guards (a, b: F2 and F5; c: F4 and F5) until that is understood.
- **G5.** F4 misses 1 to 4 on a grid: finer grids are not run. F5 misses point 2 on a grid: that speed is not run on finer grids. F4 and F5 do not stop each other.
- **G6.** Order between 2.5 and 3: missed; no further rounds; the Author decides. Below 2.5: failed.
- **G7.** No other dissipation, damping, radius or variant is tried in this plan. W2 (the change of variable) was never needed at rest; using it here would be the Author's decision.

## Runs, cost, memory

Scaled from E6 on the 32-thread machine (M/16 2.6 h, M/24 9.4 h; M/12 about 0.9 h), plus 15 % **[guess]** for the changing weights and exact values.

| Runs | Hours, 32 threads | Memory |
|---|---|---|
| F2: three speeds, M/12, M/16, M/24 | 0.1, 0.3, 1.3 per speed: about 5 | under 1 GB |
| F3 a, b, c | 2 to 3 | 2 GB |
| F4: M/12, M/16, M/24 to 50M | 0.5, 1.5, 5.4: about 7.5 | 1, 2, 5 GB |
| F5: three speeds, M/12 (one with a twin), M/16, M/24 | 1, 3, 11 per speed: about 46 | 1 to 2, 2, 5 GB |
| F6 | 5 to 8 | 4 GB |

About **65 to 70 hours** if nothing stops early. Each run saves its state about every half hour and can be resumed. No graphics card, no rental.

## Predictions, before any code [guess]

| | Prediction |
|---|---|
| F0, F1 | pass: 90 % each; order of F1c near 4 |
| F2 | stable at 0.1: 85 %; 0.3: 80 %; 0.5: 65 %. Errors on M/12 1 to 3 times E3's 1.0×10⁻⁴ |
| F3 | all three fail as they must: 80 %; a with an error near 10⁻³ that hardly falls |
| F4 | 1 to 4 on all grids: 65 %, the likeliest miss being the growth of the metric error (point 4); point 5, given the others: 85 %; all: 55 % |
| F5 | point 2 at 0.1, 0.3, 0.5: 80, 70, 60 %. All of C1 at 0.1, 0.3, 0.5: 55, 45, 35 %. The likeliest miss is the order, from uneven errors as at rest |
| F6, given C1 | 80 % |

## What a pass would not show

A hole that changes its speed; steering; a disturbed horizon; two holes; waves leaving the grid; an evolved gauge condition; a refinement boundary. The sponge and the exact boundary values help, and a real problem has neither.

## Note 1, 1 January 2027, before any code in three dimensions: F0 is missed by W1; the design changes to W2

F0 and two models added after it: `tools/shell_s3_1d_motion.py` and `tools/shell_s3_1d_joined.py`.

- **F0 is missed.** With uniform speeds one of 24 cases exceeds 1.0001: shift 1.75, grid speed −0.5, growth 1.0083 per step. So the plan's sentence that advection "only adds an imaginary part" is right for waves without an edge and wrong at an edge.
- **With the true speeds of the moving hole (F0b) it is much worse, and only behind the hole.** There the grid moves against the shift, and the boosted hole's shift is 2 to 4 times the light speed along the radius, all the way to the outer edge; at rest it is at most 1.5 times. Largest growth per step on the shell, W1:

| | v = 0 | 0.1 | 0.3 | 0.5 |
|---|---|---|---|---|
| K, spin 0.7 | 1.000000 | 1.000001 | 1.0007 | **1.054** |
| H | 1.000000 | 1.000000 | **1.011** | **1.060** |

  The growing waves sit at the outer and the inner edge. Their rate is a number per step, not per M, so finer grids are no help. Half the time step, no dissipation or three times as much do not remove them either.
- **W2 has no such growth** (at most 0.99997 per step for every hole, speed, direction and grid above). The reason: in P = Q − β^i∂_i g the equations along the shell contain only the sum of shift and grid speed, and that is about the same as for a hole at rest.
- **Shell and box joined (F0c)**, along the line of motion: W1 behind the hole at 0.5 again grows by 1.054 per step. W2 never shows more than the 1.002 or less that both variants show for the hole at rest, too. That remainder falls with the step (it is about 0.1 to 0.16 per M on every grid), so it belongs to the model, which leaves out the lower-order terms; the program at rest had no such growth over 100M.

**Consequence.** By rule G1 no run with W1 is judged. W2 is the "one change of variable" of `plan_shells.md`, Section 7, fixed on 23 December 2026 for just this case. It has been tested at rest only for its right-hand side (E1), never in a long run. The design is now **W2 at every speed, on both grids**. Radii, dissipation, criteria, controls and the other rules stay. By G7 this is **the Author's decision: the judged runs wait for it**; code, tests and trials go on.

Added for it: **F2 and F5 get a run at speed 0 with W2**, M/12 and M/16, 100M, under E6's criterion "stable" (about 3.5 h on 32 threads), before anything moves.

**Prediction, before the code [guess]:** the shell alone with W1 at v = 0.5 on M/12 blows up within 5M, starting behind the hole (90 %); at 0.1 W1 does not. With W2, F2 is stable at 0.5: 65 %, as before.

## Note 2, 1 January 2027, with the code, before any trial

- M/8 is too coarse for speed 0.5: the overlap, contracted by 1.155, is then thinner than the interpolation needs, and the program stops with a message. M/8 is not among the judged grids; trials at 0.5 use M/12.
- The saved state is complete (test F1e); control c gives a released point the value it would have had if the shell stood where it was one step earlier.
- The horizon on exact data (M/12): mass right to 2×10⁻⁵ or better and place to 10⁻⁶M, for both holes, also at 0.5. The finder adds no error that matters beside criteria 2 and 3 of F4.

## Decision of the Author, 1 January 2027, 09:06, before any judged run

1. **W2, the variable P = Q − βⁱ∂ᵢg, is used at every speed,** on the shell and in the box.
2. **The box that follows the hole counts as "crossing the grid" in C1 if F6, the run in a long fixed box, agrees** by F6's criterion. Without F6, or if it misses, C1's wording is not met by these runs, whatever their errors.
3. The runs may use a rented computer for at most about 31 dollars. The program uses its processor only.

The runs start with the hole at rest, by note 1.

## Note 3, 1 January 2027: a film of the moving hole, an illustration, not judged

- The run is F5's: Kerr–Schild, spin 0.7, speed 0.5, M/12, W2, shell and box, 100M. It is made by a program of its own, `examples/shells_gh_film.rs`, from the unchanged `src/`; the judged runs and their commit 06960da0 are not touched.
- Every 0.5M it writes one slice through the plane of motion, z = 0 (201 frames). Box points lie in that plane. The shell has none there, so its values are interpolated to it from the six nearest along the angle.
- The viewer sees on the left the lapse, with the shell's grid lines, the region cut out of the shell as a grey disc, the horizon as a dashed line and the edge of the box. All of them are narrower along the motion, by 1.155.
- On the right the viewer sees the error of the metric, the root of the summed squares of the ten components g_ab against the exact solution, in powers of ten.
- The hole travels 50M, the box is 10M wide: in a picture of the whole path the shell would be too small to see. The picture therefore moves with the hole, lines at rest pass behind it, and a strip below shows the hole's place on the whole path.
- Nothing is judged by the film: no criterion refers to it, and it is not evidence of convergence, since it shows one grid only. If the run breaks off, the film shows that and the caption must say it.
- Trials beforehand on M/8, speed 0.3, a few M, on the laptop.

**Note, 2 January 2027, 05:34, before the run: F6 begins early.** The plan starts F6 only after F5 has met C1 at 0.5, to save computing time. The third grid of F5 is at t = 54 of 100. Another computer's processor (8 cores) stands idle and costs nothing, so F6 begins there now, with the same commit, 06960da0, and the same command. Its criterion is unchanged. If F5 misses C1, F6 counts for nothing, as the plan says.

**F6, judged 2 January 2027, 08:36: met.** In the long box that does not move, v = 0.5 at M/12, the hole crosses 50M of grid and completes 100M. Over 50–100M the largest constraint is 1.032 times its value at 50M. Both errors against those with the moving window: metric 1.072, constraint 0.997; at most 1.5 was allowed (prediction: met 80 %). So the window hides nothing at its rear, and by section "point 2" the box that follows the hole counts as crossing the grid. F6 counts for C1 only if F5 meets C1 at 0.5; its third grid is still running.

**F5 at v = 0.5 on three grids, judged 2 January 2027, 09:00: C1 is missed.**

| C1 | M/12 | M/16 | M/24 | |
|---|---|---|---|---|
| metric error, 50–100M | 1.48e-4 | 5.83e-5 | 1.06e-5 | order 3.82 and 3.80, at least 3: **met** |
| largest constraint over 50–100M against its value at 50M | 1.03 | 1.12 | **4.14** | at most 2: **missed on M/24** |

- On M/24 the constraint starts 7 times smaller than on M/16, stays level to about 40M and then rises faster and faster: 2.6e-6 at 50M, 4.5e-6 at 75M, 1.08e-5 at 100M. At 100M it is still below M/16 (1.64e-5) and M/12 (3.41e-5). The run ended by itself and the metric error stays in order.
- So something grows that the larger errors of the coarser grids hide to 100M. Nothing is said here about its cause.
- F6 was met, but C1 is not, so F6 counts for nothing beyond what it is: the window is not the cause on M/12.
- The prediction was "all of C1 at 0.5: 35 %", with the order as the likeliest miss. It was the other point.
- By the plan 0.1 and 0.3 are finished on M/24 and reported as what they are. They also show whether the growth depends on the speed. No other setting is tried to save C1.
