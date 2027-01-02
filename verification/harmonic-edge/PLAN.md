# A constraint-preserving outer edge for generalized harmonic runs: plan and criteria

Written 1 January 2027, before any code of the edge and any run. A criterion is not changed afterwards; a miss stays on record. Formulas: [the specification](../../context_ai_assisted_development/08_documentation/spec_harmonic_edge_0.20.md).

**Amended on 1 January 2027, 14:35, after check R had been missed: see the last section. Nothing above it was changed except this line.**

**Known before:** the results of `verification/radial-model` (branch `verify/radial-model-0.20`), on which the choice of this edge rests, and the growing error of check 5 of `../new-checks-0.16c`. "Held" is today's edge (`"fixed"`), "plain" is `"sommerfeld"`, "new" is the edge of the specification.

**Order:** A, R, then the code on the processor, N, W, V, O, then the card, B, K, then H. A step that fails stops the work until it is understood and reported; the fallbacks of section 6 of the specification are for N alone.

| | Question | Criterion | Where |
|---|---|---|---|
| A | Do the formulas do what they say? | `algebra.py`: every remainder below 10⁻¹² on 200 random metrics | laptop; **met**, 4·10⁻¹⁵ |
| R | Is this very edge stable for a hole at rest, in the second-order form that Roemer evolves? | below | laptop |
| N | Does random noise stay? | below | 32 threads; shortest case laptop |
| W | Does a gravitational wave leave, and do the differences converge? | below | 32 threads |
| V | Is a constraint violation reflected? | below | 32 threads |
| O | Nothing changes without the option | the regression tests, reference points and the tests `gh::` and `sgb::` keep every bit; a hole and flat space at the start have G − G_given = U − U_given = 0 exactly | laptop by name; whole suites 32 threads |
| B | Card and processor | 0 values differ, in emulation and on a real card of each maker | emulation here; cards |
| K | Cost | a step of `runs/new_41.toml` takes at most 1.15 times one of `held_41.toml`, processor and card | 32 threads, card |
| H | Does a cut-out hole at rest stay? | below | 32 threads; the finer grid a card |

## R. Radial model

The equations of `verification/radial-model`, second-order form, l = 0, with sections 3 to 5 of the specification at the outer edge: R = 32 and 48M, γ₀ = 1/M, N = 64 and 96; also γ₀ = 0.5 and 2/M, and the damping that falls outwards (reported).
- **R1** With γ₀ = 1/M, no eigenvalue has Re λ > 10⁻⁴/M, at both distances. Leading modes agree between the two N to 5 %, or to 10⁻⁵ when slower than 2·10⁻⁵.
- **R2** The same for γ₀ = 0.5 and 2/M.
- **R3** The held edge in the same program gives the growth time 440M at 32M to 5 %: the program is the same model.
- **The open number:** 1/r + γ₀/2 in K_a replaces 1/r only if R1 and R2 are met with it, and the slowest mode that breaks the constraints (κ above 0.01) fades at least 1.5 times as fast at both distances.

A miss of R1: no code.

## N. Noise

Cube [−1, 1]³ with 17 and 25 points, Courant factor 0.25, dissipation 0.1, noise of ±10⁻¹⁰ on all 20 fields at every point, fixed seed. Flat space, and flat space with the shift (0.3, 0.2, 0.1) as the given solution (R06 test with a shift too). γ₀ = 0 and 1. To 100 crossings (t = 200). Measure: root mean square of ψ − ψ_given over all points, its largest value in each crossing.
- **N1** The value at the end is at most 10 times the value at 10 crossings.
- **N2** The largest of the last quarter is at most 1.2 times the largest of the third quarter.

All eight cases, N1 and N2 as they were for the Z4c edge. A miss: the next fallback.

## W. A quadrupole wave leaves the box

The even-parity l = 2, m = 0 wave of Teukolsky (1982), amplitude 10⁻⁶, width 1, regular at the centre, where it is at t = 0 and from where it runs outwards: an exact solution of the linear equations. It is transverse and without trace, so its coordinates are harmonic. The formula is the one that `z4c_grid.rs` tests with. Cube [−4, 4]³, 33, 49 and 65 points, γ₀ = 0, to t = 12. In r ≤ 2.5: E, the root mean square of ψ against the exact wave; C, that of C_a; both over the amplitude, the largest value for 7 ≤ t ≤ 12, when the exact wave has left.
- **W1** C falls at order 3 or more from 49 to 65 points.
- **W2** At 65 points C is at most 0.2 of that with the plain edge, and of that with the held edge.
- **W3** At 65 points E is not above that of the plain edge, and at most 0.2 of that of the held edge. (E need not go to zero with the spacing: no edge at a finite distance absorbs everything.)
- **The choice for the wave part:** the smaller E at 65 points between Ψ₀ and the second-order condition on the metric; within 10 %, the latter, which needs less work. Both values are recorded. Only the chosen one goes to the card.

If 7 is too early for the exact wave to have left (its E above 10⁻³ of its peak), the window begins where it has, found from the exact solution alone before the runs.

## V. A constraint violation meets the edge

Flat space, γ₀ = 0. Q_tt and Q_xx get a Gaussian of width 0.7 and amplitude 10⁻⁶ about (0.5, 0.3, 0): C_a is not zero and travels outwards as a wave. Cube [−4, 4]³, 33 and 49 points. Measure: root mean square of C_a over the evolved points, the largest for 10 ≤ t ≤ 16, over its first value.
- **V1** At 49 points at most 0.1 of that of the held edge.
- **V2** Not above that of the plain edge.

## H. A hole without spin at rest

`runs/`: four cubes, face at 32M. 41 points a side, 0.2M at the hole, to 500M: the smallest grid on which the radial model still has growth with the held edge (it has none for an edge at 22M or nearer). 61 points, 0.133M, to 1000M, for the card. No number of these runs is known to us. Measure: the mean of the root mean square of C_a (observer `constraints`) over 100 to 200M and over the last 100M.
- **H0** The test speaks only if the held edge grows by at least 1.3 in that time; the model expects about 2 at 500M. If it does not, H1 is reported as "says nothing", not as met.
- **H1** With the new edge the last mean is at most 1.1 times the first. On both grids.
- **H2** In the first 100M the largest value of C_a is at most 1.2 times that with the held edge: the edge itself disturbs nothing.
- **H3** The irreducible mass at the end is within 0.5 % of its value at 20M with the new edge, and its departure is not larger than with the held one.
- Reported, not judged: the error of the metric from 2.5 to 20M (an offset is possible), γ₀ = 0.5 and 2/M.

**Not run here:** the failed check of the spinning hole.

## For the 32-thread machine and the card

**Time of H:** five steps of `held_41` took 244 s on one thread of the busy laptop (an earlier version, 1 January 2027), so its 1250 steps are 17 hours of one thread; with 32 threads something like one hour a run, if they scale well. Nothing else is measured yet.

`run.sh` holds the commands. It works once the code is committed; the run files of `"fixed"` can be read today. `judge.py` and its tests on made-up data are written with the code, before the first run.

**Another run in Z4c (D166): no** for the edge; **not yet** for the spinning hole, only if its error still grows with this edge.

## Amendment of 1 January 2027: check S replaces check R for the amended edge

**R stays missed.** The constraint part is now K_a = D C_a + C_a/r + ½γ₀(C_a − t_a d^b C_b), derived from the published constraint equation (specification, section 10). No radial number exists yet for this condition. Known is that the similar one with 1/r + γ₀/2 for all parts was stable at 32 and 48M with γ₀ = 0.5, 1 and 2/M, and at 16, 22, 64 and 96M with 1/M.
**The rule "fades at least 1.5 times as fast" is dropped:** it was made to choose between two stable conditions. 1/r is not stable, so there is nothing to compare with.

Spectral grids N = 64 and 96, and fourth-order differences on 200 points. "Equal" means to 5 %, or to 10⁻⁵/M for slower rates.
- **S1** Edges at 24, 40 and 64M, γ₀ = 0.7 and 1.5/M, none computed before: no eigenvalue has Re λ > 10⁻⁵/M, and the leading mode is equal in all three calculations.
- **S2** The same for 32 and 48M with γ₀ = 0.5, 1 and 2/M.
- **S3** An offset does not grow: after the Gaussian of the radial model's plan, the error of the metric at 10 000M is at most 1.01 times that at 5000M, in the six cases of S1. Its size is reported.
- **S4** The explanation of weak damping: the γ₀ at which growth begins, found by halving between 0.1 and 0.7/M to 0.005, lies between 0.32 and 0.39/M, at 32 and at 48M. If not, the specification will say that we cannot explain it. S4 decides nothing about the edge.
- Reported: the damping that falls outwards, and how many modes have a rate of zero.

A miss of S1, S2 or S3: no code.

**Added to H:**
- **H4** The lasting offset is measured and does not grow: the mean error of the metric from 2.5 to 20M over the last 100M is at most 1.1 times that over the 100M which end 100M earlier (300 to 400M, and 800 to 900M on 61 points), with the new edge, γ₀ = 1/M. The same for the held edge is reported.

**Added to O:** a run file with this edge, a hole and γ₀ below 0.5/M is refused.

**Added to H before any 3D run with the new edge** (1 January 2027, 14:55). Known by then, from runs of Roemer that were not made here: with the held edge the error stops growing at γ₀ = 0.5/M and grows 2.8 times faster at 2/M than at 1/M, about tenfold in 400M.
- **H5** γ₀ = 2/M, 41 points, `held_41_double` and `new_41_double`, measured as H1. It speaks only if the held edge grows at least 3 times from 100–200M to the last 100M. Then the new edge: at most 1.1 times.

## Amendment of 1 January 2027, 17:06: check E, a condition for edges and corners, in the linear matrix only

Written after N had missed (that miss stays) and before any eigenvalue of a new condition. No Rust.

**What is known before it.** The growing mode of the present edge on 11 points (`corner_mode.py`): eigenvalue 0.124 ± 7.41i, mostly the component ψ_mm at the corners, and with a large violation of the constraints everywhere (|C| is 0.6 of the first derivatives inside). In the continuum C_a obeys the wave equation, component by component, with D C_a + C_a/r = 0 at the edge, which is a problem for one scalar field that only decays. So a growing mode of the continuum must have C_a = 0. This one has not: it belongs to the grid.

**The idea to be tested.** With n fixed, the conditions are a chain: the coordinates' components first, then the trace, then ψ_mA, then ψ_mm, each driven only by those before it. Such a chain has the spectrum of one scalar field. It closes to a loop only because n, and with it the meaning of the components, changes from point to point.
- **E1** The rays start from a centre moved by s (−1, −1, −1), so that n varies less over the three faces at the corner (1, 1, 1); the other three faces get the scalar condition for every component. s = 0, 1, 4, on 11 points. If the idea is right, the growth falls with s and is gone at s = 4. If it is not, the idea is wrong.
- **E2** Frequency × spacing of the fastest mode on 11, 13, 15 and 17 points: constant for a mode of the grid, falling like the spacing for one of the continuum.

**The three conditions.** "Together" means: on an edge or corner the second derivative normal to *each* face that meets there is unknown, ten numbers per face. The conditions of all those faces and the evolution equation are solved for them at the same time. For one scalar field and ∂_t + ∂_x = 0 squared on each face this gives 3∂_t Q = −2(∂_x + ∂_y)Q on an edge and 2∂_t Q = −(∂_x + ∂_y + ∂_z)Q at a corner. That second-order conditions need a condition of their own at a corner is Bamberger, Joly & Roberts 1990 (SIAM J. Numer. Anal. 27, 323; we have only its abstract).

| | Normal | Coordinates' part | Wave's part | From |
|---|---|---|---|---|
| E-a | that of each face, together | (D + 3/r)(D + 1/r) as now | the same condition on the metric | the conditions of Kreiss & Winicour 2006 and Seiler et al. 2008 for a face, raised by one order; together is our derivation |
| E-b | radial, as now | **L_a = d^b d^c Γ_abc: (D + 3/r) L_a = 0** | Ψ₀ | our derivation, below |
| E-c | that of each face, together | as E-b | Ψ₀ | both |

**E-b.** L_a is the acceleration of the outgoing light rays in these coordinates. For a change of coordinates, ψ_ab = ∂_a ξ_b + ∂_b ξ_a, one finds L_a = d^b d^c ∂_b ∂_c ξ_a: one equation for each ξ_a by itself, whatever n does. Ψ₀ does not see ξ at all, nor does C_a. So the loop is cut in the continuum: constraints, wave, coordinates, one after the other at every point of the edge. The present condition d^b (D + 3/r)(D + 1/r) ψ_ab contains ∂_a D D (d·ξ) besides and mixes them. The number 3/r makes an outgoing ξ_a = F(t − r)/r pass. In section 4 of the specification, with b_a = −(D + 3/r) L_a, this is g_a = b_a − ½ m_a (d·b).

**Criterion.** No eigenvalue of the matrix with a real part above 10⁻³ (time in half widths of the cube), on 11 and on 17 points, for γ₀ = 0 and 1, without shift and with the shift (0.3, 0.2, 0.1); dissipation 0.1 as in N. All eight cases. The order is E-b, E-a, E-c; one case above 10⁻³ and the condition has missed. Modes of rate zero are allowed and counted.

**Two corrections to `cube.py` come first.** It had γ₀ at the edge only, not in the equations inside, so the number 0.128 for γ₀ = 1 in RESULTS.md is not that of Roemer's equations; and it had no shift. Both are added, and the matrix must give Roemer's growth on 17 points (0.266 by N) within 5 %.

**The solver.** Dense eigenvalues on 11 points, by symmetry where there is no shift. On 17 points the Arnoldi method on e^(TA) in Runge–Kutta steps; before that it must give the dense solver's largest real part on 11 points within 10⁻⁴, for a growing and for a decaying case.

**If all three miss:** summation by parts with a penalty (fallback 2) as a specification, tested in the same matrix by the same criterion, then a report before any Rust.

**17:21, on 11 points:** E-b has missed (0.083), E-a has missed (0.051, a slow mode without oscillation), E-c has no solution at edges (the equations solved together are singular). So fallback 2 is next: section 11 of the specification, forms S-1 and S-0, `penalty.py`, the same criterion, in that order. Written before its first eigenvalue.

**1 January 2027, evening: the last specification was not written.** S-1 with a term 1/r for a shifted background was to be derived and tested, on condition that the slow mode of S-1, taken apart first, does not contradict that explanation. It does (RESULTS.md, section F). The criterion of check E stands, nothing was loosened, and the eight cases were not run.

## Amendment of 1 January 2027, 20:46: S-1 as a limited option

Decided by the Author: form S-1 (section 11 of the specification) goes on as an option with limits, for runs with constraint damping and a small shift at the edge. What follows holds for this option only. **N, V and check E stay on record as missed**: without damping S-1 throws violations back, and with a strong constant shift it has a slow growing mode. Known before this: RESULTS.md, sections E and F, the slope towards 1/R among it. S-1 stays as it is: no 1/R and no fitted factor.

**Part A, the matrix, no Rust** (`penalty_hole.py`). Written before its first eigenvalue.
- The shift points outwards on all six faces, βⁱ = b xⁱ/r² in half widths for r ≥ 1, which is every point of the edge: b on the middle of a face, falling like 1/r. Inside r = 1 it is b xⁱ (2 − r²), so that it is smooth enough and zero in the middle.
- Every point has the coefficients of flat space with its own shift. Derivatives of the shift are left out (they are terms of the size b without derivatives of the highest order). So this is the matrix of the edge, not of a hole; the hole itself is tested later, in Roemer.
- Cases: b = 0.06, γ₀ = 0.5, 1 and 2/M with the edge at 32M (16, 32 and 64 per half width), 11 and 17 points, dissipation 0.1, all symmetries.
- **Criterion A: no real part above 10⁻³ per half width in any of the six cases.** A miss ends the work.
- **Measured, no criterion:** b = 0.12, 0.25, 0.5, 1 on 11 points with the three γ₀; stable means at most 10⁻³. The largest b that is stable with all three, with every smaller one stable too, is repeated on 17 points; if it is not stable there, the next smaller one counts. **The limit of the option is half of it.**

**Part C, Roemer, after the Rust code** (17 points unless said otherwise).
- **C1** Noise as in N1 with γ₀ = 1/M and b = 0.06, edge at 32M: the largest value does not grow from 10 to 40 crossings.
- **C2** A violation of the constraints inside: at most 5 % of it left after 10 half widths, γ₀ = 1/M.
- **C3** A smooth wave (coordinates or linear) through the edge, against a run with a far edge: order at least 1.8.
- **C4** One growing case: the rates of the matrix and of Roemer agree within 10 %.

**1 January 2027, 21:30: part A has missed** (RESULTS.md, section G): b = 0.06 and γ₀ = 2/M grows on 11 and on 17 points. As decided beforehand that ends the work: no limit for b, no parts B, C and D.

## Amendment of 1 January 2027, 2nd part: part A2, a limit on the damping (written 21:36, 1 January)

Decided by the Author after the miss of part A, which stays. **The limit was found after that miss** (RESULTS.md, section G): there every case up to γ₀h = 6.4 was stable and every one from 8 on grew, h being the spacing at the edge. So it is fixed here and tested on grids that were not used before.

- **Limit: γ₀h ≤ 3.2 at the edge.** It is the largest value in the hole run files of this folder, and half of the largest found stable on 11 points.
- Form S-1 as it is; the shift of section G, b = 0.06 outwards on all six faces; edge at 32M (γ₀ in 1/(half width) is 32 times γ₀M); dissipation 0.1; `penalty_hole.py`, all symmetries.
- **Cases:** 13, 15 and 19 points, each with γ₀h = 3.2, 1.6 and 0.8. All nine are finished whatever comes out.
- **Criterion A2: no real part above 10⁻³ per half width in any of the nine.** A miss ends the work on this edge for 0.20, and no further limit is tried.
- **If met, measured without a criterion:** b = 0.12, 0.25 and 0.5 with γ₀h = 3.2 and 0.8 on 13 points. The option's limit on the shift is half of the largest b that is stable (at most 10⁻³) with both, every smaller b being stable too, and at least 0.06.
- Then parts B, C and D follow. The option refuses γ₀h above 3.2 besides. The tests of part C have γ₀h of at most 3.2: C1 and C2 with γ₀ = 1/M take 21 points instead of 17.
- The edge of section 4, which missed N1, leaves the branch in any case.

**1 January 2027, 23:10: part A2 is met** (RESULTS.md, section H). How part C is measured, written before its first number (`solver/tests/harmonic_edge.rs`):
- **C1, C2:** the cube [−1, 1]³ with 21 points, γ₀ = 32 (1/M), flat space with a constant shift of 0.06. C1: noise of ±10⁻¹⁰; no crossing from the 11th to the 40th has a larger error of the metric than the 10th (or 10⁻¹⁴, the rounding). C2: the root mean square of C_a at t = 10 over that at the start; the same with γ₀ = 0.01 is reported.
- **C3:** the quadrupole wave of check W, edge at ±4 and far edge at ±6, spacings 1/3, 1/6 and 1/12, γ₀ = 1, 6 ≤ t ≤ 9, r ≤ 2.5. Compared is the difference D_h between the two runs, which is what the near edge does. It has a limit that is not zero, since these conditions reflect a little of a wave that arrives slantwise. Order = log₂(|D_h − D_h/2| / |D_h/2 − D_h/4|), at least 1.8. |D| is reported.
- **C4:** noise with the strong constant shift (0.3, 0.2, 0.1), γ₀ = 1, 11 points, where the matrix has the rate 0.02685: the rate over the last 40 of 240 half widths.
- The run files `new_*.toml` of check H are gone: their edge at 32M and their Courant factor are refused now. A hole is planned anew, apart from this.
- Besides: the rates of a random disturbance against the matrix times it, number by number; and one test for each refusal.

## Part D: the check of the spinning hole again (written 2 January 2027, 02:47, before any of these runs)
Check 5 of [new-checks-0.16c](../new-checks-0.16c/PLAN.md) failed on 5b: with the held edge the constraint error grew by 148, 361 and 256 %. It is run again with `"constraint_preserving"`.

**Criteria: check 5's, unchanged, and its judge unchanged.** 5a: all three runs reach 1000M. 5b: in each, the mean of the constraint error over 900M to 1000M is at most 1 % above the mean over 100M to 200M. 5c: its order from the middle to the finest spacing at 900M to 1000M is at least 3.5. All must be met. The numbers of the failure were known when this was written; the limits come from the paper.

**What differs from check 5,** and only this:
| | Check 5 | Here | Why |
|---|---|---|---|
| outer edge | holds the exact values | `"constraint_preserving"` | the question |
| half-width | 32M; 41, 61, 81 points | 35.2M; 45, 67, 89 points | the option asks for 34M or farther. The next size that keeps the three spacings and a point at the centre |
| time step | 0.25 of the spacing | 0.10 | the option asks for at most 0.108 at γ₀ × spacing = 1.6, the coarsest grid |

Spacings 0.2M, 0.133M and 0.1M at the hole, spin (0.1, 0.2, 0.3)M, cut-out at 1.5M, γ₀ = 1/M, dissipation 0.1, the measure outside 2.1M: as in check 5. Nothing is tuned.

**Control D0:** the 45-point grid with the held edge and the same step. If its error grows by less than 20 %, the larger box or the shorter step has done the work and not the edge; the verdict of the check stands then, but the page does not credit the edge.
**Stopping:** coarse grid and control first. If the coarse grid misses 5a or 5b, the check has failed again and the other two are not run. The mean over 900M to 1000M is the word; nothing is stopped on an early look unless the run is not finite or the option refuses it.
**If 5b is missed narrowly** it is missed. No other γ₀, edge or step is tried under this plan.
**Also reported:** the error of the metric, the irreducible mass, and the shift at the edge.
**A second run in the other formulation (D166)?** No: the check is about this formulation.
**Film (D40):** none; nothing moves. A graph of the error against time beside the old one tells it.
**Prediction:** the coarse grid meets 5b: 55 %. All criteria: 40 %. The edge at second order could show in 5c.
**Where:** the processor of the 32-thread machine, with saved states; the option does not run on a card.

### Part D, 2 January 2027, 21:08: the coarse grid is read, and the two finer grids get a box that exists
**The coarse grid met 5a and 5b.** It reached 1000M, and the mean of the constraint error changed by −5.72 % where at most +1 % is allowed. Control D0, with the held edge, grew by 199 %: the edge has done the work, not the larger box or the shorter step.

**The plan had a fault.** The 67-point grid of the table cannot be built: inside a refined grid the number of points must be one more than a multiple of four, and the program refused it at once. No number of points for the middle grid gives a half-width of 35.2M.

**The correction,** written before any run with it: all three grids get a half-width of 38.4M, the next size for which every one of them exists: **49, 73 and 97 points** at 0.2M, 0.133M and 0.1M. Everything else stays: the edge, the step, the damping, the dissipation, the hole, the criteria and the judge. The coarse grid runs again at the new size, so that the three are one set, and all three must meet the criteria; the 45-point run stays on record as met and takes the place of none of them.
**Order:** the 49- and 73-point grids side by side, as the coarse grid has passed once. The 97-point grid only if both meet 5a and 5b. From the table of times: about 150, 750 and 2300 core hours.
