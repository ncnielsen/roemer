# Equations of state and magnetohydrodynamics (MAG)

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.

STATUS: final version. Probes: evidence/eos-mhd/mag (source), evidence/eos-mhd/open (copy of the core crate with
private functions made public, plus switches for wrong versions and counters that are off by default), evidence/eos-mhd/tools (python), outputs evidence/eos-mhd/out_*.txt.

## Read
In full: solver/src/hydro/eos.rs, eos/tabulated.rs, eos/isentrope.rs, mhd.rs, mhd/block.rs, mhd/tests.rs, mhd/tests/oblique.rs, fluid_tree.rs, fluid_tree/transport.rs,
fluid_tree/outer_boundary_tests.rs, fluid_tree/mhd_tests.rs, run/runner/refined_fluid/magnetised_star.rs, run/runner/refined_fluid/emag_diagnosis.rs.
In part: hydro/fluid_cells.rs (1-1060), hydro/fluid3d.rs (60-330, 640-1130), hydro/fluid_scheme.rs (1-140), run/runner/refined_fluid.rs (352-426); the documents of the
magnetised star. Not read: gpu/src/mhd.cu, gpu/src/eos.cu, gpu/src/eos.rs (the kernels reviewer has the kernels).

## Findings
On origin/main all of them stand as well (places given); every open branch was compared (archives left out): none changes these files beyond the reviewed commit, where "gradient" exists as an option.
### MAG-1. The default outer boundary of the vector potential makes a magnetic field out of a pure gauge wave, and a finer grid does not reduce it
- Severity: high
- Evidence: RUN (mag/src/outer.rs, out_outer.txt)
- Where: solver/src/hydro/mhd.rs:139 (default `Extrapolate`), solver/src/hydro/fluid_tree.rs:254 (`extrapolate_mag`), called at 694-697
- Input: gas at rest in flat space, box of side 2, A_i the discrete gradient of a function phi of amplitude 1, so B = 0 to round-off. Expected: B stays 0. Actual:
  - rate of B at the first instant, a wave crossing the edge, in the active cells: `extrapolate` 1.67, 1.74, 1.74 at 17, 33, 65 points (all of it in the two outermost layers);
    `gradient` 5e-14, 2e-13, 6e-13.
  - largest B in the ghost layers at that instant: `extrapolate` 2.69, 1.31, 0.66 (falls with the spacing, as the derivation below says), `gradient` 1e-14 to 5e-14, edges and corners included.
  - a pulse followed to t = 3: largest |B| with `extrapolate` 0.28, 0.29, 0.25 at 17, 25, 33 points (the layer gets thinner, the field in it does not get weaker), with `fixed` 1.0 and 1.6 at 17
    and 25 points (stronger on the finer grid), with `gradient` 3e-15 to 9e-15.
- A physical field leaving the box (RUN, mag/src/wave.rs, out_wave.txt: a magnetised blob in gas at rest, the fluid evolved, 17 points, against a box twice as large; error of B relative to the first field at t = 2): `extrapolate` 10 %,
  `gradient` 5.9 %, `fixed` 17 %. So `gradient` is not worse for real waves either; two layers further in all three give 2 to 3 %.
- Why: a linear continuation of all components continues A_n (normal) with a constant slope, and A_t (tangential) as the gradient of a phi continued with a constant slope. These are two different
  phi, so the ghost layers hold a tangential B proportional to spacing times d_t d_n^2 phi; the upwind term of the edge field divides that by the spacing again, so the rate does not depend on the spacing.
  With A_n constant (`gradient`) the ghosts' tangential B is a copy of the last active layer's, whatever the gauge.
- Why it matters: every magnetised run whose light reaches the edge gets it, without a message. The project's own blind check of a magnetised star failed with a field at the edge.
- Known: the CHANGELOG, the guide (docs/guide/src/magnetic-fields.md:183-194, validation.md:214) and the test `a_gauge_wave_leaves_no_field_at_the_outer_boundary` name the fault, and the guide tells the
  user to choose "gradient". The test's comment already says, from 17 and 25 points, that the field does not vanish with the
  spacing. New here: the rate measured up to 65 points, `fixed` growing with resolution, the comparison for a physical field, and why `gradient` is right for every gauge.
- origin/main (0.14): the same default, and no "gradient" at all (fluid_tree.rs:240, 661 there); the unmerged branch of the magnetised star holds results only, no code.
- Proposed change: make "gradient" the default and drop "fixed" as a choice for runs. Changes results of magnetised runs only, among them the golden digest `tree:gamma2/mhd`
  (solver/tests/fluid_options_golden.rs:159, which takes the default). No cost in speed. Effort S.

### MAG-2. A table file is accepted whatever it holds, if the numbers of values and the axes are right
- Severity: medium
- Evidence: RUN (mag/src/table.rs, out_table.txt; the program itself on the same files: evidence/eos-mhd/runs/*.log)
- Where: solver/src/hydro/eos/tabulated.rs:219-275 (count at 237), 167-180 (axes)
- Input: a table of a cold polytrope with a thermal part, 61 x 41 x 13 nodes, written by the project's own writer, then damaged. Expected: refused, naming the data set and the node. Actual:
  - NaN in one `logpress` node on the cold slice: read and `roemer check` accept it, `roemer run` ends with a panic "min > max. min = 1, max = 0" at fluid3d.rs:1126. Nothing names the table.
  - `dpderho` NaN at every node: check accepts it, the run completes with exit code 0 and no message. The sound speed is NaN and becomes 1 in the flux, because `NaN.min(1.0)` is 1.
  - `dpdrhoe` negative at every node (c_s^2 = -0.07 at the test point): the same, completes without a message; the fluxes then have no upwinding.
  - what the star of these two runs does (rho_c = 1.28e-3, 25^3 points at spacing 1, t = 10): central density 1.211e-3 with the undamaged table, 1.284e-3 with the negative `dpdrhoe`, 1.174e-3 with the NaN `dpderho`.
  - `dpdrhoe` 100 times too large (c_s^2 = 13): accepted, no message (three steps of a box of gas in flat space).
  - the axes in the other order (the file's shape says 61, 41, 13 where 13, 41, 61 is right): accepted; p = 1.1e-16 where 1.44e-4 is right; `roemer check` had not returned after 53 s of processor time (the whole run with the undamaged table takes 19 s).
- Why it matters: single nodes of such tables can be bad (the guide itself counts 1063 nodes of a published table where eps falls with T), and tables are converted between programs. The run then gives a wrong star or a panic far from the cause.
- A first exponent at or below 1 in a piecewise polytrope with two or more pieces is accepted (eos.rs:206) and gives eps = -1.6e4 at rho = 1e-12; the same kind of missing check (RUN, out_thermo.txt).
- Proposed change: in `read`, check every data set for finite values and for its shape (n_Ye, n_T, n_rho), and count and name nodes with c_s^2 outside [0, 1] (refuse above a small part, warn below).
  One pass over the file, no change of results. Effort S.
- origin/main: the same (count check at tabulated.rs:236, no other).

### MAG-4. The cap on the Lorentz factor and the resets of a magnetised run remove rest mass, and the budget shows zero
- Severity: medium
- Evidence: RUN (mag/src/c2p.rs, last lines of out_c2p.txt)
- Where: solver/src/hydro/mhd.rs:695-712 (`limit_mhd` scales v and keeps rho), solver/src/hydro/fluid_cells.rs:883-889 (D is written anew from it), 912-915 (code and mass set to zero for magnetised cells),
  mhd.rs:657 (a failure below `reset_below` gives the atmosphere; `keep_density`, the run files' default, is not looked at)
- Input: a cell with W = 20 at the default w_max = 10; a cell with D = 5e-7 whose energy is below that of its field. Expected: D kept, or its change counted. Actual: D 2.0e-2 -> 1.0e-2 (half of the
  cell's rest mass) and tau 0.49 -> 0.12; D 5e-7 -> 1e-10; the budget's nine paths hold 0 cells and 0 mass, and the call returns without an error.
- Documents: the guide says that resets of a magnetised run are not counted (fluids.md:630) and that the cap is on by default (magnetic-fields.md:101), not that the cap removes rest mass.
- origin/main: the same (mhd.rs:670, fluid_cells.rs:883, 913 there).
- Why it matters: the cap acts in thin, strongly magnetised gas, so (likely, not measured) in outflows first, and the mass of an outflow is a result people quote.
- Proposed change: rho = D/(sqrt(gamma) W_max) when the cap acts, so D is kept; give the magnetised recovery the paths of the unmagnetised one and `keep_density`. Changes results of magnetised runs where the cap or a
  reset acts. Effort S to M.

### MAG-6. With a table every face evaluates the equation of state 6 times (10 with the positivity limiter) where 2 are needed
- Severity: medium (speed only) | earlier: C-35, which had no number
- Evidence: MEASURED (mag/src/count.rs, out_count.txt; one thread, both variants alternating in one process, 7 repeats, table of 200 x 120 x 40 nodes, 24^3 active cells)
- Where: solver/src/hydro/mhd.rs:432-470 (`flux_mhd` calls `to_cons_mhd`, then the equation of state again; `hlle_mhd` calls `to_cons_mhd` once more per side), 475-485
- MC, HLLE: 366 624 evaluations per call of the rates, 131 424 with one state per side (h and c_s^2 passed on); every rate equal bit for bit; time of the rates 152 -> 84 ms (median; least to least 0.54). Recovery in the
  same stage: 83 ms. So rates and recovery together take about 0.7 of today's time.
- WENO-Z, HLLE, positivity: 688 824 -> 418 824; least to least 0.66 (298 -> 197 ms). The four evaluations of the limiter are of the cells' own states and could be made once per cell.
- origin/main: the same (mhd.rs:396, 431 there).
- Proposed change: a function that returns conserved variables, flux and speeds of one side together. Moves code only, results equal bit for bit. Effort S (processor and card).

### MAG-7. No test of the project sees a wrong edge field, gauge flux, source or stress of the magnetised fluid in a curved metric
- Severity: medium (a gap in the tests; the code is right today)
- Evidence: RUN (nine wrong versions of one line each; table under "Tests: what they would not catch")
- Where: solver/src/hydro/mhd/tests.rs, mhd/tests/oblique.rs, fluid_tree/mhd_tests.rs
- Expected: each wrong version fails at least one test. Actual: seven of nine pass every test they were run against. The two checks of this review see five of the seven.
- Why: waves, shock tube, loop and blob live in flat space with lapse 1 and shift 0; the one curved test is a star at rest without shift and with a weak field.
- Limit of this result: the golden digests and three long star tests were not run against the wrong versions (listed under the table).
- origin/main: the same tests of the field (one line differs), without the outer boundary's test.
- Proposed change: two new tests, about 150 lines each: the point functions from the 4-metric, and the rates of a smooth state in a curved metric with shift. No change of results. Effort S.

### MAG-3. NaN goes through the project's `ln`, `pow` and table lookups as an ordinary number, and a NaN in D Y_e is never noticed
- Severity: low
- Evidence: RUN (`nan` in mag/src/table.rs, out_nan.txt)
- Where: solver/src/hydro/eos.rs:83 and 127, eos/tabulated.rs:408-412 and 510, hydro/fluid_cells.rs (clamp of D Y_e / D in `recover_path`), run/runner/refined_fluid.rs:357-378
- Actual: ln(NaN) = 710.2, ln(-1) = 0, pow(NaN, 0.62) = 1.7e191; the table gives the pressure of its lowest density for rho = NaN, and an ordinary pressure for T, Y_e or eps = NaN. In the evolution a NaN in D, S or tau
  stops the run at the first step and names the cell (right). A NaN in D Y_e of one cell gives no message in 40 steps: that cell takes Y_e = 0.01, the table's lowest value, instead of 0.159, and the integral of D Y_e is NaN.
  The check of the whole state looks at the spacetime, the conserved and the primitive variables, not at D Y_e, T, the vector potential or the radiation.
- No path that makes such a NaN is known to me; this is a missing safeguard. origin/main: the same (eos.rs:73, tabulated.rs:410 and 509, fluid_cells.rs:492 there).
- Proposed change: add D Y_e to the finite check at the head of the recovery and the other arrays to `non_finite_anywhere`. No change of results. Effort S.

## Checked and found right
- Conserved variables, fluxes along three axes, momentum and energy sources, stress-energy: RUN (tools/geo_mhd.py) against an own calculation built only from the 4-metric and the dual field tensor (T^{mu nu}, source
  1/2 sqrt(-g) T^{mu nu} d_j g_{mu nu} and -sqrt(-g) T^{mu nu} nabla_mu n_nu). 3000 random cases (eigenvalues of gamma 0.3 to 10, W to 10, b^2/rho 1e-4 to 100, all derivatives and K_ij of order 1): largest relative
  difference 4e-11 in double precision.
- Speeds: the simplified fast speed is an upper bound of the exact ones in all 3000 cases (eigenvalues of the 7 x 7 flux Jacobian, exact derivatives): smallest margin +4e-12, median excess 1e-4, largest 0.35 of the light speed.
- The staggered scheme in a curved metric with lapse, shift and K_ij: RUN (tools/rates_mhd.py), rates of all five fluid variables, the three A_i and the gauge variable against the continuum values of a smooth state at 8, 16, 32
  cells: order 2.00 for all nine with WENO-Z, 1.84 to 2.15 with MC. This covers the edge field's velocities, the gauge terms and the damping. On a smooth state the upwind terms only have to vanish with the
  spacing, so their signs and the weights of the four states are checked by hand only (READ, against the two-dimensional HLL average), the signs also by the project's wave tests.
- Recovery: RUN, 168 000 states, Gamma-law and a table of the same gas, B^2/rho 1e-2 to 1e6, W 1.01 to 100, p/rho 1e-4 to 1 (table: to 0.05): none refused, none sent to the atmosphere, no wrong root. Error of p: median 5e-15 to 5e-9, worst 2e-6 at
  B^2/rho = 1e6 (B^2/p = 1e10 times the unit round-off); of W v: worst 1e-9. **MAG-5 (the recovery's tolerance) is withdrawn: refuted by this run.** 200 000 conserved states that mostly belong to no gas: no
  panic, no endless loop, none not finite; with the run files' limits every accepted state is slower than light. With `w_max = 0` (the guide's "none") 112 of them come back with v >= 1; one line (refuse v >= 1) would close that.
- Piecewise polytropes with a thermal part, all built-in names: RUN (mag/src/thermo.rs, out_thermo.txt), first law on the cold curve to 1e-9, eps(rho, p(rho, eps)) to 4e-16, c_s^2 against central differences of p(rho, eps) better
  than 1e-4 except where the difference itself crosses the point eps = eps_cold (143 to 232 of 20 000). The cold sound speed of several of them exceeds light above rho = 4e-3 (sly 1.34, wff1 2.17 at 5e-3), as published fits do; the flux caps it at 1.
- Tables: c_s^2 from the file's derivatives against the slope of the interpolated pressure: 1.3e-2 at 61 x 41 x 13 nodes, 1.4e-3 at 181 x 121 x 40 (second order); T(eps(T)) = T to 4e-12 in ln T; outside the table the edge's values, as the guide says.
- The divergence of B: B is the curl of one potential on every level, and the restriction takes line means of A, so the sum over a cell's faces is zero by construction; the project's wave tests on my copy print at most 2.3e-15 (|B| = 1).

## Tests: what they would not catch
RUN: nine wrong versions of one line each, switched on in my copy, against the project's own tests of the magnetised fluid (solver/src/hydro/mhd/tests.rs, mhd/tests/oblique.rs, fluid_tree/mhd_tests.rs; outputs evidence/eos-mhd/t*.txt, out_tests1.txt), and against the
two checks of this review (point functions from the 4-metric; rates in a curved metric).

| Wrong version | The project's tests | This review's checks |
|---|---|---|
| 1. sign of one upwind term of the edge field | seen by five tests | not run |
| 2. edge speeds taken from the wrong neighbour | **not seen** (both waves, field loop, refined blob, shock tube) | not seen |
| 3. shift left out of the edge field's velocities | **not seen** (star, field loop, refined blob, zero field, D Y_e) | seen: error 0.2 to 1.2, order 0 |
| 4. weights of the left-right and right-left states exchanged | **not seen** (both waves, field loop, refined blob, shock tube) | not seen |
| 5. lapse left out of the edge field's velocities | **not seen** (star, field loop, refined blob, zero field, D Y_e) | seen: error 0.06 to 0.3, order 0 |
| 6. sqrt(gamma) left out of the gauge's flux | **not seen** (star, field loop, refined blob, zero field, D Y_e) | seen: error 0.28, order 0 |
| 7. field's tension left out of the sources | **not seen** (star, two failed recoveries, field loop, refined blob, zero field, D Y_e) | seen by both |
| 8. magnetic pressure left out of the stress handed to the spacetime | **not seen** (star, two failed recoveries, field loop, refined blob, zero field) | seen by the 4-metric check |
| 9. term -(B.v)B^a left out of the energy flux | seen by the shock tube alone (not by both waves, field loop, refined blob) | seen by both |

In brackets: the tests that were run. Waves and shock tube live in flat space without shift and cannot see 3, 5, 6, 7, 8 by construction. Not run against them: the table star, the hot star with neutrinos, the recovery and energy tests after a neutrino exchange, the prolongation test.
Two safety nets are not in the table: the golden digests of two magnetised trees (solver/tests/fluid_options_golden.rs:159-160) and the bit-for-bit comparison of card and processor. They would show a later slip in one place, not a formula that was wrong
when the digest was made or that stands wrong in both texts. The code today has none of these faults; the gap matters for the rewrite.
Proposed (MAG-7): add the two checks as tests, and for 2 and 4 a two-dimensional shock (a rotor or a blast wave in a field) with a fixed reference value.

## Rewrite notes
**What it costs today.** Each formula of the fluid stands four times: unmagnetised and magnetised, for processor and card. The field alone: mhd.rs 745 + mhd/block.rs 475 + mhd.cu 1169 lines; the equations of state: eos.rs 999 +
tabulated.rs 1279 + eos.cu 522. The limiter, HLLE, sources, stress-energy and the bracketed root finder are each written once more for the field.

**One state per side, computed once.** The core of a rewrite is one plain struct; everything a face, a source or the spacetime needs is a function of it:
```rust
pub struct Thermo { pub p: f64, pub eps: f64, pub h: f64, pub cs2: f64 }
pub trait Matter: Copy {                    // Gamma-law, piecewise polytrope + thermal, table
    type Own: Copy;                         // () or (ln T, Y_e)
    fn from_state(&self, rho: f64, p: f64, own: Self::Own) -> Thermo;       // faces: no inversion
    fn from_energy(&self, rho: f64, eps: f64, own: Self::Own) -> (Thermo, Self::Own); // recovery
}
pub struct Side<const FIELD: bool> { q: Prim, th: Thermo, b: [f64; 3], vl: [f64; 3], bl: [f64; 3], w2: f64, b2: f64, bv: f64 }
impl<const FIELD: bool> Side<FIELD> {
    pub fn new(m: &Geom, q: Prim, th: Thermo, b: [f64; 3]) -> Self;
    pub fn cons(&self, m: &Geom) -> Cons;  pub fn flux(&self, m: &Geom, axis: usize) -> (Cons, Speeds);
    pub fn stress(&self, m: &Geom) -> Stress;   // sources and spacetime both use this one
}
```
- With B = 0 the magnetised flux gives the same values as the unmagnetised one (RUN, 60 000 fluxes; the project's own test asks for it bit for bit), so fluxes, sources and stress-energy can become one text without touching a golden
  digest. The switch must be a compile-time one: with B = 0 the magnetised function takes about twice the time (MEASURED, out_cost.txt: 50 against 26 ns per side, least of 9, loaded machine).
- The recovery is the exception. For the Gamma-law the bracketed solver takes about 5 times as long as the iteration on p (763 against 150 ns, least of 9) and gives other last digits. Keep the iteration where the equation of state is a formula and
  there is no field; use the bracketed solver, which failed in none of 168 000 states, for tables and fields. One result type for both: `Ok(state)`, `Floor(why, dD)`, `Failed(why)`, so that no path can change D without the budget.

**Tables.** Two numbers per node are enough at the faces besides p: ln(eps + shift) and c_s^2 itself, instead of chi and kappa. Nodes with c_s^2 between 0 and 1 then give nothing outside that range by interpolation; today c_s^2 is formed
from three interpolated numbers and can leave it. Three numbers per node instead of four, and the composition (5 more numbers per node, 5/9 of what goes to the card today) only when neutrinos are on. Checks when read: shape, finite values, eps rising with T
(count and name the exceptions), c_s^2 range, the atmosphere inside the table; one line in the log. The temperature stays taken from eps, never from p: right today, keep it.

**The staggered field.** div B = 0 should be a matter of type: a `Potential` with private data, made only by `from_function`, `prolong`, `restrict` (line means) and the time step, and a `FaceField` whose only constructor is `curl(&Potential)`.
The edge of level 0 continues the field, not the potential: ghosts such that the tangential B is copied (`gradient`). Keep the potential and its gauge wave equation: moving and merging boxes is then plain interpolation. The price is one more variable, the damping and
MAG-1.

**One text for processor and card.** The point functions above (about 450 lines) are arithmetic without memory or allocation, so they are the easiest part of the program to have once for both.

**Size.** About 1100 lines for the equations of state with reader and checks (today 2800 with the kernel) and about 1500 for the fluid's point physics, faces, recovery and staggered field, hydro and field together (today roughly 4700 in six files, without the star solver and the tests of fluid3d.rs). These are estimates, not counts.

**Keep.** The own `ln`, `exp`, `pow` (same bits on processor and card); the edge field with four states and speeds from both neighbouring faces; line means in the restriction; the stop with the cell's position when a conserved variable is not finite; the test that B = 0 is the
hydrodynamics; the wave and shock-tube tests. Add the two checks of this review as tests: the point functions from the 4-metric, and the rates in a curved metric with shift (about 150 lines each).

## Performance
MAG-6. With a table (24^3 active cells, MC, one thread, loaded machine) the rates take 11 us per active cell and stage, 6 with one state per side; the recovery 3.8 us per cell, of which 8.7 temperature inversions, each a bisection over the temperature nodes.
The composition block: read, not measured.

## Not checked, open questions
The kernels mhd.cu and eos.cu. Whether a refined box may lie at its parent's very edge, where `mag_weights` (fluid_tree.rs:204, 212) would take index 0 - 1. "gradient" in a binary and on a real card. The two runs that are to show the cause of the blind check's failure are the project's own.
