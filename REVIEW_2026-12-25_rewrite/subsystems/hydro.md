# Hydro (area `hydro`, prefix HYD), review of commit 343083a0

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.
>
> **Later note of the lead reviewer:** The branch `feat/star-balance-0.16` has changed since this report: its option with four cells at the faces acts on refined boxes too (`fluid_cells.rs:774`
> there, processor only). Measured there with WENO-Z, a star at rest gets 5 % worse, on one level 1.7 times better; with fourth order from the points at cells and faces 11 times better
> on boxes (`../04_numerics.md`, 4.2).

## Read
In full: solver/src/hydro/{mod,fluid,fluid3d,fluid_cells,fluid_scheme,fluid_options,fluid_budget,failure,prolong_fallback,fluid_tree,eos}.rs, hydro/fluid_scheme/{tests,tests/rates}.rs,
hydro/fluid_tree/{centres,centres_tests,stars,transport,outer_boundary_tests,tests}.rs, run/systems/{fluid_tree,star_tracking}.rs, run/systems/point_star.rs (to line 420 of 521);
REVIEW_2026-12-24_science.md; the star-at-rest entries of the coordination log on origin/main; verification/soft-checks/README.md; the READMEs star_drift, lost_mass, star-at-rest/trace, merger miss (other branches).
In part: spacetime/z4c.rs (matter terms, right-hand side), spacetime/z4c_grid.rs (fill, right-hand side, metric at points), hydro/eos/tabulated.rs, REVIEW_2026-12-24_code.md (through its citations only).
Not read: hydro/fluid_tree/mhd_tests.rs (MHD reviewer's), the last 100 lines of point_star.rs.

Probes: evidence/hydro/hyd (one program, subcommands named below), built against evidence/hydro/open, a copy of solver/src in which only visibility was changed (`pub(crate)` -> `pub`)
and, from HYD-2 on, two switches that are off by default (a 4th-order metric; the environment variable HYD_MUT for mutations). Outputs: evidence/hydro/*.txt. Code units G = c = M_sun = 1; density 1 = 6.18e17 g/cm^3.

## Findings
The numbers are names; the order is by severity.

### HYD-2. Cold bound matter is deleted at any density: `tau <= 0` is read as "no matter", but with a nuclear table cold matter at rest HAS tau < 0
- Severity: high (every run with a nuclear table; the other equations of state are not touched)
- Evidence: RUN: `hyd binding` (evidence/hydro/binding.txt), `hyd4 drain` (evidence/hydro/drain_*.txt); and the project's own rest-mass budget (below)
- Where: solver/src/hydro/fluid3d.rs:678-681 (the recovery) and 784 (states at faces), solver/src/hydro/mhd.rs:625, solver/src/hydro/prolong_fallback.rs:41; the same on the card: gpu/src/fluid.cu:173, 217, 247 and gpu/src/mhd.cu:439. Also on `main`: yes (card: yes).
- Why tau < 0 is physical: tau = rho W (W-1) + rho eps W^2 + p (W^2-1). The tables store ln(eps + shift) because eps is negative for bound matter (iron: -0.0012 with the atomic mass unit as the mass of a baryon, about -0.01 with the neutron's mass). At rest tau = rho eps < 0. For a Gamma-law or a hybrid gas eps >= 0, so there the test does no harm.
- Input -> expected -> actual, for a table of the cold polytrope K = 100, Gamma = 2 plus a thermal part, whose eps is lowered by a constant (this changes neither the pressure nor the first law):

  | eps lowered by | state | tau/D | expected | actual, also with `failed_recovery = "keep_density"` |
  |---|---|---|---|---|
  | 0 | rho 1e-5, v 0 | +1.0e-3 | the same state | the same state |
  | 0.0012 (1.1 MeV per baryon) | rho 1e-5 (6e12 g/cm^3), v 0 | -1.9e-4 | the same state | rho 1e-12 (the floor), path `tau_nonpositive` |
  | 0.009 (8.4 MeV) | rho 8e-5 (5e13 g/cm^3), v 0 | -9.9e-4 | the same state | the floor |
  | 0.009 | rho 1e-5, v 0.1 | -3.0e-3 | the same state | the floor |

  The table's own recovery, called directly with the same conserved values, returns the right state (error 0 in rho, 3e-17 in v): only the check in front of it loses the matter.
- What a star loses: rho_c = 1.28e-3 at rest, frozen metric, WENO-Z-HLLC, `keep_density`, outer boundary at 12-14 (evidence/hydro/drain_*.txt); rest mass removed through this path, of 1.509:

  | table, spacing | t = 1 | t = 5 | cells reset |
  |---|---|---|---|
  | 1.1 MeV, h = 0.5, as it is | -8.9e-4 | **-1.07e-3** | 49 280 |
  | the same, only the check changed to `tau <= -s D` (below) | 0 | **0** (all other losses together -6e-7) | 0 |
  | 8.4 MeV, h = 0.5, as it is | -4.42e-2 | **-5.42e-2** (3.5 %) | 85 008 |
  | the same, only the check changed | 0 | **0** (all other losses together -6e-7) | 0 |
  | 1.1 MeV, h = 1, as it is | -1.67e-3 | -1.97e-3 | 6 048 |
  | no binding energy, h = 0.5, as it is | -3.9e-6 | -1.7e-5 | 3 384 |

  The central density is the same to seven digits with either check: only the surface goes, most of it at once. In a longer run (boundary at 10) this path stopped at 1.06e-3 after t = 10.
- The project's own runs show it with the real table: verification/frontier-bns/results/g2_stageA/README.md:17: -3.20e-2 through "tau <= 0 -> atmosphere" to t = 2400 on the finer grid, -8.97e-3 on the coarse one;
  verification/frontier-bns/docs/plan_finer_g2.md:42: 9 082 and 17 643 surface cells reset at the IMPORT, where the data are set from rho, v and T, so that tau <= 0 can only come from eps < 0. (The table is not in the repository; I could not run it.)
- Why it matters: rest mass, momentum and energy of the stars' surface disappear in every nuclear-table run, about 1 % of the matter in the frontier merger, and MORE on the finer grid. Its stage A compares two grids that have lost different amounts.
  I do not claim that this explains the difference of 0.857 in the separation: that needs the run with the repaired check.
- Proposed change: compare with the lowest tau a state can have, `tau <= -s D` with s = the table's energy shift and s = 0 for all other equations of state (from eps >= -s: tau + s D >= rho W (W-1)(1-s) + p (W^2-1) >= 0, so no physical state is refused);
  or, at the root, choose the mass of a baryon when the table is read so that eps >= 0 (rho' = rho (1+eps_min), eps' = (1+eps)/(1+eps_min) - 1, an exact change of unit): then nothing in the fluid changes. Gamma-law and hybrid runs stay bit for bit; only runs with such tables change. No cost in speed. Effort S (seven places, or the reader alone).
  No open branch treats it. The reviewer of tables and MHD notes the same by reading (eos-mhd.md); not in C-1..C-43 or S-1..S-23 as far as a text search shows.

### HYD-1. The metric the fluid uses is a second-order average twice over, and in the mergers' scheme that average is 80-97 % of the error inside a star
- Severity: medium (it converges away at second order and is not wrong physics; but it wastes the fifth-order reconstruction at every resolution anybody runs)
- Evidence: RUN and MEASURED: `hyd bal` (evidence/hydro/bal.txt), `hyd boost`, `hyd rest` (evidence/hydro/rest_*.txt). My own assembly of the update agrees with `CellFluid::rhs` to the last bit, so the pieces can be exchanged one by one. Repeated by the lead with an independent star program: 6.6e-3 and 1.9e-4 at r = 4, h = 0.5.
- Where: solver/src/hydro/fluid_cells.rs:541-598 (`metric_from`: values AND derivatives at a cell = mean of its 8 corners, error h^2/8 lap), solver/src/hydro/fluid3d.rs:792-806 (`Valencia::mean`: the face = mean of two such cells,
  weights 1/4, 1/2, 1/4 along the normal and 1/2, 1/2 across, error h^2/4 d_n^2 + h^2/8 (d_t1^2 + d_t2^2)), used at fluid_scheme.rs:453. The spacetime itself is fourth order at the points. Also on `main`: yes.
- Star at rest (K = 100, Gamma = 2, rho_c = 1.28e-3): residual radial force over the weight sqrt(gamma) rho h |d alpha|, mean over four directions; every row has order 1.98-2.00 at h <= 0.125

  | r = 4 (inside) | h = 1 | 0.5 | 0.25 | 0.125 | | r = 1, h = 0.5 | r = 6, h = 0.5 | r = 7.5, h = 0.25 (near the surface, 8.13) |
  |---|---|---|---|---|---|---|---|---|
  | MC-HLLE as it is | 4.4e-2 | 1.07e-2 | 2.7e-3 | 6.7e-4 | | 4.0e-2 | 5.2e-3 | -1.1e-3 |
  | MC, exact metric at the faces only | 5.1e-2 | 1.25e-2 | 3.1e-3 | 7.9e-4 | | 4.5e-2 | 5.6e-3 | -1.1e-3 |
  | MC, exact metric at the cells only | 1.0e-2 | 2.3e-3 | 6.1e-4 | 1.5e-4 | | 2.6e-2 | 2.7e-4 | -2.0e-3 |
  | MC, exact metric at both | 1.8e-2 | 4.2e-3 | 1.1e-3 | 2.7e-4 | | 3.1e-2 | 6.9e-4 | -2.0e-3 |
  | **WENO-Z as it is** | 2.5e-2 | **6.3e-3** | 1.6e-3 | 3.9e-4 | | 8.4e-3 | 4.9e-3 | +1.3e-3 |
  | WENO-Z, exact metric at both | -6.7e-4 | **-1.9e-4** | -4.8e-5 | -1.2e-5 | | -1.3e-3 | 4.0e-4 | +4.5e-4 |
  | WENO-Z, 4th-order interpolation to both | 1.1e-3 | **-7.6e-5** | -4.1e-5 | -1.2e-5 | | -9.0e-4 | 4.3e-4 | +4.5e-4 |

- The larger part is the metric at the CELL (it enters the source terms), not the one at the face; the two errors have opposite signs and partly cancel, so repairing the faces alone makes the balance slightly WORSE on refined grids.
  Branch feat/star-balance-0.16 repairs the faces of the one-level fluid only (there the cells sit on the points and have the exact metric): it must not be carried over to the tree without the cells.
- What it does to a star at rest over a few periods (frozen metric, `hyd rest`), mean of rho_c/rho_c(0) - 1 over t = 0-100 / 100-200:

  | | as it is | 4th-order metric at cells and faces |
  |---|---|---|
  | WENO-Z-HLLC, h = 0.5 | -5.3e-3 / -7.4e-3 | **-3e-4 / -1.6e-3** |
  | WENO-Z-HLLC, h = 1, box to 14, t = 0-50 / 50-100 | -2.38e-2 / -1.79e-2 | **-2.4e-3 / -2.2e-3** |
  | MC-HLLE, h = 1, the same | -3.14e-2 / -3.68e-2 | -1.19e-2 / -2.26e-2 |

  So the shift of a star at rest shrinks by a factor of 5 or more. In the first row the box ended at 10 and its ghost layers touched the star's surface: 0.6 % of the rest mass leaves by t = 200 in both variants alike, and part of the slow drift is that.
  It does not replace what the project has already traced (the outer boundary of the lapse, the entropy error of MC).
- A star moving with v = 0.3 (exact boosted star, K_ij and shift not zero), WENO-Z-HLLC, rms error of d/dt at h = 0.5: D 7.9e-3 -> 1.3e-3, S_i 5.4e-3 -> 1.0e-3, tau 5.5e-3 -> 1.05e-3 with 4th-order interpolation; order 2.00 with either.
- Not a numerical drag: the sum of the momentum sources over a boosted star changes P_x by only 8e-7 (v = 0.15) to 6e-7 (v = 0.3) of itself per unit time at h = 0.5, the same with the exact metric (`hyd drag`);
  the centre of rest mass moves too slowly by 2.4e-4 (v = 0.15) and 5.0e-4 (v = 0.3), 1.5e-4 and 3.2e-4 with the exact metric. So this does not explain the merger time by itself.
- The way back has the same smoothing: E, S_i, S_ij at a point are the mean of 8 cells (fluid_cells.rs:955-1035); I estimate (not measured) E at the star's centre 0.6 % too low at h = 0.5.
- Relation to earlier work: the trace of the star at rest (branch verify/trace-tools-0.16) names a four-point average at the faces for the one-level fluid. Its "1 %" is 1 % of the change that is LEFT after pressure and gravity cancel, not 1 % of the source.
- Proposed change: metric at a face from the 16 points of the face's own plane (weights -1, 9, 9, -1 over 16 in the two transverse directions, nothing along the normal), at a cell from the 64 points around it in three one-dimensional passes, and the stress-energy back to the points with the SAME weights (today's two means are each other's transpose, which keeps the total momentum exchanged between fluid and spacetime balanced; keep that).
  Changes the results and golden digests of every fluid run on a tree; processor and card together. Cost on the processor: 0.81 us per cell for the cells (now 0.44) and 0.94 us for the faces (now 0), beside 1.4 us for WENO-Z-HLLC and 0.61 for MC-HLLE; with one-dimensional passes and vectors less. Effort M.

### HYD-3. The recovery refuses valid states of a Gamma = 2 gas that are cold and fast, although it has found the answer
- Severity: medium (Lorentz factor above about 3 only: jets, blast waves, fast thin ejecta; stops the run or replaces the state)
- Evidence: MEASURED: `hyd3 fuzz2` (evidence/hydro/fuzz2.txt), 20 000 states per entry, pressure guess within a factor 2 of the answer
- Where: solver/src/hydro/eos.rs:820-846 (`to_prim_with_floor_y`: the loop, the acceptance at 834 and 841). Also on `main`: yes.
- Input: u from (rho, v, p) with Gamma = 2. Expected: (rho, v, p) back. Actual: `Err("con2prim did not converge")` for this share of the states:

  | p/rho | W <= 2.5 | 3-5 | 8-12 | 30-50 | 100-200 |
  |---|---|---|---|---|---|
  | 1e-3 | 0 | 0 | 0 | 37 % | 93 % |
  | 1e-5 | 0 | 0 | 61 % | 99 % | 99.9 % |
  | 1e-7 | 0 | 16 % | 99.5 % | 100 % | 100 % |
  | 1e-9 | 0 | 73 % | 100 % | 100 % | 100 % |

  With Gamma = 5/3 none is refused (but 2 % at p/rho = 1e-11, W > 100); hybrid gas with Gamma_th = 1.75 and W up to 3: 3 of 2.4 million. A bisection of the same equation finds the refused states: p to 7e-15 of the energy density, rho to 2e-10.
- Cause (derived, agrees with the table): when p is below the last digit of e = tau + D + p, a new p no longer changes v and W, and the Newton step turns into p -> p* - (Gamma-1) v^2 (p - p*). For Gamma = 2 the factor tends to -1 as v -> 1: p swings about the answer, does not settle in 100 steps, and the last step stays above the accepted 1e-10 p. For Gamma > 2 the swing would GROW for v^2 > 1/(Gamma-1).
- What a user sees: "con2prim did not converge" and the end of the run above `cold_below`; below it a reset or the cold pressure. The comment in the code tells of the same symptom at W ~ 4 (blast wave 2); accepting 1e-10 p cured only a part.
- Proposed change: accept a step of a few last digits of e (|dp| <= 4e-16 (tau + D + p)), or use one bracketed solver for all equations of state (the tables have one). A recovery that converges today stops at the same step with the same result, so golden digests stay. No cost. Effort S; the card alike.

### HYD-4. A pressure below the floor is reported as a failed recovery
- Severity: low (rest mass is lost only with `failed_recovery = "atmosphere"`, the library's default; a run file's default is `keep_density`)
- Evidence: RUN `hyd3 floor`, `hyd3 fuzz2` (evidence/hydro/floor.txt, fuzz2.txt)
- Where: solver/src/hydro/eos.rs:833-834: the step is cut at `p_min` (default 1e-16, fluid3d.rs `pressure_floor`), so |dp| never gets small when the answer lies below. Also on `main`: yes.
- Input: Gamma = 2, K = 100, rho = 5e-10, v = 0.1, p = 2.5e-17, floor density 1e-12. Expected: rho and v kept, p = 1e-16. Actual: with `atmosphere` rho = 1e-12, v = 0 (path `reset_below`); with `keep_density` rho and v kept but p = 5e-16, twenty times the true one, and the cell counted as repaired. The same for all cold matter of this gas below rho = 1e-9 and of SLy below 3e-12.
- Why it matters: little today. A star at rest with the default floor density 1e-10 has the same budget to all digits with `pressure_floor = 1e-30` (evidence/hydro/floor.txt), because everything below 100 times the floor density already counts as atmosphere; with the default pressure floor it acts for floor densities below 1e-11 (this gas). The merger benchmark sets `pressure_floor = 1e-22` and is not touched.
- Proposed change: when the step is cut at p_min and the residual there still points downwards, return the state with p = p_min as a success. Changes results of runs that meet it. Effort S.

### HYD-5. Hybrid gas close to the causal limit: a second root, or no root, is returned without an error
- Severity: low
- Evidence: MEASURED `hyd3 fuzz2`: SLy, APR4, H4 and MS1 with Gamma_th = 1.75, 2.4 million states with sound speed below 1, W up to 3, p up to 11 times the cold pressure, three kinds of guess
- Where: solver/src/hydro/eos.rs:820-846. Also on `main`: yes
- Input -> expected -> actual: APR4, rho = 2.32e-3, W = 2.72, c_s^2 = 0.99, p guess 1000 times too high -> the same state -> rho = 4.45e-3, p 8.75 times too high, no error (a true second root: it reproduces u to 7e-16). In 5 further cases the state returned does not solve the equations (it misses u by 2e-3). In a sample of dense matter only (rho 5e-4 to 4e-3, W to 3, guess 3 to 1000 times too high; `hyd4 apr`, evidence/hydro/apr.txt) about 350 of 500 000 APR4 states come back as another state for each guess, all with c_s^2 >= 0.86, rho >= 2.1e-3 (1.3e15 g/cm^3) and W >= 2.6; SLy none.
  Where the cold fit is acausal (SLy up to rho = 1e-2, `hyd fuzz`) such answers are common: the equations then have several roots.
- Why it matters: only a collapsing core gets there. Proposed change: bracket the root, and check the residual once before returning; say in the log above which density the cold curve has c_s > 1. Effort S.

### HYD-6. The positivity limiter's guarantee holds in one dimension only
- Severity: low
- Evidence: READ solver/src/hydro/fluid_scheme.rs:391-421. Also on `main`: yes.
- What happens: each face is limited so that D - 2 lambda F stays positive. A cell has two faces in one dimension, six here: the six drains together can take up to 3 D. The published proof splits the cell among all its faces, which would need 6 lambda and a Courant factor below 1/6.
- Why it matters: a cell in a corner of a fast thin flow can still go negative; the recovery then catches it and the budget counts it. The guide should not promise positivity in three dimensions.
- Proposed change: one factor per cell for all outgoing high-order corrections (needs one more pass), or say what it does. Effort S-M.

### HYD-7. A run on one level and a run on a tree use two different fluid codes
- Severity: low (both converge to the same answer), but the costliest part of today's shape
- Evidence: READ solver/src/hydro/fluid3d.rs:336-515 against solver/src/hydro/fluid_cells.rs:541-1035. Also on `main`: yes
- Differences: `Fluid3d` holds the fluid ON the points (exact metric in the cells, mean of two at the faces), the tree in cells between them (HYD-1); `Fluid3d::rhs` runs on one core and computes every face twice; it drops the flag of a flux set to zero (fluid3d.rs:494) and counts no resets (branch warn/one-level-rest-mass treats the rest mass);
  it ignores `temperature_power` and has no Y_e; it excises within the last horizon found, the tree within the largest ever found.
- Why it matters: a finding on one level does not carry over. The trace of the star at rest was made with the one-level code; on the tree the main error sits elsewhere (HYD-1).
- Proposed change: a one-level run is a tree with one box; delete `Fluid3d`. Changes the results of one-level fluid runs. Effort M.

### HYD-8. tau is formed by a subtraction and loses digits in cold gas
- Severity: low
- Evidence: MEASURED (tools/geo_mp.py, 80 digits): relative error of tau up to 4.0e-9 at p/rho = 1e-8 (2.3e-13 of the energy density)
- Where: solver/src/hydro/fluid3d.rs:645-654 (`rho h W^2 - p - rho W`). Also on `main`: yes
- Proposed change: tau = rho W^3 v^2/(W+1) + (rho eps + p v^2) W^2, no cancellation. Changes the last digits of every run (golden digests): only together with another change. Effort S.

### For the failed physics checks
I looked for one fault that explains them and found none in the fluxes, the sources, the stress-energy or the coupling of the stages (next section). What I can say:
with a frozen metric the star at rest is shifted by the metric means (HYD-1), at second order, 5 times or more what a fourth-order metric leaves; a moving star feels no numerical drag; runs with a nuclear table lose surface matter (HYD-2), in the project's own budget 3.6 times more on the finer grid.

## Checked and found right
1. **Conserved variables, fluxes, sources, stress-energy, wave speeds** against my own version, written from the four-dimensional metric only (T^{mu nu} = rho h u u + p g; source of S_j = 1/2 sqrt(-g) T^{mu nu} d_j g_{mu nu}; source of tau = -sqrt(-g) T^{mu nu} nabla_mu n_nu; speeds = eigenvalues of the flux Jacobian).
   2000 random states (eigenvalues of gamma 0.3-10, W to 32, p/rho 1e-8 to 10, all first derivatives, K_ij and shift of order 1), 60 of them with 80 digits: D 1.2e-13, S 1.4e-13, fluxes 2.3e-13, sources 2.3e-13, speeds 9e-16, E, S_i, S_ij 2.9e-13 at points and 7.3e-13 through the cells. RUN tools/geo.py, tools/geo_mp.py.
2. **The whole update** with K_ij and shift not zero: rates of an exact boosted star, order 2.00 in all five equations. RUN `hyd boost`.
3. **Boxes that touch**: they cannot. `RefinedTree` treats boxes as closed cubes and merges two that share a face (two boxes of 17 points at x = -0.4 and 0.4 become one of 33). With the smallest gap, one parent cell, a blob crossing from one box into the other changes the totals of D, S_i, tau by at most 1.1e-13 of D in 48 steps, MC and WENO-Z. RUN `hyd sib`, `hyd3 sib2`.
4. **Covered parent cells** are recovered with the metric of before the restriction (fluid_tree.rs:859, 870). Harmless: refreshing the metric first changes no bit of the evolved fluid in 8 coarse steps of a collapsing star; only the reported density of covered cells is off, by up to 7e-5. RUN `hyd3 sib2`.
5. **Recovery, ordinary range**: W up to 2.5, p/rho from 1e-11 to 1: nothing refused; for p/rho >= 1e-6 rho back to 1.5e-14, p to 7e-15 of the energy density. 600 000 arbitrary conserved states (a tenth with tau < 0, |S| up to 1000 times the energy): never a NaN, never rho or p <= 0, v^2 < 1 always, about a fifth refused with an error. RUN `hyd fuzz`.
6. **Stages**: metric and stress-energy are exchanged within the same Runge-Kutta stage in both directions (fluid_tree.rs:670-802), and S and S_ij may be averaged separately because the trace is removed at the point (spacetime/z4c.rs:752-772). READ.

## Tests: what they would not catch
- **A table with negative eps.** Every table in the tests is made with energy shift 0 (hydro/eos/tabulated.rs:869, 882, 902, 1117, convergence.rs:385, hydro/fluid_tree/mhd_tests.rs:217), so HYD-2 cannot be seen. One line repairs this: the same round-trip test with eps lowered by 0.009.
- **The source terms with K_ij and the shift.** By reading, the tests that run by default are flat space, stars at rest (K_ij = shift = 0), or two runs compared bit for bit; the boosted-star tests are `#[ignore]`. A wrong sign of S_k d_i beta^k or a missing alpha S^{jk} K_jk would show only in the golden digests, which fix what the code did, not what is right.
  I prepared both mutations (evidence/hydro/open, HYD_MUT = 1, 2; script evidence/hydro/mut.sh) but stopped the build to spare the machine: not shown by running.
- **Suggestion**: the rates of the exact boosted star need one evaluation of the right-hand side per resolution, no evolution: seconds, not minutes. As a default test (order 2 in all five equations) it catches both mutations. The force balance of a star at rest at r = 1, 4, 7.5 likewise, with a bound on its size.

## Rewrite notes
Today: fluid.rs 294, fluid3d.rs 1638, fluid_cells.rs 1389, fluid_scheme.rs 507, fluid_options.rs 129, fluid_budget.rs 568, failure.rs 300, prolong_fallback.rs 358, fluid_tree.rs 1602, eos.rs 999, mhd.rs 745 lines (tests inside included), 8529 together. My guess for one path with hydro and field: about half.
1. **One update for every fluid.** `trait Fluid { const N; fn flux(face, dir, left, right) -> [f64; N]; fn source(cell, prim, cons) -> [f64; N]; fn recover(cell, cons, guess) -> Outcome; }`. Hydro is N = 5; Y_e and tracers ride on the mass flux; the magnetic field adds its components to the states and takes the electric field from the same face values. Left and right states are arguments: today `Valencia` carries `ye, ye_r, lt, lt_r, atm_lt` as fields that are rewritten per face. Delete `Fluid3d` and `Fluid1d`: one level is a tree with one box.
2. **Faces once.** Per direction: reconstruct, solve, store the flux array; the update, the flux registers and the electric field read it. The zeroed-flux flag is part of the array.
3. **Where the metric lives.** Spacetime on the points, as now. Per stage, `FaceGeometry` (lapse, shift, gamma_ij and what follows from them, 14 numbers, values only) from the points of the face's plane and `CellGeometry` (the same plus K_ij and the derivatives, 45 numbers) from three one-dimensional passes; stress-energy back with the transposed weights. Arrays per quantity, not a record of 424 bytes per cell.
   Alternative: spacetime at the cell centres (`Z4cGrid::set_centred` exists): no interpolation to cells, but restriction and prolongation of the spacetime become interpolations.
4. **One recovery.** `Outcome { prim, cons, what: Solved | PressureFloor | ColdCurve | Atmosphere(reason) }`: always a pair (prim, cons) that belongs together, the difference goes to the budget. One bracketed root for every equation of state, with and without field; convergence measured in last digits of the energy; `eos.tau_min(D)` is the only place that knows the lowest energy. Then `reset_below` and `cold_below` have no work left.
5. **Time.** Keep the three-stage third-order scheme and the exchange within the stage. Ghost cells at level edges are linear in time today (fluid_tree.rs:617-666), second order; a cubic through both ends and their rates costs one more stored rate.
6. **Keep**: conservative restriction, flux registers, merging of boxes that touch, the budget with its paths, the fall-back of the prolongation, HLLE, HLLC and the four reconstructions, the atmosphere falling with radius.
7. **Invariants and how to hold them**: conservation to round-off (exists); order 2 and a size bound for the boosted star's rates and the star's balance (new, seconds); prim and cons consistent after every recovery (debug assertion); no repair without an entry in the budget (the only constructor of `Outcome` that changes `cons` takes the counter).

## Performance
Processor time of one core per cell, one evaluation (`evidence/hydro/perf.txt`): metric at the cells 0.44 us, right-hand side MC-HLLE 0.61, WENO-Z-HLLC with the limiter 1.40, recovery 0.15, stress-energy back to the points 0.08; `Fluid3d::rhs` with MC-HLLE 0.79.
So with MC-HLLE two fifths of a stage go into averaging the metric.

Leads, READ only: every stage recovers the primitives twice from the same conserved values (`update_primitives`, then `rhs_ye`: fluid_cells.rs:790-852 and 860-929); `metric_from` computes gamma_ij and K_ij twice (values, then values with derivatives); `Fluid3d::rhs` computes each face twice on one core (C-32, C-34 and C-35 not judged).

## Not checked, open questions
- The frontier merger with the repaired check (HYD-2): how much of the separation's change with resolution is the lost surface? Needs the table and the card.
- Comparison with exact Riemann solutions in three dimensions (the fluxes themselves are checked, and the update is conservative, so the jump conditions hold); order in time; `prolong_fallback` by running; moving boxes by running (the project's tests cover their conservation).
- hydro/fluid_tree/mhd_tests.rs; the card's version of every finding (read only at the lines named); the migration test itself.
