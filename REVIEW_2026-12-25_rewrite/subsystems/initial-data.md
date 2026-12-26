# initial-data (IDA)

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.

Commit `343083a0`; `main` = `517c66a6`. Paths are relative to the work folder. Probes and logs are in
`evidence/initial-data/`: `p1` (Bowen–York, spectral solver), `p2` and `p3` (run-file data against the spectral solution, cost,
stars, XCTS, TOV, readers), `p4` (XCTS through run files), `p5` (XCTS with every source; the proposed cures), `scripts/*.py`
(own solvers and the key test in Python). The finding numbers from IDA-2 on differ from version 1 of this file.

## Read

- In full: `solver/src/initial_data/{mod,punctures,two_punctures,poisson,multigrid,xcts,lorene,fuka}.rs`, `xcts/tests.rs`,
  `solver/src/hydro/fluid3d.rs` (with `Tov`), `solver/src/hydro/fluid_tree/stars.rs`, `solver/src/run/runner/refined_fluid.rs`,
  `tools/lorene-export/*`, `tools/fuka-export/*`, guide pages `initial-data.md`, `lorene.md`, `fuka.md`.
- In part: `solver/src/run/runner.rs` (all code, not its tests), `solver/src/run/runfile.rs` (parser of `[initial_data]`),
  `initial_data/fuka/tests.rs`, `solver/src/run/systems/point_star.rs`, `docs/guide/src/black-holes.md`.

## Findings

No earlier review covers these files (`REVIEW_2026-12-24_code.md:29`), so no finding has an earlier ID.

### IDA-1. On the grids of the reference binary the default solver for moving or spinning punctures is 13 to 19 % off in the correction u, does not converge with those grids, and leaves the missing mass as a constraint violation at the edges of the boxes

- Severity: high. It is the default and it is silent, but the holes themselves are nearly right (see "how much it matters").
- Evidence: MEASURED. `p2/r1.log` and `p3/kink.log` (through `runner::build`), `p3/fd.log`.
- Where: `solver/src/run/runner.rs:284-317` (level by level, one way), `solver/src/initial_data/punctures.rs:140-181`; the
  default: `solver/src/run/runfile.rs:1697`. Also on `main`: yes (`runner.rs:290,297` there).
- What happens: the source of the puncture equation sits within about one bare mass of each hole. Level 1 has a spacing of
  several bare masses, cannot resolve it, and still supplies the boundary values of level 2, and so on down. Nothing goes back
  up, so finer inner levels do not repair it. For the R1 binary (bare masses 0.483, outer boundary at 80) the exact mass is
  0.995703 (spectral solver, checked below). Level 1 alone gives:

  | spacing of level 1 | run file | mass of the data far out | error of u |
  |---|---|---|---|
  | 2.0 | `binary_r1.toml` | 0.99132 | −14.8 % |
  | 5/3 | `binary_r1m.toml` | 1.00144 | **+19.3 %** |
  | 4/3 | `binary_r1f.toml` | 0.99188 | −12.9 % |
  | 1.0 | – | 0.99518 | −1.8 % |

  The sign depends on where the holes fall between the points. The three runs of the resolution series therefore start from
  data whose masses differ by 1 %, not from a converging sequence.
- The constraint after the first restriction (rule of `mesh/refinement.rs:137`), around the edge of each finer box of `binary_r1`:

  | edge of level | max \|H\|, default / spectral | sum of \|H\|h³, default / spectral | mass in it, default / spectral |
  |---|---|---|---|
  | 2 (r = 34) | 2.3e-5 / 2.4e-8 | 0.95 / 2.5e-4 | −3.9e-3 / 5e-7 |
  | 3 (r = 17) | 6.9e-6 / 4.4e-7 | 3.0e-2 / 2.8e-4 | +1.3e-4 / 9e-7 |
  | 4 (r = 8.5) | 2.3e-4 / 4.5e-5 | 0.10 / 7.9e-4 | −5.0e-4 / 4e-6 |

  The three add up to −4.2e-3; the mass far out is too small by 4.4e-3. The two measurements agree: the missing mass is
  constraint violation, which the evolution then radiates or damps.
- How much it matters: near the holes u is off by 8e-5 only (1.4 %). The project's runs found horizon masses of 0.5048 to 0.5050
  (exact 0.50508; `verification/orbiting-binary/results/README.md:120-121`) and no change of the merger time with spectral data
  (`:78-83`). What it does touch: every statement about the mass of the data, convergence tests, and energy balances. The balance
  "M_H + E_rad = 0.997 against E_ADM 0.996 (0.1%)" (`:25`) takes the paper's mass; the data of that run (M/48) have 0.9919 far
  out, 0.5 % less, so it does not test that run.
- Who is hit: 18 of the 22 run files in the repository with momenta or spins use the default. `roemer check` says nothing about the
  solver or its error, and the guide says the difference "falls with its grid" (`docs/guide/src/black-holes.md:62-63`).
  `kind = "xcts"` with black holes has the same error (0.991314 against 0.991316 on the same 49³ grid) and no alternative.
- Cost is no argument for it: on one thread `binary_r1` takes 23 s of processor time with the default and 24 s with the spectral
  solver (3.6 s to solve, 20 s to evaluate at 2.67 million points). The 114 s against 21 s seen earlier were wall-clock times on a
  loaded machine, and the 21 s left out the evaluation; they should not be quoted.
- Proposed change: make the spectral solver the only one for one or two holes and drop the key `solver` in format 4. For three or
  more holes keep finite differences, but take the source of a coarse level from the finest box that covers each cell (not tried).
  Changes the initial data, so golden digests of those runs change (Author's agreement). Speed: same, or 3 times faster (see
  Performance). Effort S for the default, M for three holes.

### IDA-2. `kind = "xcts"` with a compact star silently returns a different star: 0.647 instead of 1.448 solar masses, reported as converged

- Severity: high (wrong spacetime without a word; a supported but less common case)
- Evidence: RUN and MEASURED, `p4/p4.log` (also through `runner::build` from a run file), `p3/xcts.log`, `p5/power.log`
- Where: `TovMatter`, `solver/src/initial_data/xcts.rs:183-191`; `solver/src/run/runner.rs:448-452`; the log line in
  `solver/src/run/systems/point_star.rs:394-404`. Also on `main`: yes, by reading (`runner.rs:441` there; same `TovMatter`, same start from flat space).
- What happens: with the density given as a function of position, the equation for ψ has two solutions. Starting from flat space,
  Newton finds the weaker one as soon as the star is compact enough. 33³ points; Γ = 2 has K = 100 (maximum mass at ρ_c = 3.18e-3):

  | star | M/R | ψ(0): star / solve | mass: star / solve |
  |---|---|---|---|
  | Γ = 2, ρ_c 2.8e-3 | 0.206 | 1.3315 / 1.3313 | 1.6325 / 1.6312 (right) |
  | 3.0e-3 (still a stable star) | 0.211 | 1.3455 / 1.3383 | 1.636 / 1.605 |
  | 3.4e-3 | 0.218 | 1.3713 / 1.3173 | 1.636 / 1.420 |
  | 7.993e-3 (the unstable star of collapse tests) | 0.248 | 1.5596 / 1.2210 | 1.448 / 0.647 |
  | SLy, 2.0e-3 (with IDA-4 repaired) | 0.239 | 1.3331 / 1.3266 | 1.816 / 1.783 |
  | SLy, 2.4e-3 (with IDA-4 repaired) | 0.268 | 1.4043 / 1.2722 | 1.961 / 1.360 |

  The residual is below 1e-12 in every row, and a finer grid gives the same wrong star (49³: 0.6472). `validate` accepts the file. The
  run's log prints the mass of the TOV star (`tov.mass`), so it says 1.4476 while the grid holds 0.647. A check of the constraints
  would not show it: both solutions satisfy them. The star is simply not in equilibrium in that spacetime.
- Proposed change: let `TovMatter` give the rescaled sources ψ⁸ρ and ψ⁸S with the star's own ψ, and `psi_power() = 8`. The solver supports it
  and its documentation names the reason (`xcts.rs:166-170`), but nothing uses it. Tried in `p5/power.log`: the right star in all 13
  cases (up to M/R = 0.32, APR4) from flat space, in 6 or 7 Newton steps instead of 7 to 12. The star's metric as first guess is not enough: near the
  density where the two solutions meet it can fail (SLy at 2.0e-3 on 41³: no convergence in 40 steps, `p5/sly.log`). Also compare the mass of the
  result with the star's and stop if they differ by more than a few per cent. Results of files that work today change by the
  truncation error (1.3998 → 1.4000 for a star of 1.4002). Effort S. Must come with IDA-4, whose repair alone would let heavy SLy stars in.

### IDA-3. Imported LORENE and FUKA data are refused for valid grids, because the look-up key rounds exact ties

- Severity: medium (a loud error, but it comes after the evaluation, and its advice cannot help)
- Evidence: RUN, `p3/read.log`; the cure MEASURED, `keys.log`
- Where: `solver/src/initial_data/lorene.rs:136-138` (`key`), used at `:502-512`, `:515-575`, `:587-607`. Also on `main`: yes (`lorene.rs:137` there).
- What happens: a point's key is its coordinate times 10⁶, rounded. The points go to the exporter in km and come back divided by the same
  number, which can change the last bit. If coordinate × 10⁶ ends in exactly .5 (odd multiples of 1/128, for example), that bit
  decides the rounding and the point is "missing".
  Input: the cell centres of a box of 14³ cells of 9/64 (coarsest spacing 9, seven levels), written with `write_points`, read
  back through a values file. Expected: covered. Actual: "the imported values do not cover this grid (1016 points missing …): the
  grid changed since they were evaluated; run roemer lorene-points … again".
- How often: of 162 combinations of coarsest spacing (1.5 to 24) and levels (1 to 9), 29 fail with LORENE's unit and 32 with FUKA's,
  among them spacing 6 with 8 levels, 3 with 7, 1.5 with 6 and 4.5 with 6. All have fine innermost boxes, so it will
  meet the first high-resolution merger. No run file in the repository is hit.
- Proposed change: multiply by a power of two, `(c * 1048576.0).round()`. Of 11,304 layouts (942 spacings, 1 to 12 levels) 5,839 have a
  coordinate exactly on a tie today and none with 2²⁰. One line, no result changes. Better: no map at all (see Rewrite notes). Test: the case above. Effort S.

### IDA-4. `kind = "xcts"` with a star and a piecewise polytrope (`eos = "sly"`, `"apr4"`, …) always fails in the first step

- Severity: medium (documented combination; fails with an error, no wrong result)
- Evidence: RUN, `p4/p4.log`, `p3/xcts.log`; the cure RUN, `p5/sly.log`
- Where: `Tov::energy_density`, `solver/src/hydro/fluid3d.rs:1032`, and `PiecewisePolytrope::cold`, `solver/src/hydro/eos.rs:298-302`.
  Also on `main`: yes, by reading (`fluid3d.rs:989`, `eos.rs:274` there).
- What happens: outside the star the density is 0 and `cold(0.0)` returns `(0, NaN, 0)`, because it divides 0 by 0. The energy density
  is then 0 × NaN. Input: `kind = "xcts"`, `[initial_data.star] rho_c = 1.45e-3`, `[fluid] eos = "sly"`. `validate` accepts it, `roemer check`
  describes it, the run stops with "XCTS: the residual is not finite (Newton iteration 1)". The same star with `kind = "tov"` works.
- Proposed change: return ε = a₀ at ρ = 0 in `cold`, or 0 for ρ = 0 in `energy_density`. With the sources set to 0 there, SLy and APR4
  stars of 1.40 and 1.35 come back right (1.4028 for 1.4019, 1.3524 for 1.3515). One line; no working run changes. Effort S. Together with IDA-2.

### IDA-5. Two superposed stars are each about 9 % heavier than asked for at a separation of 45 km

- Severity: medium (documented as approximate, but the size is not, and nothing prints it)
- Evidence: MEASURED, `p3/stars.log`, `p4/p4.log` (rest mass of one star, summed on a grid of 0.4, against the same sum for the star alone)
- Where: `solver/src/hydro/fluid_tree/stars.rs:138-160`, `superposed`. Also on `main`: yes (the file is identical there).
- What happens: two stars of 1.400 (rest mass 1.506), at rest:

  | separation | rest mass of each | Hamiltonian constraint at the centre | rest mass with the adjusted form (below) |
  |---|---|---|---|
  | 20 | +13.5 % | −13 % | +0.02 % |
  | 30.47 (45 km) | +8.6 % | −8.7 % | 0.00 % |
  | 60 | +4.3 % | −4.5 % | 0.00 % |

  The companion's field is added to the volume element while the density stays that of the star alone. The rest mass is conserved, so
  the star stays too heavy. By this arithmetic a star whose rest mass alone is above 1.66 would start over the maximum of 1.80 at 45 km.
- Proposed change: the project already has the remedy for two boson stars, where it is the default: `superposition = "adjusted"`
  (`initial_data/boson_star.rs:710`), which subtracts the companion's metric at the star's centre. For two equal stars it removes the error in
  the rest mass (last column; the constraint was not measured with it). Offer it for `kind = "stars"`, and print each star's
  rest mass on the grid next to the one asked for. Changes results of runs with two stars if it becomes the default. Effort S to M.

### IDA-6. The spectral solver does not say how accurate it is, and "solved to round-off" holds only for easy binaries

- Severity: low
- Evidence: MEASURED, `p1/c.log`, `p1/d.log`
- Where: `solver/src/run/runner.rs:278-282`; `docs/guide/src/run-files.md:52`, `black-holes.md:50-51`. Also on `main`: yes.
- What happens: the spread of the ADM mass over directions, which is zero for the exact solution, at the default 40 × 40 × 16: R1 6.5e-12, mass
  ratio 10 4e-8, mass ratio 100 2.5e-6, two holes with spins of about 0.9 1.4e-5, one hole with P = 5 m 9e-5. All of these are good
  enough to start a run, but the user is not told. The code has the numbers (`adm_mass_and_spread`, `puncture_masses`), calls
  neither outside `two_punctures.rs`, and does not print even the masses of the holes, which everybody needs in order to set up a binary.
- Proposed change: log M_ADM with its spread and the holes' masses, and warn above 1e-6. No result changes. Effort S.

### IDA-7. The importers refuse a speed above that of light also where there is no matter

- Severity: low (it is not known whether real files contain such values; I had none)
- Evidence: RUN with synthetic files, `p3/read.log`
- Where: `solver/src/initial_data/lorene.rs:436-463`; new in this release candidate, not on `main`.
- What happens: one vacuum point with U^x = 1.5 → "the fluid's speed 1.64 is not below that of light … not the data of a star", for LORENE and FUKA. The
  velocity of nothing has no meaning, and `tools/lorene-export/lorene_export.C:67` passes LORENE's value on unfiltered.
- Proposed change: test the speed only where ρ > 0 and store 0 elsewhere. No result changes. Effort S.

### IDA-8. A star with Γ close to 1 uses up all memory

- Severity: low
- Evidence: RUN, `p3/tovbad.log`: K = 10, Γ = 1.1, ρ_c = 1e-3, allowed by the parser (`gamma > 1`), aborts after 13 s with 4 GB allowed
- Where: `solver/src/hydro/fluid3d.rs:1059-1079`, `Tov::integrate_to`: a fixed step of 1e-4 until the pressure has fallen by 10¹⁴, every step stored.
  Also on `main`: yes (`:1035` there).
- Proposed change: end with an error beyond a largest radius. `Tov::solve` should return a `Result` (today it panics on bad input). No result changes. Effort S.

### IDA-9. Small things in the importers and a stale line

- Severity: low
- Evidence: RUN (`p3/read.log`) for the first, READ for the others. `main` not compared.
- NaN in a header number (orbital frequency, separation, masses, M_ADM) is accepted and printed. K_ij in a wrong unit and a shift with the other sign are accepted
  too; the constraint at t = 0 would show the first (see rule 2 below). A point count of 2⁶¹ + n wraps and is read as n, harmless.
- `lorene_export.C:165,215,217` do not test `fclose`: a full disk leaves a short file, which the reader refuses.
- `initial_data/punctures.rs:15` still says that data with momentum and spin "follow later".

## Checked and found right (keep these)

- **Bowen–York curvature**: equal to an independent vector formula to 4e-16 at 200 points; P and J from integrals over spheres of radius 6 and 20 equal ΣP
  and Σ(S + x × P) to 10 digits (`p1/a.log`).
- **Spectral solver**: M_ADM of one hole with S = 0.5, 1 and 5 m² is 1.0846851040, 1.2504231264, 2.3736520656, equal to my own axisymmetric solver
  (Python) in every digit, also with the spin oblique to the axis of the map. With P = m: 1.49932280 against 1.49932279. Hand-derived limits
  (M−m)m³/S² → 2/5 and (M−m)m/P² → 5/8 are met. R1: 0.995703306754, puncture masses 0.505085 (published 0.996 and 0.505).
  The constraint evaluated with my own 8th-order differences falls exponentially with the number of modes. It converged for every hard case tried:
  separations 0.2 to 200, mass ratio up to 100, spin 0.9, P = 5 m, any axis.
- **The XCTS equations, every source term**: a star boosted to v = 0.3 oblique to the axes is an exact solution with a curved conformal metric, ū, K, ∂_tK and a momentum
  density, all non-zero. With exact boundary values the solver reproduces it: Γ = 5/3, 33 to 65 points per side, order 4.0 in ψ, 3.95 in the lapse, 3.6 in the shift, 2.6 in
  K_ij; Γ = 2 (kink at the surface) to 6e-6 or better at spacing 0.375 (`p5/{conv,conv3,smooth}.log`). `psi_power = 8` gives the same star (`p5/mut.log`).
- **XCTS convergence test**: a solve that does not converge is an error (`max_newton = 2`), and with the linear solver crippled to one iteration it still ends at the
  right answer. I looked for a false "converged" in the damping and in the test `rel <= 0.5` and found none.
- **TOV**: mass, rest mass, central lapse and ψ⁴ agree with my own integration (enthalpy as variable, 8th order) to about 2e-8 or better for seven stars, Γ from 4/3 to 2.75,
  stable and unstable; for example 1.400159730 and 1.506176244. The radius is right to the step, 1e-4, except for Γ = 4/3 (300.39 for 300.74: the integration stops at 10⁻¹⁴ of the central pressure).
- **One boosted star**: E → γM and P → γMv as the sphere grows; both constraints with matter hold to about 1e-5 or better inside; outside they fall at 4th order.
- **Readers**: 201 different cuts of a LORENE and of a FUKA file, wrong and absurd counts (2⁶⁰, 2⁶⁴−1), the other byte order, density in g/cm³,
  coordinates in m, NaN in a field: all refused, no panic, no large allocation.
- **FUKA's units**: lengths and densities are converted each by its own constant, so 16πρ is off by 6.8e-5 against the metric. Far below any truncation error.

## Tests: what they would not catch

- `spectral_puncture_data_on_every_level` (`runner.rs:1977-1994`) compares the two puncture solvers with a coarsest spacing of 0.4 for holes of 0.5 and allows 5e-3 in χ.
  No test uses the spacing of a real run, where IDA-1 appears.
- The XCTS star is tested at ρ_c = 1.28e-3 only, and with a piecewise polytrope it is only parsed (`runfile.rs:2474-2478`), never solved: IDA-2 and IDA-4.
- No XCTS test has a momentum density, ū, ∂_tK or `psi_power`. In my probe the other sign of 16πS_j moves the shift by 0.14 (its size is 0.15), the other sign of ū by 3e-3, a
  missing ∂_tK the lapse by 8e-3; all would stay green. The boosted star with Γ = 5/3 on 33 and 49 points (about 20 s on one thread) is a ready test for all of them.
- The importers' tests use grids whose coordinates have no ties (IDA-3).
- `kind = "stars"` is compared with an imported copy of the same superposition, so the formula stands on both sides. No test looks at a rest mass (IDA-5).

## Rewrite notes

**One interface, built once.** Today the kinds of data are matched in at least five places (layout, checks, spacetime, fluid, description), a star is solved at ten
places and a values file read at four (C-16, C-17). Instead:

```rust
pub trait InitialData: Sync {
    fn adm(&self, x: [f64; 3]) -> Adm;               // metric, extrinsic curvature, lapse, shift
    fn fluid(&self, x: [f64; 3]) -> Option<Prim5>;
    fn centres(&self) -> &[[f64; 3]];                // for the boxes that follow
    fn report(&self) -> DataReport;                  // asked-for and obtained masses, solver, steps, error estimate
}
```

One `Arc<dyn InitialData>` is made from the run file and handed to all of them; `fill_initial` becomes one loop over boxes.

**Three rules, each with its guard:**
1. The data are those asked for: `report` compares obtained with requested masses; more than 1 % off is an error unless the kind is declared approximate. It would have caught IDA-2 and -5.
2. The data satisfy the constraints: print H and M per level at t = 0, *after one restriction*, so the box edges count. It would have caught IDA-1 and -5 (not -2).
3. The data do not depend on the boxes: one solution evaluated everywhere; test two layouts for equal bits at shared points.

**Keep as it is:** `two_punctures.rs`, the boosted star, `Tov` (add a `Result` and a largest radius), the file formats and their strict readers, the XCTS solver with Poisson and multigrid.
**Merge or drop:** the solver half of `BowenYorkData` for one and two holes. `kind = "xcts"` in run files: for black holes ψ is by construction the puncture solution, so only the lapse is new
(one linear equation, with ψ from the spectral solver); for a star it only re-derives the TOV metric with an error. Drop both from format 4.
**What XCTS would be good for** is two stars: with the superposition as free data and the rescaled matter as source it would remove the constraint violation of IDA-5. Every term needed is there and
right. Two pieces are missing: levels that feed back, and far-field boundary values for free data that fall off like 1/r. Today's assume compact sources; with them the boosted star had not
converged after several minutes (`p5/mut.log`, stopped), with exact boundary values it takes 5 steps. Effort L.
LORENE and FUKA: one container in the order of the boxes' points, compared with the grid's coordinates to 1e-9, instead of a hash map.

## Performance

- Processor time on one thread, `binary_r1` (2.67 million points): default solver 23 s; spectral 3.6 s + 7.5 µs per point = 24 s. At 32 × 32 × 8 it is 0.5 s + 2.75 µs per point = 8 s, with u equal to 2.4e-11
  (`p3/time.log`): choosing the resolution by the error estimate would make it 3 times faster than either.
- A TOV star costs 0.01 to 0.02 s and about 3 MB, a Γ = 4/3 star 0.5 s and about 100 MB (times measured, memory computed from the arrays). Solving it at ten places is untidy, not slow.
- Imported data take about 650 bytes per point while being read (file, arrays, samples, map; READ): 1.7 GB for a 2.7-million-point run.

## Not checked, open questions

- Real LORENE and FUKA files; the two exporters were read, not compiled. The order of the Poisson solver (its tests were read, not repeated). Horizon finders on these data.
- What IDA-1 does to an evolution, beyond the project's own comparison. The proposed coarse source for three or more holes.
- Stars from tabulated equations of state and the reader of those tables (see `reviews/eos-mhd.md`). LORENE and FUKA are the only kinds of data read from files; there is no reader of general 3+1 data to test.
- arXiv is not reachable from here: published values are those quoted in the repository, or from memory.
