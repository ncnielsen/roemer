# What the software provides for this study

The items of the plan's section 4 as they are done. Each names the library pieces and the test that accepts it.

## S1. Light on the refinement tree (17 Dec 2026)

The boxes of `RefinedTree` now carry electromagnetic fields (the built-in `Maxwell` matter) through everything a run
does to them, on the processor and on the GPU:

- **Layouts with light.** `RefinedTree::puncture_layout_with(.., Some(Arc::new(Maxwell)))` and
  `RefinedTree::layout_with_matter(layout, Arc::new(Maxwell))` (for example on `refinement::nested_cubes`) make
  boxes with E and B; `RefinedTree::fill_em` sets the field in every box in global coordinates.
- **Boxes created during a run keep it.** Moved boxes keep their own grids; merged boxes, boxes made by a regrid
  and boxes restored from a checkpoint's layout are made with the run's matter (`Z4cGrid::empty_box`). The six
  field components are prolonged into the boundary bands and new layers and restricted into the parents exactly
  as the metric fields are: a tree with one box per level steps to the same bits as the `Refined` chain.
- **GPU.** `GpuZ4c::for_grid` builds each box with its grid's matter; `GpuRefinedTree` follows on the device,
  merges and regrids through the processor, and equals the processor tree bit for bit (test GR11, emulated:
  10 follows on the device, 2 merges, 7 regrids, 0 values differ over 60 steps). The same holds for `MaxwellCleaning` (S4, eight
  fields): the field count is taken from the matter, never assumed.
- **Not yet:** run files (S2, after the extension registry of 0.10), observers of the light's energy and angular
  momentum (S3). (Divergence cleaning, S4, is a separate item.)

**V2** (`solver/tests/tree_light.rs`): the weak pulse (A = 10⁻³, σ = 2, r0 = 8, κ = 1) through three nested boxes
(half-widths 16, 8, 4), flat space, against the exact solution. U and J_z are measured on the coarsest box, which
holds the finer boxes' values by restriction.

Coarse grid (65 points, spacing 0.5 → 0.125), relative field error per box and U, J_z over their exact values:

| t | box 0 | box 1 | box 2 | U | J_z |
|---|---|---|---|---|---|
| 2 | 1.3 % | 0.44 % | 0.07 % | 1.0081 | 1.0079 |
| 4 | 1.9 % | 1.5 % | 0.19 % | 1.0120 | 1.0115 |
| 8 | 2.1 % | 2.1 % | 1.7 % | 1.0129 | 1.0122 |
| 14 | 2.4 % | 2.3 % | 4.7 % | 1.0090 | 1.0091 |

U and J are kept to 1.3 % throughout (the plan asks 2 %; the 1.2 % at t = 4 is the plan's checked value for the
chain of boxes, reproduced). At t = 14 the pulse has left the innermost box, whose remaining field is small, hence
its larger relative error.

Convergence (`light_on_the_tree_converges`): the narrower pulse of the quick test (σ = 1.5, r0 = 6) to t = 4, when
it lies across all three boxes (half-widths 12, 6, 3), on spacings 0.5 and 0.4; fourth order predicts a factor
(5/4)⁴ = 2.44:

| t | U − 1 | J − 1 | field error ratio, boxes 0, 1, 2 |
|---|---|---|---|
| 2 | 1.90 % → 0.79 % (2.40) | 1.88 % → 0.74 % (2.55) | 2.54, 1.89, 2.34 |
| 4 | 2.65 % → 1.00 % (2.64) | 2.53 % → 0.91 % (2.76) | 2.66, 2.43, 2.25 |

The plan's medium grid for the plan's pulse (81 points, spacing 0.4, to t = 14) was not run to the end on the
shared laptop (it needs about four hours of four threads); it is the next check when a machine is free.

The quick test (a narrower pulse in a smaller tree to t = 2, two minutes) runs with the suite; the long one is
`cargo test --release -p numerical-relativity --test tree_light -- --ignored --nocapture`.

## The study as an extension (S2, S3, S5 and the watch of S4; 17 Dec 2026)

The study's pieces are the first real extension of the registry of 0.10 (`solver/src/registry/`, guide chapter
"Extensions"): the crate `numerical-relativity-light` in this folder (`src/`), registered by
`numerical_relativity_light::extension::Light` and built into the program with `cargo install roemer --features
light` (`roemer extensions` lists the pieces and their keys). No fifth run loop: a run file of this study is an
ordinary format-2 file, run by the one loop, checkpointed, resumed and branched like any other, on the processor or
the GPU.

A run file of the plan's coarse grid (section 6):

```toml
format = 2
[grid]
spacing = 4.0            # half-widths 128, 64, …, 1: spacing 0.5 at r < 16
points = 65
levels = 8
[initial_data]
kind = "light_pulse"
amplitude = 0.7
kappa = 1.0              # σ = 2, r0 = 8, ω = 1 and the two solves are the defaults
[light]                  # cleaning = true, kappa = 1.0: with damped divergence cleaning (S4)
[gauge]
kappa1 = 0.02
eta = 1.0                # 1/M
[evolution]
t_end = 60.0
courant = 0.25
dissipation = 0.1
device = "gpu"
[[observe]]
kind = "horizon"         # before the observers that use the horizon
every = 0.5
[[observe]]
kind = "light_budget"    # spheres r = 6, 10, 12
every = 0.5
[[observe]]
kind = "light_centre"
every = 0.5
[[observe]]
kind = "trapped"
every = 0.5
[[observe]]
kind = "em_constraints"  # r < 12, limit 1e-2
every = 0.5
[[observe]]
kind = "negative_lapse"
every = 0.5
```

### S2. The light pulse as initial data

`[initial_data] kind = "light_pulse"` (`src/pulse.rs`): the pulse of section 2 (`src/packet.rs`, the prototype's,
taken over with its tests) with the keys `amplitude` (required), `kappa` (1), `sigma` (2), `r0` (4σ), `omega` (1).
Its `fill_tree` makes the constraint solve of `initial_data::solve_with_momentum_using` (conformally flat, maximal
slice) twice, as the plan asks: a coarse solve (`coarse_spacing` 1 out to `coarse_extent` 128) and a fine one
(`fine_spacing` 0.25 out to `fine_extent` 32), blended between r = 18 and 24 (`blend`) with a quintic step. Every box
point takes ψ and Ā_ij from the solves by sixth-order interpolation (exact where a box point is a solve point), and
E^i = ψ⁻⁶Ē^i, B^i = ψ⁻⁶B̄^i with the exact flat pulse (Ē, B̄) at the point itself; α = 1 or ψ⁻² (`[gauge]
initial_lapse`), β = 0.

Two details make the blend converge, found while testing it:

- **The fine solve is nested in the coarse one.** Its Poisson problems (V^i, U, ψ − 1) take their boundary values
  from the coarse solve's solutions of the same problems, as the puncture solver nests its boxes. With the
  free-space boundary values (monopole and dipole) the two solves differed near the fine boundary by the omitted
  multipoles, and the constraint violation in the blend did not fall with resolution (test case below: H 6.9·10⁻⁴
  → 5.7·10⁻⁴ when every spacing was halved).
- **Ā_ij next to the fine solve's faces.** `initial_data` sets the derivatives on the two outermost layers to zero,
  so Ā_ij is wrong two and three layers inside the faces, and with it the Hamiltonian constraint's source there,
  which shifts ψ everywhere by about 10⁻⁶. Inside the coarse solve, the fine solve takes that source from the
  coarse one (the patch is in the study's code; the library's solve is unchanged). With a coarse solve of the
  same spacing the blended data then have the fine solve's constraints to three digits in every shell
  (8 < r < 10: H 9.13·10⁻¹⁰ against 9.17·10⁻¹⁰). The blend must lie four fine points inside the fine solve.

`[light]` (`src/light.rs`) supplies the boxes' matter: `Maxwell`, or `MaxwellCleaning { kappa }` with
`cleaning = true` (`kappa`, default 1). Both pieces declare `gpu: true`. The pulse without `[light]` is refused
before the solves (the boxes would carry no field). With `solver = "gpu"` the Poisson iterations run on the GPU
(conjugate gradients, equal bit for bit to `solver = "cg"` on the processor); the default is the processor's
multigrid-preconditioned method. A run records its solves in the output attribute `light_pulse` (U and J flat, M
of each solve, J by the surface integral, iterations).

### S3. Observers

`src/observers.rs`, each on the boxes of the run (`SystemView::Tree`), each with its state in the checkpoint:

| Kind | Columns | What |
|---|---|---|
| `light_budget` | t, E_total, J_total, then per sphere R: E_in_R, J_in_R, E_out_R, J_out_R | the energy ∫√γ(αρ − β^jS_j) and angular momentum ∫√γ S_φ of the light on the whole grid and inside each sphere (keys `radii` [6, 10, 12], `centre`), every region counted once by its finest box (trapezoidal weights at the boxes' faces, the sphere's edge linear across one cell); the outflow through each sphere, the surface integrals of section 7 (`n_theta` 16 Gauss–Legendre points in θ, each point on the finest box that holds it, or `level`), accumulated at every step by the trapezoidal rule. With `excise` (default) the inside of the horizons found is left out |
| `light_centre` | t, rho_centre, e2_minus_b2, alpha_centre, proper_time, rho_max, alpha_min | at the centre ρ, E_iE^i − B_iB^i, α and the proper time ∫α dt (accumulated at every step); over all boxes the largest ρ and the smallest α (the dispersal rule of section 3) |
| `trapped` | t, level, r_trapped, r_mean_negative, theta_mean_min | the direct test of the prototype (`src/trapped.rs`): the outgoing expansion on spheres (or spheroids, `q`) about the centre of a level's box (`level`, default the finest): the largest radius whose shell has Θ < 0 at every point, and the largest whose mean Θ is negative |
| `em_constraints` | t, div_e_rms, div_e_max, div_b_rms, div_b_max, e_max, relative, level | S4's watch, below |
| `negative_lapse` | t, alpha_min, alpha_min_outside | S5, below |

The horizons the built-in `horizon` observers find are shared with the others (`Shared::horizon_r`,
`horizon_centre`, new for vacuum runs); `light_budget` and `negative_lapse` keep their own copy in the checkpoint, so
a resumed run uses the same ones. On the GPU the per-step work reads every box, which the loop copies back at every
step (`Need::All`; the loop's step is the coarsest level's, Δt = 1 on the plan's grids, so 60 copies to t = 60).

### S4. The watch

`em_constraints` calls `maxwell::em_constraints` on the boxes from the finest level whose box holds the ball (keys
`radius` 12, `centre`) inward, and reports the largest |div E|, |div B| and |E| over them, the RMS over their points,
and `relative` = max divergence × σ / max |E| (σ from the light pulse, or the key `sigma`). The first time
`relative` exceeds `limit` (10⁻²) the output's attribute named after the observer records it; with `stop = true`
the run ends there (the mechanism of S5).

### S5. The stop condition

`negative_lapse` checks every box at every step (after the observers before it in the file, so a horizon found at
that step counts): a point with α below `below` (0) counts as inside a horizon if it lies within `margin` (1) times
a found horizon's mean radius of its centre, or if a shell of the direct test about the centre, at a radius at least
the point's, has Θ < 0 at every point (a trapped sphere encloses it). Any other such point ends the run cleanly:

```text
result = "stopped at t = 23.5: the lapse is -0.012 < 0 at (…) (level 6, the farthest such point from the centre),
          outside every horizon found (mean radii [0.61]) and no trapped sphere about the centre encloses it"
```

For this the run loop has a new, general mechanism (`solver/src/run/drive.rs`): an observer's `stop_request`
returning a reason ends the run like a completed one (the `result` attribute, the output written, the checkpoint
removed; `Ending::EndedByObserver`). Before, an observer could only fail the run, without a `result`. Runs without
such an observer are unchanged: the golden set's digests are the same.
