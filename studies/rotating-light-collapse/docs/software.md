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
- **Run files and observers** (S2, S3): since 17 Dec through the extension below.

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
format = 3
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
eta = 1.0                # 1/M
[evolution]
t_end = 60.0
courant = 0.25
dissipation = 0.1
[evolution.damping]
kappa1 = 0.02
[device]
kind = "gpu"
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
initial`), β = 0.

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

`em_constraints` measures the ball (keys `radius` 12, `centre`) with each point counted once, on the finest box that
holds its stencil (the Author's decision of 18 Dec 2026): a box measures its points at least two of its spacings
inside its faces (the fourth-order divergence's stencil), and a coarser box leaves out the points a finer box
measures, as the volume integrals leave out what a finer box covers (so a finer box's two outer layers are measured
on its parent). `maxwell::em_constraints_where` takes the box's rule. It reports the largest |div E|, |div B| and |E|
over those points, the RMS over them, `relative` = max divergence × σ / max |E| (σ from the light pulse, or the key
`sigma`) and `level`, the coarsest level with points counted. The first time `relative` exceeds `limit` (10⁻²) the
output's attribute named after the observer records it; with `stop = true` the run ends there (the mechanism of
S5). The columns kept their names; until 18 Dec the measure took every box from the finest level whose box holds the
ball inward, each over the whole ball, so a coarser box's own stencil error where a finer box resolves the field
counted as a violation.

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

### Tests

`tests/extension.rs` (with the suite; about fifteen minutes of four threads), on a smaller pulse (σ = 1, r0 = 4) in
three boxes of half-width 24, 12, 6:

- **The pieces register and files check**: the keys and their errors (a misspelt key named, κ outside [−1, 1], a
  blend too close to the fine solve's faces, `kappa` without cleaning, the pulse without `[light]`), the
  description, GPU allowed, `roemer extensions`.
- **The initial data satisfy the constraints** (A = 0.6), over r < 10 on the box of half-width 12, when the solves'
  and the boxes' spacings are halved together: H_rms 7.32·10⁻⁵ → 2.59·10⁻⁶ (ratio 28), M_rms 9.26·10⁻⁴ →
  9.20·10⁻⁵ (ratio 10; fourth order is 16). Against the fine solve alone (out to 24): with a coarse solve of the
  same spacing H and M are equal to three digits (ratio 1.00); with the coarse solve at twice the spacing H is 3.8
  times the fine solve's alone, from the blend zone (the coarse solve's own discretisation; on the plan's grid it
  is negligible, below).
- **The observers against the exact pulse** (A = 10⁻³, to t = 8; spheres r = 3 and 5): at t = 0 the energy and J
  inside the spheres equal the exact integrals to 1·10⁻³ of U and J (on the whole grid to 4·10⁻⁴); while the light
  comes in, focuses and leaves, the budgets inside + outflow close to 4.8·10⁻³ (E) and 3.6·10⁻³ (J) of U and J;
  inside the spheres the evolution's own error reaches 2.6% when the outgoing pulse crosses r = 3 at t = 7. At the
  centre ρ and E² − B² equal the exact field at t = 0 (to 10⁻⁴, the data's ψ⁻⁸) and follow it within 5% of the peak
  through the focus (the evolution's error on boxes of spacing 0.25 for σ = 1), the proper time equals t to
  3·10⁻⁶ (α = 1 but for the pulse's weak gravity), and the divergence measure in r < 5 stays at most 4.1·10⁻³.
- **Trapped surfaces**: on a Brill–Lindquist hole of mass 2 (horizon at r = 1), trapped spheres out to 0.85 and
  the mean expansion negative out to 0.95, as the prototype's test.
- **The stop condition**: in flat space with `below = 1.5` the run ends at t = 0 with the reason in `result` and the
  output written, the checkpoint removed; on the hole with the pre-collapsed lapse, α < 0.2 (only inside r ≈ 0.81)
  is enclosed by trapped spheres and the run completes, α < 0.45 (out to r ≈ 2) ends it; `em_constraints` with
  `stop = true` ends a run too.
- **S4 on the finest box**: on the exact data (A = 10⁻³, t = 0, √γE^i = Ē^i, so the measure is the stencil error
  alone), in the ball r < 8, which reaches beyond the finest box (half-width 6) into the next: 1.00·10⁻² with the
  finest spacing 0.25 and 7.56·10⁻⁴ with 0.125 (ratio 13.3; fourth order is 16), against 5.37·10⁻² and 4.11·10⁻³
  for the measure until 18 Dec (every box from the half-width 12 one inward over the whole ball); each point of the
  ball counted once (93 643 points against 107 375 on all the boxes that hold them).
- **Resume**: stopped after three steps and resumed, a run with every observer equals the straight run bit for bit,
  plain and with cleaning (the accumulated fluxes and proper time included).
- **GPU** (`--features numerical-relativity-gpu/emulate`, or a card): the same runs on the device equal the
  processor's bit for bit, plain and with cleaning, with the constraint solve's Poisson iterations on the GPU
  (`solver = "gpu"` against `"cg"`).
- `src/packet.rs`: the prototype's three tests, and that −κ is the mirror image y → −y of κ (for V3).

### Acceptance on the plan's grids

`tests/acceptance.rs` (long, by hand: `cargo test --release -p numerical-relativity-light --test acceptance --
--ignored --nocapture --test-threads 1`), on the laptop, four threads shared with other work.

**V4, the table of section 2** (κ = 1, σ = 2), from the run's own two solves (257³ points each, spacing 0.25 out
to 32 and spacing 1 out to 128); M from the fine solve's volume integral, J by the surface integral
(1/8π)∮Ā_ijφ^in^j dA at r = 25.6 on the fine solve (and at r = 96 on the coarse one, the same to the digits shown):

| A | U | M (table) | M here | deviation | M, coarse solve | J flat | J by the surface − J flat |
|---|---|---|---|---|---|---|---|
| 0.4 | 0.3397 | 0.326 | 0.32649 | +0.15% | 0.32644 | 0.25996 | 4.2·10⁻¹² |
| 0.6 | 0.7644 | 0.702 | 0.70278 | +0.11% | 0.70253 | 0.58491 | 4.1·10⁻¹² |
| 0.7 | 1.0404 | 0.930 | 0.93182 | +0.20% | 0.93136 | 0.79613 | 4.0·10⁻¹² |
| 0.8 | 1.3589 | 1.180 | 1.18327 | +0.28% | 1.18252 | 1.03984 | 4.2·10⁻¹² |
| 0.9 | 1.7198 | 1.449 | 1.45390 | +0.34% | 1.45274 | 1.31605 | 4.1·10⁻¹² |
| 1.0 | 2.1233 | 1.733 | 1.74080 | +0.45% | 1.73911 | 1.62475 | 3.9·10⁻¹² |

Within the plan's 0.5% (the largest, +0.45% at A = 1.0, close to it), and J to 4·10⁻¹² (the plan asks 10⁻³). The
deviation grows with the strength, and always upward: the table's solve (97³ points, spacing 0.4, out to 19.2) is
coarser and smaller than these; that the masses here are the better ones is likely but not shown (a solve at spacing
0.125 would settle it). Each A took 6 to 11 minutes (both solves and the fixed-point iterations, 7 to 14 of them).

**S2's acceptance, the blend against the fine solve alone** (A = 0.7, the plan's coarse grid, levels down to
half-width 16), constraints of the data filled into the boxes:

| | box of half-width 32 (spacing 1), r < 28: H, M | 17 < r < 25 (the blend): H, M | box of half-width 16 (spacing 0.5), r < 14: H, M |
|---|---|---|---|
| blended | 1.363·10⁻⁴, 1.654·10⁻⁴ | 2.36·10⁻⁷, 2.15·10⁻⁸ | 4.159·10⁻⁵, 6.476·10⁻⁵ |
| fine solve alone | 1.363·10⁻⁴, 1.654·10⁻⁴ | 7.13·10⁻⁹, 2.20·10⁻⁸ | 4.159·10⁻⁵, 6.476·10⁻⁵ |

The ratio over each box is 1.00 (the plan asks at most 2). In the blend zone alone H is 33 times the fine solve's
there (the coarse solve's spacing 1 resolves the source less well: their masses differ by 0.05%), but still 580
times below the box's RMS, which the light region and the box's own spacing set.

**V2 with the observers** (A = 10⁻³ through the coarse grid's six outer boxes, half-widths 128 to 4, spacing 0.5
at r < 16 and 0.25 at r < 8, to t = 14; 39 minutes of four threads, all but 0.1% of it the evolution; all eight
boxes take about four times longer, `LIGHT_V2_LEVELS=8`), from `light_budget` and `em_constraints`:

| t | U / U_flat | J / J_flat | r = 6: in + out | r = 10: in + out | r = 12: in + out | div measure (S4), finest box | until 18 Dec |
|---|---|---|---|---|---|---|---|
| 0 | 1.0013 | 1.0014 | 0.098 + 0.000 | 0.884 + 0.000 | 0.994 + 0.000 | 1.16·10⁻² | 1.2·10⁻² |
| 2 | 1.0092 | 1.0089 | 0.473 − 0.369 | 1.002 − 0.117 | 1.009 − 0.009 | 2.30·10⁻² | 2.3·10⁻² |
| 4 | 1.0127 | 1.0122 | 0.883 − 0.770 | 1.013 − 0.126 | 1.013 − 0.009 | 7.56·10⁻³ | 8.5·10⁻³ |
| 8 | 1.0130 | 1.0123 | 1.013 − 0.907 | 1.013 − 0.126 | 1.013 − 0.009 | 4.48·10⁻³ | 5.0·10⁻³ |
| 12 | 1.0127 | 1.0121 | 0.891 − 0.778 | 1.013 − 0.125 | 1.013 − 0.009 | 9.01·10⁻³ | 9.0·10⁻³ |
| 14 | 1.0097 | 1.0098 | 0.487 − 0.383 | 1.003 − 0.117 | 1.010 − 0.008 | 2.87·10⁻² | 2.9·10⁻² |

(energies in units of U; J behaves the same to 0.01.) U and J are kept to 1.32% (the plan asks 2%; S1 measured
1.3% on three boxes). The budgets in + out move by at most 1.5% of U while the light crosses the spheres, about the
coarse grid's own growth of U. **The divergence measure exceeds the plan's 10⁻² on this grid, also on the finest box at each point.** Measured
that way (the Author's decision of 18 Dec 2026, the column before last; the same run, which only the observer changed,
so the last column stands for the old measure) it hardly moves: the ball r < 12 reaches beyond the box of half-width
8 (spacing 0.25, measured out to 7.5), and the pulse (r0 = 8, σ = 2) lies mostly in 7.5 < r < 12, where the box of
half-width 16 (spacing 0.5) is the finest. At t = 0, where the field is exact, 1.16·10⁻² is that box's
fourth-order stencil error; in r < 7, all on the boxes of spacing 0.25 and finer, the measure is 7.9·10⁻⁴ at t = 0
(about (1/2)⁴ of it: the stencil error at spacing 0.25), and 4.3·10⁻³ and 6.2·10⁻³ at t = 1 and 2 while the light
comes in (a run to t = 2 with a second `em_constraints`, `radius = 7`). During the crossing the measure in r < 12
(2.3·10⁻² at t = 2, 2.9·10⁻² at t = 14) is set where the light crosses the spacing 0.5. By the rule of item S4 the
coarse grid's runs would need the cleaning (`[light] cleaning = true`); the medium and fine grids should lower it by (5/4)⁴ and (3/2)⁴.

### What remains before the V-runs

- **V2 on the medium and fine grids** (S1's convergence; hours on a processor, minutes on the RTX 4090), and V3 (the
  mirror image is now a run file: `kappa = -1`).
- **The horizon search the plan asks for** (section 7: l up to 8, several starting radii 0.3 to 1.4 M, every 0.5 once
  the lapse is below 0.4) and the rule for counting a collapse (section 3: three successive searches with
  |Θ| < 10⁻², at least 8 cells, M_irr not falling, the direct test within 15%). The built-in `horizon` observer
  searches from one radius; the `trapped` observer gives the direct test. The decision itself (collapse, dispersal,
  undecided) is best made from the outputs, by a script.
- **The budget's closure with the hole**: J of the light outside the horizon (`light_budget`, excised) + J of the
  hole (`horizon`, J_z) + J that left through r = 12 (`light_budget`), against the initial J: a script over the
  outputs. The total J by the Komar form at large radius (section 7) is not an observer yet.
- **V5** (the published dipole data, Ē^φ = −8η e^{−r²}) needs its own initial-data kind (a few lines beside
  `light_pulse`), **V6** is a run file (a Kerr hole of spin 0.9 as Bowen–York punctures) and **V7** runs.
- **Run times on the RTX 4090** (section 6 asks to measure one run before stage 2), and run files for the stages.
