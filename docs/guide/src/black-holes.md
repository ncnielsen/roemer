# Black holes and mesh refinement

A black-hole simulation has four parts, and this chapter takes them in order: initial data that put the
black holes on the grid, an evolution with a gauge that copes with them, mesh refinement so the grid is fine
near the holes and coarse far away, and a horizon finder that tells you where the black holes are and how
massive they are. Each section shows the library calls; in a run file the same things are a few keys (see
[Run files](run-files.md)).

## Initial data: punctures

Black holes start out as punctures. `roemer_core::initial_data::punctures` provides conformally flat black-hole
data for the moving-puncture method, in two kinds:

- **Brill–Lindquist** (`brill_lindquist`): black holes at rest, γ_ij = ψ⁴δ_ij with
  ψ = 1 + Σ mₐ/(2rₐ) and K_ij = 0. These data satisfy both constraints exactly away from the
  punctures.
- **Bowen–York** (`BowenYorkData::solve`): black holes with momentum P and spin S. The
  extrinsic curvature is the Bowen–York solution. The conformal factor is ψ = 1 + Σ m/(2r) + u,
  with u from the puncture equation, solved by fixed-point iteration of the 4th-order Poisson
  solver. On refined grids (run files), the coarsest box is solved with far-field boundary values and every
  finer box with boundary values interpolated from its parent's solution (`BowenYorkData::solve_with_boundary`),
  so the data do not depend on the boxes' sizes. Run files with one or two such holes use the spectral solver below instead.

Here's a single spinning black hole, solved and loaded onto a grid:

```rust,no_run
# fn main() -> Result<(), String> {
use roemer_core::initial_data::punctures::{BowenYork, BowenYorkData, InitialLapse, staggered};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

let (n, h) = (97, 1.0 / 10.0); // 10 cells per mass
let p = vec![BowenYork { mass: 1.0, position: staggered([0.0; 3], h), momentum: [0.0; 3], spin: [0.0, 0.0, 0.2] }];
let data = BowenYorkData::solve(p, n, h, 1e-12)?;
let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
g.fill_from_adm(data.adm(InitialLapse::PreCollapsed));
# Ok(())
# }
```

A few things are worth knowing when you set up your own:

- **Positions:** keep punctures off grid points. `staggered` moves a position half a cell off
  the grid.
- **Lapse:** the pre-collapsed lapse α = ψ⁻² spares the gauge the initial collapse.
- **Checks:** for these data the Hamiltonian and momentum constraints converge at 4th order
  away from the punctures, and the Komar angular momentum equals S.

### Spectral puncture data (`two_punctures`)

`roemer_core::initial_data::two_punctures::TwoPunctures` solves the same puncture equation for one or
two Bowen–York punctures (any masses, momenta and spins) once, on all of space, to round-off,
independently of the evolution grid. It follows Ansorg, Brügmann & Tichy 2004 (the "TwoPunctures"
method):
- **Coordinates:** prolate spheroidal coordinates about the punctures' axis, compactified so that
  A ∈ [0, 1] (A = 1 is infinity) and B ∈ [−1, 1], with the angle φ about the axis. The punctures are
  the points (A, B) = (0, ∓1), where the solution is smooth.
- **Method:** Chebyshev collocation in A and B, Fourier in φ; Newton's method, each step solved by
  BiCGStab preconditioned mode by mode in φ.
- **Accuracy:** exponential convergence. For the R1 binary (m = 0.483 at ±3.257, momenta ±0.133) u
  agrees with a 48 × 48 × 16 solution to 1e-10 at the default 40 × 40 × 16 (about 2 s on 8 threads).
  ADM mass 0.9957033068 (the 1/r coefficient at infinity; the volume integral of the source gives the
  same to 1e-12), puncture masses 0.505085 (Brügmann et al. 2008 quote 0.996 and 0.505). Against the
  finite-difference solver the difference is that solver's error and falls with its grid.
- **Evaluation:** u, ψ and the ADM data at any point (`adm(lapse)`), so every box of every refinement
  level gets the same solution. Brill–Lindquist data give u = 0 exactly.

```rust,no_run
# fn main() -> Result<(), String> {
# let mut tree = roemer_core::spacetime::z4c_grid::Z4cGrid::new(33, 1.0, roemer_core::spacetime::z4c_grid::Z4cBoundary::Sommerfeld);
use roemer_core::initial_data::punctures::{BowenYork, InitialLapse};
use roemer_core::initial_data::two_punctures::{SpectralResolution, TwoPunctures};

let p = [
    BowenYork { mass: 0.483, position: [3.257, 0.0, 0.0], momentum: [0.0, 0.133, 0.0], spin: [0.0; 3] },
    BowenYork { mass: 0.483, position: [-3.257, 0.0, 0.0], momentum: [0.0, -0.133, 0.0], spin: [0.0; 3] },
];
let data = TwoPunctures::solve(&p, SpectralResolution::default())?;
println!("M_ADM = {}", data.adm_mass());
tree.fill_from_adm(data.adm(InitialLapse::PreCollapsed)); // any grid or RefinedTree
# Ok(())
# }
```

In run files it is the default for one or two punctures with a momentum or a spin (`kind = "punctures"`);
the optional keys `n_a`, `n_b`, `n_phi` set the resolution (4–64 each; the preconditioner needs
8 (n_a n_b)² (n_phi/2 + 1) bytes, 180 MB at the default). Three or more such punctures are solved with finite
differences on the run's own boxes, and `solver = "finite_difference"` selects that for one or two as well.

Finite differences need a fine coarsest level: it alone fixes the mass seen far away, because the finer boxes take their edge from it and
give nothing back. On the grids of the R1 binary, with a coarsest spacing of 2, 5/3 and 4/3, the ADM mass comes out as 0.9913, 1.0014 and 0.9919 instead of
0.9957. For three or more holes, make the coarsest spacing small compared with the mass of the smallest hole where the far field matters, or compare two spacings.
Holes at rest need no solver.

### Thin-sandwich data (`xcts`)

`roemer_core::initial_data::xcts` solves the extended conformal thin-sandwich equations for the
same punctures, or for general free data and matter. It returns the lapse and shift of a quasi-equilibrium
slice together with the constraint-satisfying data. See [Initial data](initial-data.md).

### A single black hole from FUKA

`kind = "fuka_hole"` starts a run from one black hole of FUKA 3 (`BH_TOTAL_BC`): conformally flat, maximally sliced, spinning
about z, at the origin. It runs on refinement boxes of vacuum spacetime, on the processor and the GPU. It is tested with
values made from known solutions, on the processor and on an emulated card, and with FUKA's own data for a hole of spin 0.84 on an AMD card: for 98 times
the hole's mass the spin stays within 0.033 % at a finest spacing of 0.016
([the check](https://github.com/ncnielsen/roemer/tree/main/verification/fuka-hole)). In runs four times as long the errors of the constraints rise again, on two grids; the reason is not known. Spacings near 0.006 are not tested.
Read the horizon on a `level` whose box reaches at least [twice the horizon's radius](#apparent-horizons): the search starts from a sphere larger than the horizon and finds nothing if that does not fit. The horizon of this hole may reach a radius
of about 0.8 (0.8 of its mass), so the file below reads it on level 7. The boxes of levels 8 and 9 do not reach twice as far, and `roemer check` warns if the horizon is read there.

```toml
format = 4
defaults = "0.17"
system = "vacuum"
[grid]
spacing = 6.144
points = 65
levels = 9                 # finest spacing 0.024; its box reaches to 0.768
[initial_data]
kind = "fuka_hole"
file = "hole.values"       # what fuka-export writes
horizon_radius = 0.541624  # the radius of FUKA's excision sphere (a wrong one is refused, and the right one named)
mass = 1.0                 # optional: refuse a file with another Christodoulou mass ...
dimensionless_spin = 0.84  # ... or another dimensionless spin (both to 1 part in 10⁴)
# filling_order = 6        # see "The filling"
[gauge]
initial = "from_data"      # the default: FUKA's lapse and shift; "one" or "pre_collapsed": that lapse, zero shift
eta = 1.0
[evolution]
t_end = 100.0
courant = 0.25
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "horizon"
every = 1.0
r0 = 0.45                  # the search starts at 1.3 times this
level = 7                  # spacing 0.096; its box reaches to 3.072
```

```sh
roemer fuka-points hole.toml                                                  # writes hole.points
fuka-export -j 4 BH_TOTAL_BC.1.0.84.s0.r13.info hole.points hole.values       # its .dat beside it
roemer check hole.toml                                                        # describes the hole and the filling
roemer run hole.toml
```

**What the exporter writes.** The hole comes from FUKA 3.0's `codes/FUKA/BH`, files `BH_TOTAL_BC.*`; [Building FUKA](fuka.md#building-fuka) says how to build `fuka-export`. It recognises a hole and writes the lapse, the shift, the metric and the curvature at the points outside the excision sphere, and for each point
inside it a flag and no value. The format is described in `tools/fuka-export/single_hole.cpp`; `check_single_hole.py` beside it checks an export against Einstein's equations.

One unit of length is one of FUKA's. FUKA solves outside a sphere, the apparent horizon, and has no data inside. Roemer cuts nothing out of its grid, so it
fills the inside.

**The filling.** What is inside a horizon cannot reach the outside, so a smooth filling serves in place of the true inside
([Brown et al. 2007](https://arxiv.org/abs/0707.3101), [Brown et al. 2009](https://arxiv.org/abs/0809.3533)). But FUKA's data end at the horizon itself,
and the finite differences of points outside reach in by up to four cells, so there the filling must go on as the solution
would. `fuka-points` therefore adds 8192 points on 16 spheres between 1.001 and 1.8 horizon radii. On these ln α, β^i, ln χ, K and Ã_ij are expanded in spherical harmonics (to l = 14)
and fitted in r_h/r (degree 8). Inside, every coefficient continues as its Taylor polynomial in r² about the horizon. The filling is
a polynomial in x, y and z: regular at the centre, with a positive lapse and χ, and the same for every grid. The values
outside are the file's, unchanged.

At the horizon the value and the first `filling_order` radial derivatives are the solution's, as far as the data give them. The
error a distance d inside falls as d^(N+1) for order N, and what it does to second derivatives next to the horizon as h^(N−1): with the default N = 6
at fifth order, one above the scheme's. On a hole whose inside is known, the filling changes the constraints next to the horizon by less than the scheme's own error there (2.3 · 10⁻⁵ of 4.9 · 10⁻⁵ at a
spacing of 0.04, 7 · 10⁻⁷ of 3.4 · 10⁻⁶ at 0.02); with N = 3 by far more. `roemer check` says how far the fit is from the data just outside.

**What may differ outside.** The horizon holds back what travels at the speed of light. The lapse of the 1+log slicing travels faster, so two
fillings that differ deep inside can give a slightly different *slicing* outside, and that difference does not vanish with the spacing. On a synthetic hole evolved to t = 1 with orders 3 and 6 the lapse just outside differed by 4 · 10⁻⁴ at a spacing of 0.12 and at 0.06 alike, while
the constraints farther than the stencils' reach from the horizon differed by 5 · 10⁻⁴ and 3 · 10⁻⁵. So compare what does not depend on the
coordinates: the horizon's mass and spin, waves, and the constraints a few cells outside the horizon as it is then (its coordinate radius changes in the first M). To see the filling's effect, run twice, with two values of `filling_order`.

**What is refused:** values of a binary (and those of a hole with `kind = "fuka"`), another format or FUKA before 3; points of another grid or another `horizon_radius`;
a hole that is not at the origin, whose excision surface is not a sphere or whose metric is not conformally flat; a mass or spin other than the run file's; data that the fit misses by
more than 10⁻³, or whose filling leaves a sensible range; adaptive boxes, a periodic grid, and a finest box that does not hold the horizon with 4 cells to spare; and a resume after the values file changed.

The spheres and every box's points are evaluated once, and the values take 160 bytes a point on disk and, while the run starts, in memory.

## Evolution: the moving-puncture gauge

You don't need to configure anything special to evolve black holes: the default `Z4cParams` are the
moving-puncture gauge:
- 1+log slicing, ∂ₜα = −2αK̂ + βⁱ∂ᵢα;
- the Gamma driver, ∂ₜβⁱ = ¾Γ̃ⁱ − ηβⁱ + βʲ∂ⱼβⁱ, with η = 2;
- constraint damping κ₁ = 0.02.

The conformal factor χ = ψ⁻⁴ vanishes at a puncture, so the right-hand side uses
max(χ, `CHI_FLOOR` = 10⁻⁶), which leaves everything above that unchanged.

**Resolution.** Give each hole at least 10 cells of the finest spacing per mass, and more for long runs: a hole with fewer can start to move by itself
([Resolution of a black hole](#resolution-of-a-black-hole), and [the measured drifts](validation.md#cells-per-mass)). Put a single hole at the middle of the grid: one off the centre [moves towards it](validation.md#off-centre-hole).

**Dissipation.** Every evolved variable gets sixth-order Kreiss–Oliger dissipation of strength σ₀ (`[evolution]
dissipation`, 0.1 by default). As an option, `[evolution] dissipation_shift_weight = 2.6666666666666665` (8/3) weights it by the
shift, σᵢ = σ₀ + c_p |βⁱ| along each axis xⁱ (arXiv:2612.25040, Eq. 45, per direction as its Sec. V.5.3 says for
three dimensions), which adds dissipation where the shift is large, around the horizon, and leaves the far zone,
where β falls off, as it was. It is off by default; see [Run files](run-files.md) for the details, and note there
that our upwinded advection already carries an equal amount of the same kind of dissipation.

### Resolution of a black hole

Give each hole at least 10 cells of the finest spacing per mass (mass ÷ spacing; for a binary, each hole's own mass), and look at its `track`. A hole with fewer can start to move by itself: in our tests with the
default dissipation, spinning holes at rest with 8 cells drifted by 0.18 in t = 100, and with 5.7 or fewer they ran away. More dissipation makes it worse: with 0.5 a hole with 10 cells drifted by 0.22.
The dissipation of χ and γ̃ᵢⱼ inside the hole drives this. `[evolution] dissipation_weight = "sqrt_chi"` takes most of it away there ([Run files](run-files.md)): in the same tests the
hole with 8 cells then moved by 0.004 in t = 100, the one with 10 cells and dissipation 0.5 by 0.014, and one with 6.4 cells and 0.5, which had moved by 1.8 at t = 40, by 0.006. It weakens the
drive and does not remove the instability: with 4 cells the hole still starts (0.07 at t = 40). So the advice of at least 10 cells stays, with the key too. What the key does to the waves, to the noise at the edges of the boxes and
to a binary is not measured yet, so it is off by default. `roemer check`, and the log of a run at its start, warn of a hole with fewer than 10 cells per mass, and of a dissipation above 0.1 without the key.

## BSSN

Our black holes are evolved with Z4c, but much of the published work on binaries used BSSN, and when you compare
with such a paper it can help to run its own formulation. So BSSN is there as an option: put
`formulation = "bssn"` under `[evolution]` (in code, `Z4cParams::default().with_formulation(Formulation::Bssn)`). It is the moving-puncture
BSSN with the conformal factor χ = ψ⁻⁴ of Brügmann et al. 2008 (Phys. Rev. D 77, 024027, Sec. II.B–C):
- Θ is not evolved. It stays zero in the state, so K̂ is K, and initial data, output, checkpoints and the GPU work
  as with Z4c.
- There's no constraint damping, so a BSSN run file can't set `kappa1`, `kappa2` or `divide_by_lapse`.
- As in their code, where Γ̃ⁱ appears undifferentiated, the one computed from γ̃ is used. In our equations that
  touches a single term of the Ricci tensor; the Γ̃ⁱ equation already takes the computed Γ̃ⁱ in its shift terms.
  (With Z4c, `[evolution] ricci_gamma = "from_metric"` does the same to that term, see [Run files](run-files.md).)

The gauge is the same moving-puncture gauge as above. Brügmann et al. imposed det γ̃ = 1 and a trace-free Ã at
every step; we do so only on request, in BSSN as in Z4c (`[evolution] impose_algebraic_constraints`, see [Run files](run-files.md)).

What should you expect? A single black hole (m = 1, five levels, finest spacing M/10) settles to the trumpet as
with Z4c, with M_irr = 1.0017 at t = 60 (Z4c: 0.9954). The constraints in a shell just outside the horizon are
about ten times Z4c's (H_rms 7.6·10⁻³ at t = 60, against 7.7·10⁻⁴), and they creep up slowly, about linearly,
rather than staying flat: without Θ there is nothing to carry constraint violations away or damp them. The
puncture, placed half a cell off the grid's centre, drifts along the diagonal in both formulations, by 0.08 M over 75 M with
BSSN and 0.04 M with Z4c (less than a cell of the finest grid). `verification/orbiting-binary/runs/binary_r1_bssn.toml`
runs the R1 binary of that paper this way.

## Mesh refinement

Nested boxes let the grid be fine near the black holes and coarse far away.
`roemer_core::mesh::refinement::Refined` evolves them:
- **Geometry:** concentric cubes, each with half its parent's spacing and n ≡ 1 (mod 4) points.
  The coarsest level has the outer radiative boundary.
- **Time stepping (Berger–Oliger):** a level takes two steps per parent step.
- **Interfaces:** a level's boundary band is filled from its parent at every Runge–Kutta stage
  (4th-order Lagrange in space, quadratic in time). The parent takes the child's values where
  they overlap.

```rust,no_run
use roemer_core::mesh::refinement::{nested_cubes, Refined};
use roemer_core::initial_data::punctures::{brill_lindquist, InitialLapse, Puncture};

let mut r = Refined::new(nested_cubes(61, 0.4, 3)); // h = 0.4, 0.2, 0.1: 10 cells per mass
r.fill_from_adm(brill_lindquist(vec![Puncture { mass: 1.0, position: [0.05; 3] }], InitialLapse::PreCollapsed));
for _ in 0..400 {
    r.step(0.1, &Default::default(), 0.1); // coarse dt; finer levels take 2^l steps
}
```

How well does it work? A pulse crossing a refinement interface agrees with a uniform fine grid, converging
at 4th order. Refinement also runs on the GPU (`[device] kind = "gpu"` in run files, or
`roemer_gpu::GpuRefined` in code), computationally equivalent (identical to the last bit) to the processor. For two holes on
four levels of 65³ points a coarse step took 0.58 s on an RTX 4090, 28.8 s on the eight threads of a laptop's processor and 24.0 s on 16 threads
of the card's own computer (measured in December 2026 with a development version of 0.5).

For several black holes, you'll want boxes around each one, and that's what
`roemer_core::mesh::refinement_tree::RefinedTree` does: it holds several boxes per level.
`RefinedTree::puncture_layout` builds single boxes down to a chosen level and one chain of boxes per puncture
below it, and `follow` moves each box toward the punctures it contains and merges boxes that would overlap.
Stepping is the same Berger–Oliger scheme (a tree with one box per level is computationally equivalent to `Refined`), and the
GPU version `roemer_gpu::GpuRefinedTree` is computationally equivalent to it, merges included. On the GPU a box
that shifts is moved in GPU memory, with only the new layer filled from its parent; only the rare moves in which
boxes merge copy the state to the processor and back. A pulse through
two fine boxes converges to a uniform fine grid at third order.

**Adaptive refinement.** `RefinedTree::regrid` rebuilds the boxes of the finer levels from an error indicator and
from tags (the table `[grid.adaptive]` in run files, see [Run files](run-files.md#a-run-file)):
- **Indicator:** the undivided centred difference of χ or the lapse (first, h|∂u|, or second, h²|∂²u|, the
  largest over the axes) on every box of level l − 1; a point above `threshold` needs level l. χ marks black holes
  whatever the slicing; undivided differences scale with the spacing, so one threshold nests the levels. A
  Richardson estimate would cost an extra step per level; the differences need only the current fields.
- **Tags from users and matter models:** anything implementing `refinement_tree::RefinementTagger` (a closure
  `|level, x, h| -> bool` does) adds tags: `PunctureTags` a cube around each puncture, `Tov::surface_tags` a star's
  surface; run files take a program's tagger through `RunOptions::tagger`.
- **Clustering:** Berger–Rigoutsos (cut at holes in the tag signatures, then at inflections, then in the middle)
  into rectangles with at least `efficiency` of their points tagged, grown by `buffer` cells and made into cubes
  (the boxes are cubes) centred on parent points, at least `min_box` points per side; overlapping cubes merge, and
  at most `max_boxes` per level.
- **Nesting and filling:** levels are built finest first and widened until every finer box, with the four parent
  cells of the interpolation stencils, lies in one box; new boxes copy the old boxes' values where they overlap and
  are interpolated from their parent elsewhere (as when boxes move or merge).

```rust
# fn regrid(tree: &mut roemer_core::mesh::refinement_tree::RefinedTree) -> Result<(), String> {
use roemer_core::mesh::refinement_tree::{RefineCriterion, RegridSettings};

let s = RegridSettings { criterion: RefineCriterion::ChiGradient, threshold: 0.05, ..Default::default() };
let star = |_level: usize, x: [f64; 3], _h: f64| x[0].hypot(x[1]).hypot(x[2]) < 2.0; // a user's tags
tree.regrid(&s, Some(&star))?; // every few coarse steps
# Ok(())
# }
```

A flat metric in distorted coordinates carried across the grid by a constant shift (an exact solution that moves)
is followed by the regridded boxes with the error of a fixed box covering its whole path (converging at order 3.5
like it, with 38% of its fine points); two Brill–Lindquist
black holes get one box each on the finest level, merged into one as they approach. On the GPU the regrid goes
through the processor (the state is copied there and back), so the results are computationally equivalent to the processor's.

## Apparent horizons

The apparent horizon is how you know a black hole is there, and how big it is.
`roemer_core::analysis::horizon::find_horizon(grid, centre, r0, settings)` finds the outermost
surface of zero expansion around `centre`. Start it outside the horizon, with radius `r0`.
- **Method:** the surface is star-shaped and expanded in spherical harmonics up to `l_max`; a
  simplified fast flow finds it, and where the flow does not converge, Newton's method on the
  harmonic coefficients takes over. Keep the flow stable: its step ε and damping L must satisfy
  ε·L < 2, or modes above l ≈ 3 grow (harmless for nearly round horizons, fatal for elongated ones).
- **Result:** the area, the irreducible mass √(A/16π), the mean coordinate radius, and the
  residual expansion, a measure of the accuracy.

For Schwarzschild data it recovers the mass to 3 × 10⁻⁵, converging at 4th order, also with the
puncture away from the search centre. For two Brill–Lindquist holes it finds the common horizon and
agrees with an independent axisymmetric solver (`benchmarks/tools/bl_common_horizon.py`) to 10⁻⁴ in
shape.

**Give the horizon a box that reaches at least twice its radius.** The horizon grows in coordinate radius as the gauge settles, the search starts from a sphere 1.3 times the last radius, and every surface needs three
cells to the box's faces. In a tighter box the search starts closer to the horizon, or from the last surface. A horizon that does not fit its box is not found: the row stays empty, and the log says once why and which level
would do. The observer never changes its level by itself. `roemer check` warns beforehand, with 0.8 of the mass as the radius the horizon will reach.
In the library `search_horizon` returns the reason why there is no horizon (`NoHorizon`): the start does not fit, the surface left the grid, shrank to nothing, did not converge, or has a large expansion left.

**Give the horizon at least 5 cells to its radius**, better 8 or more. These are the errors of M_irr on known horizons of mass 1 (`l_max` = 6, the
worst of three places between the grid points):

| Cells to the mean radius | Schwarzschild, isotropic | Kerr, a = 0.6 | Kerr, a = 0.9 | Largest residual × 2 M_irr |
|---|---|---|---|---|
| 2.7 | not found, or a smaller surface | 4 × 10⁻² | 9 × 10⁻² | 0.8 |
| 4 | 2 × 10⁻³ | 4 × 10⁻³ | 4 × 10⁻² | 0.13 |
| 5.3 | 5 × 10⁻⁴ | 1 × 10⁻³ | 8 × 10⁻³ | 0.07 |
| 8 | 8 × 10⁻⁵ | 1 × 10⁻⁴ | 5 × 10⁻⁴ | 0.008 |
| 10.7 | 3 × 10⁻⁵ | 4 × 10⁻⁵ | 3 × 10⁻⁴ | 0.003 |

(Kerr in Kerr–Schild coordinates.) A run warns of a horizon with fewer than 5 cells and of a surface whose residual times 2 M_irr is above 0.1, and marks them in the
[output](outputs.md); in Rust ask `Horizon::cells` and `Horizon::keeps_expansion`. The second can also be a correct common horizon that is deeply
waisted, just after it forms: its harmonics up to `l_max` do not represent it. The horizon of a puncture that does not spin has a radius of half its mass at the
start and of about 0.8 of its mass once the gauge has settled, so a hole with 10 cells per mass can be warned of in the first moments only: the attribute gives the last time.

Mind the units if you compare with the literature: a common horizon exists for equal bare
masses m only below a separation of 1.532 m, that is 0.766 for a total mass of 1. Near that separation
the common horizon is deeply waisted. `horizon::find_common_horizon` starts
from ellipsoids along the punctures' axis and finds it up to 0.76 (compared with the independent solver
at 0.5, 0.7 and 0.76).

In an evolution, the run-file observer warm-starts each search from the last surface. In the head-on
collision on the GPU (`benchmarks/runs/black_holes/head_on_gpu.toml`), for example, the common horizon is
found from t = 6.0 (M_irr 0.956) at every output to t = 20, settling at 0.9987.

## Examples

Two examples put all of this together:

```sh
cargo run --release -p roemer-core --example schwarzschild_refined -- 61 0.4 3 40 2
cargo run --release -p roemer-core --example head_on -- 65 0.5 4 2.0 60 1 10
```

- `schwarzschild_refined` evolves one black hole and prints the lapse, the constraints outside
  the horizon, and the horizon mass and radius.
- `head_on` collides two equal black holes from rest. It tracks the punctures along −β, looks for the
  individual and common horizons (each on the finest level that holds it), and extracts Ψ₄ and the
  radiated energy.

Here's what `head_on` gives with separation 2, n = 65, 4 levels, to t = 60 (8 cells per mass of each hole, fewer than the 10 we advise; the pair's centre stays within 3 × 10⁻⁵ to t = 20). The common horizon appears at
t ≈ 6 and settles to an irreducible mass of 0.9987 by t ≈ 15. Ψ₄₂₀ peaks about 10M after the start at the
extraction radius 10, and the radiated energy is 9.1 × 10⁻⁴ M at that radius in the stored output, whose Ψ₄ has flat angular vectors (about 6.2 × 10⁻⁴ M
[with that taken off](validation.md#psi4-finite-radius)); but R = 10 is too close to the holes. Extrapolated to infinity from several radii the energy is 5.6–5.9 × 10⁻⁴ M
(`benchmarks/results/black_holes/head_on_waves.md`), so 1 − E_rad = 0.9994 against the horizon's 0.9987. The
published 5.56 × 10⁻⁴ M (Sperhake et al. 2011) is close, but the runs start differently (a close start carries
spurious initial radiation and less infall), so that comparison is a plausibility check, not a validation. The run from the published separation of 12.74M gives 1.009 of the published energy, with [spheres far from the hole](validation.md#known-limitations). One thing to be aware of: after
t ≈ 20 the horizon mass drifts down slowly (0.5% by t = 60), as for a single black hole on this grid; the
outer boundary is the suspected cause.
