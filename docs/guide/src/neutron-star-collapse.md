# Neutron stars: collapse, refined grids and tracers

*On the processor and the GPU, computationally equivalent (identical to the last bit). AMD cards: tested on one card
([known limitations](known-limitations.md#amd-cards)).*

This chapter goes on from [a first star](fluids.md): a star that collapses to a black hole, stars on refined grids whose boxes follow
them, and tracers that record where matter goes.

## When the star collapses to a black hole

An unstable star pushed inward collapses: the lapse falls towards zero at the centre, an apparent horizon
appears, and the matter disappears into it. The moving-puncture gauge handles the spacetime on its own, but the
fluid needs help. Right next to the centre of the young black hole the metric changes by a factor of ten or more
from one grid point to the next, and a fluid state that is fine at its own point moves faster than light when
the scheme puts it on the face between two points. Those fluxes are not numbers, and without a remedy the run stops a few
M after the horizon forms. That's where the problem starts: the spacetime itself is still well behaved then (lapse
about 0.04 at the centre, no large fields).

The software uses the standard remedy, called hydro-excision. Once a `horizon` observer has found an apparent
horizon, the fluid inside it wherever the lapse is below `excision_lapse` (under `[fluid]`, default
0.2) is held at the atmosphere: there it neither moves nor acts as a source for the spacetime. Inside the
horizon, a point whose primitive variables can't be recovered (matter rushing into the emptied core) is reset
to the atmosphere too, instead of stopping the run, as GR-Athena++ does (Daszuta & Cook 2024,
arXiv:2406.05126). The threshold
0.2 is the one AthenaK uses for neutron-star mergers, also with Z4c (Fields et al. 2025,
arXiv:2409.10384). Thierfelder, Bernuzzi, Hilditch, Brügmann & Rezzolla (2011, Phys. Rev. D 83, 064022, arXiv:1012.3703; not the binary paper of Thierfelder, Bernuzzi & Brügmann cited elsewhere) collapsed this very star with and without
setting the matter to the atmosphere well inside the horizon and saw no difference. The horizon is needed as
well as the lapse because, in a collapse, the lapse at the centre falls below 0.2 long before any horizon exists, and the star must not be touched then.

The excision itself changes nothing outside the horizon. But the resets described below ("Just outside the
horizon") also act outside it, and without any horizon: a run is computationally equivalent to one without them only where
neither the excision nor those resets act. The log and the output's attribute `fluid_excision` say when it first acted. The rest mass inside
the horizon is removed from the grid, which is what happens anyway as the matter falls in.

**Finding the horizon in time.** The excision can only act once the horizon has been found, and a fluid left alone
near a young black hole [fails within some ten M](https://github.com/ncnielsen/roemer/blob/main/verification/neutron-star-merger/results/atmosphere_and_resets.md#the-horizon-must-be-found-in-time). A `horizon` observer that searches every 24 M can find it that much too
late. So on refined grids it searches more often once a collapse is under way: when the lapse at its centre has
fallen below `fast_below_lapse` (default 0.3), the next search comes after `fast_every` (default a quarter of
`every`, at least one coarse step) instead of `every`. The lapse at the centre falls below 0.3 well before a horizon
exists (in these gauges the horizon appears when the central lapse is about 0.05 to 0.1), so the searches are
frequent by the time it forms. `fast_below_lapse = 0` keeps the plain `every`. The search changes nothing until it
finds a horizon, so before that the run is computationally equivalent.

**Cells under a finer box.** With mesh refinement the coarse boxes go on evolving their cells under the finer
boxes (Berger–Oliger), and after the finer boxes' steps the restriction replaces them with the mean of the fine
cells. When a star collapses, a coarse box sees the shrinking core as a cell or two; its own step there can give a
state whose primitive variables can't be recovered (or NaN) while the finer boxes are fine. That value is about to
be discarded, so on refined grids a failed recovery in a cell at least four cells inside a finer box's active region
is reset to the atmosphere instead of stopping the run. The four cells keep the reset away from everything the finer
box reads from its parent in the stage the reset happens (its ghost cells' prolongation and the widest reconstruction
stencil): in a test where the central covered cell is made NaN, every value of every box after the step equals that
of the run without the NaN: computationally equivalent. The margin does not isolate a reset at the edge of the covered region,
though: a child reads its parent again after the parent's three stages, and within those a reset spreads by up to
two cells per stage (MC) or three (the other reconstructions). A reset right at the margin's edge therefore changes the finer box a little, [by up to 2.6 × 10⁻⁵ of D in one step](https://github.com/ncnielsen/roemer/blob/main/verification/neutron-star-merger/results/atmosphere_and_resets.md#a-reset-at-the-edge-of-the-covered-region). A failure that none of
the rules in this section covers still stops the run (every rule that acts is counted: [Interventions](neutron-star-matter.md#interventions)). The log says when this first happens ("a failed recovery in cells
covered by a finer box, reset to the atmosphere"), the progress lines count the resets, and the output keeps the
count as the attribute `covered_resets`. The Einstein Toolkit's GRHydro does the same: its check of failed recoveries
skips the points Carpet restricts from a finer level ("Even with mesh refinement, this point is not restricted from
a finer level, so this is really an error"; Mösta et al. 2014). GR-Athena++ and AthenaK evolve only the finest block
at each place, so they have no such cells (Stone et al. 2020).

**Just outside the horizon.** The black hole grows as it swallows the remnant's matter, and the cells just outside
its horizon are in the strong field: there the lapse is barely above the excision lapse and √γ is tens. With the excision on, a failed recovery where √γ > 30 (several
times anything in a neutron star) or within 1.2 times the latest horizon's radius is reset to the atmosphere
instead of stopping the run. This reset is the software's own choice, without a precedent we know of. IllinoisGRMHD
has a similar test, but uses it differently: where ψ⁶ (√γ) exceeds its `Psi6threshold` "we assume we're inside the
horizon in the primitives solver, and certain limits are relaxed or imposed", which changes only its limits on the
momentum and the pressure. A failed recovery there gets a cold-pressure fix, and if that fails too the run stops,
inside the horizon as well; IllinoisGRMHD never turns such a cell into atmosphere. Two consequences need saying.
The √γ test needs no horizon: once the excision is on, √γ > 30 alone is enough, whether or not a horizon has been
found (the log line names both criteria). And between 1 and 1.2 horizon radii the cells lie outside the horizon, so
matter removed there changes the exterior and violates the constraints where the violation can travel outwards. The
resets are counted, and so is the rest mass they remove ([Interventions](neutron-star-matter.md#interventions)). The log says when this first happens ("a failed recovery in the strong field near the
horizon"), the progress lines count the resets, and the output keeps the count as the attribute
`strong_field_resets`. A failure that none of these rules covers still stops the run. The excised radius follows every
later horizon find, and only grows: a search that finds a smaller horizon, or none, leaves it as it was. Checkpoints
keep the largest radius (the output's attribute `excision_radius`), so a resumed run excises the same sphere
as one run straight through. A
run without such a failure is computationally equivalent.

**Following the hole.** A black hole formed from a merger's remnant need not stay where it formed. The `horizon` observer
therefore searches about the centroid of the horizon it found last (its `centre`, default the grid centre, only
for the first search), and the excised region is a sphere about that centroid, its radius the largest horizon
radius found so far. The log says when the excised region grows or moves, and the output's attribute
`horizon_centres` keeps the centres (so a resumed run goes on from them). The boxes that follow the
stars (`follow`, `[grid.chains]`) follow the hole too once a horizon has been found: the tracked star nearest to its
centroid is replaced by the centroid (with `follow`, the boxes go to the centroid), so that the finest boxes stay
on the black hole instead of following the centre of rest mass of the matter left over (the log says
"the finest boxes follow the horizon's centroid from here"). Before a horizon is found nothing changes.

**Fluxes and recoveries next to the black hole.** Three more things keep a NaN from being made there, or from
travelling unseen. A cell's state that is subluminal at its own centre can be faster than light in
the metric averaged to the face with its neighbour nearer the hole, where √γ changes by a factor of several from
cell to cell; the face's flux is then NaN. A face flux that is not finite is therefore set to zero, as BAM sets "the numerical
fluxes to zero whenever the velocity becomes larger than the speed of light" (Thierfelder, Bernuzzi & Brügmann
2011, Phys. Rev. D 84, 044012, arXiv:1104.4751, sec. IV.D). This applies to every face, at any density and lapse, not
only next to the hole: a degenerate state inside a star would also lose the pressure on that face. These
faces are counted, and the log names the first one's position ([Interventions](neutron-star-matter.md#interventions)). Conserved variables that are not finite are a failed recovery, so that no NaN reaches the
spacetime as its source. And the cold fallback (surface layers below `cold_below`,
or inside a collapse) caps its velocity at a Lorentz factor of 10, IllinoisGRMHD's `GAMMA_SPEED_LIMIT`: without the cap a
state that fails with |S| near τ + D moves with W of several hundred, and its stress-energy, D h W, is hundreds of
times the cell's energy. Where a cell's metric itself is not finite, the run stops there, whatever the excision
or the resets would do, and the physical metric the fluid sees takes χ no smaller than 10⁻⁶ (the floor the Z4c
right-hand side uses; Brügmann et al. 2008, sec. II.C: χ "consistently replaced … by max(χ, ε) … wherever divisions
by χ occur"). A finite flux, a finite state and a recovery that converges are not touched.

[Where the runs of a neutron-star merger stopped](https://github.com/ncnielsen/roemer/blob/main/verification/neutron-star-merger/results/atmosphere_and_resets.md#where-the-runs-of-the-merger-stopped) without these rules is in the record of that reproduction.

## Stars on refined grids

*On the processor and the GPU.*

A star wants fine cells where its matter is and coarse ones far away, where only the spacetime's waves travel.
Two stars of a merger want that twice, and the fine cells have to move with them. So the fluid runs on every box of
the refinement tree, the same boxes the black holes use: nested boxes about the centre, boxes that `follow` a star,
or one chain of boxes per star (`[grid.chains]`) that merge when the stars meet.

On refined grids the fluid lives on the **cells** of each box, between its grid points, while the spacetime stays
on the points. That is how GR-Athena++ does it (Cook et al. 2023, arXiv:2311.04989): the box edges lie on points of
the parent box, so every parent cell is exactly eight cells of its child, and that is what conservation across
levels needs. A cell takes its metric as the mean of its eight corners; a point takes the fluid's stress-energy as
the mean of its eight neighbouring cells. Each box keeps two layers of ghost cells inside its edges (four with the
higher-order reconstructions).

<a id="coupling"></a>`[fluid] coupling = "fourth_order"` carries both to fourth order instead. The metric of a cell, with its derivatives, is the cubic
through the 4 × 4 × 4 points about it, that of a face the cubic through the 4 × 4 points in its plane, and the stress-energy at a point
the cubic through the 4 × 4 × 4 cells about it. The mean stays where a cubic is no use: where its lapse is not positive or its metric not
positive definite; at a point with atmosphere among the 64 cells, as at a star's surface; at a point beside the edge of a box, and where the
cubic's energy density is not positive.

- *What it changes.* For a star at rest on coarse boxes, the force left over inside the star is about ten times smaller with
  `"wenoz"`. With `"mc"` the reconstruction's own error is the larger one and little is gained.
- *What it does not.* The scheme as a whole stays of second order: the reconstruction's fluxes, the edges' electric fields, the
  neutrinos' fluxes and the slopes between levels are what they are. Near a puncture, where the metric is not smooth, the volume element of
  the cells within about a quarter of the hole's mass is worse than with the mean, and light gas there has failed recoveries where
  the mean has none.
- *Where it works.* Any star on refined levels, with every other option, on the processor and on one or several cards, with the same
  values. A star on one level has its fluid on the points, and the key is refused there.
- *What it costs.* A step of a star on two levels takes 1.4 times as long on an RTX 4090, and 1.1 times on a processor. It takes 11 numbers more per point on a card (a magnetic field has them already), and on several cards one layer more of halo
  points on each side of a block.

Stepping is Berger–Oliger, as for black holes: a box takes two steps for each step of its parent, the spacetime and
the fluid together with the third-order Runge–Kutta scheme of the one-level star. At every stage the box's boundary
points come from its parent (as for black holes) and its ghost cells from the parent's cells, interpolated linearly
in time and then with a limited linear slope in space. That prolongation is conservative, the eight children
averaging to their parent, and it can't make a density negative. After the two fine steps the parent cells under
the box take the mean of their children (restriction).

The slope is set by `[fluid] prolongation`. The default is `"mc"`: monotonized-central slopes
(the central difference, at most twice either one-sided difference, zero at an extremum), all three scaled down
together by one factor where needed so that no child lies outside the range of its parent cell and the parent's 26
neighbours. This is the conservative linear interpolation of AMReX (`mf_cell_cons_lin_interp_mcslope` in
`AMReX_MFInterp_3D_C.H`). Where the flow is smooth it takes the central slopes, so the children are second-order
accurate with a smooth error. `"minmod"` is the prolongation of Athena++ (Stone et al.
2020; `ProlongateCellCenteredValues`, "calculate 3D gradients using the minmod limiter"). It takes the smaller
one-sided difference, a one-sided slope almost everywhere, and with the fifth-order schemes the coarse–fine
interface then converges at 1.45 instead of 2 (oblique wave through a refined box, see
[Neutron stars and matter](https://numericalsolution.com/verification/neutron-stars.html); with MC 2.21). Both are conservative and positive. A run
file without the key that resumes a checkpoint written with minmod continues with minmod, with a note
in the log.

D, S_i and τ are prolonged one by one. At the surface of a moving star a child cell can so get more momentum than its
energy allows, and then it has no density, velocity and pressure at all. With `"mc"` every child is therefore tried
with the primitive recovery. If one child of a parent cell fails, all the prolonged children of that parent take the
minmod slopes; if one still fails, they all take the parent's value. If one fails even then, they all go back to
the minmod values, and the recovery treats the failure by its own rules, as with `"minmod"`. The eight
children average to their parent in each case, and where every child recovers, as in smooth flow, nothing changes.
This isn't a guarantee: a fast, compact star at a box's edge can still stop the run, as it can with `"minmod"`.
The log says how many cells fell back ([Interventions](neutron-star-matter.md#interventions)).

The same prolongation fills D Y_e, the leakage's optical depths and the M1 radiation. The
staggered magnetic potential has a prolongation of its own (third order).

The one thing a finite-volume code must add on refined grids is **refluxing** (Berger & Colella 1989). The coarse
cell just outside a fine box was updated with the coarse flux through their common face; the fine cells on the other
side saw four fine fluxes over two fine steps, and the two differ. Left alone, rest mass, momentum and energy would
leak at every interface, a little every step. Both sides therefore keep flux registers, the Runge–Kutta weighted sum
of each face's fluxes over a step, and after the fine steps the coarse cell is corrected by the difference. The
Einstein Toolkit does the same for its hydrodynamics on Carpet (Reisswig et al. 2013).

When boxes move or merge, a cell that was inside a box of the same level keeps its values and a new cell is
prolonged from its parent, so the rest mass doesn't change. The stars are tracked by their centres of rest mass,
and the boxes follow them after every coarse step. The atmosphere, the floors and the excision inside a black hole
are those of the one-level star, on every box.

Conservation across box edges, moving boxes, stop and resume, and the collapse on refined levels are checked by the
`fluid_tree` and `runner::refined_fluid` tests ([results on the website](https://numericalsolution.com/verification/neutron-stars.html)).

With the usual moving-puncture gauge the boosted star moves more slowly in the coordinates (0.41 by t = 5): the
Gamma driver's damping removes the shift that comes with the boost, and the coordinate speed depends on the shift.
That's the gauge, not the star, and the box follows it all the same.

A star on refined levels in a run file is a `tov` star with `levels > 1`:

```toml
format = 4
defaults = "0.18"
system = "fluid"
[grid]
spacing = 1.0
points = 25            # level 1 must hold 1.2 times the star's isotropic radius
levels = 3             # boxes of half the spacing each, about the star
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 500.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 1.0
```

Two stars, each with its own chain of boxes, are `kind = "stars"`:

```toml
format = 4
defaults = "0.18"
system = "fluid"
[grid]
spacing = 1.0
points = 65
levels = 3
[grid.chains]
first_level = 2 # levels 2, 3, … hold one box per star, following it; boxes merge when they meet
points = 33
[initial_data]
kind = "stars"
[[initial_data.star]]
k = 100.0
rho_c = 1.28e-3
position = [-10.0, 0.0, 0.0]
velocity = [0.0, 0.1, 0.0]
[[initial_data.star]]
k = 100.0
rho_c = 1.28e-3
position = [10.0, 0.0, 0.0]
velocity = [0.0, -0.1, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 300.0
[evolution.damping]
kappa1 = 0.02
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[[observe]]
kind = "track"         # each star's centre of rest mass
every = 1.0
[[observe]]
kind = "fluid"
every = 1.0
```

Each star is the TOV star Lorentz-boosted to its `velocity`, an exact solution on its own. Two of them are
superposed (the metrics' deviations from flat space added), which is only approximate: the constraints are violated
at the order of one star's field at the other, and the stars are not on a quasi-equilibrium orbit. That's fine for
trying out the machinery. For a real merger, start from a quasi-equilibrium binary imported from LORENE: the
chains then follow those stars in just the same way (see [Binary neutron stars](lorene.md)).

Two keys help with a merger. The chains have to sit inside the last single box above them, and that box is also
where they merge once the stars come close; `common_points` (under `[grid.chains]`, with `first_level` of 3 or more) gives
that common region its own size, so the coarser boxes can stay small. And the `waves` observer works for stars as
it does for black holes: Ψ₄'s modes on spheres about the grid centre, each taken on the finest box that holds the
sphere. The spheres should lie well outside the matter, where only the thin atmosphere is left.

**Keep η times the coarsest time step at or below 2** (`eta` under `[gauge]`), or the damping of the shift becomes unstable; run files are checked for it.

What isn't there: adaptive refinement with fluids, and XCTS stars on more than one level.

### Refined stars on the GPU

`[device] kind = "gpu"` runs stars on refined grids on the graphics card too, through `roemer`, and
the output and checkpoints are those of a processor run, computationally equivalent. Everything a step does happens on the card:
every box's Runge–Kutta stages, its boundary points and ghost cells from its parent, the flux registers, the
restriction and the refluxing. Each sum is done in the processor's order (the eight children of a cell, the four
fine faces of a coarse face, the stages and fine steps of a register), so no value depends on how the card
schedules its threads.

Three things go through the processor. After every coarse step the card hands back each cell's D and ρ, and the
processor finds the stars' centres of rest mass, in its own fixed order; that's two numbers per cell, only when
the stars are tracked. When a box has to move, the whole state comes back, the processor moves the boxes and
rebuilds their fluids as above, and the result goes back up; that happens when a star has moved half a parent cell,
not every step. And observers and checkpoints read a copy of the state, as for every other GPU run.

In code, `roemer_gpu::GpuFluidTree` does the same for a `FluidTree` you've set up yourself:

```rust,no_run
# fn evolve(mut ft: roemer_core::hydro::fluid_tree::FluidTree, steps: usize, dt: f64) -> Result<(), String> {
use roemer_gpu::GpuFluidTree;
let mut g = GpuFluidTree::new(&ft)?;      // ft: a FluidTree as on the processor
for _ in 0..steps { g.step(dt)?; }
g.download_into(&mut ft)?;               // every box's spacetime, time history and fluid
# Ok(())
# }
```

`roemer check` gives the card's memory for such a run, at the start and after the chains' boxes merge. It counts the spacetime and the part of the parent's states for the boundary points,
the fluid on the cells with its metric, the sums of the fluxes at the boxes' faces, the arrays that the boxes share, the table and the driver's context, and
what a magnetic field, a table's Y_e and temperature and M1 neutrinos add.
[How much memory a run needs](gpu.md#how-much-memory-a-run-needs) has examples. **Look at the memory after the merger too:** two stars with chains of 121³ boxes on
three levels below a 129³ root start in 12.14 GB, on a 24 GB card, but can need up to 88.90 GB once their boxes have merged. RAM expansion (`[device] ram_expansion = true`) shares more
of the buffers between the boxes and, if that is not enough, keeps the coarse boxes in host memory (see
[GPU and RAM expansion](gpu.md#refinement-trees-larger-than-the-card)).

**Several cards.** `gpus` under `[device]`, or `roemer run --gpus`, spreads stars on refinement trees over several cards: a number of cards, `"all"`, or a list such as `[0, 1]`. `computers` adds the cards of a [second computer](gpu.md#several-cards-and-two-computers). Every box is cut into blocks along x and y, or by the cards' speeds along x where they differ much, and blocks exchange
two to four layers of cells and points with their neighbours in every stage of a step, and one layer of points more with `coupling = "fourth_order"`. When boxes move or merge, the state goes
through the processor, as on one card. The results are computationally equivalent to one card's, with moving boxes, tables, a
magnetic field, neutrinos, excision and the rest-mass budget, and a checkpoint resumes on any number of cards or on the processor.
`roemer check --gpus 4 FILE` prints the blocks and the memory on each card.

The second computer needs no run file and no table: the first one sends every number of the equation of state, the atmosphere, the magnetic field and the neutrinos, and both check that they
compile the same kernels. For each stage a box of n points per side, cut once, sends 3n² points of 22 values and about as many cells of 5 values each way: 24 MB at 193³, 0.08 s over a cable that carries 0.3 GB/s. A move
of a box sends the whole state of the other computer's blocks to the first and back. Four limits:

- RAM expansion (`ram_expansion`) runs on one card only, and so do stars on one level (`levels = 1`) with neither a magnetic field nor a
  table, which another code evolves. `roemer` says so by name.
- A failed recovery is reported in the same cell as on one card. The failure snapshot is the same too unless the box that fails has a
  sibling that one card would have stepped before it: then the snapshot shows a somewhat later state.
- Tested on up to four NVIDIA A100 cards in one computer: no value differs from one card's, and a pair of stars ran 3.10 times as fast on
  four cards as on one. One comparison, neutrino transport with a magnetic field on four cards, has not been completed.
- On two computers, two neutron stars and a magnetised star with a table and neutrinos ran to the same fields as on one card, to the last bit
  ([the record](https://github.com/ncnielsen/roemer/blob/main/benchmarks/runs/several_cards/results/README.md)). Boxes of stars that move and merge on two computers are tested in emulation only.

What the GPU's tests of these stars cover is listed under [Running the tests](validation.md#the-gpu-tests).

## Tracer particles

The fluid is a field: it tells you how much matter is where, but not where a given piece of matter came from or
where it goes. Tracers answer that. They are massless markers carried along by the fluid, and each one keeps a
history: its position, the density and specific internal energy ε of the matter around it (ε, from the run's equation
of state, is the temperature proxy), its velocity, and whether that matter is unbound. That is what research on ejecta needs (how
much matter leaves, how fast, how hot it was on the way out) and what shows mixing in a merger.

A tracer moves with the fluid's coordinate velocity, dx^i/dt = α v^i − β^i, with v^i the Eulerian velocity of
the [fluid's equations](fluids.md#equations-and-numerics) (the same combination that carries the rest mass through a cell face). The fluid, the lapse,
the shift and the metric are interpolated to the tracer **trilinearly** from the eight nearest values: cell
centres on refined grids, points on one level, always on the finest box whose active cells hold all eight.
Why not 4th order? The fluid itself is only piecewise linear with a limiter, and first order at the surface of a
star and at shocks, so a higher-order interpolant gains nothing there and overshoots: a negative density, or a
velocity in the atmosphere that isn't there. A trilinear value always lies between its eight neighbours.

Tracers step with **Heun's method** (second-order Runge–Kutta) on the states the evolution produces at its own
coarse steps: k₁ = V(tₙ, xₙ), a trial position xₙ + Δ k₁, k₂ = V(tₙ₊₁, trial), then xₙ₊₁ = xₙ + Δ (k₁ + k₂)/2.
Each step needs only the state at its own time, so nothing is stored between steps and nothing reaches into the
Runge–Kutta stages of the evolution: the tracers sit entirely outside it and never change it. By default they
step with every coarse step; `integrate_every_steps = k` makes it every k-th step, and the error then grows as k²
(the tests measure exactly 4 per doubling).

**Unbound matter.** Both usual criteria are computed from u_t = W(−α + β^i v_i), following the review of Foucart
et al. 2021 (Phys. Rev. D 104, 123010, arXiv:2109.00565, sec. II): the *geodesic* criterion −u_t > 1 (matter
coasting on geodesics of a stationary spacetime; right for cold ejecta) and the *Bernoulli* criterion
−h u_t > 1, with h = 1 + ε + p/ρ the specific enthalpy (h u_t is constant along the streamlines of a steady flow,
so heat can still turn into motion). The threshold is the enthalpy of cold matter far away, h_∞; the software
takes 1. That is right for the Γ-law gas, whose h → 1 as it expands and cools, and for the piecewise polytrope, whose cold
part has ε → 0 and p/ρ → 0 at low density; for a nuclear table with a binding energy h_∞ is
slightly less than 1, so there the criterion counts slightly too little. With a piecewise polytrope ε includes the thermal part. Bernoulli is the
default, being the most widely used; it tends to count somewhat too much matter as unbound, and the geodesic
criterion too little, which is why every tracer's history carries both values and you can choose afterwards.
Both assume the spacetime is nearly stationary, so read them well away from a merger's remnant and after the
first violent phase.

**Placing them.** Give one of three:
- `count = N`: N tracers placed by rest mass among the cells denser than `rho_min` (default 100 ρ_atm), each
  standing for the same rest mass M/N. The k-th lands where the running total of mass passes (k + ½) M/N, at a
  position inside its cell from a fixed sequence, so the same file always gives the same tracers;
- `points` with `box_min` and `box_max`: a lattice (ends included), only where ρ > `rho_min` if you give it;
- `positions = [[x, y, z], …]`: exactly where you want them.

Placing by mass follows where the matter is, which is right for mixing and for the bulk of the ejecta; Bovard &
Rezzolla (2017, Class. Quantum Grav. 34, 215005) found that for the thin unbound tail a placement uniform in
density does better, which a lattice restricted by `rho_min` comes close to.

**Leaving.** A tracer that would step outside the grid gets `status` 1, one that enters the excised region inside
a black hole `status` 2 (also when the region grows over it); either stops there, and its last state is repeated
in later rows.

**On the GPU.** The tracers are integrated on the processor by the same code from the state at their steps: a
GPU run copies the state back at those steps, as it does for any observer. The GPU evolution equals the processor's
computationally equivalent, so the tracer histories are too, for the same run file, on one level and on refined levels (tests GF3
and GR11). With every step that is one copy per step; a
larger `integrate_every_steps` makes the copies rarer at the cost of the accuracy above.

The integration is checked against exact flows (second order in the step) and on static and boosted stars (`tracers`
tests; the website has [the results](https://numericalsolution.com/verification/neutron-stars.html)).

The static star is a fair picture of what tracers can tell you: they stay put exactly as well as the star does.
The velocities they pick up are the star's own truncation error at its surface, and they shrink as the grid is
refined.
