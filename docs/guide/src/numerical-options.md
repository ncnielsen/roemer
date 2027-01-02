# Numerical options

These keys of a run file change how the equations are solved, not what is solved. Of these only `kappa1` must be given, about 0.02 over the mass; the others have defaults that suit a first run. The
[run-file reference](run-files.md) shows where they stand. Read a section here before you change its key.

| Key | What it changes |
|---|---|
| [`kappa1`, `kappa2`](#constraint-damping-and-the-time-step) | how fast violations of the constraints are damped, and what that asks of the time step |
| [`divide_by_lapse`](#the-damping-divided-by-the-lapse) | the damping inside a black hole and in a universe whose lapse grows |
| [`kappa3`](#the-third-constant-of-ccz4) | how the shift's derivatives enter the equations of CCZ4; set 0.5 for black holes |
| [`dissipation_shift_weight`](#shift-weighted-dissipation) | more dissipation where the shift is large |
| [`dissipation_weight`](#less-dissipation-inside-a-black-hole) | less dissipation inside a black hole |
| [`impose_algebraic_constraints`](#the-algebraic-constraints) | det γ̃ = 1 and a trace-free Ã after every step |
| [`ricci_gamma`](#the-gamma-of-the-ricci-tensor) | the published form of one term of the Ricci tensor |
| [`[boundary] kind`](#the-outer-edge-of-an-open-box) | what the outer edge of the grid follows |
| [`[boundary] fall_off`](#the-outer-edge-of-an-open-box) | how fast the interior's rate falls off at the outer edge |
| [`[fluid] reconstruction`](fluids.md#higher-order-numerics) | how the fluid's values at the faces of the cells are found |
| [`difference_order`](generalized-harmonic.md#differences-of-sixth-order) | the order of the differences in space, with `formulation = "gh"` |
| [`[scalar_gauss_bonnet] scalar_scheme`](scalar-gauss-bonnet.md#two-schemes-for-the-scalar) | which second variable and which differences the scalar of scalar–Gauss–Bonnet gravity has |
| [`join_order`](#the-joins-between-refinement-boxes) | how a refined box takes its edge from its parent |
| [`join_uncopied`, `join_refill`](#what-a-parent-takes-back) | what a parent takes back from its boxes, and whether their edges are then filled again |

All of them are part of the numerics: a checkpoint does not resume with another value, but [a branch](checkpoints.md#branching-from-a-checkpoint) may change it. The exception is `scalar_scheme`, which a branch cannot change either, because it decides what is saved.

## What `roemer check` suggests

After its description and its warnings `roemer check` prints suggestions: options that your run file does not set, each with a value that one of our measurements found better for a run like yours. Each
tells what it improved and by how much, what it costs or made worse, and where the measurement can be read. `roemer run` prints none of this, and nothing changes unless you write the line into your file.

A value is suggested only when your run is like the measured one: the same kind of object, the same formulation and gauge, and a spacing, a distance of the edge and a time that lie within the measured range or at most twice beyond it. These are the runs for which there is one:

| For | The suggestion | What was measured |
|---|---|---|
| one black hole without spin, at rest at the middle of the grid, with an edge 3 to 12 masses away in a short run, or 40 to 60 masses away in a run to 300 to 800 masses | [`[boundary] fall_off = 3.0`](#the-outer-edge-of-an-open-box) | [the hole's mass](https://github.com/ncnielsen/roemer/blob/main/verification/outer-distance/README.md) and [the lapse at its horizon](https://github.com/ncnielsen/roemer/blob/main/verification/outer-edge/README.md) |
| one star at rest on refined boxes, a polytrope with Γ = 2, with a finest spacing of 0.375 to 1 for a mass of 1.4, the outer edge at 21 or farther and a run to at least 25; with `reconstruction = "wenoz"`, also with a magnetic field of `b_max` up to 3e-5 and the edge at 24 or farther, or with `"mc"` and the edge `"sommerfeld"` | [`[fluid] coupling = "fourth_order"`](neutron-star-collapse.md#coupling) | the central density [with the default edge](https://github.com/ncnielsen/roemer/blob/main/verification/outer-edge/README.md) and [with `"sommerfeld"`](https://github.com/ncnielsen/roemer/blob/main/verification/star-balance/fourth-order-metric/0.16/RESULTS.md), also [with a magnetic field](https://github.com/ncnielsen/roemer/blob/main/verification/star-balance/fourth-order-metric/PLAN_0.18.md) |
| one spinning black hole at rest with 6.4 to 10 cells per mass | [`[evolution] dissipation_weight = "sqrt_chi"`](#less-dissipation-inside-a-black-hole) | [how far the hole moves by itself](https://github.com/ncnielsen/roemer/blob/main/verification/dissipation-weight/README.md) |
| one star at rest on one box without refinement (on refined boxes it is not yet measured), a polytrope with Γ = 2 without a magnetic field, with a spacing of 0.19 to 0.75 for a mass of 1.4, the outer edge at 24 or farther and a run of 3.5 to 9.8 ms | [`[fluid] reconstruction = "wenoz"`](fluids.md#higher-order-numerics) together with `[fluid.atmosphere]` `rho_atm = 1e-13` and `threshold = 1.0`; `rho_atm` is scaled with the star's central density, here 1.28 × 10⁻³ | [the central density and the rest mass](known-limitations.md#star-drift) |
| a long vacuum run on a periodic grid, 500 to 2000 crossings of the box, with Z4c or CCZ4, harmonic slicing, a frozen shift and neither constraint damping nor dissipation | [`[evolution] impose_algebraic_constraints = true`](#the-algebraic-constraints) | [how noise on flat space grows](https://github.com/ncnielsen/roemer/blob/main/verification/new-checks-0.15/README.md) |

For every other run the command says that it has no suggestion. Its last line names the other numerical options that your run can use and its file does not set. That it has no advice on them says neither that they help nor that they do not:
this page tells what each does and what was measured. In Rust the same is given by `RunFile::suggestions()` and `RunFile::options_without_advice()`, and in Python by [`nr.check`](python.md).

## Constraint damping and the time step

The damping terms decay at the rate 2κ₁α (κ₁(2+κ₂)α for κ₂ > 0), α being the lapse. The time
integrator can only follow a decay whose rate times the time step stays below a limit: 2.785 for black holes, light and
cosmological runs (fourth-order Runge–Kutta), 2.512 for stars (third order). Above it the damping itself grows. `roemer check` warns when the number is above 0.8 of the limit, for a lapse of 1 (isolated bodies) or the lapse of the homogeneous universe
(cosmological runs), and the run warns once in its log when the lapse it finds brings it there. When the number passes the limit
itself, the run stops and gives this as its reason, in the message and in the output's `result`. (On a GPU the lapse is looked at when an observer
or a checkpoint is due, so there the warning and the stop can come later.) A smaller `kappa1` or `courant` cures it.

**The mass of a field.** The field of boson and Proca stars has mass 1 in the units of their run files and oscillates at least that fast. The coarsest time step must be below 2.83, or the field grows
there; long before that every step takes a part of it: 0.6 % with a time step of 1, 4 % with 1.4. `roemer check` and the run warn from 2.26 on. They also compare the damping of the Proca field's
Gauss constraint (`gauss`) with the step: `gauss` × time step is stable up to 2.785, and the warning comes from 0.8 of that on.

### The damping divided by the lapse

Key: `[evolution.damping] divide_by_lapse`, `false` by default.

With `true`, the program puts κ₁/α in the place of κ₁ in every damping term, as Alic, Kastaun & Rezzolla 2013
(arXiv:1307.7391) do for CCZ4. The rate is then 2κ₁ everywhere. Two cases ask for it: a lapse that grows without bound, as in the
expanding [Gowdy test](benchmarks.md), where the constant κ₁ always ends the run; and a black hole's inside,
where α → 0 switches the usual damping off. The program never divides by α, so α = 0 is harmless, and the
limit on the time step inside a hole is the same as far outside. The terms then depend on the slicing (they are no longer covariant in four dimensions). It works with
`z4c`, `ccz4` and `z4cc`, for every kind of run, on the processor and the GPU.

### The third constant of CCZ4

Key: `[evolution.damping] kappa3`, 1 by default. It works with `ccz4` only.

`kappa3` is the third constant of CCZ4, from Alic et al. 2012 (arXiv:1106.2254). It multiplies the part of
the constraint vector Z in the terms of ∂ₜΓ̂ⁱ that contain the shift's first derivatives. With 1, the equations are covariant
in four dimensions. The paper found that black holes need a smaller value with a constant κ₁, and uses 0.5.
[Our own test](known-limitations.md#ccz4-spin) agrees, so set 0.5 whenever there is a black hole.

## Shift-weighted dissipation

Key: `[evolution] dissipation_shift_weight`, off by default.

The
Kreiss–Oliger strength along each axis xⁱ becomes σᵢ = σ₀ + c_p |βⁱ| at every point and Runge–Kutta stage, with σ₀
the `dissipation` and βⁱ the shift of that stage. It is the dissipation of Carroll, Garey, Hirschmann, Neilsen et
al. 2026 (arXiv:2612.25040, Eq. 45 and Sec. V.5.3; Appendix C.3 for c_p), who use it to suppress noise near the
horizon; in three dimensions it applies per direction, as there. The value is a number between 0 and 10:
c_p = 8/3, written 2.6666666666666665, is the strength of the sixth-order dissipation hidden in a one-point upwinded fourth-order
advection stencil, which matches our operators (32/15 belongs to sixth order). There is no cap. Note that our
advection terms are already upwinded in that way, so the weight adds the same amount again on top of what the
stencil carries; the paper's runs with the weight used centred (compact) advection. On a single puncture the
weight [did not lower the constraints](https://github.com/ncnielsen/roemer/tree/main/benchmarks/shift_weighted_dissipation) near the horizon. The key is part of the numerics, so a branch
may switch it on or off.

## Less dissipation inside a black hole

Key: `[evolution] dissipation_weight = "sqrt_chi"`; `"one"`, the default, is the plain dissipation.

The strength
of the Kreiss–Oliger dissipation is multiplied by √χ at every point and Runge–Kutta stage, and is 0 where χ is not positive. √χ goes to 0 at a puncture and to 1
far away (it is the W of arXiv:2404.01137, whose Eq. 20 weights the dissipation in the same way). It is meant for a black hole with few cells, which the plain
dissipation can set in motion ([Resolution of a black hole](black-holes.md#resolution-of-a-black-hole)). What to know:

- With `dissipation_shift_weight` the whole σᵢ = σ₀ + c_p |βⁱ| is multiplied.
- It acts on all variables of the spacetime and on matter fields on the same points (electromagnetic, scalar and Proca fields), which get the same
  dissipation as the spacetime. The fluid of stars and of cosmological runs has no such dissipation and is not touched.
- The outer band of the grid has no dissipation, with or without the key.
- In a cosmological run χ falls as 1/a², so the dissipation falls as 1/a everywhere, not only in a collapsing region. Where χ > 1 it is stronger than the plain one.
- It works with all four formulations and every kind of run on the processor and the GPU (several cards and RAM expansion included; on cards tested in
  emulation only). `formulation = "gh"` and `system = "scalar_gauss_bonnet"` have no χ and refuse the key, and so does `cowling = true`.
- **It does not take the place of a finer grid.** A spinning hole at rest with 8 cells per mass moved by 0.004 within t = 100 with it and by 0.18 without it, but [one with 4 cells still started to move](https://github.com/ncnielsen/roemer/blob/main/verification/dissipation-weight/README.md).
- **Not measured yet:** its effect on gravitational waves, on the noise at the edges of refinement boxes, and on a binary.
- The key is part of the numerics: a checkpoint of a run without it does not resume with it, but a branch may switch it on or off.

## The algebraic constraints

Key: `[evolution] impose_algebraic_constraints`, `false` by default.

The conformal metric has det γ̃ = 1 and
the conformal extrinsic curvature is trace-free by definition, but the discretised equations keep that only up to truncation error, and
nothing takes a violation away again. With `true` both are imposed after every step: γ̃ᵢⱼ is multiplied by (det γ̃)^(−1/3), then
⅓ γ̃ᵢⱼ γ̃ᵏˡÃₖₗ is subtracted from Ãᵢⱼ. χ, K̂ and all other variables stay as they are, so the volume element and the trace of the extrinsic
curvature are those of the plain step; the physical metric γ̃ᵢⱼ/χ changes by the violation that is removed. What to know:

- It works with all four formulations, on one grid and on refined levels, with every kind of matter, on the processor and the
  GPU (also on several cards and with RAM expansion). `formulation = "gh"` and `system = "scalar_gauss_bonnet"` have no such variables and refuse the key, and so
  does `cowling = true`.
- It is done once per step of each box, after its boundary band is filled and before finer boxes, the parent or the fluid read the box.
  Some codes do it after every Runge–Kutta substep instead (Hilditch et al. 2013, arXiv:1212.2901, name one of each kind). For the fluids'
  integrator, whose stages enter its later sums, that would lower the order in time from 3 to 2.
- Points that a box takes from its parent when it moves are interpolated; they satisfy the two constraints again after the box's next step.
- When it helps: [noise that violates them grows without limit](benchmarks.md#with-the-algebraic-constraints-imposed) otherwise. In harmonic slicing without constraint damping its error grew [10.6 to 11.9 times from 500 to 1000 crossings of the box without the key and at most 2.4 times with it](https://github.com/ncnielsen/roemer/blob/main/verification/new-checks-0.15/README.md).
- When it does not: for one fast-spinning black hole, in a comparison with another code, it changed nothing.
- The key is part of the numerics: a checkpoint of a run without it does not resume with it, but a branch may switch it on or off.

<a id="the-gamma-of-the-ricci-tensor"></a>

## The Γ̃ᵏ of the Ricci tensor

Key: `[evolution] ricci_gamma`, `"evolved"` by default, for `formulation = "z4c"` only.

The conformal Ricci tensor contains
Γ̃ᵏ once without a derivative, in the term Γ̃ᵏ Γ̃₍ᵢⱼ₎ₖ. The solver's Z4c takes the evolved Γ̃ᵏ there. `"from_metric"` takes γ̃ˡᵐ Γ̃ᵏₗₘ, computed from the conformal
metric, which is what the papers on Z4c print (Bernuzzi & Hilditch 2010, arXiv:0912.2920; Cao & Hilditch 2012, arXiv:1111.2177; Hilditch et al. 2013,
arXiv:1212.2901). The two are the same where the constraint Γ̃ᵏ = γ̃ˡᵐ Γ̃ᵏₗₘ holds. What to know:

- Choose `"from_metric"` to compare with a code that evolves the published equations. The choice can matter: for the gauge wave of amplitude 0.1 with κ₁ = 1 the largest error of γ_xx
  after 50 crossing times is about seven times larger with `"from_metric"` (`verification/published-ricci/PLAN.md`).
- The other formulations have no such choice and refuse the key: BSSN always computes it from the metric, and CCZ4 and Z4cc take the evolved one, which is their published form. So do
  `formulation = "gh"` and `system = "scalar_gauss_bonnet"`, and `cowling = true`.
- It works with every kind of matter, on one grid and refined levels, on the processor and the GPU (also on several cards and with RAM expansion).
- The `constraints` and `waves` observers measure both forms in the same way, with the evolved Γ̃ᵏ.
- The key is part of the numerics: a checkpoint of a run without it does not resume with it, but a branch may change it.

## The outer edge of an open box

Keys: `[boundary] kind` and `fall_off`. They set what the outermost three points on each side of the coarsest grid follow. Both
values use the Sommerfeld condition: every variable u of the spacetime, and of matter fields on the same points, is taken as a wave that runs outwards on top of its value
u₀ far away, ∂ₜu = −v (∂ᵣu + (u − u₀)/r).

- `"interior_rate"`, the default, adds what the evolution equations give besides such a wave: the difference between the rate of change and the Sommerfeld
  condition's at the nearest point inside the band, times r_inside/r. Parts of the solution that are not outgoing waves, such as the field of a body that moves, then change at the edge much as they do inside.
- `"sommerfeld"` is the condition alone.
- `fall_off = p` goes with `"interior_rate"` and takes the difference times (r_inside/r)ᵖ; p = 1 is the default. Of a field at rest that falls off as 1/rⁿ the condition alone makes a false rate of change as 1/rⁿ⁺¹, so p = n + 1 takes just that away: the 1/r² parts of the
  field of a star or a hole at rest are left alone with `fall_off = 3.0`. It is an option and not the default, because it met its criteria for a hole at rest and an orbiting pair, but missed one for a star at rest ([the results](https://github.com/ncnielsen/roemer/tree/main/verification/outer-edge)).

What to know:

- With the default the lapse near the edge can drift in long runs, because the edge follows the interior's own rate. The plain condition's term (u − u₀)/r pulls every variable towards its value far away.
- **For a black hole at rest with a near edge use `fall_off = 3.0` or `"sommerfeld"`.** With the edge at 48M the default's lapse at the horizon was off by 3.1 % at t = 300 to 400M, with `"sommerfeld"` by 0.10 % and with `fall_off = 3.0` by 0.014 %. The (2,2) wave of an orbiting pair was the same with
  all three to t = 300. Other cases have not been measured: if the edge matters to a result, compare the conditions, and a box twice as large.
- **Neither kind holds a star at rest whose edge is close:** at 2.6 times the star's radius its central density drifts by 0.4 to 2 % within t = 50, down with the default and up with the plain condition. With `fall_off = 3.0` it stays nearer to that of a star with a distant edge. Keep the edge [well away from a star](known-limitations.md#star-near-the-edge).
- It works for black holes, boson and Proca stars and stars of fluid, on one grid and on refined levels, on the processor and the GPU (several cards, two computers and
  RAM expansion included; on cards tested in emulation only). The refined boxes take their edges from the next coarser level either way.
- <a id="how-far-away-the-edge"></a>**How far away the edge should be.** No condition lets everything out: the edge disturbs the run a little from its first step on, and the disturbance travels inwards. It starts at the innermost of the edge's three points, 2 h from the
  face of the coarsest box (h is its spacing). Light and gravitational waves need the time L − 2h − r to a sphere of radius r, where L is half the width of the coarsest box, and changes of the lapse are √2 times faster with the default slicing.
  Until then the edge is not felt there: in [our runs](https://github.com/ncnielsen/roemer/tree/main/verification/outer-distance) of stars and holes at rest the difference before this time was below a thousandth of what came later. `roemer check` prints both times for each hole, each star (to its middle, where it is at the start) and each sphere of `waves`, `psi4`, `adm` and `cce_worldtube`, beside the end of the run.
  The simplest way to move the edge is one more coarse level: take `levels` one higher and `spacing` twice as large, and the finer boxes stay as they are. That doubles L and costs one box more in memory and less than a hundredth more time with seven levels, a sixth with two.
  Raise `level` by one too where an observer names it, and keep `[gauge] eta` times the coarsest time step (`courant` × `spacing`) at 2 or below; `roemer check` refuses more.
- **How much the edge changes, for a star at rest.** Up to the time 2.2 L the central density changes at most by 6.9 (m/L)^2.24 of itself with the default edge, by 32 (m/L)^2.76 with `"sommerfeld"` and by 28 (m/L)^3.66 with `fall_off = 3.0`, m being the star's mass. For a star of mass 1.4 with the edge at 24
  that is 1.2, 1.3 and 0.09 %, and with the edge at 48 it is 0.25, 0.19 and 0.007 %. The rule was made from one star and then [held for a second, denser one](https://github.com/ncnielsen/roemer/tree/main/verification/outer-distance). It was measured for polytropes with Γ = 2 on coarse grids (8 cells to the radius), with the edge at 8.6 to 34 star masses;
  `roemer check` tells the number for such a star and nothing for others. What happens after 2.2 L was not measured.
  For holes and for waves there is no rule yet: test the distance by running once more with one coarse level more.
- `"periodic"` boxes have no edge. With `cowling = true`, where the spacetime is not evolved, the table is refused; `formulation = "gh"` and `system = "scalar_gauss_bonnet"` have
  boundaries of their own, with the words of their pages. The fluid's and the magnetic field's own boundary (`[fluid.magnetic] outer_boundary`) is not touched.
- Both keys are part of the numerics: a checkpoint of a run with one value does not resume with the other, but a branch may change it.

## The joins between refinement boxes

Key: `[evolution] join_order`, 4 by default.

A box takes the outermost three points on each side from the next coarser level, its parent, at every
stage of a step, and so do the points it newly covers when it moves or the boxes are laid out anew. In space the values are interpolated with a Lagrange polynomial through 4 points of the parent
per axis, exact for cubic functions, with an error of fourth order in the spacing; with `join_order = 6` through 6 points, exact for degree 5, with an error of sixth order. What to know:

- **It is an experiment.** Whether it improves a black-hole run is not known. The other errors at a join stay: the interpolation in time, and the finer box's values copied to the coincident points of its parent, are the same with both.
- **It needs more room.** A box must lie at least 5 cells of its parent inside its parent's faces, with 4 points 4 cells. A box without that room is refused before the first step with its level and place; a box that moves
  stops the run when it comes closer, and adaptive boxes are cut there. Give the parent more points, or place the boxes further in.
- Black holes and boson and Proca stars take it, on the processor and the GPU (several cards and two computers included; on cards tested in emulation only). `formulation = "gh"` takes it for a black hole at rest without spin, on the processor
  ([with differences of sixth order](generalized-harmonic.md#differences-of-sixth-order)). Stars of fluid and `system = "scalar_gauss_bonnet"` refuse
  6, and one level refuses the key, because it has no join.
- Filling the edges reads 216 points in the place of 64 for each value; the planner of a run on several cards counts that.
- The key is part of the numerics: a checkpoint of a run with one value does not resume with the other, but a branch may change it if the boxes have the room.

### What a parent takes back

Keys: `[evolution] join_uncopied`, 1 by default, and `join_refill`, false by default.

When a box has caught up with its parent, the parent takes the box's values at the points they share. The outermost layers inside the box are left out, because its edge was interpolated. Two keys choose how that is done:

- **`join_uncopied`**, from 0 to 8, is the number of the parent's layers inside the box that keep their own values. With 0 the parent takes every shared point inside the box's filled edge.
- **`join_refill = true`** fills the edge of each box once more, from the values its parent has after it took those of all its boxes. Otherwise the edge keeps what it was given before that, until the next stage.

What to know:

- **They are experiments.** Whether they improve a run is not known.
- **`join_refill` acts only where the edge reads a point that the parent took:** with `join_uncopied = 0`, and with `join_order = 6` also with 1. Elsewhere it would change nothing and is refused.
- A box must be so large that its parent takes something: 9 + 4 × `join_uncopied` points per side or more.
- Black holes and boson and Proca stars take them, on the processor, on one card with whole boxes or in blocks (`[device] block_points`), on several cards and on two computers, and their boxes may move, merge and adapt. RAM expansion, stars of fluid, `formulation = "gh"` and
  `system = "scalar_gauss_bonnet"` refuse them, and so does a run with one level.
- With `join_refill = true` a box's edge is filled nine times in a step of its parent, otherwise eight times. It takes no more memory; with `join_uncopied = 0` the lists of the points that a parent takes are longer, which `roemer check` counts for a run in blocks.
- The keys are part of the numerics: a checkpoint does not resume with other values, but a branch may change them.
