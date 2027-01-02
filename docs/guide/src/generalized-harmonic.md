# The generalized harmonic formulation and excision

Next to Z4c, CCZ4, Z4cc and BSSN, Roemer evolves the Einstein
equations in the generalized harmonic (GH) formulation, with black holes excised instead of punctured. It is the
form [scalar–Gauss–Bonnet gravity](scalar-gauss-bonnet.md) builds on (modified harmonic gauge).

*It is for black holes at rest (see the [known limitations](known-limitations.md#excision-at-rest)).*

## Run files

```toml
format = 4
defaults = "0.18"
system = "vacuum"
[grid]
spacing = 0.4
points = 41
levels = 3
[grid.follow]
body = 1
[boundary]
kind = "fixed"           # level 1's outer band keeps its values (the default for a hole at rest); or "sommerfeld" or "constraint_preserving"
[initial_data]
kind = "kerr_schild"     # also "harmonic_schwarzschild" (below), "flat", "gauge_wave", "linear_wave" (amplitude)
mass = 1.0
kerr_a = 0.0             # a = J/M, a length
velocity = [0.0, 0.0, 0.0] # excision is supported for holes at rest; a moving one gives a warning
position = [0.0, 0.0, 0.0]
[gauge]
source = "initial"       # or "harmonic"
mu_l = 0.0               # damped-wave gauge
mu_s = 0.0
# fit_start = true       # with "harmonic", mu_l or mu_s: a start with C_a = 0 (below)
[evolution]
formulation = "gh"
t_end = 50.0
courant = 0.25
dissipation = 0.1
shift_term = true        # the default with scheme = "copy"; needed at h = 0.1M and finer
# difference_order = 6   # differences of sixth order, for a hole at rest without spin (below); 4 when not given
# join_order = 6         # points per axis by which a finer box takes its edge from its parent, for the same hole; 4 when not given
[evolution.damping]
gamma0 = 1.0             # constraint damping (the default with a hole: 1/M)
[[excision]]
body = 1
radius = 1.5
from_horizon = true
buffer = 0.75
scheme = "copy"          # simple excision; or "one_sided"
[device]
kind = "cpu"             # or "gpu"
[[observe]]
kind = "constraints"     # RMS of |C_a|, Hamiltonian and momentum constraints outside the horizon
every = 1.0
[[observe]]
kind = "horizon"
every = 2.0
[[observe]]
kind = "metric_error"    # the metric against the exact solution, over the shell r_min to r_max
every = 1.0
r_min = 2.5
r_max = 4.0
```

**The error against the exact solution.** The `metric_error` observer compares the evolved metric of a black hole with the exact solution at the same time and place. It writes the group `metric_error` of the output, with the columns `t`, `metric_error`, `rate_error` and `points`:

```text
metric_error = √⟨ Σ (g_ab − exact g_ab)² ⟩     over the ten components, tt, tx, ty, tz, xx, xy, xz, yy, yz, zz
rate_error   = the same of ∂_t g_ab
```

The mean ⟨…⟩ is over the volume, in the grid's coordinates, of the shell from `r_min` to `r_max` about the exact centre of the hole, which is at position + velocity × t. Every place counts once, on the finest box that evolves it, and excised points do not count. `points` is how many points that are.
The exact solution is known in the coordinates of the data. The observer is therefore refused where the gauge source leaves them: with `mu_l` or `mu_s`, and for a Kerr–Schild hole with `source = "harmonic"`. A shell that leaves the grid is refused too.

**The outer boundary.** `"fixed"` keeps the outer band of level 1 at the initial values. For a black hole at rest these are exact, so this is the default there.
`"sommerfeld"` applies an outgoing-wave condition to every field; it is the default for all other data: flat space, waves and a moving hole. Do not use it for a hole at rest; `roemer check` warns of it.
It treats the fields as waves on flat space that fall off like 1/r, but the stored gauge source of a Kerr–Schild hole falls off like 1/r². The condition moves it at the
edge although nothing happens there, and the disturbance travels inward: with 33 points at h = 0.4M on one level the irreducible mass is 2 % too small at t = 15M. With
`"fixed"` a wave that reaches the edge is reflected, so a disturbed hole needs an edge far enough away. A checkpoint goes on with the boundary its run was begun with.

**An edge that holds the constraints at zero.** `"constraint_preserving"` is for runs with constraint damping and a small shift at the edge, on the processor: flat space, waves, and a hole at rest far from the edge. It evolves every point up to the faces. There it asks for C_a = 0,
and lets the coordinates' part and the gravitational wave go out (conditions of [Seiler et al. 2008](https://arxiv.org/abs/0802.3341)); for a hole at rest what comes in is held as it is at the start. **It has not been tested on a black hole yet**, only on flat space.

- **The damping removes violations of the constraints, not the edge.** C_a = 0 at the edge throws a violation back into the grid. In our test on flat space 2.3 % of a violation was left after 10 half widths of the grid with `gamma0` × half width = 32, and 48 % with almost no damping.
- It refuses what it is not stable for, and says what would do:
  - `gamma0 = 0`, and for a hole `gamma0` below 0.5/M;
  - `gamma0` × `spacing` above 3.2, with the spacing of level 1;
  - a shift at the edge above 0.06 of the speed of light, looked at when the run begins and after every step (`roemer check` does not see it); for a hole of mass M in Kerr–Schild coordinates the edge must be at 34M or farther;
  - a `courant` above 2.5/(18.5 + 2.8 `gamma0` × `spacing`), for instance 0.10 for `gamma0` × `spacing` = 2;
  - a moving hole, a `[gauge]` that leaves the coordinates of the hole's data, and `[device] kind = "gpu"`.
- Its differences are of second order next to the edge, and of fourth order inside. The [tests and the limits](https://github.com/ncnielsen/roemer/blob/main/verification/harmonic-edge/RESULTS.md) come from a linear model and from flat space.

`roemer run` and `roemer check` read these files (`formulation = "gh"` selects this formulation); runs write
`<name>.h5` and resume from `checkpoints/<name>.ckpt`. The Hamiltonian and momentum constraints and the horizon are
measured by the Z4c code's own measurements on the same spacetime (the GH state converted to ADM data).

Values that make no sense are refused when the file is read, with the key, its value and what is allowed. `courant` is above
0 and at most 0.75 (0.25 is usual; a gauge wave ran 600 steps at 0.75 and stopped after 28 at 0.8), `dissipation` from 0 to
0.93/`courant`, where the time step itself becomes unstable; the `amplitude` of a wave is below 1 in size.

A run ends with an error when the determinant of the spatial metric is not positive at a point that is not excised, because the equations have no meaning there although all numbers may still be finite. The message
names the time, the level, the position and the value. The processor looks at every step; on the GPU the run looks when an observer or a checkpoint is due and at the end, so the time in the message can be later than the first bad step.

## Limits of excision

<a id="moving-black-holes-are-open"></a>

- **Moving black holes are open: holes at rest only.** A run file with an excised hole and a velocity runs with a warning. Simple excision copies
  time derivatives, which for a moving hole are wrong by O(h v ∂²g): a moving hole converges at first to second order
  only, and on fine grids (0.2M and finer) the run becomes non-finite, with the shift term too. One-sided differences
  converge at fourth order but grow on Kerr–Schild slices after about 10M.
- **At h = 0.1M and finer keep the shift term on** (the default with `scheme = "copy"`): without it a Schwarzschild
  hole becomes non-finite within the first 15M.
- **The error of a spinning hole grows with time.** At a = 0.7M, tested to 300M, the constraint drifts upwards about
  linearly. At a = 0.37M, tested to 1000M, it grows to 2.5 to 4.6 times its early value on three grids, and the hole's
  mass is 0.16 % too large at the end on the finest (0.1M). A finer grid makes the error smaller but does not stop the
  growth. The cause has not been found (the outer boundary is one candidate). Watch the `constraints` observer in long runs.

## Differences of sixth order

`[evolution] difference_order = 6` takes the derivatives in space with differences of sixth order in the place of fourth. On one uniform grid with a spacing of 0.05M the metric of a hole at rest was then 188 times nearer to the exact solution between 2M and 2.5M, and 264 times between 2.5M and 3M, at t = 10M. The error fell with the sixth power of the spacing
([the measurement](https://github.com/ncnielsen/roemer/blob/main/verification/sixth-order-0.20/PLAN_BOXES.md)). On three nested boxes with a spacing of 0.1M near the hole, and with `join_order = 6`, the error was 80 to 200 times smaller than with fourth order up to t = 20M, and a step took 1.5 times as long. Set both keys: either of them alone hardly helps.

With more than one level give `join_order = 6` too. The finer boxes then take their edges from their parents through 6 points per axis. With 4, the default, the edges are of fourth order and limit the whole run to that, and `roemer check` warns of it. `join_order = 6` is accepted without `difference_order = 6` too, for the same black holes.

What to know:

- **Both keys are for a black hole at rest without spin,** on the processor or on one graphics card, on one level or several (`join_order` needs several). For everything else, waves and flat space too, they are refused. On one level with an outer edge only that hole was tested. On refined boxes a wave was tested as well. The joins between the boxes are of third order in time, and a gauge wave through three boxes did not get more accurate at every output: its error was 1.5 to 3.1 times smaller than with fourth order at the first five crossings, and 2 % larger at the sixth. In the library, `GhGrid::set_sixth_order` takes periodic boxes too.
- `difference_order = 6` is refused, with the reason, for
  - a hole with a `velocity`: the time derivatives copied next to the excised sphere are then wrong at first order, and no order of the differences changes that;
  - a hole with spin, with which it has not been tested;
  - `scheme = "one_sided"`; and
  - an edge other than `kind = "fixed"`, the default for this hole.
- **The layer next to the excised sphere is thicker.** Every point that would read an excised one takes the time derivatives of a point farther out. This layer must end inside the horizon. A run where it does not is refused when it begins, and ended if it happens later; take a finer spacing or a smaller sphere. With `radius = 1.5` for a hole of mass 1, 0.1M at the hole is fine enough and 0.2M is not. The coarser boxes do not need this where a finer box gives them its values.
- **Boxes need more room.** A box must lie 4 cells of its parent inside its parent's faces, one more with `difference_order = 6` and one more with `join_order = 6`. Boxes about one centre need 25 points per side with both. `roemer check` does not lay out the boxes; the run refuses them before its first step.
- **The steps in time stay as they are:** the steps of fourth order, and the interpolation in time at the edges of the boxes of third. For a hole at rest this costs nothing.
- The gauge source must keep the coordinates of the hole's data (`source = "initial"`, without `mu_l` and `mu_s`), as in all our tests of it. Otherwise the metric changes with time, the copied time derivatives are wrong at first order, and `roemer check` warns.
- The Hamiltonian and momentum constraints of the `constraints` observer are measured with differences of fourth order all the same. `gh_constraint` uses those of the run.
- Both keys are part of the numerics. A checkpoint does not resume with another value, but [a branch](checkpoints.md#branching-from-a-checkpoint) may change them if the boxes have the room.

## A start for another gauge source

The constraint C_a = H_a + Γ_a contains the time derivatives of the lapse and the shift. The initial data bring those of their own coordinates, which satisfy the constraint only with their own gauge source. With `source = "harmonic"`, or with the
damped-wave gauge, C_a is therefore not zero at the start: the run begins with a violation, about 0.1/M to 1/M next to a black hole, which the constraint damping then has to remove.

`[gauge] fit_start = true` removes it at the start. The definition of Γ_a is linear in the time derivatives Q_ta = ∂_t g_ta, and each of them stands in one component of C_a alone:

```text
C_i = g^tt Q_ti + H_i + g^tj Q_ij + g^jc ∂_j g_ic − ½ g^bc ∂_i g_bc
C_t = ½ g^tt Q_tt + H_t + g^jc ∂_j g_tc − ½ g^ij Q_ij
```

(b, c run over time and space, i, j over space.) The option solves C_a = 0 for the four Q_ta at every point, for the source that the run uses. The metric, the Q_ij and so the extrinsic curvature stay as they are, to the last bit, and with them the Hamiltonian
and momentum constraints. The run starts from the same slice of the same spacetime, and only its later coordinates differ.

The spatial derivatives are those of the metric's formula, so that the new values are smooth and the same on every level. On the grid, C_a starts at the error of the fourth-order differences, the same as with `source = "initial"`.
The option is off unless a run file asks for it. It is refused with `source = "initial"` without `mu_l` and `mu_s`, where the start satisfies the constraint already.

The coordinates of a Kerr–Schild hole are not harmonic, so with `source = "harmonic"` the lapse and the shift of a hole at rest change with time. The edge that keeps its first values (`kind = "fixed"`) then no longer has an exact solution to keep.
The option does nothing for the errors of excision when a hole moves (see [Limits of excision](#limits-of-excision)).

## A black hole in harmonic coordinates

A Kerr–Schild hole does not keep its shape in the harmonic gauge: its horizon changes its coordinate size, at rest too. `[initial_data] kind = "harmonic_schwarzschild"` starts from a black hole without spin that is written in harmonic coordinates. At rest it
is static, and moving it is carried along without change, so the exact solution is known at every time.

The metric is Schwarzschild's in the coordinates of Cook & Scheel 1997 (PRD 56, 4775), as Cook gives them (2000, Living Rev. Relativ. 3, 5, Sec. 3.3.2). They are regular through the future horizon, so that the inside can be cut out. With r the distance from the centre,
n^i = x^i/r, R = r + M the areal radius and s = 2M/R,

```text
g_tt = −(1 − s)
g_ti = s² n_i
g_ij = (R/r)² (δ_ij − n_i n_j) + (1 + s)(1 + s²) n_i n_j
```

The four coordinates are harmonic, so the gauge source is H_a = 0, exactly, with `source = "initial"` as with `"harmonic"`, and C_a = 0 at the start without any adjustment. With a `velocity` the metric is the Lorentz boost of this one. A boost is a linear map and keeps the coordinates harmonic.
The time derivatives of all ten components, those of the lapse and the shift included, come from the formula.

**The horizon is at r = M**, half the radius that it has in Kerr–Schild coordinates, with the same area 16πM². The coordinates end at r = 0, where R = M. So the excised sphere is smaller too: `radius = 0.75` for a hole of mass 1. A radius that reaches the horizon is refused.
The same spacing puts half as many points across the hole as in Kerr–Schild coordinates.

At rest on three levels with 0.1M at the hole, the horizon's mean radius stays within 0.04 % of its first value to t = 4M. At speed 0.1 on the same grid the constraint grows from the start, and at t = 4M the horizon finder finds no horizon: the errors of
[excision with a moving hole](#limits-of-excision) are there in these coordinates too ([all results](https://github.com/ncnielsen/roemer/tree/main/verification/harmonic-start-0.19)).

## Not yet

Excision for [moving black holes](#limits-of-excision), merging boxes (binary black holes need it), constraint-preserving outer boundaries, adaptive
refinement, initial data other than the built-in kinds, Ψ₄ extraction from GH runs, and the coalesced (structure of
arrays) layout on the GPU.

<a id="other-systems-on-these-grids"></a>How to evolve another system of equations on these grids is in [Design](design.md#other-systems-on-the-generalized-harmonic-grids).

## GPU

`[device] kind = "gpu"` runs every step on the card (kernels `gh.cu`, and `gh_sixth.cu` for [differences and joins of sixth order](#differences-of-sixth-order)): right-hand side with the excision stencils,
the radiative band, RK4, the refill, the band of refined boxes and their restriction. The results are
computationally equivalent (identical to the last bit) to the processor's (tests GH1–GH6, checked without a card with `--features emulate`). A box move or a new
excision mask is made on the processor and uploaded.

## The equations

The second-order GH system with constraint damping (Lindblom et al. 2006, CQG 23, S447, gr-qc/0512093, Eq. 18; the
system of Gundlach et al. 2005 and Pretorius 2005):

```text
g^cd ∂_c∂_d g_ab = −2∇_(a H_b) + 2 g^cd g^ef (∂_e g_ca ∂_f g_db − Γ_ace Γ_bdf) + γ₀ [2δ^c_(a t_b) − g_ab t^c] C_c
C_a = H_a + Γ_a,   Γ_a = g^bc Γ_abc
```

evolving g_ab and Q_ab = ∂_t g_ab (24 fields per point with the stored gauge source H_a) with fourth-order finite
differences, RK4 and Kreiss–Oliger dissipation, as East & Ripley 2021 (PRD 103, 044040, arXiv:2011.03547) evolve
{g_ab, ∂_0 g_ab}. Their modified harmonic equations reduce to this system when the two auxiliary metrics equal the
spacetime metric (their Appendix C, κ = −γ₀).

**Why the second-order form and not the first-order one** (ψ_ab, Π_ab, Φ_iab of Lindblom et al.): scalar–Gauss–Bonnet
gravity in modified harmonic gauge (Kovács & Reall 2020, arXiv:2003.08398) is evolved in exactly this form by East &
Ripley: their equations are A^cd_ab ∂_0² g_cd + … = F_ab (their Eq. 11), solved for ∂_0² g at each point, and contain
second derivatives of the metric in the Gauss–Bonnet terms. Extending this code to sGB replaces the division by g^tt
with that linear solve and adds F_ab; the fields, stencils, excision and refinement stay. A first-order version
"would require introducing a new evolution variable constrained to be equal to ∂_α g_ab" (East & Ripley, Sec. IV A).

The **gauge source** is H_a = stored H_a + F_a(g): the stored part is the data's own (−Γ_a of the initial slice, so
that Kerr–Schild coordinates stay Kerr–Schild), frozen or advected with the black hole's velocity, or zero (harmonic
coordinates); F_a is the damped-wave gauge of Lindblom & Szilágyi 2009 (PRD 80, 084019, Eq. A15),
F_a = μ_L log(γ^p/N) t_a − μ_S N⁻¹ g_ai N^i, off unless μ_L or μ_S is set.

## Excision

The points inside a sphere within the apparent horizon are not evolved. For a hole in Kerr–Schild coordinates `radius` must lie
above |a|, so that the ring singularity is cut out, and below the horizon's nearest distance from the centre: M + √(M² − a²) for a hole at rest, less for a
moving one, which is flattened along its motion. Other values are refused, and the message says the two limits. A radius that `from_horizon` sets during the run is not checked. The evolved points next to it take
their time derivatives from the first point inward of full (centred) stencils along their outward diagonal: the
"simple excision" of Alcubierre & Brügmann 2001 (PRD 63, 104006, Sec. III), which they found long-term stable for
Schwarzschild. One-sided fourth-order differences at the surface are available (`scheme = "one_sided"`) but are not
stable on Kerr–Schild slices: a one-sided stencil along a grid axis needs both characteristic speeds along that axis,
−β^x ± N√γ^xx, to leave the evolved region, and at points of the jagged surface whose normal is far from the axis
that holds only for r < 2M/3 (with r_ex = 1.5M the constraint grows e-fold in about 3M and the run stops near 10M;
with simple excision it stays constant to t = 100M). Dissipation acts only along axes with three evolved points
on both sides. The
excised shell next to the surface (4√3 h deep) is refilled after every step by cubic extrapolation along the grid line
pointing away from the centre: nothing evolved reads it, the measurements see smooth values, and a point the sphere
moves off starts from them. On refined grids the same sphere is excised on every box; the boxes follow the black hole
by whole parent cells, and with `from_horizon = true` the sphere follows the horizon the `horizon` observer finds
(radius = `buffer` × its mean radius).

**The shift term** (`shift_term`, on by default with `scheme = "copy"`) is needed at h = 0.1M and finer. Inside the horizon the shift of Kerr–Schild coordinates exceeds the
speed of light. Calabrese 2004 (arXiv:gr-qc/0410062) showed that the usual centred differences of a second-order system
are then unstable for any time integrator: the second difference that multiplies β^iβ^i is larger at short wavelengths
than the square of the first difference in 2β^i∂_i∂_t, and the shortest waves grow at a rate ∝ 1/h. At h = 0.4M
dissipation hides it. The term adds (β^i)² δ_i⁶u/(12h²) to ∂_t²g_ab, which vanishes like h⁴ and makes that second
difference never larger than the square of the first; Calabrese's own cure (his Method 3) uses the first difference applied twice there,
on a wider stencil. With it a point needs three evolved points on every side, not two, to be evolved and not copied.
`shift_term = false` switches it off; in the library (`GhGrid`) it is off unless set.

The wider layer is part of the cure, as [a model in one dimension shows](design.md#excision-in-one-dimension). In Kerr–Schild coordinates of a hole without spin the shift is 2M/r times the radial light
speed, 1.33 at r = 1.5M and 2 at r = M. `scheme = "one_sided"` is refused with the shift term:
the two have not been tested together, and one-sided differences grow in the 3D runs without it (see [Limits of excision](#limits-of-excision)).

## Verification

The equations are compared with the constraint-damping rates of Gundlach et al. 2005 (CQG 22, 3767) and tested against
exact solutions; excision passes for holes at rest and fails for moving holes. Results:
[Generalized harmonic and excision](https://numericalsolution.com/verification/harmonic-excision.html). The tests are in
`solver/src/spacetime/gh/tests.rs` (`cargo test --release -p roemer-core gh::`).
