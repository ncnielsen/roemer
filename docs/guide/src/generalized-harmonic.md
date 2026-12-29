# The generalized harmonic formulation and excision

*For black holes at rest (see the
[known limitations](validation.md#known-limitations-of-release-011)).* Next to Z4c, CCZ4, Z4cc and BSSN, Roemer evolves the Einstein
equations in the generalized harmonic (GH) formulation, with black holes excised instead of punctured. It is the
form [scalar–Gauss–Bonnet gravity](scalar-gauss-bonnet.md) builds on (modified harmonic gauge).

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

The points inside a sphere within the apparent horizon are not evolved. The evolved points next to it take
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

The wider layer is part of the cure. In a 1D model (the shifted wave equation with constant shift w, light speed 1, an excised
region at an outflow surface; `cargo run --release -p roemer-core --example excision_1d`), the growth per step
with dissipation 0.1 on 256 points is

| w | no shift term | shift term, two evolved points needed | shift term, three needed (the run files' choice) |
|---|---|---|---|
| −1.05 | 1.10 | 1.02 | 1.0000 |
| −1.5 | 1.43 | 1.19 | 1.0000 |
| −2 | 1.73 | 1.35 | 1.0000 |

Without dissipation the last column still grows slowly. In Kerr–Schild coordinates of a hole without spin the shift is 2M/r times the radial light
speed, 1.33 at r = 1.5M and 2 at r = M. `scheme = "one_sided"` is refused with the shift term:
the two have not been tested together, and one-sided differences grow in the 3D runs without it (see [Limits of excision](#limits-of-excision)).

## Run files

```toml
format = 4
defaults = "0.17"
system = "vacuum"
[grid]
spacing = 0.4
points = 41
levels = 3
[grid.follow]
body = 1
[boundary]
kind = "fixed"           # level 1's outer band keeps its values (the default for a hole at rest); or "sommerfeld" (below)
[initial_data]
kind = "kerr_schild"     # also "flat", "gauge_wave", "linear_wave" (amplitude)
mass = 1.0
kerr_a = 0.0             # a = J/M, a length
velocity = [0.0, 0.0, 0.0] # excision is supported for holes at rest; a moving one gives a warning (below)
position = [0.0, 0.0, 0.0]
[gauge]
source = "initial"       # or "harmonic"
mu_l = 0.0               # damped-wave gauge
mu_s = 0.0
[evolution]
formulation = "gh"
t_end = 50.0
courant = 0.25
dissipation = 0.1
shift_term = true        # the default with scheme = "copy"; needed at h = 0.1M and finer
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
```

**The outer boundary.** `"fixed"` keeps the outer band of level 1 at the initial values. For a black hole at rest these are exact, so this is the default there.
`"sommerfeld"` applies an outgoing-wave condition to every field; it is the default for all other data: flat space, waves and a moving hole. Do not use it for a hole at rest; `roemer check` warns of it.
It treats the fields as waves on flat space that fall off like 1/r, but the stored gauge source of a Kerr–Schild hole falls off like 1/r². The condition moves it at the
edge although nothing happens there, and the disturbance travels inward: with 33 points at h = 0.4M on one level the irreducible mass is 2 % too small at t = 15M. With
`"fixed"` a wave that reaches the edge is reflected, so a disturbed hole needs an edge far enough away. A checkpoint goes on with the boundary its run was begun with.

`roemer run` and `roemer check` read these files (`formulation = "gh"` selects this formulation); runs write
`<name>.h5` and resume from `checkpoints/<name>.ckpt`. The Hamiltonian and momentum constraints and the horizon are
measured by the Z4c code's own measurements on the same spacetime (the GH state converted to ADM data).

Values that make no sense are refused when the file is read, with the key, its value and what is allowed. `courant` is above
0 and at most 0.75 (0.25 is usual; a gauge wave ran 600 steps at 0.75 and stopped after 28 at 0.8), `dissipation` from 0 to
0.93/`courant`, where the time step itself becomes unstable; the `amplitude` of a wave is below 1 in size.

A run ends with an error when the determinant of the spatial metric is not positive at a point that is not excised, because the equations have no meaning there although all numbers may still be finite. The message
names the time, the level, the position and the value. The processor looks at every step; on the GPU the run looks when an observer or a checkpoint is due and at the end, so the time in the message can be later than the first bad step.

## GPU

`[device] kind = "gpu"` runs every step on the card (kernels `gh.cu`): right-hand side with the excision stencils,
the radiative band, RK4, the refill, the band of refined boxes and their restriction. The results are
computationally equivalent (identical to the last bit) to the processor's (tests GH1–GH4, checked without a card with `--features emulate`). A box move or a new
excision mask is made on the processor and uploaded.

## Verification

The equations are compared with the constraint-damping rates of Gundlach et al. 2005 (CQG 22, 3767) and tested against
exact solutions; excision passes for holes at rest and fails for moving holes. Results:
[Generalized harmonic and excision](https://numericalsolution.com/verification/harmonic-excision.html). The tests are in
`solver/src/spacetime/gh/tests.rs` (`cargo test --release -p roemer-core gh::`).

## Limits of excision

- **Holes at rest only.** A run file with an excised hole and a velocity runs with a warning. Simple excision copies
  time derivatives, which for a moving hole are wrong by O(h v ∂²g): a moving hole converges at first to second order
  only, and on fine grids (0.2M and finer) the run becomes non-finite, with the shift term too. One-sided differences
  converge at fourth order but grow on Kerr–Schild slices after about 10M. A treatment for moving holes is open.
- **At h = 0.1M and finer keep the shift term on** (the default with `scheme = "copy"`): without it a Schwarzschild
  hole becomes non-finite within the first 15M.
- **The error of a spinning hole grows with time.** At a = 0.7M, tested to 300M, the constraint drifts upwards about
  linearly. At a = 0.37M, tested to 1000M, it grows to 2.5 to 4.6 times its early value on three grids, and the hole's
  mass is 0.16 % too large at the end on the finest (0.1M). A finer grid makes the error smaller but does not stop the
  growth. The cause has not been found (the outer boundary is one candidate). Watch the `constraints` observer in long runs.

## Other systems on these grids

`gh::grid::PointKernel` is the right-hand side at a point (field count, the leading fields with second derivatives,
the dissipated fields); `GhGrid::with_fields`, `GhTree::nested_with`, `fill_with` and `step_kernel_with` evolve any
such kernel with the same stencils, excision, refinement and RK4. Scalar–Gauss–Bonnet keeps the 24 GH fields first
(so the constraint, ADM and horizon measurements apply) and adds its own; its kernel builds the GH terms from
`GhKernel::derivs` and replaces the division by g^tt with its linear solve. On the GPU it has kernels of its own (`sgb.cu`), which use
the stencils, boxes and copies of the GH system's (`gh.cu`).

## Not yet

Moving excision for moving black holes (above), merging boxes (binary black holes need it), constraint-preserving outer boundaries, adaptive
refinement, initial data other than the built-in kinds, Ψ₄ extraction from GH runs, and the coalesced (structure of
arrays) layout on the GPU.
