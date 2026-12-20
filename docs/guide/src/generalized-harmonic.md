# The generalized harmonic formulation and excision

*Since release 0.11, for black holes at rest (see the
[known limitations](validation.md#known-limitations-of-release-011)).* Next to Z4c, CCZ4, Z4cc and BSSN, Roemer evolves the Einstein
equations in the generalized harmonic (GH) formulation, with black holes excised instead of punctured. It is the
form the scalar–Gauss–Bonnet theory of 0.11 builds on (modified harmonic gauge).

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
region at an outflow surface; `cargo run --release -p numerical-relativity --example excision_1d`), the growth per step
with dissipation 0.1 on 256 points is

| w | no shift term | shift term, two evolved points needed | shift term, three needed (the run files' choice) |
|---|---|---|---|
| −1.05 | 1.10 | 1.02 | 1.0000 |
| −1.5 | 1.43 | 1.19 | 1.0000 |
| −2 | 1.73 | 1.35 | 1.0000 |

Without dissipation the last column still grows slowly. In Kerr–Schild coordinates of a hole without spin the shift is 2M/r times the radial light
speed, 1.33 at r = 1.5M and 2 at r = M. `scheme = "one_sided"` is refused with the shift term:
the two have not been tested together, and one-sided differences grow in the 3D runs without it (above).

## Run files

```toml
format = 3
[grid]
spacing = 0.4
points = 41
levels = 3
boundary = "radiative"   # or "fixed": level 0's band keeps its values (stationary data)
follow = true
[initial_data]
kind = "kerr_schild"     # also "flat", "gauge_wave", "linear_wave" (amplitude)
mass = 1.0
spin = 0.0
velocity = [0.0, 0.0, 0.0] # excision is supported for holes at rest; a moving one gives a warning (below)
[evolution]
formulation = "gh"
t_end = 50.0
courant = 0.25
dissipation = 0.1
[evolution.gh]
gamma0 = 1.0             # constraint damping, about 1/M
gauge_source = "initial" # or "harmonic"
mu_l = 0.0               # damped-wave gauge
mu_s = 0.0
shift_term = true        # the default with scheme = "copy"; needed at h = 0.1M and finer
[excision]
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

`roemer run` and `roemer check` read these files (`formulation = "gh"` sends them to the GH reader); runs write
`<name>.h5` and resume from `checkpoints/<name>.ckpt`. The Hamiltonian and momentum constraints and the horizon are
measured by the Z4c code's own measurements on the same spacetime (the GH state converted to ADM data).

## GPU

`[device] kind = "gpu"` runs every step on the card (kernels `gh.cu`): right-hand side with the excision stencils,
the radiative band, RK4, the refill, the band of refined boxes and their restriction. The results equal the
processor's bit for bit (tests GH1–GH4, checked without a card with `--features emulate`). A box move or a new
excision mask is made on the processor and uploaded.

## What the tests show

Tests in `solver/src/spacetime/gh/tests.rs` (run with `cargo test --release -p numerical-relativity gh::`):

| Test | Result |
|---|---|
| The equations against exact solutions: Schwarzschild, Kerr (a = 0.6), boosted Schwarzschild in Kerr–Schild coordinates, the gauge wave, with constraint damping and the damped-wave gauge | ∂_t Q equals ∂_t² g of the solution to 10⁻⁷ |
| Gauge wave, A = 0.1, ρ = 1, 2, 4, two crossing times | error 5.6·10⁻⁶, 3.5·10⁻⁷, 2.2·10⁻⁸: order 4.00, 4.00; the constraints stay at round-off (10⁻¹³), as Babiuc et al. 2008 (CQG 25, 125012, Fig. 5) report for harmonic codes |
| Linear wave, ρ = 1, 2 | order 3.7 (at ρ = 4 the error, 10⁻¹⁴, is round-off) |
| Robust stability, ρ = 1, 2, 20 crossing times | no growth (‖C‖ 6·10⁻⁹ → 1·10⁻⁹; with γ₀ = 1 → 6·10⁻¹⁴) |
| **Paper reproduction** (decision D33): constraint-damping rates of Gundlach et al. 2005 (CQG 22, 3767, Sec. III, matrix 19, Eqs. 20–21), ω = 2π, γ₀ = 20 | C_y: 2.22044 (paper 2.22044); C_x: 2.22069 (2.22044); C_t: 1.01252 (1.01259) |
| Excised Schwarzschild (Kerr–Schild, r_ex = 1.5M, simple excision), h = 0.4M, 0.2M, t = 5M | error 8.5·10⁻⁵ → 9.6·10⁻⁶ (order 3.2), ‖C‖ 1.4·10⁻³ → 1.2·10⁻⁴ (3.5); at t = 35M ‖C‖ 1.38·10⁻³ / 1.13·10⁻⁴ (3.6) |
| The same to t = 100M (h = 0.4M) | ‖C‖ 1.374·10⁻³ at 5M, 1.385·10⁻³ at 100M: no growth |
| Boosted Schwarzschild, v = 0.1, moving excision, one-sided differences, t = 5M | error 2.0·10⁻⁴ → 1.1·10⁻⁵ (order 4.2), ‖C‖ order 4.2 |
| A run file end to end (two levels, excision following the horizon) | horizon found, M_irr = 1 to 1% |
| Another kernel (scalar wave) on the same grids | order 4 |
| The shift term, h = 0.4M, 0.2M, 0.1M, dissipation 0.5, t = 5M | error 4.3·10⁻⁵ → 8.3·10⁻⁶ → 5.8·10⁻⁷ (order 2.4, 3.8), ‖C‖ 1.5·10⁻³ → 7.5·10⁻⁵ → 4.4·10⁻⁶ (4.3, 4.1) |
| The same at rest on a cube of half-width 3.2M, h = 0.2M, 0.1M, 0.05M | error 1.2·10⁻⁵ → 9.7·10⁻⁷ → 6.4·10⁻⁸ (order 3.6, 3.9), ‖C‖ 1.6·10⁻⁴ → 9.1·10⁻⁶ → 5.1·10⁻⁷ (4.2, 4.1) |
| The same for a hole moving with v = 0.1 (simple excision, shift term, dissipation 0.5) | error 8.8·10⁻³ → 1.6·10⁻³ → 2.6·10⁻⁴ (order 2.5, 2.6), ‖C‖ 3.9·10⁻² → 2.5·10⁻² → 6.9·10⁻³ (0.6, 1.8); on a smaller cube at h = 0.05M not finite at t = 4.25M |
| GPU (GH1–GH4, `--features emulate`): channel, excised boosted Kerr (both excision schemes, damped-wave gauge), three-level tree with a box move | bit for bit |

**Long runs at fine spacing** (GPU run files, three levels of 65³ points with h on the finest, four of 97³ at 0.05M;
γ₀ = 1/M; ‖C‖ is the RMS of C_a outside the horizon):

| Hole | h | r_ex | shift term | dissipation | Result |
|---|---|---|---|---|---|
| Schwarzschild | 0.1M | 1.5M | no | 0.1 | not finite at t = 8M |
| Schwarzschild | 0.1M | 1.5M | no | 0.5 | not finite at t = 14M |
| Schwarzschild | 0.1M | 1.5M | yes | 0.1, 0.3, 0.5 | to 100M: ‖C‖ at most 1.6·10⁻⁵, 1.4·10⁻⁵ at the end; M_irr = 0.99997, 0.99997, 0.99996 |
| Schwarzschild | 0.1M | 1.2M | yes | 0.5 | to 100M: ‖C‖ at most 1.5·10⁻⁵, 1.4·10⁻⁵ at the end; M_irr = 0.99996 |
| Schwarzschild | 0.05M | 1.5M | yes | 0.5 | to 100M: ‖C‖ 3.2·10⁻⁶ at 10M, 3.3·10⁻⁶ at the end; M_irr = 0.999997 |
| Kerr, a = 0.7M | 0.1M | 1.3M | yes | 0.5 | to 300M: ‖C‖ 1.8·10⁻⁵, 2.0·10⁻⁵, 2.3·10⁻⁵, 2.6·10⁻⁵ at 20M, 100M, 200M, 300M; M_irr = 0.92593 (0.92580 at the start) |

The spinning hole is not stationary: its constraint drifts upwards about linearly in time, a little more slowly towards the
end, and the Hamiltonian constraint grows from 5.7·10⁻⁵ at 20M to 2.7·10⁻⁴ at 300M. It is not the fast growth of the shortest waves.
Its cause has not been found (the outer boundary, held fixed at 12.8M, is one candidate).

**Moving black holes are open: excision is supported for holes at rest only.** A run file with an excised hole and a velocity runs with a warning. Simple excision copies time derivatives, which for a moving hole are wrong by
O(h v ∂²g): the boosted hole then converges at first to second order only. It is also **unstable at fine spacing, with the shift term too**.
Runs to 50M on the card (three levels, h on the finest, r_ex = 1.5M following the horizon, the term with dissipation 0.5):

| v | h | shift term | Result |
|---|---|---|---|
| 0.1 | 0.4M | yes; no (dissipation 0.1) | both complete 50M |
| 0.1 | 0.2M | yes; no (dissipation 0.1) | not finite at t = 39M; 13M |
| 0.1 | 0.1M | yes; no (dissipation 0.5) | not finite at t = 15M; 4M |
| 0.05 | 0.1M | yes | not finite at t = 33M |
| 0.02 | 0.1M | yes | not finite at t = 49M |
| 0 | 0.1M | yes | completes 50M |

One-sided differences converge at
fourth order but grow on Kerr–Schild slices after ~10M (above). A treatment for moving holes (extrapolation along the
surface normal, or coordinates in which the shift makes every axis an outflow direction at the surface, as in the
harmonic-type gauges East & Ripley use) is the next step.

## Other systems on these grids

`gh::grid::PointKernel` is the right-hand side at a point (field count, the leading fields with second derivatives,
the dissipated fields); `GhGrid::with_fields`, `GhTree::nested_with`, `fill_with` and `step_kernel_with` evolve any
such kernel with the same stencils, excision, refinement and RK4. Scalar–Gauss–Bonnet keeps the 24 GH fields first
(so the constraint, ADM and horizon measurements apply) and adds its own; its kernel builds the GH terms from
`GhKernel::derivs` and replaces the division by g^tt with its linear solve. The GPU kernels are the GH system's.

## Not yet

Moving excision for moving black holes (above), merging boxes (binary black holes need it), constraint-preserving outer boundaries (roadmap 7c), adaptive
refinement, initial data other than the built-in kinds, Ψ₄ extraction from GH runs, and the coalesced (structure of
arrays) layout on the GPU.
