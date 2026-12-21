# Proca stars: the complex massive vector field

A complex massive vector field (a Proca field) is built-in matter, and Proca stars, its
self-gravitating equilibrium solutions, are a kind of initial data: single stars, boosted stars and superposed
stars, on the processor and on the graphics card (bit for bit). The code is one module, `numerical_relativity::fields::proca`
(the field and its charge) with `proca::star` (the stars). The run-file kind `proca_star` and the observer `noether`
are entries of the run-file registry, built in ([Extending the software](extensions.md#built-in-pieces-with-build-functions-boson-and-proca-stars)).

## Conventions

The action is that of Brito, Cardoso, Herdeiro & Radu, *Proca stars: gravitating Bose–Einstein condensates of
massive spin 1 particles* (Phys. Lett. B 752, 2016; arXiv:1508.05395):

S = ∫ √−g [ R/(16π) − ¼ F_ab F̄^ab − ½ μ² A_a Ā^a ] d⁴x, F = dA,

so that ∇_a F^ab = μ² A^b, which implies the Lorenz condition ∇_a A^a = 0, and
T_ab = F_c(a F̄_b)^c − ¼ g_ab F_cd F̄^cd + μ² [A_(a Ā_b) − ½ g_ab A_c Ā^c]. Units: G = c = ħ = 1, μ = 1 (lengths in 1/μ,
masses in M_Pl²/μ), as for boson stars. Written as A = A_R + iA_I, the field is two real Proca fields with the usual
normalisation.

**3+1 form.** Each real part is split into the scalar potential Φ = −n^a A_a, the vector potential a_i = A_i, the
electric field E_i = F_ib n^b and a damping variable Z. The evolution equations are those of Zilhão, Witek &
Cardoso, *Nonlinear interactions between black holes and Proca fields* (Class. Quantum Grav. 32, 234003, 2015;
arXiv:1505.00797, eqs. 2.10–2.16), as used for Proca stars by Sanchis-Gual et al. (arXiv:1702.04532, eqs. 22–25):

∂_t a_i = −α (E_i + D_i Φ) − Φ D_i α + L_β a_i,
∂_t E^i = α (K E^i + D^i Z + μ² a^i + ε^ijk D_j B_k) − ε^ijk B_j D_k α + L_β E^i,
∂_t Φ = −a^i D_i α + α (K Φ − D_i a^i − Z) + L_β Φ,
∂_t Z = α (D_i E^i + μ² Φ − κ Z) + L_β Z,

with B^i = ε^ijk D_j a_k. Z damps the Gauss constraint D_i E^i + μ² Φ = 0 at the rate κ (with κ > 0 the constraint
obeys a damped Klein–Gordon equation; Z = 0 is the original system). The software's matter interface passes first
derivatives only, so, as for the scalar fields (whose gradients are evolved), the coordinate curl b^i = [ijk] ∂_j a_k
(B^i = b^i/√γ) is evolved too, by ∂_t b^i = [ijk] ∂_j(−α E_k − (β × b)_k), the curl of ∂_t a_k without its
gradient part. That gives 11 real fields per part, **22 fields per point** after the 22 of Z4c
(`proca::FIELD_NAMES`: Φ, a_i, E^i, b^i and Z, real and imaginary parts).

The sources of the Einstein equations (each part, summed) are ρ = ½(E² + B²) + ½ μ²(Φ² + a²),
S_i = ε_ijk E^j B^k + μ² Φ a_i, S_ij = −(E_i E_j + B_i B_j) + μ² a_i a_j + γ_ij [½(E² + B²) − ½ μ² (a² − Φ²)]
(Sanchis-Gual et al. eqs. 27–30, whose fields carry the factor √(4π)).

The **Noether charge** of the global U(1) symmetry (Brito et al.) is, in 3+1 form,
Q = ∫ √γ (E_I^i a_R,i − E_R^i a_I,i) d³x, positive for a star A ∝ e^{−iωt} with ω > 0. μQ is the field's energy
without binding energy; the binding energy μQ − M is positive along the stable branch.

## Equilibrium stars

`proca::star::ProcaStar::solve(phi_c, options)` solves Brito et al.'s spherically symmetric equations in polar-areal
coordinates, ds² = −σ²N dt² + dr²/N + r² dΩ², N = 1 − 2m/r, A = e^{−iωt}[f(r) dt + i g(r) dr], by shooting on ω for
the fundamental star (f with one node, g without), continues the fields by their exponential tails, and gives the
ADM mass M, the charge Q, ω (lapse → 1 at infinity), the areal radius r₉₉, the compactness, and the isotropic
profile. Stars are labelled by their central scalar potential |Φ_c| = f(0)/α(0), gauge invariant; Sanchis-Gual et
al. tabulate it (their value is √(4π) times ours, from their scaling 4πG = 1). `ProcaStar::with_frequency(omega,
options)` finds the star of a given frequency on the branch that starts at the Newtonian limit (ω falls along it
from 1 to its minimum, past the maximum mass).

Compared with the published numbers (tests `proca::tests`):

| model | quantity | here | published |
|---|---|---|---|
| PS1, ω = 0.95 (Sanchis-Gual et al. 2017, Table I) | M, Q, √(4π)\|Φ_c\| | 0.84923, 0.86225, 0.02139 | 0.849, 0.864, 0.0214 |
| PS2, ω = 0.90 | M, Q, √(4π)\|Φ_c\| | 1.03537, 1.06247, 0.07789 | 1.036, 1.063, 0.0779 |
| PS3, ω = 0.85 (unstable branch) | M, Q, √(4π)\|Φ_c\| | 1.03858, 1.06521, 0.21211 | 1.039, 1.065, 0.2121 |
| PS4, √(4π)\|Φ_c\| = 2.2547 (on the spiral) | ω, M, Q | 0.85000, 0.57570, 0.50378 | 0.85, 0.576, 0.504 |
| PS5, √(4π)\|Φ_c\| = 5.6473 (on the spiral) | ω, M, Q | 0.90000, 0.49624, 0.41220 | 0.90, 0.496, 0.412 |
| the most massive star (Brito et al. 2016) | M_max, ω there | 1.05812, 0.87362 | 1.058, 0.875 |
| the largest charge (Brito et al. 2016) | Q_max | 1.08799 | 1.088 |
| the smallest frequency (Sanchis-Gual et al., app. A) | ω_min, M there | 0.81375, 0.8199 | 0.814, ≈ 0.82 |
| the Newtonian limit, \|Φ_c\| = 2·10⁻⁴ | μQ/M | 1.0019 | → 1 |

The published values are themselves numerical. The tests hold M to one unit of the last printed digit, Q to 0.3 %
(PS1's Q comes out 0.2 % below the table, while the maximum charge agrees with Brito et al. to all printed digits),
|Φ_c| to 0.5 %, and the frequencies at M_max and Q_max to 0.002 (Brito et al. print ω ≃ 0.875). The solve is converged
in its radial step to 10⁻⁹, and Brito et al.'s virial relation holds to 10⁻¹¹.

## Run files

```toml
[initial_data]
kind = "proca_star"
kappa = 1.0                  # damping rate of the Gauss constraint (default 1)
dr = 0.001                   # radial step of the equilibrium solve
[[initial_data.star]]
frequency = 0.9              # or central_potential = |Φ_c| (physical units, e.g. 0.02)
position = [0.0, 0.0, 0.0]
velocity = [0.0, 0.0, 0.0]   # a Lorentz-boosted star; speed below 0.9
phase = 0.0                  # A = e^{−i(ωt + phase)} (f dt + i g dr)
[[observe]]
kind = "noether"             # t, Q (the Noether charge over all boxes), max_abs_Phi (largest |Φ| on the finest level)
every = 1.0
```

Every box of the run carries the field, also boxes that move, merge or are regridded. A single star starts with its
own lapse and shift (boosted for a moving star); several stars are superposed plainly, γ = Σ γ_A − (n − 1) δ, with
the fields added, α = (det γ)^(−1/6) and β = 0 (an approximation: the constraints are violated where the stars
overlap). `[device] kind = "gpu"` runs them on the graphics card with the same results to the last bit.

## Validation in 3D

- The initial data satisfy the Hamiltonian, momentum and Gauss constraints to the grid's truncation error, falling
  at fourth order (orders 3.95–3.98, at rest and boosted to v = 0.3).
- The right-hand side of the 22 fields for a star at rest equals the exact rotation ∂_t X_R = ω X_I, ∂_t X_I = −ω X_R
  to truncation error, falling at fourth order (order 3.96): every term a static curved background exercises.
- A star on the stable branch (|Φ_c| = 0.02, ω = 0.904, M = 1.027) on two levels (spacing 0.8 on the star), coupled
  to Z4c, over t = 16 (more than two periods of the field): the charge changes by 5.2·10⁻⁵, the central |Φ| by 0.29 %,
  the central lapse by 1.7·10⁻⁴, and the Gauss constraint does not grow. With spacing 0.6 the drift is smaller
  (`stable_star_converges`, ignored by default, about 20 minutes on two threads): the central |Φ| drifts by
  0.085 % (order 3.9 in the spacing 0.8 → 0.58), the charge by 1.2·10⁻⁵.
- The charge on the boxes of a run file equals the equilibrium star's to the grid's accuracy (0.3 % at spacing 0.8),
  also for a moving star.
- GPU tests GF29 (the right-hand side, Z4c and CCZ4, with and without damping), GF30 (RK4 evolution) and GR31 (a
  refined run file, also stopped and resumed on the GPU): every value equal to the processor's.

## In code

```rust,no_run
use numerical_relativity::fields::proca::star::{PlacedStar, ProcaStar, ProcaStarData, SolveOptions};
use numerical_relativity::fields::proca::{noether_charge, ProcaField};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

let star = Arc::new(ProcaStar::with_frequency(0.9, SolveOptions::default()).unwrap());
println!("M = {}, Q = {}, |Phi_c| = {}, r99 = {}", star.mass, star.charge, star.phi_c, star.r99);
let data = ProcaStarData::new(vec![PlacedStar { star, position: [0.0; 3], velocity: [0.0; 3], phase: 0.0 }]).unwrap();
let mut g = Z4cGrid::new_with_matter(49, 0.6, Z4cBoundary::Sommerfeld, Arc::new(ProcaField::new(1.0, 1.0)));
data.fill_grid(&mut g, [0.0; 3]);
println!("Q on the grid = {}", noether_charge(&g));
```

On the GPU the field's kernels come with the grid (`numerical_relativity_gpu::GpuZ4c::for_grid`, or
`numerical_relativity_gpu::proca::proca_cuda` for your own use).

## Open items

Rotating Proca stars (Brito et al.'s m ≥ 1 families) need an axisymmetric elliptic solver; boxes that follow the
stars and binaries with an adjusted superposition are not done yet.

## Superradiance round a spinning black hole (experimental, not validated)

`numerical_relativity::fields::superradiance` evolves the Proca field as a test field on a fixed Kerr background in
Cartesian Kerr–Schild coordinates, on the boxes and the excision of the generalized harmonic module (a spheroid
inside the horizon, its surface points copying time derivatives along the ingoing null direction). The program
`gpu/examples/superradiance.rs` runs it on the GPU and writes the field's energy and angular momentum outside the
horizon against time; `SR_FILTER` makes cleaner start data by filtering an earlier run in time.

It is **experimental**: it does not meet its pass mark. For spin 0.99M, Mμ = 0.4 and the m = 1 mode, against Dolan
2018 (arXiv:1806.01604, Table I), at finest spacing 0.05M to 400M:

| | this software | Dolan 2018 | difference | pass mark |
|---|---|---|---|---|
| Mω_I (growth rate) | 2.196·10⁻⁴ | 2.36943·10⁻⁴ | −7.3 % | 5 % (missed) |
| Mω_R (frequency) | 0.35921 | 0.35920565 | +0.002 % | 0.5 % |

A finer grid, which should bring the growth rate closer, gave a field that grew by itself near the horizon
(the Gauss-constraint field, 0.010 to 0.023 per M from 68M on at 0.025M). The cause is the layout, not the
spacing and not the excision: that run's finest box reached only 1.7M from the hole, so its faces cut the
ergoregion. At 0.05M the same layout grows the same way (0.027 per M from 64M to 144M), while a finest box of
half-width 2.0M stays flat. Since 0.13 the programs refuse a layout whose finest box does not hold the ergoregion,
√(4M² + a²) from the hole, and four points beyond it (`fields::superradiance_layout::check`; the message names the
points per side that would; `SR_ANY_LAYOUT=1` runs such a layout anyway, for diagnostics). The data of the runs
and their commands are in `benchmarks/superradiance/`.
