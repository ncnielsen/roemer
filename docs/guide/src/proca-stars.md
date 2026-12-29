# Proca stars: the complex massive vector field

A complex massive vector field (a Proca field) is built-in matter, and Proca stars, its
self-gravitating equilibrium solutions, are a kind of initial data: single stars, boosted stars and superposed
stars, on the processor and on the graphics card (computationally equivalent, identical to the last bit). The code is one module, `roemer_core::fields::proca`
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

The masses, charges and frequencies agree with Sanchis-Gual et al. 2017 and Brito et al. 2016 within 0.2 %, which is not always
the last digit printed there: for ω = 0.95 the charge is 0.8622 against 0.864. A second program, written from the papers' equations,
gives this code's values to 2·10⁻⁶ (tests `proca::tests`; the comparison: [Fundamental fields](https://numericalsolution.com/verification/fundamental-fields.html)).

**Every star is checked before it is returned.** The scalar potential must have one node and the vector potential none, and the virial relation of Brito et al. 2016, which the shooting does not use, must hold to
10⁻⁴; otherwise the solver stops with an error. Tested are central potentials from 0.0001 to 60. `frequency` can be 0.814 (about the smallest of the branch) to 0.983; others are refused.

## Run files

With `system = "proca"` at the top of the [run file](run-files.md):

```toml
[initial_data]
kind = "proca_star"
dr = 0.001                   # radial step of the equilibrium solve
[[initial_data.star]]
frequency = 0.9              # or central_potential = |Φ_c| (physical units, e.g. 0.02)
position = [0.0, 0.0, 0.0]
velocity = [0.0, 0.0, 0.0]   # a Lorentz-boosted star; speed below 0.9
phase = 0.0                  # A = e^{−i(ωt + phase)} (f dt + i g dr)
[[observe]]
kind = "noether"             # t, Q (the Noether charge over all boxes), max_abs_Phi (largest |Φ| on the finest level)
every = 1.0
[evolution.damping]
kappa1 = 0.02
gauss = 1.0                  # damping rate of the Gauss constraint (default 1)
```

Every box of the run carries the field, also boxes that move, merge or are regridded. A single star starts with its
own lapse and shift (boosted for a moving star); several stars are superposed plainly, γ = Σ γ_A − (n − 1) δ, with
the fields added, α = (det γ)^(−1/6) and β = 0 (an approximation: the constraints are violated where the stars
overlap). **Boxes do not follow Proca stars:** with `[grid.chains]` each star gets a box of its own, but the box stays where it was at the start, and a star that moves leaves it; `roemer check` and the log warn of it. So make the boxes
large enough for the star's whole path. The observer `track` gives no positions for these stars. `[device] kind = "gpu"` runs them on the graphics card with computationally equivalent results.

## Verification

Compared with Sanchis-Gual et al. 2017: the masses of equilibrium Proca stars agree within 0.1 %, the charges within
0.2 %. The criterion, half a unit of the last printed digit, is missed by one charge (ω = 0.95: 0.8622 against 0.864), so this
comparison counts as failed. In 3D the stars are tested by convergence; results:
[Fundamental fields](https://numericalsolution.com/verification/fundamental-fields.html). The longer test of a stable
star coupled to Z4c, `stable_star_converges`, is ignored by default (about 20 minutes on two threads).

## In code

```rust,no_run
use roemer_core::fields::proca::star::{PlacedStar, ProcaStar, ProcaStarData, SolveOptions};
use roemer_core::fields::proca::{noether_charge, ProcaField};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

let star = Arc::new(ProcaStar::with_frequency(0.9, SolveOptions::default()).unwrap());
println!("M = {}, Q = {}, |Phi_c| = {}, r99 = {}", star.mass, star.charge, star.phi_c, star.r99);
let data = ProcaStarData::new(vec![PlacedStar { star, position: [0.0; 3], velocity: [0.0; 3], phase: 0.0 }]).unwrap();
let mut g = Z4cGrid::new_with_matter(49, 0.6, Z4cBoundary::Sommerfeld, Arc::new(ProcaField::new(1.0, 1.0)));
data.fill_grid(&mut g, [0.0; 3]);
println!("Q on the grid = {}", noether_charge(&g));
```

On the GPU the field's kernels come with the grid (`roemer_gpu::GpuZ4c::for_grid`, or
`roemer_gpu::proca::proca_cuda` for your own use).

## Open items

Rotating Proca stars (Brito et al.'s m ≥ 1 families) need an axisymmetric elliptic solver; boxes that follow the
stars and binaries with an adjusted superposition are not done yet.

## Superradiance round a spinning black hole (compared at one configuration)

`roemer_core::fields::superradiance`, an [internal module](library.md#what-you-can-rely-on), evolves the Proca field as a test field on a fixed Kerr background in
Cartesian Kerr–Schild coordinates, on the boxes and the excision of the generalized harmonic module (a spheroid
inside the horizon, its surface points copying time derivatives along the ingoing null direction). The program
`gpu/examples/superradiance.rs` runs it on the GPU and writes the field's energy and angular momentum outside the
horizon against time; `SR_FILTER` makes cleaner start data by filtering an earlier run in time.

It is **compared with a paper at one configuration only**: spin 0.99M, Mμ = 0.4, the m = 1 mode, finest spacing 0.05M. Compared with Dolan 2018
(arXiv:1806.01604): passed, narrowly. The frequency agrees; the growth rate is 4.7 % low, where 5 % is allowed
([Fundamental fields](https://numericalsolution.com/verification/fundamental-fields.html)). The difference is not explained,
and no finer grid has confirmed it. For another spin, mass or spacing, compare with a known rate first.
The programs refuse a layout whose finest box does not hold the ergoregion, √(4M² + a²) from the hole, and four points
beyond it (`fields::superradiance_layout::check`; the message names the points per side that would; `SR_ANY_LAYOUT=1`
runs such a layout anyway, for diagnostics): with the box's faces inside the ergoregion, a field grows by itself near
the horizon. The data of the runs and their commands are in `benchmarks/superradiance/`.
