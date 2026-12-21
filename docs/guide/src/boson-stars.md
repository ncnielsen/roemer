# Boson stars: the complex scalar field

A complex scalar field is built-in matter, and boson stars, its self-gravitating
equilibrium solutions, are a kind of initial data: single stars, boosted stars and binaries, on the processor
and on the graphics card (bit for bit). The run-file kind `boson_star` and the observer `noether` are entries of the
run-file registry, built in ([Extending the software](extensions.md#built-in-pieces-with-build-functions-boson-and-proca-stars)).

> **Known limitation.** Collisions of boson stars are not validated, and the coarse run file fails. On 20 December 2026
> `benchmarks/runs/boson_stars/head_on_soli_adjusted.toml` (finest spacing 0.35, about 11 times coarser than the
> published run it follows) lost its boson number by t = 63 and stopped with a non-finite state at t = 100.8 of 400.
> One such star alone, moving at v = 0.1 on the same spacing, does the same, so the collision is not the cause. The
> grid is: at a spacing of 0.233 the lone star loses 0.12 % of its boson number by t = 42, against about 3 % at 0.35.
> No comparison at the published run's own resolution has been made. These runs used a development build of 0.11.
> What has been tested of boson stars is their equilibrium and the field equations.

**Tracking (0.13).** With `[grid.chains]` each star is tracked, and its boxes follow it as boxes follow punctures,
merging when the stars meet. The star's position is the centroid of |φ|² on the common region, the level below the
chains, where every point counts for the nearest star. The `track` observer writes the positions (`x1 y1 z1` …).
Before 0.13 the boxes stayed where they were built.

## Conventions

The action is that of Liebling & Palenzuela's review (*Dynamical boson stars*, Living Rev. Relativ., 2023
version, eqs. 7–8) and of Helfer et al. 2021 (eq. 1):

S = ∫ √−g [ R/(16π) − ½ (g^ab ∇_a φ̄ ∇_b φ + V(|φ|²)) ] d⁴x,

so that T_ab = ∇_(a φ̄ ∇_b) φ − ½ g_ab (g^cd ∇_c φ̄ ∇_d φ + V) and ∇^a∇_a φ = V′ φ with V′ = dV/d|φ|².
Units: G = c = ħ = 1 and the boson mass μ = 1, so lengths are in 1/μ and masses in M_Pl²/μ. Written as
φ = φ_R + iφ_I, the field is two real fields, each normalised as the built-in real field
(`matter::ScalarField`), coupled through the potential:

| `potential` | V(\|φ\|²) | source |
|---|---|---|
| `"mini"` | \|φ\|² | L&P eq. 12 |
| `"self-interacting"` (`lambda`) | \|φ\|² + ½ λ \|φ\|⁴ | L&P eq. 50, Colpi, Shapiro & Wasserman 1986 (their Λ = λ/4π) |
| `"solitonic"` (`sigma0`) | \|φ\|² (1 − 2\|φ\|²/σ₀²)² | Helfer et al. eq. 2 (L&P eq. 52 with φ₀² = σ₀²/2) |

The evolved fields (`complex_scalar::FIELD_NAMES`) are φ_R, φ_I, their momenta Π = (∂_t φ − β^i ∂_i φ)/α (Helfer
et al.'s Π is −Π/2) and Ψ_i = ∂_i φ for each part, ten fields per point after the 22 of Z4c:

∂_t φ = α Π + β^i Ψ_i, ∂_t Ψ_i = ∂_i(α Π + β^j Ψ_j),
∂_t Π = β^i ∂_i Π + γ^(−1/2) ∂_i(α √γ γ^ij Ψ_j) + α K Π − α V′ φ.

Kreiss–Oliger dissipation and the radiative outer boundary act on them as on every field. The **boson number**
(Noether charge, L&P eqs. 13–15) is N = ∫ √γ (φ_R Π_I − φ_I Π_R) d³x, positive for a star φ = A(r) e^{iωt} with
ω > 0 (the sign convention of both sources).

## Equilibrium stars

`boson_star::BosonStar::solve(potential, A_ctr, options)` solves the spherically symmetric Einstein–Klein–Gordon
system in polar-areal coordinates (Helfer et al. eqs. 21–29, L&P eqs. 34–36) by shooting on ω for the ground state
(no node), continues the field by its exponential tail beyond the radius where the shooting solutions separate,
and gives the ADM mass M, the boson number N, the frequency ω (lapse → 1 at infinity), the areal radius r₉₉ holding
99 % of the mass, the compactness max m(r)/r, and the profile in isotropic coordinates (Helfer et al. eqs. 31–34).
Compared with the published numbers (tests `boson_star::tests`):

| model | quantity | here | published |
|---|---|---|---|
| mini, A_ctr = 0.0124 (Helfer et al. Table 1) | M, ω, r₉₉, max m/r | 0.39502, 0.97073, 22.310, 0.0249 | 0.395, 0.971, 22.31, 0.0249 |
| solitonic σ₀ = 0.2, A_ctr = 0.17 (Helfer et al. Table 1; S-170 of Evstafyeva et al. 2023) | M, ω, r₉₉, max m/r | 0.71306, 0.43916, 3.972, 0.2217 | 0.7134, 0.4392, 3.97, 0.222 |
| solitonic, A_ctr = 0.16 / 0.147 / 0.1 (Evstafyeva et al. Table 1) | M | 0.53657 / 0.36083 / 0.26992 | 0.5368 / 0.3606 / 0.2701 |
| mini, the most massive star (L&P sec. 2.4) | M_max | 0.6330 | 0.633 |
| ... at | √(4π) A_ctr (L&P's σ, eq. 45), A_ctr | 0.2711, 0.0765 | ≈ 0.27 (Seidel & Suen 1990) |
| ... its | ω, N, r₉₉ | 0.8530, 0.6530, 7.86 | 0.853, 0.653, 7.86 (arXiv:2404.07257, Table 2) |

The published values are themselves numerical; the tests hold mass and frequency to 0.1 %, r₉₉ to 0.01 and the
compactness to 0.001, and the solve is converged in its radial step to 10⁻¹⁰. One remark on the sources: in the
polar-areal system the radial-pressure term of Φ′ carries the factor X² = (1 − 2m/r)⁻¹ (as in L&P eq. 35 and
the Tolman–Oppenheimer–Volkoff form Φ′ = (m + 4πr³p)/(r(r − 2m))). Read without it, Helfer et al.'s eq. 25
gives other stars (the solitonic model above with M = 1.05 instead of 0.713); with it, their Table 1 comes out.

The stable branch lies at amplitudes below the maximum mass, the unstable branch above it.

## Run files

```toml
[initial_data]
kind = "boson_star"
potential = "mini"           # "mini", "self-interacting" (with lambda) or "solitonic" (with sigma0)
# lambda = 40.0
# sigma0 = 0.2
superposition = "adjusted"   # two stars: "adjusted" (Helfer et al. 2021 eq. 45, the default) or "plain" (eq. 43)
dr = 0.001                   # radial step of the equilibrium solve
[[initial_data.star]]
central_amplitude = 0.0124   # A(0) of φ = A(r) e^{i(ωt + phase)}
position = [-20.0, 0.0, 0.0]
velocity = [0.1, 0.0, 0.0]   # a Lorentz-boosted star (Helfer et al. sec. 2.4)
phase = 0.0
[[initial_data.star]]
central_amplitude = 0.0124
position = [20.0, 0.0, 0.0]
velocity = [-0.1, 0.0, 0.0]
[[observe]]
kind = "noether"             # t, N (the boson number over all boxes), max_abs_phi (largest |φ| on the finest level)
every = 1.0
```

Every box of the run carries the field; boxes that move, merge or are regridded keep it. A single star starts with
its own lapse and shift (the boosted ones for a moving star); several stars start with α = (det γ)^(−1/6) and β = 0,
as in Helfer et al. `[device] kind = "gpu"` runs them on the graphics card with the same results to the last bit.

## Binaries: the adjusted superposition

Adding two stars' metrics as γ = γ_A + γ_B − δ ("plain", Helfer et al. eq. 43) changes each star's volume element
at its centre by the companion's γ_B(x_A) − δ: a small excess of mass that can make the stars pulsate or collapse
early. Helfer et al.'s remedy (their eq. 45) subtracts γ_B(x_A) instead of δ, which restores both centres for
equal stars in the centre-of-mass frame; here the subtracted constant is ½[γ_B(x_A) + γ_A(x_B)], the same for
those binaries. The metric then does not tend to δ far away; as in Helfer et al., the radiative boundary still
assumes δ there, a difference well below the discretisation error. For unequal stars use `"plain"` (the
generalisation of Evstafyeva et al. 2023 is an open item).

## In code

```rust,no_run
use numerical_relativity::initial_data::boson_star::{BosonStar, BosonStarData, PlacedStar, SolveOptions, Superposition};
use numerical_relativity::fields::complex_scalar::{ComplexScalarField, Potential, noether_charge};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

let star = Arc::new(BosonStar::solve(Potential::Mini, 0.05, SolveOptions::default()).unwrap());
println!("M = {}, N = {}, omega = {}, r99 = {}", star.mass, star.number, star.omega, star.r99);
let data = BosonStarData::new(vec![PlacedStar { star, position: [0.0; 3], velocity: [0.0; 3], phase: 0.0 }], Superposition::Plain).unwrap();
let mut g = Z4cGrid::new_with_matter(49, 0.5, Z4cBoundary::Sommerfeld, Arc::new(ComplexScalarField::new(Potential::Mini)));
data.fill_grid(&mut g, [0.0; 3]);
println!("N on the grid = {}", noether_charge(&g));
```

On the GPU the field's kernels come with the grid (`numerical_relativity_gpu::GpuZ4c::for_grid`, or
`complex_scalar::complex_scalar_cuda` for your own use); tests GF26, GF27 and GR28 compare every value with the
processor's.
