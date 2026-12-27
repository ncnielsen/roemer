# The hot star's leakage: does it converge, and to what? Results (27 December 2026)

Plan and criteria: [`PLAN.md`](PLAN.md), committed before the program. The star: LS220, 1.5 M_sun, 10 MeV. Units G = c = M_sun = 1.

**Answer.** The leakage converges, with an order of 1.7 to 2 at the finest spacings, to the limit derived in the plan. But the neutrinos leave a layer about 0.15 thick,
where the density falls by a factor of about 3 every 0.05, and no grid of the old test comes near it: at h = 0.6 the ν_e luminosity is 13 % of the limit, at 0.3
32 %, at 0.15 59 %. Two of the seven criteria are missed: 2.5 % instead of 2 % at the finest spacing, and the octant agrees with the full box to 4 × 10⁻⁷ instead of 10⁻⁸.

## The two references

Luminosities in erg/s as the program defines them (energy per coordinate time, without the redshift to infinity); ν_x: four species.

| | L(ν_e) | L(ν̄_e) | L(ν_x) | Mean energies in MeV |
|---|---|---|---|---|
| R: depths along the radius | 1.4596e53 | 1.1141e53 | 2.7658e52 | 30.98, 38.18, 21.58 |
| R by the second program (`radius.py`) | 1.4591e53 | 1.1139e53 | 2.7654e52 | 30.97, 38.18, 21.58 |
| A: depths along the nearest axis | 1.2032e53 | 9.8963e52 | 2.2790e52 | 30.81, 37.35, 21.81 |
| R, redshifted to infinity (one more lapse) | 1.165e53 | 8.88e52 | 2.20e52 | |
| A, redshifted to infinity | 9.60e52 | 7.89e52 | 1.81e52 | |

Half the steps change R by at most 2 × 10⁻⁴ and A by at most 3 × 10⁻⁴.

**What the city-block paths cost at zero spacing: R is 21 % (ν_e), 13 % (ν̄_e) and 21 % (ν_x) above A.** This does not go away with a finer
grid. It is not special to our sweeps: Ruffert et al. also take the directions ±x, ±y, ±z only (the text after A21), and in a sphere the
best city-block path is the straight one along the nearest axis. (They take the direction of the least diffusion time, not of the least depth.)

## The grids

L/A − 1 for ν_e, ν̄_e, ν_x:

| h | the program | own solver of the same equations |
|---|---|---|
| 0.6 | −0.870, −0.796, −0.797 | −0.871, −0.798, −0.799 |
| 0.3 | −0.677, −0.561, −0.644 | −0.679, −0.562, −0.645 |
| 0.15 | −0.408, −0.360, −0.409 | −0.409, −0.360, −0.410 |
| 0.075 (one octant) | −0.201, −0.207, −0.126 | −0.201, −0.207, −0.126 |
| 0.0375 | | −0.082, −0.085, −0.029 |
| 0.01875 | | −0.026, −0.025, −0.007 |

Order between neighbouring spacings (own solver): 0.3 to 0.15: 0.7, 0.6, 0.7; to 0.075: 1.0, 0.8, 1.7; to 0.0375: 1.3, 1.3, 2.1; to 0.01875: 1.7, 1.8, 2.0.
Of these spacings, 25 % of A is reached first at 0.075, 10 % at 0.0375, 5 % at 0.01875.

**Cells along the radius** (`radial_cells`: one state per cell, the depth summed as in the sweep) against R; the average over 16 positions of the
surface in its cell, in brackets the largest error of one position:

| h | ν_e | ν̄_e | ν_x |
|---|---|---|---|
| 0.6 | −0.87 (1.00) | −0.76 (0.99) | −0.82 (0.92) |
| 0.15 | −0.47 (0.70) | −0.40 (0.54) | −0.46 (0.56) |
| 0.0375 | −0.113 (0.141) | −0.110 (0.172) | −0.032 (0.082) |
| 0.01875 | −0.037 (0.048) | −0.034 (0.056) | −0.009 (0.013) |
| 0.009375 | −0.010 (0.014) | −0.008 (0.016) | −0.002 (0.004) |
| 0.0046875 | −0.003 (0.004) | −0.002 (0.005) | −0.001 (0.001) |

Second order from 0.0375 on. The same dependence on the spacing without any path off the radius.

**Share of the luminosity by radius** (reference A; the hot matter ends at 6.851, the star at 6.957):

| r | below 6.5 | 6.5–6.6 | 6.6–6.7 | 6.7–6.8 | 6.8–6.851 |
|---|---|---|---|---|---|
| ν_e | 0.003 | 0.046 | 0.610 | 0.312 | 0.029 |
| ν̄_e | 0.008 | 0.121 | 0.548 | 0.278 | 0.045 |
| ν_x | 0.131 | 0.736 | 0.059 | 0.049 | 0.026 |

## The two spheres in flat space

Radius 1, κ₀ = 50, by the program's `sweep`. The error is the largest one of a cell against the closed formula along the nearest axis, over the
depth at the centre; the ratios are the depth over that along the radius for r < 0.9.

| Sphere | h | Error | Order | Smallest, mean and largest ratio | Largest ratio of the limit at these cells |
|---|---|---|---|---|---|
| uniform | 0.1 | 4.5e-2 | | 0.88, 1.137, 1.70 | 1.51 |
| | 0.05 | 2.4e-2 | 0.90 | 0.87, 1.114, 1.67 | 1.53 |
| | 0.025 | 1.2e-2 | 0.97 | 0.92, 1.113, 1.67 | 1.57 |
| smooth | 0.1 | 2.4e-3 | | 1.015, 1.135, 1.85 | 1.57 |
| | 0.05 | 6.0e-4 | 1.98 | 1.004, 1.121, 1.64 | 1.59 |
| | 0.025 | 1.5e-4 | 2.00 | 1.001, 1.118, 1.65 | 1.64 |

So the sweeps do converge to the depth along the nearest axis, and the city-block paths alone make the depth 11 to 12 % larger on average, 60 to 65 % near the diagonals.

## Criteria

| # | Criterion | Result |
|---|---|---|
| 1 | References: half the steps change L and N by less than 10⁻³ | met: 3 × 10⁻⁴ |
| 2 | Second program within 2 % of R | met: 0.04 % in L, 0.06 % in the mean energies |
| 3 | Smooth sphere: order at least 1.8, error below 1 % of the depth at the centre; uniform sphere: at most κh | met: order 2.00, 0.015 %; 0.49 κh |
| 4 | Both spheres: between the depth along the radius and √3 times it, up to that error | met |
| 5 | Octant against full box, 10⁻⁸ | **missed:** 4.4 × 10⁻⁷ (without weight here: the grids differ from the limit by 40 % at this spacing) |
| 6 | Own solver against the program at 0.15 and 0.075: 1 % | met: 0.2 % and 0.1 % |
| 7 | At the finest spacing L within 2 % of A, mean energies within 1 %, the error falling | **missed in one part:** L of ν_e −2.55 % and of ν̄_e −2.51 % at 0.01875 (ν_x −0.7 %). Mean energies 0.6 % and falling errors: met |

The plan named h = 0.0094 "if time allows". It was not run: the cells along the radius show the same approach at 0.0094 and 0.0047 at no cost.

**Faults of my own on the way.** The own solver first had no transparent plane outside, so its depths grew without end; that run was stopped after two hours
and the plane added. The bounds of criterion 4 were first programmed relative to the depth, not up to the error of criterion 3 as the plan says.

## The diffusion time

What the paper has (A21): t_diff = 3 (Δs/c) τ, Δs = s₂ − s₁ the length of the path along which τ is integrated. The factor "is of order unity but its exact value
cannot be fixed from theoretical arguments. It must therefore be adjusted in course of a calibration" with more precise transport. The least of these times over the six
directions counts.

What ours has: t_diff = 6 τ²/(c κ), τ the city-block depth and κ the cell's own opacity. So it differs in two things:

- **The length.** τ/κ stands for Δs. With uniform κ the two are equal; where κ falls outwards τ/κ is shorter. On this star (energy, ν_e, proper lengths, to the
  star's surface; `radius.py`):

  | r | depth | τ/κ | Δs |
  |---|---|---|---|
  | 6.75 | 0.087 | 0.050 | 0.235 |
  | 6.70 | 0.27 | 0.058 | 0.297 |
  | 6.65 | 0.77 | 0.060 | 0.359 |
  | 6.60 | 5.3 | 0.020 | 0.421 |
  | 6.00 | 384 | 0.88 | 1.17 |

- **The factor,** 6 for 3. At r = 6.7 our time is 0.35 τ/c and A21's, with its 3, 0.89 τ/c: ours is 2.6 times shorter in spite of the larger factor.

Where they come from, by the papers: the length τ/κ with the factor 3 is Rosswog & Liebendörfer's (2003, astro-ph/0302301), whose text says that the 3 of Ruffert et al. was found
by calibration with a transport scheme. O'Connor & Ott (2010, arXiv:0912.2393) use that scheme and "increase their diffusion time scale by a
factor of 2 to obtain more reasonable neutrino luminosity predictions": 3 × 2 = 6. Siegel & Metzger (2018, arXiv:1711.00868) and Werneck et al. (2023, arXiv:2208.14487)
write D_diff τ²/κ with D_diff = 6 and cite them. So the 6 was chosen for core-collapse stars, not derived and not calibrated on a star like this one.

**Beside a full transport calculation** of the same star, made separately (its details are not in this study), all at infinity, in 10⁵² erg/s:

| | ν_e | ν̄_e | ν_x (four species) |
|---|---|---|---|
| Transport | 4.75 | 5.63 | 2.96 |
| Leakage, depth along the nearest axis (A), the limit of the program's grids | 9.60 | 7.89 | 1.81 |
| over the transport | 2.02 | 1.40 | 0.61 |
| Leakage, depth along the radius (R) | 11.65 | 8.88 | 2.20 |
| over the transport | 2.45 | 1.58 | 0.74 |

On the coarse grids of the old test the leakage lies below the transport for every species; as the grid is refined, ν_e and ν̄_e pass it. Whether the method changes is for the Author to decide.

## The tests now

- `leakage_converges_on_cells_that_resolve_the_surface` (needs the table): cells of 0.01875 and 0.009375 along the radius against the integral computed in the test: within 10 %, and the error
  falls by more than 2.5 times.
- `sweeps_converge_to_the_depth_along_the_nearest_axis` (needs nothing, runs always): the program's sweeps in the two spheres.
- `leakage_with_a_real_table` (needs the table) keeps what its coarse boxes can show: an opaque centre, the mean energies, and the same light on both grids from the
  cells outside the fine box. By the numbers of `../neutrino-leakage-versions/` 0.15.0 and earlier would fail the last one: their coarse level lost the star's surface.

## Again

`NR_EOS_TABLE=… cargo test --release -p numerical-relativity --lib the_hot_star_s_convergence -- --ignored --nocapture` (about 15 minutes with 2 threads);
`NR_EOS_TABLE=… python3 radius.py`.
