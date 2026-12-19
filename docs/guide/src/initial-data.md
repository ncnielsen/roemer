# Initial data: the extended conformal thin sandwich

*Since release 0.8.*

`numerical_relativity::initial_data::xcts` solves the constraint equations in the extended conformal thin-sandwich (XCTS)
formulation (Pfeiffer & York 2003). You give the free data and the objects; the solver returns the conformal
factor, the lapse and the shift that go with them. Unlike the puncture solvers of
[Black holes](black-holes.md), it accepts general free data and matter.

## The equations

The physical metric is γ_ij = ψ⁴ γ̄_ij. The free data are:
- the conformal metric γ̄_ij and its time derivative ū_ij = ∂_t γ̄_ij;
- the mean curvature K and its time derivative ∂_t K;
- the matter's energy density ρ, stress trace S and momentum density S_i.

The unknowns are ψ, the lapse in the combination η = αψ, and the shift β^i. They solve:

```text
∇̄²ψ − R̄ψ/8 − K²ψ⁵/12 + ψ⁻⁷ Ā_ijĀ^ij/8 = −2πψ⁵ρ
∇̄²η − η [R̄/8 + 5ψ⁴K²/12 + 7ψ⁻⁸Ā_ijĀ^ij/8 + 2πψ⁴(ρ + 2S)] = −ψ⁵(∂_tK − β^k∂_kK)
(Δ̄_Lβ)^i − (L̄β − ū)^ij ∂_j ln ᾱ = D̄_jū^ij + (η/ψ) γ̄^ij (4/3 ∂_jK + 16π S_j)
```

Here ᾱ = ηψ⁻⁷ and Ā^ij = (L̄β − ū)^ij/(2ᾱ). The initial data are then γ_ij = ψ⁴γ̄_ij,
K_ij = ψ⁻²Ā_ij + ⅓γ_ij K, α = η/ψ and β^i.

## Discretisation and solver

- **Grid:** 4th-order finite differences, as in the rest of the software. The unknowns sit at the points
  `[2, n−2)³`; the two outer layers hold boundary values.
- **Curved conformal metric:** the operators are expanded as a principal part (with compact second-derivative
  stencils) plus first- and zeroth-order terms. Their coefficients (Christoffel symbols, Ricci tensor) come from
  4th-order differences of γ̄ on the grid extended by four ghost layers. A flat conformal metric skips all of this.
- **Newton–Raphson** on the coupled system: five unknowns per point (u, v, β). The Jacobian is applied exactly,
  without being stored, by evaluating the residual in dual numbers. Each linear step is solved by BiCGSTAB,
  preconditioned with one multigrid V-cycle of the Laplacian per component (the multigrid of the Poisson
  solver). It typically takes 4 to 7 Newton steps and 15 to 80 BiCGSTAB iterations in all.
- **Outer boundary** (asymptotic flatness: ψ → 1, αψ → 1, β → Ω × r):
  - On the coarsest grid, the boundary layers take the far-field solution of the current sources: the monopole
    and dipole of the Green's function for ψ and η, and Kelvin's monopole solution of the vector Laplacian for β.
    This coupling through the sources is part of the Newton Jacobian, so Newton keeps converging fast.
  - A refinement box takes the regular parts on its boundary layers (and as its first guess) from its parent's
    solution. The boxes are solved level by level, as the Bowen–York solver does. Solving all levels as one
    problem would also feed the fine levels back into the coarse ones, but it needs a composite operator across
    level interfaces, and the level-by-level solve already makes the data independent of the box sizes.

## Black holes: punctures

Black holes are punctures. The singular parts are analytic:
- **Conformal factor:** ψ = 1 + Σ mₐ/(2rₐ) + u.
- **Lapse:** αψ = 1 + Σ α_p mₐ/(2rₐ) + v.
- **Unknowns:** u and v are regular.

The lapse at every puncture is α_p (`lapse_at_puncture`, from 0 to 1). The default 0 lets α vanish there,
as a pre-collapsed lapse does.

The extrinsic curvature carries the analytic Bowen–York part of each hole:
Ā^ij = Σ Ā^ij_BY + (L̄β − ū)^ij/(2ᾱ). The Bowen–York part is trace-free and divergence-free in the flat
conformal metric. It carries the momenta and spins exactly and drops out of the shift equation.

Why not let the shift carry the momenta, as in pure thin-sandwich data? The weight 1/(2ᾱ) ∝ ψ⁷/η is singular
at a puncture. Hannam, Evans, Cook & Baumgarte (Phys. Rev. D 68, 064003, 2003) showed that the thin-sandwich
and puncture requirements then conflict: quasi-equilibrium slices with an everywhere positive lapse cannot be had,
and some relaxation is needed. This split is the relaxation chosen here. We chose
punctures rather than excision with apparent-horizon boundary conditions (Cook & Pfeiffer 2004) for two
reasons. On Cartesian 4th-order grids, excision needs boundary stencils on a sphere that cuts through the
grid. And the evolutions here use the moving-puncture method.

With the data the run files use (K = 0, ū = 0, no matter near the holes), two things follow. β = Ω × r solves
the shift equation exactly, and ψ is the Bowen–York puncture solution of `punctures`. What the XCTS solve adds
is the lapse of maximal slicing, ∂_tK = 0, which comes with the data.

## Matter

Matter enters through the trait `XctsMatter`. It returns ρ, S and S_i at a position, optionally as
ψ^p times the physical values (the conformally rescaled sources of some matter models). `TovMatter` is a
TOV star. Boson stars and other fields implement the same trait.

## In a run file

```toml
[initial_data]
kind = "xcts"
omega = [0.0, 0.0, 0.0]  # angular velocity of the frame: the shift → Ω × r far away (corotation)
lapse_at_puncture = 0.0  # α at the punctures, 0 to 1
tolerance = 1e-10        # Newton: largest update
[[initial_data.puncture]]          # a black hole
mass = 0.5
position = [3.0, 0.03, 0.03]       # not on a grid point of any level
momentum = [0.0, 0.1, 0.0]
spin = [0.0, 0.0, 0.0]

[gauge]
initial = "from-data"    # the default here: lapse and shift from the solve; "one" or "pre-collapsed": that lapse, zero shift
```

Instead of black holes, a star:

```toml
[initial_data.star]      # a TOV star at the centre, the matter source; one level, evolved like kind = "tov"
k = 100.0
gamma = 2.0
rho_c = 1.28e-3

[fluid.atmosphere]
rho_atm = 1e-10          # the atmosphere's density
```

The run files use a flat conformal metric, K = 0, ∂_tK = 0 and ū = 0. For other free data, use the library.
Black holes and a star together are not available yet. `roemer check` describes the data and the solver.

## From the library

```rust,no_run
# fn main() -> Result<(), String> {
use numerical_relativity::initial_data::punctures::{staggered, BowenYork};
use numerical_relativity::initial_data::xcts::{solve, XctsGrid, XctsOptions, XctsProblem};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

let (n, h) = (97, 1.0 / 6.0);
let bh = BowenYork { mass: 1.0, position: staggered([0.0; 3], h), momentum: [0.0; 3], spin: [0.0, 0.0, 0.2] };
let problem = XctsProblem { black_holes: vec![bh], ..Default::default() };
let sol = solve(&problem, &XctsGrid::new(n, h, [0.0; 3]), &XctsOptions::default())?;
let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
g.fill_from_adm(sol.adm(None)); // None: the XCTS lapse and shift
# Ok(())
# }
```

General free data are functions of position: `conformal_metric`, `conformal_metric_dot`, `mean_curvature`,
`mean_curvature_dot` and `matter`. `XctsGrid` takes optional boundary values, an initial guess, and points held
at given values (an excised region with known data, as in the tests below).

## Checks

These tests run with the suite (`cargo test -p numerical-relativity xcts`). Orders are between the two
resolutions; errors are maxima over the solved points.

| Test | Free data | Result |
|---|---|---|
| Schwarzschild, isotropic | flat, K = 0; r < M and the outer layers exact | ψ: 1.9e-4 → 4.6e-6, α: 1.7e-4 → 4.3e-6 (h = 0.25 → 0.125), order 5.4 |
| Schwarzschild, Kerr–Schild | γ̄ = δ + 2H l l, K of Kerr–Schild, ū = 0; r < 2M and the outer layers exact | ψ, α, β reproduced (ψ = 1, β ≠ 0): 1.4e-5, 2.9e-5, 3.7e-5 → 1.9e-6, 3.4e-6, 5.1e-6 (h = 0.25 → 0.156), orders 4.3, 4.6, 4.2 |
| TOV star (K = 100, Γ = 2, ρ_c = 1.28e-3) | flat, K = 0, the star's ρ and S | ψ: 5.3e-6 → 6.0e-7, α: 8.2e-6 → 9.3e-7 (h = 0.5 → 0.25), order 3.1. The density has a kink at the surface. With far-field boundary values instead of exact ones: 1.4e-6, 1.8e-6, order 2.7–2.9 |
| Spinning puncture (m = 1, S = 0.2) | flat, K = 0 | u equals the Bowen–York solve with the same boundary values to 1e-14. Angular-momentum flux 0.200000 at r = 3 and 6, Komar J_z 0.20000. H: 6.0e-5 → 3.6e-6, M: 1.7e-5 → 1.1e-6 in the shell 2 < r < 5 (h = 1/3 → 1/6), orders 4.0, 4.0. Lapse positive, 0 at the puncture |
| Binary, corotating (m = 0.5 at ±2.5, P = ±0.1, one spin 0.05, Ω = 0.05) | flat, K = 0 | Momentum flux around hole 1 0.100000 (its P); J_z total 0.550000 as input; |β − Ω × r| ≤ 3e-15. H: 1.5e-5 → 8.1e-7, M: 4.6e-6 → 2.5e-7 in 4.5 < r < 6.5, orders 4.2, 4.2 |

Two more tests go through run files:
- **Black holes on three refined levels:** χ and Ã_ij equal those of `kind = "punctures"` on every level to the
  difference of the coarsest level's far-field sums (≤ 4e-5 on a small 25³ grid). The lapse lies between 0.24
  and 0.94, and the shift is Ω × r to 1e-15.
- **A star from `kind = "xcts"`:** χ and α equal the TOV solution's to 2e-5 at h = 0.5, and the star stays in
  equilibrium over a short run.
