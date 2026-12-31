# Your own matter

If you want to put a kind of matter into spacetime that the software doesn't have yet, you can write it
yourself. Gravity sees matter only through its stress-energy in
the 3+1 split: ρ, S_i, S_ij and S. So a matter model provides that, plus its own evolution equations on the
curved slice.

Built in are Maxwell's field, a massless scalar field (`roemer_core::spacetime::matter::ScalarField`), a complex scalar field with
a potential, the matter of boson stars (`roemer_core::fields::complex_scalar`, see [Boson stars](boson-stars.md)),
and a complex massive vector field, the matter of Proca stars (`roemer_core::fields::proca`, see
[Proca stars](proca-stars.md)).
The rest of this chapter shows how to write your own model, with a scalar field with mass as the example. To use it in run files, see
[extensions](extensions.md).

## Functions of a point: `PointMatter`

You name the model and its fields, and write two functions: its stress-energy at a point, and the time derivatives of its fields there. You write them
once. The processor and graphics cards (NVIDIA and AMD) then run the same operations, and give the same results to the last bit.

```rust
use roemer_core::spacetime::matter::{Near, PointMatter, Real, StressEnergy};

/// ∇²φ = m²φ, with Π = (∂_t φ − β^a ∂_a φ)/α.
struct Scalar { m: f64 }

impl PointMatter for Scalar {
    fn name(&self) -> &str { "massive-scalar" }
    fn field_names(&self) -> &[&'static str] { &["phi", "pi"] }

    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let (phi, pi, dphi) = (at.f(0), at.f(1), at.d(0));
        let half = T::c(0.5);
        let potential = T::c(self.m * self.m) * phi * phi;
        let (kinetic, gradient) = (pi * pi, at.dot(&dphi, &dphi));
        let l = half * (kinetic - gradient - potential);
        let rho = half * (kinetic + gradient + potential);
        at.stress_energy(rho, dphi.map(|d| -pi * d), |a, b| dphi[a] * dphi[b] + at.gamma(a, b) * l)
    }

    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (phi, pi, dphi, dpi) = (at.f(0), at.f(1), at.d(0), at.d(1));
        out[0] = at.along_shift(&dphi) + at.alpha * pi;
        out[1] = at.along_shift(&dpi)
            + at.alpha * (at.k * pi + at.laplacian(0) - T::c(self.m * self.m) * phi)
            + at.dot(&at.dalpha, &dphi);
    }
}

// a grid with this matter
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
let grid = Z4cGrid::new_with_matter(17, 0.5, Z4cBoundary::Sommerfeld, std::sync::Arc::new(Scalar { m: 0.5 }));
```

Everything the model knows of the point comes in `at`:

| | |
|---|---|
| `at.f(i)`, `at.d(i)`, `at.dd(i, a, b)` | field i, its first derivatives ∂_a, its second derivatives ∂_a∂_b |
| `at.alpha`, `at.beta`, `at.k`, `at.gamma(a, b)` | lapse α, shift β^a, K, metric γ_ab |
| `at.dalpha`, `at.dbeta`, `at.dgamma(c, a, b)` | their first derivatives: ∂_a α, ∂_a β^b as `[a][b]`, ∂_c γ_ab |
| `at.up(a, b)`, `at.sqrt_det()`, `at.christoffel(c, a, b)` | γ^ab, √γ, Γ^c_ab |
| `at.dot(&v, &w)`, `at.along_shift(&v)`, `at.laplacian(i)` | γ^ab v_a w_b, β^a v_a, γ^ab D_aD_b of field i |
| `at.stress_energy(rho, s_a, s_ab)` | the sources of gravity, with the trace S worked out from S_ab |

What you do not use costs nothing.

**How it works.** When a grid gets the model, both functions are run once with a number type `T` that writes down the operations. That list is what runs: on
the processor for many points at a time, together with the spacetime's equations, and on a card as part of its kernels. So

- a constant and a parameter of the model enter through `T::c`;
- what depends on a field's value is decided with `T::choose(mask, a, b)`, with a mask from `gt`, `ge` or `ne`. An `if` on a field does not compile;
- loops over indices, functions of your own and an `if` on a parameter are as usual;
- the operations are + − × ÷, `sqrt`, `exp`, `ln`, `abs`, `max` and `choose`;
- the functions must do the same whenever they are called: no clock, no random numbers, no files.

The matter fields are stored after the 22 fields of the spacetime at every point, at most 32 of them. `radiative(f)` sets a field's data at the outer boundary: the
value it tends to and the speed of its waves; by default 0 and the speed of light.

All boxes of a refinement tree have one model with the same parameters. A box with another is refused when the tree is made.

On a card there is nothing more to do: `GpuZ4c::for_grid`, `GpuRefinedTree::new` and the evolvers of `roemer_gpu` take the grid or the tree as it is.
For a model with more than 10 fields (measured with 22, on 65³ and 129³ points) the first step takes about 13 s on an RTX 4090 and 29 s on an RX 9070 XT, as the kernels are compiled then, and every later step takes 9 to 14 % longer on the RTX 4090, and 12 to 13 % less time on the RX 9070 XT, than with functions written by hand for the card.

A run on several cards or on [two computers](gpu.md#several-cards-and-two-computers) takes the model too. The second computer does not need your program: `roemer assist` of the same version is enough. The first
one sends it the model's name and the list of its operations with every parameter. Both make the text of the kernels from that list and compare it before the first step; if the two texts differ, or if the second cannot
read the list, both stop with a message that names the model. From a program of your own the call is `BlockedTree::on_two_computers`. Two computers with such a model, and with boson and Proca stars, are tested in emulation only.

## Functions of your own: the `Matter` trait

What a list of operations at a point cannot say (a table, a loop that ends by the data, the place) can be written as a `Matter` itself, with functions of `f64` that may do
anything. They are called at every point, which takes longer, and they run on the processor only: a card refuses the model by its name before the run begins. Every
`PointMatter` is a `Matter` too.

```rust
use roemer_core::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};

struct Decaying;

impl Matter for Decaying {
    fn name(&self) -> &str { "decaying" }
    fn field_names(&self) -> &[&'static str] { &["f"] }
    fn stress_energy(&self, p: &MatterPoint, d: &MatterDerivs) -> StressEnergy {
        // p.fields (this model's fields), p.gamma (γ_ij), p.alpha, p.beta, p.ktr (K), p.x; d as in `rhs`
        StressEnergy { rho: 0.0, s_i: [0.0; 3], s_ij: [0.0; 6], s: 0.0 }
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        // d.dgamma (∂_k γ_ij), d.dalpha, d.dbeta, d.dfields[f][k] = ∂_k of field f
        out[0] = -p.fields[0];
    }
}
```

`p.x` is the point in the coordinates of the run, the same on every box: with `[grid] centre`, on refinement boxes, and after a box has moved. (A grid's own `point(ix, iy, iz)` counts from the middle of its box.)

Only first derivatives are given here, so second-order equations have to be written in first-order form. A complete, tested example is in the repository:
[`solver/tests/user_matter_scalar_field.rs`](https://github.com/ncnielsen/roemer/blob/main/solver/tests/user_matter_scalar_field.rs).
At weak amplitude its scalar field reproduces the exact spherical wave φ = [F(t − r) − F(t + r)]/r, converging at 4th order.
