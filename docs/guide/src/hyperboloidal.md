# Hyperboloidal slices (experimental)

> **Experimental.** A minimal piece: a test field in flat spacetime, in spherical symmetry,
> on the processor only. It is not coupled to Einstein's equations, has no run file and no observer, and may change
> without notice. The standard route to waves at null infinity is [Cauchy-characteristic extraction](null-infinity.md).

Hyperboloidal slices are spacelike but reach future null infinity 𝓘⁺, so a wave can be read off there directly,
with no extraction radius and no extrapolation. `numerical_relativity::spacetime::hyperboloidal` evolves the
spherically symmetric wave equation for ψ = rφ (l = 0) on such slices, with the compactification and scri-fixing of
Zenginoğlu 2008 (arXiv:0712.4333) for Minkowski spacetime:

r = 2ρ/(1 − ρ²),  t = τ + (1 + ρ²)/(1 − ρ²),  0 ≤ ρ ≤ 1.

ρ = 1 is 𝓘⁺, and there τ is retarded time t − r. With π = ∂_τψ and c = (1 − ρ²)²/(2(1 + ρ²)):

∂_τψ = π,  ∂_τπ = ½(1 + ρ²) ∂_ρ(c ∂_ρψ) − (1 − ρ²)/(1 + ρ²) π − 2ρ ∂_ρπ.

The equation is regular up to and including 𝓘⁺, where it reduces to ∂_τπ = −2∂_ρπ: everything leaves the grid there,
so no boundary condition is needed. Fourth-order differences and the fourth-order Runge–Kutta step.

```rust
use numerical_relativity::spacetime::hyperboloidal::HyperboloidalWave;
let f = |x: f64| (-(x - 2.0) * (x - 2.0) / 0.25).exp();
let df = |x: f64| -2.0 * (x - 2.0) / 0.25 * f(x);
let mut w = HyperboloidalWave::from_exact(200, 0.0, &f, &df);   // ψ = f(t − r) − f(t + r) at τ = 0
for _ in 0..2000 { w.step(1e-3); }       // to τ = 2, when the pulse crosses 𝓘⁺
println!("ψ at scri at τ = {}: {} (exact {})", w.tau, w.at_scri(), f(w.tau));
```

**Verification** (`spacetime::hyperboloidal::tests`): against the exact outgoing wave, no paper; it converges at
fourth order at 𝓘⁺ ([Waves and null infinity](https://numericalsolution.com/verification/waves.html)).

**Not done:** l > 0, black-hole backgrounds, three dimensions, the GPU, and coupling to the Einstein equations, which
need hyperboloidal slices with moving excision.
