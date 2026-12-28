# Your own matter

If you want to put a kind of matter into spacetime that the software doesn't have yet, you can write it
yourself. Gravity sees matter only through its stress-energy in
the 3+1 split: ρ, S_i, S_ij and S. So a matter model provides that, plus its own evolution equations on the
curved slice.

A massless scalar field is built in: `numerical_relativity::spacetime::matter::ScalarField` (CPU) with
its CUDA through `numerical_relativity_gpu::GpuMatter::cuda_source` (GPU, computationally equivalent, identical to the last bit), and so is a complex scalar field with
a potential, the matter of boson stars (`numerical_relativity::fields::complex_scalar`, see [Boson stars](boson-stars.md)),
and a complex massive vector field, the matter of Proca stars (`numerical_relativity::fields::proca`, see
[Proca stars](proca-stars.md)).
The rest of this
chapter shows how to write your own model, first for the processor and then for the graphics card, using
that scalar field as the running example.

## On the CPU: the `Matter` trait

On the processor, a matter model is a Rust type that implements `Matter`. You name it, name its fields, and
write two functions: its stress-energy at a point, and the right-hand side of its evolution equations.

```rust
use numerical_relativity::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};

struct ScalarField; // fields: φ, Π, Ψ_x, Ψ_y, Ψ_z

impl Matter for ScalarField {
    fn name(&self) -> &str { "scalar-field" }
    fn field_names(&self) -> &[&'static str] { &["phi", "pi", "psi_x", "psi_y", "psi_z"] }
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy {
        // p.fields (this model's fields), p.gamma (γ_ij), p.alpha, p.beta, p.ktr (K), p.x
        todo!()
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        // d.dgamma (∂_k γ_ij), d.dalpha, d.dbeta, d.dfields[f][k] = ∂_k of field f
        todo!()
    }
}
```

Then hand it to the grid:

```rust
# use numerical_relativity::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};
# struct ScalarField;
# impl Matter for ScalarField {
#     fn name(&self) -> &str { "scalar-field" }
#     fn field_names(&self) -> &[&'static str] { &["phi", "pi", "psi_x", "psi_y", "psi_z"] }
#     fn stress_energy(&self, _p: &MatterPoint) -> StressEnergy { todo!() }
#     fn rhs(&self, _p: &MatterPoint, _d: &MatterDerivs, _out: &mut [f64]) { todo!() }
# }
# use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
# let (n, h) = (9, 1.0);
let grid = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, std::sync::Arc::new(ScalarField));
```

`p.x` is the point in the coordinates of the run, the same on every box: with `[grid] centre`, on refinement boxes, and after a box has moved. (A grid's own `point(ix, iy, iz)` counts from the middle of its box.)

The matter fields are stored after the 22 Z4c fields at every point. Only first
derivatives are provided, so you'll need to write second-order equations in first-order form.
`radiative(f)` sets a field's outer-boundary data (asymptotic value and speed; by default
it falls off to 0 at the speed of light).

You don't have to start from a blank page: a complete, tested example is in the repository:
[`solver/tests/user_matter_scalar_field.rs`](https://github.com/ncnielsen/roemer/blob/main/solver/tests/user_matter_scalar_field.rs).
Your two functions are called at every point. The equations of the built-in models are carried out together with
the spacetime's for many points at a time, so a built-in model takes less time than the same model written by you, with the same values.
At weak amplitude the scalar field reproduces the exact spherical wave
φ = [F(t − r) − F(t + r)]/r, converging at 4th order.

## On the GPU: `GpuMatter`

To run your matter on a graphics card as well, you write the same physics once more in CUDA C. The GPU
kernels are compiled at run time, and your matter's CUDA C is compiled in with them. Implement `GpuMatter`
by returning device functions with these exact signatures:

```c
__device__ void matter_stress_energy(const MatterPoint* p, Matter* out);
__device__ void matter_rhs(const MatterPoint* p, const MatterDerivs* d, double* out);
__device__ void matter_radiative(int f, double* asym, double* speed);
```

- `MatterPoint` has `f` (your fields), `gamma[6]`, `alpha`, `beta[3]`, `ktr` and `x[3]`.
- `MatterDerivs` has `dgamma[3][6]`, `dalpha[3]`, `dbeta[3][3]`, and `df[field][3]`.
- `Matter` (the output) has `rho`, `s_i[3]`, `s_ij[6]` and `s`.

The same struct is used without and with RAM expansion.

```rust,no_run
# use numerical_relativity::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};
# struct ScalarField;
# impl Matter for ScalarField {
#     fn name(&self) -> &str { "scalar-field" }
#     fn field_names(&self) -> &[&'static str] { &["phi", "pi", "psi_x", "psi_y", "psi_z"] }
#     fn stress_energy(&self, _p: &MatterPoint) -> StressEnergy { todo!() }
#     fn rhs(&self, _p: &MatterPoint, _d: &MatterDerivs, _out: &mut [f64]) { todo!() }
# }
# const SCALAR_FIELD_CU: &str = "";
use numerical_relativity_gpu::{GpuMatter, verify_matter};

impl GpuMatter for ScalarField {
    // the device functions above, e.g. include_str!("scalar_field.cu")
    fn cuda_source(&self) -> String { SCALAR_FIELD_CU.to_string() }
}

# fn check(grid: &numerical_relativity::spacetime::z4c_grid::Z4cGrid, params: &numerical_relativity::spacetime::z4c::Z4cParams, eps_ko: f64) -> Result<(), String> {
// in your tests: CPU and GPU right-hand sides on a test state
let (max_diff, scale) = verify_matter(&ScalarField, &grid, &params, eps_ko)?;
assert!(max_diff <= 1e-12 * scale);
# Ok(())
# }
```

Kernels are compiled without fused multiply-add. That means if your CUDA performs the same operations
in the same order as your Rust, CPU and GPU are computationally equivalent, as they are for the built-in
Maxwell and for the repository's scalar-field test (GPU test GP13). So write the physics in
both languages, and let `verify_matter` keep them in step.

The GPU part is optional: a model without `GpuMatter` runs on the CPU. A GPU evolver refuses it by its name when the
simulation is built, never mid-run, so you won't lose a run to it. On refinement trees the built-in models are recognised;
for your own, build the tree with its `GpuMatter`: `GpuRefinedTree::with_matter(&tree, &model)`. All boxes of a tree have one
matter model; a box with another is refused. For a model of your own the evolver compares its name and its fields with the
grid's, not its parameters: give both the same.
