//! Scalar–Gauss–Bonnet gravity on the GPU: the grids and the refinement tree of
//! [`crate::gh`] with the right-hand side of `roemer_core::spacetime::sgb` (kernel in `sgb.cu`), computationally
//! equivalent to the processor's (identical to the last bit).

use crate::gh::{GpuGhGrid, GpuGhTree, Orders, Source};
use roemer_core::spacetime::gh::tree::GhTree;
use roemer_core::spacetime::gh::GhGrid;
use roemer_core::spacetime::sgb::grid::{ScalarScheme, SgbKernel, NF};

/// The kernel source: gh.cu for 27 fields, then the right-hand side.
pub(crate) const SGB_SRC: &str = concat!("#define GH_NF 27\n#define GH_FLAT_ONE 26\n", include_str!("gh.cu"), include_str!("sgb.cu"));

fn source(k: &SgbKernel, eps_ko: f64, shift_term: bool) -> Source<'static> {
    let (p, v) = (&k.params, k.velocity);
    Source { src: SGB_SRC, rhs: "sgb_rhs", prm: vec![k.lambda, p.a_tilde, p.a_hat, p.kappa, p.rho, v[0], v[1], v[2], eps_ko, f64::from(u8::from(shift_term)), f64::from(u8::from(k.scalar == ScalarScheme::Upwind))], nf: NF, orders: Orders::default() }
}

/// Whether the grid has the points that the kernel's differences read, as the processor asks.
fn admits(g: &GhGrid, k: &SgbKernel) -> Result<(), String> {
    if k.scalar == ScalarScheme::Upwind { g.admits_along_shift() } else { Ok(()) }
}

/// One grid stepped on the GPU (`GhGrid::step_kernel_with` with the [`SgbKernel`]).
pub fn grid(g: &GhGrid, kernel: &SgbKernel, eps_ko: f64) -> Result<GpuGhGrid, String> {
    admits(g, kernel)?;
    GpuGhGrid::with_source(g, &source(kernel, eps_ko, g.shift_term()))
}

/// A refinement tree stepped on the GPU (`GhTree::step_kernel_with` with the [`SgbKernel`]).
pub fn tree(t: &GhTree, kernel: &SgbKernel, eps_ko: f64) -> Result<GpuGhTree, String> {
    t.levels.iter().flatten().try_for_each(|b| admits(&b.grid, kernel))?;
    GpuGhTree::with_source(t, &source(kernel, eps_ko, t.levels[0][0].grid.shift_term()))
}

/// The GPU for scalar–Gauss–Bonnet run files (`[device] kind = "gpu"`): pass to `roemer_core::spacetime::sgb::run::run`.
#[derive(Clone, Copy, Debug, Default)]
pub struct SgbGpu;

impl roemer_core::spacetime::sgb::run::SgbDevice for SgbGpu {
    fn stepper(&self, t: &GhTree, kernel: &SgbKernel, eps_ko: f64) -> Result<Box<dyn roemer_core::spacetime::gh::run::GhStepper>, String> {
        Ok(Box::new(tree(t, kernel, eps_ko)?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gpu_available;
    use roemer_core::spacetime::gh::data::KerrSchild;
    use roemer_core::spacetime::gh::{Excision, GhBoundary};
    use roemer_core::spacetime::sgb::equations::MghParams;
    use roemer_core::spacetime::sgb::grid as sg;

    fn same(label: &str, a: &[f64], b: &[f64]) {
        assert!(a.iter().all(|v| v.is_finite()), "{label}: the processor's values are not finite");
        let bad = a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
        if bad > 0 {
            for f in 0..NF {
                let w = a.chunks(NF).zip(b.chunks(NF)).map(|(x, y)| (x[f] - y[f]).abs()).fold(0.0, f64::max);
                let n = a.chunks(NF).zip(b.chunks(NF)).filter(|(x, y)| x[f].to_bits() != y[f].to_bits()).count();
                let m = a.chunks(NF).map(|x| x[f].abs()).fold(0.0, f64::max);
                println!("{label}: field {f}: {n} differ, at most by {w:.2e} of {m:.2e}");
            }
        }
        assert_eq!(bad, 0, "{label}: {bad} of {} values differ", a.len());
    }

    /// A spinning hole with a scalar that is neither static nor spherical, so that every term of the equations is used.
    fn row(x: [f64; 3], out: &mut [f64]) {
        let ks = KerrSchild { mass: 1.0, spin: 0.5, position: [0.0; 3], velocity: [0.1, 0.05, 0.0] };
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let y = if r > 1.2 { x } else if r > 0.0 { x.map(|v| v * 1.2 / r) } else { [1.2, 0.0, 0.0] };
        let g = (-0.1 * r * r).exp();
        out.copy_from_slice(&sg::fields(&ks, 0.0, y, [0.05 * (1.0 + 0.3 * x[0] * x[1]) * g, 0.01 * x[2] * g], 0.2));
        out[sg::W] = sg::switch_off(r, 1.6, 2.2);
    }

    fn kernel() -> SgbKernel {
        SgbKernel { lambda: 0.07, params: MghParams { kappa: -1.0, rho: 0.1, ..Default::default() }, velocity: [0.1, 0.05, 0.0], scalar: sg::ScalarScheme::Centred }
    }

    /// SG1: one radiative grid with excision (one-sided stencils; copied time derivatives of reach 2 and 3).
    #[test]
    fn sg1_excised_hole_bit_for_bit() {
        if !gpu_available() {
            println!("SG1 skipped: no GPU device");
            return;
        }
        let k = kernel();
        for reach in [0, 2, 3] {
            let mut cpu = GhGrid::new(25, 0.3, GhBoundary::Radiative, [0.0; 3]).with_fields(sg::flat());
            cpu.fill_with(row);
            if reach == 0 {
                cpu.set_copy_rhs(false).unwrap();
            } else {
                cpu.set_copy_reach(reach).unwrap();
            }
            cpu.set_excision(Some(Excision::sphere([0.0; 3], 1.4))).unwrap();
            cpu.set_shift_term(reach != 2);
            let mut gpu = grid(&cpu, &k, 0.1).unwrap();
            same("SG1 rhs", &cpu.rhs_kernel(&k, 0.1), &gpu.rhs().unwrap());
            for _ in 0..3 {
                cpu.step_kernel_with(0.03, &k, 0.1, |_, _| {});
                gpu.step(0.03).unwrap();
            }
            let mut back = cpu.clone();
            gpu.download(&mut back).unwrap();
            same(&format!("SG1 state, reach {reach}"), cpu.raw(), back.raw());
        }
    }

    /// SG2: the refinement tree of the hair runs (three levels, copy reach 3), 3 coarse steps.
    #[test]
    fn sg2_tree_bit_for_bit() {
        if !gpu_available() {
            println!("SG2 skipped: no GPU device");
            return;
        }
        let k = kernel();
        let make = || {
            let mut t = GhTree::nested_with(33, 0.8, 3, [0.0; 3], GhBoundary::Radiative, &sg::flat()).unwrap();
            t.fill_with(row);
            t.set_copy_reach(3).unwrap();
            t.set_shift_term(true);
            t.set_excision(Some(Excision::sphere([0.0; 3], 1.5))).unwrap();
            t
        };
        let (mut cpu, mut back) = (make(), make());
        let mut gpu = tree(&cpu, &k, 0.1).unwrap();
        for _ in 0..3 {
            cpu.step_kernel_with(0.2, &k, 0.1, &|_, _| {});
            gpu.step(0.2).unwrap();
        }
        gpu.download(&mut back).unwrap();
        for l in 0..3 {
            same(&format!("SG2 level {l}"), cpu.levels[l][0].grid.raw(), back.levels[l][0].grid.raw());
        }
    }

    fn upwind() -> SgbKernel {
        SgbKernel { scalar: ScalarScheme::Upwind, ..kernel() }
    }

    /// SG3: lopsided differences for the scalar, one radiative grid with excision, with and without the metric's shift term; a grid
    /// without the points they read is refused.
    #[test]
    fn sg3_upwind_scalar_bit_for_bit() {
        if !gpu_available() {
            println!("SG3 skipped: no GPU device");
            return;
        }
        let k = upwind();
        let mut cpu = GhGrid::new(25, 0.3, GhBoundary::Radiative, [0.0; 3]).with_fields(sg::flat());
        cpu.fill_with(row);
        cpu.set_excision(Some(Excision::sphere([0.0; 3], 1.4))).unwrap();
        assert!(grid(&cpu, &k, 0.1).is_err_and(|e| e.contains("copy reach of 3")));
        cpu.set_copy_reach(3).unwrap();
        for term in [true, false] {
            cpu.set_shift_term(term);
            let mut gpu = grid(&cpu, &k, 0.1).unwrap();
            let rates = cpu.rhs_kernel(&k, 0.1);
            same("SG3 rhs", &rates, &gpu.rhs().unwrap());
            assert_ne!(rates, cpu.rhs_kernel(&kernel(), 0.1), "the option changes the rates");
            for _ in 0..3 {
                cpu.step_kernel_with(0.03, &k, 0.1, |_, _| {});
                gpu.step(0.03).unwrap();
            }
            let mut back = cpu.clone();
            gpu.download(&mut back).unwrap();
            same(&format!("SG3 state, shift term {term}"), cpu.raw(), back.raw());
        }
    }

    /// SG4: the same in the refinement tree of SG2.
    #[test]
    fn sg4_upwind_tree_bit_for_bit() {
        if !gpu_available() {
            println!("SG4 skipped: no GPU device");
            return;
        }
        let k = upwind();
        let make = || {
            let mut t = GhTree::nested_with(33, 0.8, 3, [0.0; 3], GhBoundary::Radiative, &sg::flat()).unwrap();
            t.fill_with(|x, out| {
                row(x, out);
                out[sg::W] = 1.0;
            });
            t.set_copy_reach(3).unwrap();
            t.set_shift_term(true);
            t.set_excision(Some(Excision::sphere([0.0; 3], 1.5))).unwrap();
            t
        };
        let (mut cpu, mut back) = (make(), make());
        let mut gpu = tree(&cpu, &k, 0.1).unwrap();
        for _ in 0..3 {
            cpu.step_kernel_with(0.2, &k, 0.1, &|_, _| {});
            gpu.step(0.2).unwrap();
        }
        gpu.download(&mut back).unwrap();
        for l in 0..3 {
            same(&format!("SG4 level {l}"), cpu.levels[l][0].grid.raw(), back.levels[l][0].grid.raw());
        }
    }
}
