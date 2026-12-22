//! The Proca test field round a Kerr hole on the GPU (experimental, not validated): the grids and the tree of [`crate::gh`]
//! with the right-hand side of `numerical_relativity::fields::superradiance` (kernel in `superradiance.cu`), computationally equivalent to the processor's (identical to the last bit).

use crate::gh::{GpuGhGrid, GpuGhTree, Source};
use numerical_relativity::fields::superradiance::{ProcaKernel, NF};
use numerical_relativity::spacetime::gh::tree::GhTree;
use numerical_relativity::spacetime::gh::GhGrid;

/// The kernel source: gh.cu for 32 fields, the Proca field's functions with the structs they take, the right-hand side.
fn source_text(k: &ProcaKernel) -> String {
    const STRUCTS: &str = "
struct Matter { double rho, s_i[3], s_ij[6], s; };
struct MatterPoint { const double* f; double gamma[6]; double alpha; double beta[3]; double ktr; double x[3]; };
struct MatterDerivs { double dgamma[3][6]; double dalpha[3]; double dbeta[3][3]; const double (*df)[3]; };
";
    format!("#define GH_NF {NF}\n{}\n{STRUCTS}\n{}\n{}", include_str!("gh.cu"), crate::proca::proca_cuda(&k.0), include_str!("superradiance.cu"))
}

/// One grid stepped on the GPU (`GhGrid::step_kernel_with` with the [`ProcaKernel`]).
pub fn grid(g: &GhGrid, kernel: &ProcaKernel, eps_ko: f64) -> Result<GpuGhGrid, String> {
    GpuGhGrid::with_source(g, &Source { src: &source_text(kernel), rhs: "sr_rhs", prm: vec![eps_ko], nf: NF })
}

/// A refinement tree stepped on the GPU (`GhTree::step_kernel_with` with the [`ProcaKernel`]).
pub fn tree(t: &GhTree, kernel: &ProcaKernel, eps_ko: f64) -> Result<GpuGhTree, String> {
    GpuGhTree::with_source(t, &Source { src: &source_text(kernel), rhs: "sr_rhs", prm: vec![eps_ko], nf: NF })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gpu_available;
    use numerical_relativity::fields::proca::{ProcaField, P_FIELDS};
    use numerical_relativity::fields::superradiance::{flat, initial_data};
    use numerical_relativity::spacetime::gh::data::KerrSchild;
    use numerical_relativity::spacetime::gh::{Excision, GhBoundary};

    /// SR1: the field round an excised hole of spin 0.7 on a tree of three boxes, with every field excited: computationally equivalent.
    #[test]
    fn sr1_tree_bit_for_bit() {
        if !gpu_available() {
            println!("SR1 skipped: no GPU device");
            return;
        }
        let ks = KerrSchild { mass: 1.0, spin: 0.7, position: [0.0; 3], velocity: [0.0; 3] };
        let make = || {
            let mut t = GhTree::nested_with(33, 0.8, 3, [0.0; 3], GhBoundary::Fixed, &flat()).unwrap();
            t.fill_with(|x, u| {
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                let y = if r > 0.9 { x } else if r > 0.0 { x.map(|v| v * 0.9 / r) } else { [0.9, 0.0, 0.0] };
                initial_data(&ks, 1.0, 6.0, y, u);
                for (f, v) in u.iter_mut().enumerate().take(P_FIELDS) {
                    *v += 0.01 * (f as f64 + 1.0) * (0.3 * x[0] - 0.2 * x[1] + 0.1 * x[2] + f as f64).sin() * (-0.05 * r * r).exp();
                }
            });
            t.set_copy_reach(3).unwrap();
            t.set_excision(Some(Excision::spheroid([0.0; 3], 0.9, ks.spin))).unwrap();
            t
        };
        let kernel = ProcaKernel(ProcaField::new(0.4, 1.0));
        let (mut cpu, mut back) = (make(), make());
        let mut gpu = tree(&cpu, &kernel, 0.3).unwrap();
        for _ in 0..3 {
            cpu.step_kernel_with(0.2, &kernel, 0.3, &|_, _| {});
            gpu.step(0.2).unwrap();
        }
        gpu.download(&mut back).unwrap();
        for l in 0..3 {
            let (a, b) = (cpu.levels[l][0].grid.raw(), back.levels[l][0].grid.raw());
            assert!(a.iter().all(|v| v.is_finite()), "level {l}: not finite");
            for f in 0..NF {
                let n = a.chunks(NF).zip(b.chunks(NF)).filter(|(x, y)| x[f].to_bits() != y[f].to_bits()).count();
                let w = a.chunks(NF).zip(b.chunks(NF)).map(|(x, y)| (x[f] - y[f]).abs()).fold(0.0, f64::max);
                assert_eq!(n, 0, "level {l}, field {f}: {n} values differ, at most by {w:e}");
            }
        }
    }
}
