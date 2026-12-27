//! The M1 neutrino transport on the GPU: the kernels of `numerical_relativity::hydro::m1` (`m1.cu`), compiled
//! after `fluid.cu`, `fluid_cells.cu` and `leakage.cu` and used by [`crate::fluid_tree::GpuFluidTree`]: the closures,
//! the opacities and emissivities, the face fluxes, the two substeps with the implicit sources (Newton's method with
//! the 4 × 4 solve per species and cell), the outer boundary, the ghost cells' limits, the exchange with the fluid,
//! the budget of the outer boundary and the radiation's stress-energy, every operation in the processor's order, so
//! that the evolution is computationally equivalent to the processor's (identical to the last bit). The constants come from `M1::params` (an array on the
//! device), the rates from `leakage.cu`'s `lk_rates`, the composition from the table (`eos_tb_comp`).

use crate::device::CudaSlice;
use crate::Gpu;

/// The kernel source (after `fluid.cu`, `fluid_cells.cu` and `leakage.cu`).
pub(crate) const M1_SRC: &str = include_str!("m1.cu");

/// The constants on the device.
pub(crate) fn upload_params(gpu: &Gpu, params: &[f64]) -> Result<CudaSlice<f64>, String> {
    gpu.stream.clone_htod(params).map_err(|e| format!("{e:?}"))
}

#[cfg(test)]
#[allow(clippy::needless_range_loop)]
pub(crate) mod tests {
    use super::*;
    use crate::device::PushKernelArg;
    use crate::leakage::tests::{leak_eos, leak_table};
    use numerical_relativity::hydro::eos;
    use numerical_relativity::hydro::m1::{eval_reference, ClosureKind, M1, EVAL_IN, EVAL_OUT, GPU_MSZ};

    /// The evaluation of one state, as `m1::eval_reference`.
    const EVAL_SRC: &str = r#"
#define MEVAL_IN (53 + 3 + 15 + 3 + 5 + 4 + 15)
#define MEVAL_OUT (42 + 45 + 15 + 11 + 15 + 30 + 1 + 5 + 2)
EOS_FN void m1_eval_one(const double* prm, const double* x, double* out) {
    const double* m = x;
    const double* v = x + 53;
    const double* rad = x + 56;
    const double* chi = x + 71;
    const double* comp = x + 74;
    double rho = x[79], y = x[80], ye = x[81], dt = x[82];
    const double* rate = x + 83;
    int edd = prm[M1_EDD] != 0.0;
    double fr[8];
    m1_frame(m, v, fr);
    double mo[3 * M1_NMOM];
    double sg = m[MSQ];
    for (int s = 0; s < 3; s++) {
        int b = s * 5;
        double f[3] = {rad[b + 2] / sg, rad[b + 3] / sg, rad[b + 4] / sg};
        m1_closure(rad[b + 1] / sg, f, fr, m, edd, mo + s * M1_NMOM);
    }
    int o = 0;
    for (int k = 0; k < 3 * M1_NMOM; k++) out[o++] = mo[k];
    for (int a = 0; a < 3; a++) {
        m1_cell_flux(rad, mo, fr, m, a, out + o);
        o += 15;
    }
    m1_metric_terms(rad, mo, m, out + o);
    o += 15;
    m1_stress(rad, chi, fr, m, out + o);
    o += 11;
    double nj[6];
    for (int s = 0; s < 3; s++) {
        nj[2 * s] = rad[s * 5] / (sg * mo[s * M1_NMOM + MO_GAM]);
        nj[2 * s + 1] = mo[s * M1_NMOM + MO_J];
    }
    double* co = out + o;
    m1_coefficients(prm, rho, y, ye, comp, nj, dt, co);
    o += 15;
    int fb = m1_update_cell(prm, rad, rate, dt, co, fr, m, out + o, out + o + 15);
    double* delta = out + o + 15;
    o += 30;
    out[o++] = (double)fb;
    double* ex = out + o;
    m1_exchange_of(delta, ex);
    o += 5;
    m1_theta(prm, ex, 0.5 * fabs(rad[1]), 1.0, 0.1, out + o);
}
"#;

    /// A metric in the GPU's layout: flat, or curved (γ_ij positive definite, α < 1, a shift, derivatives).
    fn metric(curved: bool) -> [f64; GPU_MSZ] {
        let mut m = [0.0; GPU_MSZ];
        let g: [f64; 6] = if curved { [1.3, 0.1, -0.05, 1.2, 0.08, 1.4] } else { [1.0, 0.0, 0.0, 1.0, 0.0, 1.0] };
        let det = g[0] * (g[3] * g[5] - g[4] * g[4]) - g[1] * (g[1] * g[5] - g[4] * g[2]) + g[2] * (g[1] * g[4] - g[3] * g[2]);
        let gi = [
            (g[3] * g[5] - g[4] * g[4]) / det,
            (g[2] * g[4] - g[1] * g[5]) / det,
            (g[1] * g[4] - g[2] * g[3]) / det,
            (g[0] * g[5] - g[2] * g[2]) / det,
            (g[1] * g[2] - g[0] * g[4]) / det,
            (g[0] * g[3] - g[1] * g[1]) / det,
        ];
        m[..6].copy_from_slice(&g);
        m[6..12].copy_from_slice(&gi);
        m[12] = det.sqrt();
        m[19] = if curved { 0.8 } else { 1.0 };
        if curved {
            for k in 0..6 {
                m[13 + k] = 0.01 * (k as f64 - 2.5);
            }
            m[20] = 0.05;
            m[21] = -0.03;
            m[22] = 0.02;
            for k in 23..GPU_MSZ {
                m[k] = 0.003 * ((k * 7 % 11) as f64 - 5.0);
            }
        }
        m
    }

    /// The states of GF24: two metrics, three velocities, radiation from none to free streaming (|F|/E = 0 .. 1.2,
    /// the last superluminal), matter from 10¹⁰ to 3 × 10¹⁴ g/cm³ at 1, 10 and 30 MeV, two time steps.
    pub(crate) fn inputs() -> Vec<Vec<f64>> {
        let t = leak_table();
        let mut v = Vec::new();
        let mut k = 0usize;
        for curved in [false, true] {
            for vel in [[0.0, 0.0, 0.0], [0.3, -0.2, 0.1], [0.6, 0.0, 0.0]] {
                for ff in [-1.0f64, 0.0, 0.5, 0.99, 1.0, 1.2] {
                    for &(rho_cgs, temp) in &[(1e10, 1.0), (1e13, 10.0), (3e14, 30.0)] {
                        for dt in [1e-3, 0.1] {
                            k += 1;
                            let rho = rho_cgs / eos::DENSITY_UNIT_CGS;
                            let y = eos::ln(temp);
                            let ye = 0.1 + 0.05 * (k % 5) as f64;
                            let comp = t.composition_at(rho, y, ye);
                            let mut x = metric(curved).to_vec();
                            x.extend(vel);
                            let sg = x[12];
                            for s in 0..3 {
                                let e = if ff < 0.0 { 0.0 } else { 1e-6 * (1.0 + s as f64) * (1.0 + 0.3 * (k % 3) as f64) };
                                // a direction off the axes, |F| = ff E in the metric γ^ij
                                let dir = [0.6, -0.48, 0.64];
                                let gi = &x[6..12];
                                let n2 = gi[0] * dir[0] * dir[0] + gi[3] * dir[1] * dir[1] + gi[5] * dir[2] * dir[2] + 2.0 * (gi[1] * dir[0] * dir[1] + gi[2] * dir[0] * dir[2] + gi[4] * dir[1] * dir[2]);
                                let sc = ff.max(0.0) * e / n2.sqrt();
                                x.extend([sg * e * 0.9, sg * e, sg * sc * dir[0], sg * sc * dir[1], sg * sc * dir[2]]);
                            }
                            x.extend([0.4, 0.6, 0.9]);
                            x.extend(comp);
                            x.extend([rho, y, ye, dt]);
                            x.extend((0..15).map(|j| 1e-6 * (((j * 5 + k) % 7) as f64 - 3.0)));
                            assert_eq!(x.len(), EVAL_IN);
                            v.push(x);
                        }
                    }
                }
            }
        }
        v
    }

    fn params(closure: ClosureKind, both_nucleons: bool) -> Vec<f64> {
        let t = leak_table();
        let rates = numerical_relativity::hydro::neutrinos::Leakage { both_nucleons, ..Default::default() };
        M1 { closure, rates, ..Default::default() }.params((t.data[numerical_relativity::hydro::eos::tabulated::H_Z0], t.data[numerical_relativity::hydro::eos::tabulated::H_ZL]))
    }

    fn hex(v: f64) -> String {
        format!("{:016x}", v.to_bits())
    }

    /// GF24, on the processor: the M1 device functions compiled as C++ (-ffp-contract=off) give values computationally
    /// equivalent to the Rust's (closures, fluxes, metric terms, stress-energy, coefficients, the implicit update with its Newton
    /// solve, the exchange and its limit), Minerbo and Eddington.
    #[test]
    fn m1_cuda_source_matches_the_rust_on_the_processor() {
        let cxx = std::env::var("CXX").unwrap_or_else(|_| "c++".into());
        if std::process::Command::new(&cxx).arg("--version").output().is_err() {
            println!("GF24 (C++) skipped: no C++ compiler ({cxx})");
            return;
        }
        let dir = std::env::temp_dir().join(format!("nr_m1_cpp_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let main = r#"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdlib>
using std::round; using std::fmax; using std::fabs; using std::sqrt; using std::floor; using std::fmin;
#define EOS_HOST
#define EOS_FN static inline
static inline long long eos_bits(double x) { long long i; std::memcpy(&i, &x, 8); return i; }
static inline double eos_double(long long i) { double x; std::memcpy(&x, &i, 8); return x; }
#define EOS_BITS(x) eos_bits(x)
#define EOS_DOUBLE(i) eos_double(i)
static double EOS_TAB[3 + 7 + 24];
static const double* EOS_TB;
#include "eos.cu"
#include "leakage.cu"
#include "m1.cu"
#include "eval.cu"
static double rd() { unsigned long long b; if (std::scanf("%llx", &b) != 1) std::exit(1); double x; std::memcpy(&x, &b, 8); return x; }
int main() {
    int ntb; if (std::scanf("%d", &ntb) != 1) return 1;
    double* tb = new double[ntb];
    for (int i = 0; i < ntb; i++) tb[i] = rd();
    EOS_TB = tb;
    int np; if (std::scanf("%d", &np) != 1) return 1;
    double* prm = new double[np];
    for (int i = 0; i < np; i++) prm[i] = rd();
    int n; if (std::scanf("%d", &n) != 1) return 1;
    for (int k = 0; k < n; k++) {
        double in[MEVAL_IN], out[MEVAL_OUT];
        for (int j = 0; j < MEVAL_IN; j++) in[j] = rd();
        m1_eval_one(prm, in, out);
        for (int j = 0; j < MEVAL_OUT; j++) { unsigned long long b; std::memcpy(&b, &out[j], 8); std::printf("%016llx ", b); }
        std::printf("\n");
    }
    return 0;
}
"#;
        std::fs::write(dir.join("eos.cu"), crate::eos::EOS_SRC).unwrap();
        std::fs::write(dir.join("leakage.cu"), crate::leakage::LEAKAGE_SRC).unwrap();
        std::fs::write(dir.join("m1.cu"), M1_SRC).unwrap();
        std::fs::write(dir.join("eval.cu"), EVAL_SRC).unwrap();
        std::fs::write(dir.join("main.cpp"), main).unwrap();
        let exe = dir.join("m1_check");
        let out = std::process::Command::new(&cxx).args(["-O2", "-std=c++17", "-ffp-contract=off", "-o"]).arg(&exe).arg(dir.join("main.cpp")).output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        let xs = inputs();
        let (mut differ, mut total, mut fallbacks, mut failures) = (0, 0, 0, 0);
        for (closure, both) in [(ClosureKind::Minerbo, false), (ClosureKind::Eddington, false), (ClosureKind::Minerbo, true)] {
            let p = params(closure, both);
            let tb = &leak_table().data;
            let mut stdin = format!("{} ", tb.len());
            stdin += &tb.iter().map(|v| hex(*v)).collect::<Vec<_>>().join(" ");
            stdin += &format!(" {} ", p.len());
            stdin += &p.iter().map(|v| hex(*v)).collect::<Vec<_>>().join(" ");
            stdin += &format!(" {}\n", xs.len());
            for x in &xs {
                stdin += &x.iter().map(|v| hex(*v)).collect::<Vec<_>>().join(" ");
                stdin += "\n";
            }
            // (through a file: the output is larger than a pipe's buffer, writing and reading at once would block)
            let input = dir.join("input.txt");
            std::fs::write(&input, &stdin).unwrap();
            let res = std::process::Command::new(&exe).stdin(std::fs::File::open(&input).unwrap()).output().unwrap();
            let text = String::from_utf8(res.stdout).unwrap();
            for (x, line) in xs.iter().zip(text.lines()) {
                let want = eval_reference(&p, leak_table(), x);
                fallbacks += (want[EVAL_OUT - 8] as u8 & numerical_relativity::hydro::m1::FELL_BACK != 0) as usize;
                failures += (want[EVAL_OUT - 8] as u8 & numerical_relativity::hydro::m1::FAILED != 0) as usize;
                for (j, (w, got)) in want.iter().zip(line.split_whitespace()).enumerate() {
                    total += 1;
                    if hex(*w) != got {
                        differ += 1;
                        if differ < 20 {
                            println!("{closure:?}, value {j}: Rust {w:e}, C++ {got}");
                        }
                    }
                }
            }
        }
        println!("GF24 (C++): {total} values of the M1 device functions compiled as C++ (-ffp-contract=off) at {} states, Minerbo, Eddington, and Minerbo with both nucleons blocked ({fallbacks} implicit solves fell back to chi = 1/3, {failures} failed with it too), {differ} differ from the Rust", xs.len());
        assert_eq!(total, 3 * EVAL_OUT * xs.len());
        assert_eq!(differ, 0);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The kernel program of the test below.
    pub(crate) fn eval_program() -> String {
        format!(
            "{}\n{}\n{}\n{M1_SRC}\n{EVAL_SRC}\nextern \"C\" __global__ void m1_eval(const double* prm, const double* in, double* out, int n) {{\n    int i = blockIdx.x * blockDim.x + threadIdx.x;\n    if (i < n) m1_eval_one(prm, in + MEVAL_IN * i, out + MEVAL_OUT * i);\n}}\n",
            crate::fluid::kernel_source(),
            crate::fluid_tree::FLUID_CELLS_SRC,
            crate::leakage::LEAKAGE_SRC
        )
    }

    /// GF24 on the device: the same values from a kernel (on a card, or emulated).
    #[test]
    fn gpu_m1_functions_match_cpu() {
        if !crate::gpu_available() {
            println!("GF24 skipped: no GPU device");
            return;
        }
        let src = eval_program();
        let gpu = Gpu::new().unwrap();
        let k = gpu.load(&src, &["eos_set", "eos_set_table", "m1_eval"]).unwrap();
        let e = leak_eos();
        crate::eos::set_eos(&gpu, &k[0], &e).unwrap();
        let _table = crate::eos::set_table(&gpu, &k[1], &e).unwrap();
        let xs = inputs();
        let flat: Vec<f64> = xs.iter().flatten().copied().collect();
        let din = gpu.stream.clone_htod(&flat).unwrap();
        let mut differ = 0;
        for (closure, both) in [(ClosureKind::Minerbo, false), (ClosureKind::Eddington, false), (ClosureKind::Minerbo, true)] {
            let p = params(closure, both);
            let dp = upload_params(&gpu, &p).unwrap();
            let mut dout = gpu.stream.alloc_zeros::<f64>(EVAL_OUT * xs.len()).unwrap();
            let n = xs.len() as i32;
            let mut b = gpu.stream.launch_builder(&k[2]);
            b.arg(&dp).arg(&din).arg(&mut dout).arg(&n);
            unsafe { b.launch(crate::blocks(xs.len())) }.unwrap();
            let out = gpu.stream.clone_dtoh(&dout).unwrap();
            for (i, x) in xs.iter().enumerate() {
                let want = eval_reference(&p, leak_table(), x);
                for j in 0..EVAL_OUT {
                    if want[j].to_bits() != out[EVAL_OUT * i + j].to_bits() {
                        differ += 1;
                        if differ < 20 {
                            println!("{closure:?}, state {i}, value {j}: CPU {:e}, GPU {:e}", want[j], out[EVAL_OUT * i + j]);
                        }
                    }
                }
            }
        }
        println!("GF24: {} values of the M1 device functions on the GPU ({}), {differ} differ from the processor", 3 * EVAL_OUT * xs.len(), crate::device::BACKEND);
        assert_eq!(differ, 0);
    }
}
