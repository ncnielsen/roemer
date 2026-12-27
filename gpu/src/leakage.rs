//! Neutrino leakage on the GPU: the kernels of `numerical_relativity::hydro::neutrinos` (`leakage.cu`),
//! compiled after `fluid.cu` and `fluid_cells.cu` and used by [`crate::fluid_tree::GpuFluidTree`]: the opacities,
//! the optical-depth sweeps and the sources of every box, with the processor's operations in the processor's order,
//! so that the evolution is computationally equivalent to the processor's (identical to the last bit). The rates' constants come from
//! `Leakage::params` (an array on the device), the composition from the table's block (`eos_tb_comp`).

use crate::device::CudaSlice;
use crate::Gpu;

/// The kernel source (after `fluid.cu` and `fluid_cells.cu`).
pub(crate) const LEAKAGE_SRC: &str = include_str!("leakage.cu");

/// The rates' constants on the device.
pub(crate) fn upload_params(gpu: &Gpu, params: &[f64]) -> Result<CudaSlice<f64>, String> {
    gpu.stream.clone_htod(params).map_err(|e| format!("{e:?}"))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::device::PushKernelArg;
    use numerical_relativity::hydro::eos::tabulated::{model::IdealModel, synthetic, Table};
    use numerical_relativity::hydro::eos::{self, Eos};
    use numerical_relativity::hydro::neutrinos::{cell_rates, model_composition, Leakage, NP};

    /// The synthetic table of the leakage tests (as the processor's: the ideal model with the closed-form
    /// composition `model_composition`).
    pub(crate) fn leak_table() -> &'static Table {
        use std::sync::OnceLock;
        static T: OnceLock<&'static Table> = OnceLock::new();
        T.get_or_init(|| {
            let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 61, 25], 1e-3);
            t.set_composition(model_composition);
            Box::leak(Box::new(t))
        })
    }

    pub(crate) fn leak_eos() -> Eos {
        Eos::Tabulated(eos::Tabulated::new(leak_table(), 1e-3, -1.0))
    }

    /// The evaluation of one state: in = (ρ, y = ln T, Y_e, τ[6], opacities only), out = κ[6], R_free[3], Q_free[3],
    /// R_eff[3], Q_eff[3], R, Q, κ_a[6], κ_s[6] and the composition [5].
    const EVAL_SRC: &str = r#"
#define LEVAL_IN 10
#define LEVAL_OUT 37
EOS_FN void lk_eval_one(const double* lp, const double* in, double* out) {
    double comp[5];
    eos_tb_comp(in[0], in[1], in[2], comp);
    lk_rates(lp, in[0], in[1], in[2], comp, in + 3, (int)in[9], out);
    for (int c = 0; c < 5; c++) out[LK_OUT + c] = comp[c];
}
"#;

    fn inputs() -> Vec<[f64; 10]> {
        let mut v = Vec::new();
        for &rho_cgs in &[1e6, 3e10, 2e13, 3e14, 9e14] {
            for &t in &[0.02, 0.7, 5.0, 30.0] {
                for &ye in &[0.04, 0.25, 0.49998, 0.5, 0.52] {
                    for (k, tau) in [[0.0; 6], [0.2, 0.5, 1.0, 0.3, 0.8, 2.0], [30.0, 50.0, 80.0, 40.0, 70.0, 120.0]].iter().enumerate() {
                        let rho = rho_cgs / eos::DENSITY_UNIT_CGS;
                        let mut x = [rho, eos::ln(t), ye, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, (k == 1) as i32 as f64];
                        x[3..9].copy_from_slice(tau);
                        v.push(x);
                    }
                }
            }
        }
        v
    }

    const NOUT: usize = 37;

    fn eval_rust(p: &[f64; NP], x: &[f64; 10]) -> [f64; NOUT] {
        let t = leak_table();
        let comp = t.composition_at(x[0], x[1], x[2]);
        let tau: [f64; 6] = std::array::from_fn(|j| x[3 + j]);
        let r = cell_rates(p, x[0], x[1], x[2], &comp, &tau, x[9] != 0.0);
        let mut o = [0.0; NOUT];
        o[..6].copy_from_slice(&r.kappa);
        o[20..26].copy_from_slice(&r.kappa_a);
        o[26..32].copy_from_slice(&r.kappa_s);
        if x[9] == 0.0 {
            o[6..9].copy_from_slice(&r.r_free);
            o[9..12].copy_from_slice(&r.q_free);
            o[12..15].copy_from_slice(&r.r_eff);
            o[15..18].copy_from_slice(&r.q_eff);
            o[18] = r.r_src;
            o[19] = r.q_src;
        }
        o[32..37].copy_from_slice(&comp);
        o
    }

    fn hex(v: f64) -> String {
        format!("{:016x}", v.to_bits())
    }

    /// GF22, on the processor: the leakage's device functions compiled as C++ (-ffp-contract=off) give values
    /// computationally equivalent to the Rust's (opacities, free and effective rates, sources, the table's composition).
    #[test]
    fn leakage_cuda_source_matches_the_rust_on_the_processor() {
        let cxx = std::env::var("CXX").unwrap_or_else(|_| "c++".into());
        if std::process::Command::new(&cxx).arg("--version").output().is_err() {
            println!("GF22 (C++) skipped: no C++ compiler ({cxx})");
            return;
        }
        let dir = std::env::temp_dir().join(format!("nr_leak_cpp_{}", std::process::id()));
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
#include "eval.cu"
static double rd() { unsigned long long b; if (std::scanf("%llx", &b) != 1) std::exit(1); double x; std::memcpy(&x, &b, 8); return x; }
int main() {
    int ntb; if (std::scanf("%d", &ntb) != 1) return 1;
    double* tb = new double[ntb];
    for (int i = 0; i < ntb; i++) tb[i] = rd();
    EOS_TB = tb;
    double lp[LK_NP];
    for (int i = 0; i < LK_NP; i++) lp[i] = rd();
    int n; if (std::scanf("%d", &n) != 1) return 1;
    for (int k = 0; k < n; k++) {
        double in[LEVAL_IN], out[LEVAL_OUT];
        for (int j = 0; j < LEVAL_IN; j++) in[j] = rd();
        lk_eval_one(lp, in, out);
        for (int j = 0; j < LEVAL_OUT; j++) { unsigned long long b; std::memcpy(&b, &out[j], 8); std::printf("%016llx ", b); }
        std::printf("\n");
    }
    return 0;
}
"#;
        std::fs::write(dir.join("eos.cu"), crate::eos::EOS_SRC).unwrap();
        std::fs::write(dir.join("leakage.cu"), LEAKAGE_SRC).unwrap();
        std::fs::write(dir.join("eval.cu"), EVAL_SRC).unwrap();
        std::fs::write(dir.join("main.cpp"), main).unwrap();
        let exe = dir.join("leak_check");
        let out = std::process::Command::new(&cxx).args(["-O2", "-std=c++17", "-ffp-contract=off", "-o"]).arg(&exe).arg(dir.join("main.cpp")).output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        let xs = inputs();
        let tb = &leak_table().data;
        let (mut differ, mut total) = (0, 0);
        for both_nucleons in [false, true] {
            let p = Leakage { both_nucleons, ..Default::default() }.params();
            let mut stdin = format!("{} ", tb.len());
            stdin += &tb.iter().map(|v| hex(*v)).collect::<Vec<_>>().join(" ");
            stdin += " ";
            stdin += &p.iter().map(|v| hex(*v)).collect::<Vec<_>>().join(" ");
            stdin += &format!(" {}\n", xs.len());
            for x in &xs {
                stdin += &x.iter().map(|v| hex(*v)).collect::<Vec<_>>().join(" ");
                stdin += "\n";
            }
            use std::io::Write;
            let mut child = std::process::Command::new(&exe).stdin(std::process::Stdio::piped()).stdout(std::process::Stdio::piped()).spawn().unwrap();
            child.stdin.take().unwrap().write_all(stdin.as_bytes()).unwrap();
            let res = child.wait_with_output().unwrap();
            let text = String::from_utf8(res.stdout).unwrap();
            for (x, line) in xs.iter().zip(text.lines()) {
                let want = eval_rust(&p, x);
                for (j, (w, got)) in want.iter().zip(line.split_whitespace()).enumerate() {
                    total += 1;
                    if hex(*w) != got {
                        differ += 1;
                        println!("input {x:?}, value {j}: Rust {w:e}, C++ {got}");
                    }
                }
            }
        }
        println!("GF22 (C++): {total} values of the leakage's device functions compiled as C++ (-ffp-contract=off), {differ} differ from the Rust");
        assert_eq!(total, 2 * NOUT * xs.len());
        assert_eq!(differ, 0);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The kernel program of the test below.
    pub(crate) fn eval_program() -> String {
        format!(
            "{}\n{}\n{LEAKAGE_SRC}\n{EVAL_SRC}\nextern \"C\" __global__ void lk_eval(const double* lp, const double* in, double* out, int n) {{\n    int i = blockIdx.x * blockDim.x + threadIdx.x;\n    if (i < n) lk_eval_one(lp, in + LEVAL_IN * i, out + LEVAL_OUT * i);\n}}\n",
            crate::fluid::kernel_source(),
            crate::fluid_tree::FLUID_CELLS_SRC
        )
    }

    /// GF22 on the device: the same values from a kernel (on a card, or emulated).
    #[test]
    fn gpu_leakage_rates_match_cpu() {
        if !crate::gpu_available() {
            println!("GF22 skipped: no GPU device");
            return;
        }
        let src = eval_program();
        let gpu = Gpu::new().unwrap();
        let k = gpu.load(&src, &["eos_set", "eos_set_table", "lk_eval"]).unwrap();
        let e = leak_eos();
        crate::eos::set_eos(&gpu, &k[0], &e).unwrap();
        let _table = crate::eos::set_table(&gpu, &k[1], &e).unwrap();
        let xs = inputs();
        let flat: Vec<f64> = xs.iter().flatten().copied().collect();
        let din = gpu.stream.clone_htod(&flat).unwrap();
        let mut differ = 0;
        for both_nucleons in [false, true] {
            let p = Leakage { both_nucleons, ..Default::default() }.params();
            let lp = upload_params(&gpu, &p).unwrap();
            let mut dout = gpu.stream.alloc_zeros::<f64>(NOUT * xs.len()).unwrap();
            let n = xs.len() as i32;
            let mut b = gpu.stream.launch_builder(&k[2]);
            b.arg(&lp).arg(&din).arg(&mut dout).arg(&n);
            unsafe { b.launch(crate::blocks(xs.len())) }.unwrap();
            let out = gpu.stream.clone_dtoh(&dout).unwrap();
            for (i, x) in xs.iter().enumerate() {
                let want = eval_rust(&p, x);
                for j in 0..NOUT {
                    if want[j].to_bits() != out[NOUT * i + j].to_bits() {
                        differ += 1;
                        println!("input {x:?}, value {j}: CPU {:e}, GPU {:e}", want[j], out[NOUT * i + j]);
                    }
                }
            }
        }
        println!("GF22: {} values of the leakage on the GPU ({}), {differ} differ from the processor", 2 * NOUT * xs.len(), crate::device::BACKEND);
        assert_eq!(differ, 0);
    }
}
