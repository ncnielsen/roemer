//! The fluid's equation of state on the GPU: the device functions of `eos.cu`, the same operations as
//! `roemer_core::hydro::eos` (written line by line from the Rust). The fluid kernels call them; a piecewise
//! polytrope reaches them as a table ([`roemer_core::hydro::eos::Eos::table`]) that `set_eos` writes into the
//! module once after loading. A module whose table was never written evaluates the Γ-law.

use crate::device::{CudaFunction, CudaSlice, PushKernelArg};
use crate::Gpu;
use roemer_core::hydro::eos::Eos;

/// The device functions (prepended to the fluid kernels' source).
pub(crate) const EOS_SRC: &str = include_str!("eos.cu");

/// Write the table of `eos` into the module of `f_set` (its `eos_set` kernel).
pub(crate) fn set_eos(gpu: &Gpu, f_set: &CudaFunction, eos: &Eos) -> Result<(), String> {
    set_coefficients(gpu, f_set, &eos.table())
}

/// The same with the numbers of [`Eos::table`].
pub(crate) fn set_coefficients(gpu: &Gpu, f_set: &CudaFunction, coefficients: &[f64]) -> Result<(), String> {
    let tab = gpu.stream.clone_htod(coefficients).map_err(|e| format!("{e:?}"))?;
    let mut b = gpu.stream.launch_builder(f_set);
    b.arg(&tab);
    let cfg = crate::device::LaunchConfig { grid_dim: (1, 1, 1), block_dim: (1, 1, 1), shared_mem_bytes: 0 };
    unsafe { b.launch(cfg) }.map(|_| ()).map_err(|e| format!("{e:?}"))
}

/// Upload a tabulated EOS's data (`Table::data`) and write its address into the module of `f_set_table` (its
/// `eos_set_table` kernel); None for the other equations of state. The returned array must outlive the module's use.
pub(crate) fn set_table(gpu: &Gpu, f_set_table: &CudaFunction, eos: &Eos) -> Result<Option<CudaSlice<f64>>, String> {
    table_of(eos).map(|data| set_table_data(gpu, f_set_table, data)).transpose()
}

/// The values of a tabulated equation of state (`Table::data`).
pub(crate) fn table_of(eos: &Eos) -> Option<&[f64]> {
    if let Eos::Tabulated(t) = eos { Some(&t.table.data) } else { None }
}

/// [`set_table`] with these values.
pub(crate) fn set_table_data(gpu: &Gpu, f_set_table: &CudaFunction, data: &[f64]) -> Result<CudaSlice<f64>, String> {
    let d = gpu.stream.clone_htod(data).map_err(|e| format!("{e:?}"))?;
    let mut b = gpu.stream.launch_builder(f_set_table);
    b.arg(&d);
    let cfg = crate::device::LaunchConfig { grid_dim: (1, 1, 1), block_dim: (1, 1, 1), shared_mem_bytes: 0 };
    unsafe { b.launch(cfg) }.map_err(|e| format!("{e:?}"))?;
    Ok(d)
}

#[cfg(test)]
pub(crate) mod tests {
    use roemer_core::hydro::fluid_options::FluidOptions;
    use super::*;
    use crate::gpu_available;
    use roemer_core::hydro::eos::{self, Hybrid, PiecewisePolytrope, EOS_TABLE_LEN};
    use roemer_core::hydro::eos::GammaLaw;
    use roemer_core::hydro::fluid::{Cons, Prim};

    /// Every EOS function at one input, shared by the C++ build and the GPU kernel: in = (ρ, p, D, S, τ, p_guess),
    /// out = (h, c_s², p_atm(ρ), p_cold-recovery(ρ), ρ^Γ_th, ln ρ, exp(−p/ρ), recovered ρ, v, p, status, h_cold-recovery(ρ)).
    const EVAL_SRC: &str = r#"
#define EVAL_IN 6
#define EVAL_OUT 12
EOS_FN void eos_eval_one(double gamma, const double* in, double* out) {
    double rho = in[0], p = in[1];
    double h = eos_enthalpy(gamma, rho, p);
    out[0] = h;
    out[1] = eos_cs2(gamma, rho, p, h);
    out[2] = eos_atm_pressure(gamma, rho);
    out[3] = eos_cold_recovery_pressure(gamma, rho);
    out[4] = eos_pow(rho, gamma);
    out[5] = eos_ln(rho);
    out[6] = eos_exp(-p / rho);
    double r = 0.0, v = 0.0, pp = 0.0;
    int st = eos_to_prim(gamma, in[2], in[3], in[4], in[5], 1e-16, &r, &v, &pp);
    out[7] = r; out[8] = v; out[9] = pp; out[10] = (double)st;
    out[11] = eos_cold_recovery_enthalpy(gamma, rho);
}
"#;

    /// The same on the processor, from the Rust (for a table `gamma` is the state's Y_e, as on the GPU; the other
    /// equations of state ignore the `_y` functions' Y_e).
    fn eval_rust(e: &Eos, gamma: f64, x: &[f64; 6]) -> [f64; 12] {
        let (rho, p) = (x[0], x[1]);
        let h = e.enthalpy_y(rho, p, gamma);
        let (r, v, pp, st) = match e.to_prim_with_floor_y(&Cons { d: x[2], s: x[3], tau: x[4] }, x[5], 1e-16, gamma) {
            Ok(q) => (q.rho, q.v, q.p, 0.0),
            Err(_) => (0.0, 0.0, 0.0, 1.0),
        };
        [h, e.cs2_y(rho, p, h, gamma), e.atm_pressure(rho), e.cold_recovery_pressure_y(rho, gamma), eos::pow(rho, gamma), eos::ln(rho), eos::exp(-p / rho), r, v, pp, st, e.cold_recovery_enthalpy_y(rho, gamma)]
    }

    /// Inputs across the pieces of SLy (crust to core), cold and hot, at rest and moving.
    fn inputs(e: &Eos) -> Vec<[f64; 6]> {
        let mut v = Vec::new();
        if let Eos::Tabulated(t) = e {
            // across the table: densities from the atmosphere to the core, cold to hot, at rest and moving (Y_e = TAB_YE)
            for &rho in &[1e-12f64, 3e-10, 2e-9, 7e-8, 4e-6, 1e-4, 8.1e-4, 3e-3] {
                for temp in [1e-3f64, 0.02, 1.7, 60.0] {
                    for vel in [0.0, 0.4, -0.9] {
                        let p = t.table.pressure_at(rho, temp.ln(), TAB_YE);
                        let hh = e.enthalpy_y(rho, p, TAB_YE);
                        let w2: f64 = 1.0 / (1.0 - vel * vel);
                        let d = rho * w2.sqrt();
                        v.push([rho, p, d, rho * hh * w2 * vel, rho * hh * w2 - p - d, 0.7 * p]);
                    }
                }
            }
            return v;
        }
        for &rho in &[1e-10, 3e-10, 2e-9, 7e-8, 4e-6, 1e-4, 2.3e-4, 4.4e-4, 8.1e-4, 1.6e-3, 3e-3] {
            let pc = match e {
                Eos::Hybrid(h) => h.cold.pressure(rho),
                Eos::GammaLaw(_) => 100.0 * rho * rho,
                Eos::Tabulated(_) => unreachable!(),
            };
            for hot in [0.0, 0.01, 2.0] {
                for vel in [0.0, 0.4, -0.9] {
                    let p = pc * (1.0 + hot);
                    let u = e.to_cons(&Prim { rho, v: vel, p });
                    v.push([rho, p, u.d, u.s, u.tau, 0.7 * p]);
                }
            }
        }
        v
    }

    /// The electron fraction of the tabulated cases (the GPU's `gamma` argument for a table).
    const TAB_YE: f64 = 0.27;

    /// A synthetic table (GF16): the cold polytrope K = 100, Γ = 2 with an ideal-gas thermal part and a
    /// β-equilibrium of its own ([`eos::tabulated::synthetic`]), the atmosphere at 0.01 MeV in β-equilibrium.
    pub(crate) fn table_eos() -> Eos {
        use roemer_core::hydro::eos::tabulated::{model::IdealModel, synthetic};
        use std::sync::OnceLock;
        static T: OnceLock<&'static eos::tabulated::Table> = OnceLock::new();
        let t = *T.get_or_init(|| Box::leak(Box::new(synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [97, 37, 23], 1e-3))));
        Eos::Tabulated(eos::Tabulated::new(t, 0.01, -1.0))
    }

    /// The table of [`table_eos`] with bound matter, as in a nuclear table: ε lowered by 0.009 (8.4 MeV per baryon, iron), so that cold
    /// matter has τ < 0.
    pub(crate) fn bound_eos() -> Eos {
        use roemer_core::hydro::eos::tabulated::{model::IdealModel, NodeValues, Table};
        use std::sync::OnceLock;
        static T: OnceLock<&'static Table> = OnceLock::new();
        let m = IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 };
        let axes = [((1e-14f64).ln(), (1e-2f64).ln(), 97), ((1e-3f64).ln(), (100f64).ln(), 37), (0.01, 0.6, 23)];
        let t = *T.get_or_init(|| {
            Box::leak(Box::new(
                Table::from_fn(axes, 0.009 + 1e-6, 1e-3, "synthetic, bound", |rho, t, ye| {
                    let ((p, eps), (chi, kappa)) = (m.p_eps(rho, t, ye), m.chi_kappa(rho, t, ye));
                    NodeValues { p, eps: eps - 0.009, chi, kappa, mu_nu: m.mu_nu(rho, ye) }
                })
                .unwrap(),
            ))
        });
        Eos::Tabulated(eos::Tabulated::new(t, 0.01, -1.0))
    }

    fn eoses() -> Vec<(&'static str, Eos, f64)> {
        let sly = Eos::Hybrid(Hybrid { cold: PiecewisePolytrope::builtin("sly").unwrap(), gamma_th: 1.75 });
        vec![("SLy + Gamma_th 1.75", sly, sly.gamma_arg()), ("Gamma-law 2", Eos::GammaLaw(GammaLaw { gamma: 2.0 }), 2.0), ("GF16 tabulated (synthetic table, Ye 0.27)", table_eos(), TAB_YE)]
    }

    /// The table's data (empty for the other equations of state).
    fn table_data(e: &Eos) -> &'static [f64] {
        match e {
            Eos::Tabulated(t) => &t.table.data,
            _ => &[],
        }
    }

    fn hex(v: f64) -> String {
        format!("{:016x}", v.to_bits())
    }

    /// The device functions of `eos.cu`, compiled as C++ with `-ffp-contract=off` (the GPU's rounding: no fused
    /// multiply–add), give values computationally equivalent to the Rust's (identical to the last bit), for SLy with a thermal part, the Γ-law and a table (GF16). Skipped
    /// when no C++ compiler is found.
    #[test]
    fn eos_cuda_source_matches_the_rust_on_the_processor() {
        let cxx = std::env::var("CXX").unwrap_or_else(|_| "c++".into());
        if std::process::Command::new(&cxx).arg("--version").output().is_err() {
            println!("skipped: no C++ compiler ({cxx})");
            return;
        }
        let dir = std::env::temp_dir().join(format!("nr_eos_cpp_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let main = r#"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdlib>
using std::round; using std::fmax; using std::fabs; using std::sqrt;
#define EOS_HOST
#define EOS_FN static inline
static inline long long eos_bits(double x) { long long i; std::memcpy(&i, &x, 8); return i; }
static inline double eos_double(long long i) { double x; std::memcpy(&x, &i, 8); return x; }
#define EOS_BITS(x) eos_bits(x)
#define EOS_DOUBLE(i) eos_double(i)
static double EOS_TAB[3 + 7 + 24];
static const double* EOS_TB;
using std::floor; using std::fmin;
#include "eos.cu"
#include "eval.cu"
static double rd() { unsigned long long b; if (std::scanf("%llx", &b) != 1) std::exit(1); double x; std::memcpy(&x, &b, 8); return x; }
int main() {
    for (int i = 0; i < EOS_TAB_LEN; i++) EOS_TAB[i] = rd();
    int ntb; if (std::scanf("%d", &ntb) != 1) return 1;
    double* tb = new double[ntb > 0 ? ntb : 1];
    for (int i = 0; i < ntb; i++) tb[i] = rd();
    EOS_TB = tb;
    double gamma = rd();
    int n; if (std::scanf("%d", &n) != 1) return 1;
    for (int k = 0; k < n; k++) {
        double in[EVAL_IN], out[EVAL_OUT];
        for (int j = 0; j < EVAL_IN; j++) in[j] = rd();
        eos_eval_one(gamma, in, out);
        for (int j = 0; j < EVAL_OUT; j++) { unsigned long long b; std::memcpy(&b, &out[j], 8); std::printf("%016llx ", b); }
        std::printf("\n");
    }
    return 0;
}
"#;
        std::fs::write(dir.join("eos.cu"), EOS_SRC).unwrap();
        std::fs::write(dir.join("eval.cu"), EVAL_SRC).unwrap();
        std::fs::write(dir.join("main.cpp"), main).unwrap();
        let exe = dir.join("eos_check");
        let out = std::process::Command::new(&cxx).args(["-O2", "-std=c++17", "-ffp-contract=off", "-o"]).arg(&exe).arg(dir.join("main.cpp")).output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        assert_eq!(EOS_TABLE_LEN, 34);
        for (name, e, gamma) in eoses() {
            let xs = inputs(&e);
            let mut stdin = e.table().iter().map(|v| hex(*v)).collect::<Vec<_>>().join(" ");
            let tb = table_data(&e);
            stdin += &format!(" {} ", tb.len());
            stdin += &tb.iter().map(|v| hex(*v)).collect::<Vec<_>>().join(" ");
            stdin += &format!(" {} {}\n", hex(gamma), xs.len());
            for x in &xs {
                stdin += &x.iter().map(|v| hex(*v)).collect::<Vec<_>>().join(" ");
                stdin += "\n";
            }
            use std::io::Write;
            let mut child = std::process::Command::new(&exe).stdin(std::process::Stdio::piped()).stdout(std::process::Stdio::piped()).spawn().unwrap();
            child.stdin.take().unwrap().write_all(stdin.as_bytes()).unwrap();
            let res = child.wait_with_output().unwrap();
            let text = String::from_utf8(res.stdout).unwrap();
            let mut differ = 0;
            let mut total = 0;
            for (x, line) in xs.iter().zip(text.lines()) {
                let want = eval_rust(&e, gamma, x);
                for (w, got) in want.iter().zip(line.split_whitespace()) {
                    total += 1;
                    if hex(*w) != got {
                        differ += 1;
                        println!("{name}: input {x:?}: Rust {w:e} ({}), C++ {got}", hex(*w));
                    }
                }
            }
            println!("{name}: {total} values of the EOS device functions compiled as C++ (-ffp-contract=off), {differ} differ from the Rust");
            assert_eq!(total, 12 * xs.len());
            assert_eq!(differ, 0);
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The kernel program of the test below.
    pub(crate) fn eval_program() -> String {
        format!(
            "{EOS_SRC}\n{EVAL_SRC}\nextern \"C\" __global__ void eos_eval(const double* in, double* out, double gamma, int n) {{\n    int i = blockIdx.x * blockDim.x + threadIdx.x;\n    if (i < n) eos_eval_one(gamma, in + EVAL_IN * i, out + EVAL_OUT * i);\n}}\n"
        )
    }

    /// GF13 (values): the EOS device functions on the GPU give values computationally equivalent to the processor's (SLy with a thermal
    /// part, and the Γ-law); GF16: also for a tabulated EOS (a synthetic table: interpolation, the temperature
    /// inversions, the atmosphere and the Palenzuela et al. recovery with Brent's method, Y_e passed as `gamma`).
    #[test]
    fn gpu_eos_values_match_cpu() {
        if !gpu_available() {
            println!("GF13 (values) skipped: no GPU device");
            return;
        }
        let src = eval_program();
        for (name, e, gamma) in eoses() {
            let gpu = Gpu::new().unwrap();
            let k = gpu.load(&src, &["eos_set", "eos_eval", "eos_set_table"]).unwrap();
            set_eos(&gpu, &k[0], &e).unwrap();
            let _table = set_table(&gpu, &k[2], &e).unwrap();
            let xs = inputs(&e);
            let flat: Vec<f64> = xs.iter().flatten().copied().collect();
            let din = gpu.stream.clone_htod(&flat).unwrap();
            let mut dout = gpu.stream.alloc_zeros::<f64>(12 * xs.len()).unwrap();
            let n = xs.len() as i32;
            let mut b = gpu.stream.launch_builder(&k[1]);
            b.arg(&din).arg(&mut dout).arg(&gamma).arg(&n);
            unsafe { b.launch(crate::blocks(xs.len())) }.unwrap();
            let out = gpu.stream.clone_dtoh(&dout).unwrap();
            let mut differ = 0;
            for (i, x) in xs.iter().enumerate() {
                let want = eval_rust(&e, gamma, x);
                for j in 0..12 {
                    if want[j].to_bits() != out[12 * i + j].to_bits() {
                        differ += 1;
                        println!("{name}: input {x:?}, value {j}: CPU {:e}, GPU {:e}", want[j], out[12 * i + j]);
                    }
                }
            }
            println!("GF13 (values) {name}: {} values of the EOS on the GPU, {differ} differ from the processor", 12 * xs.len());
            assert_eq!(differ, 0);
        }
    }

    /// GF13: a SLy star (Γ_th = 1.75, ρ_c = 1.45e-3, about 1.4 M_sun) on one level, the fluid on a fixed spacetime and
    /// coupled to Z4c: the GPU's fluid and spacetime are computationally equivalent to the processor's.
    #[test]
    fn gpu_piecewise_star_matches_cpu() {
        use crate::fluid::{GpuFluid, GpuFluidZ4c};
        use roemer_core::hydro::fluid3d::{Fluid3d, FluidZ4c, Tov};
        use roemer_core::spacetime::z4c::Z4cParams;
        use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
        if !gpu_available() {
            println!("GF13 skipped: no GPU device");
            return;
        }
        let e = eoses()[0].1;
        let Eos::Hybrid(hy) = e else { unreachable!() };
        let tov = Tov::solve_cold(&hy.cold, 1.45e-3);
        let (n, h, steps) = (25, 0.7, 4);
        let star = || {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| tov.at(x).0);
            let f = Fluid3d::new(&g, FluidOptions::new(e, 1e-10), |x| tov.at(x).1);
            (g, f)
        };
        let diff = |a: &[[f64; 5]], b: &[[f64; 5]]| a.iter().flatten().zip(b.iter().flatten()).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
        let dt = 0.25 * h;
        let (g, mut f) = star();
        let mut gf = GpuFluid::new(&f, &g).unwrap();
        for _ in 0..steps {
            f.step(dt).unwrap();
            gf.step(dt).unwrap();
        }
        let (u, q) = gf.download().unwrap();
        let (du, dq) = (diff(&f.u, &u), diff(&f.q, &q));
        println!("GF13 SLy star, Cowling, n = {n}, {steps} steps: u {du} of {} differ, q {dq} differ; rho_c {:.6e}", 5 * u.len(), f.central_density());
        assert_eq!((du, dq), (0, 0));
        let (g, f) = star();
        let mut fz = FluidZ4c { grid: g, fluid: f, params: Z4cParams::default(), eps_ko: 0.1 };
        let mut gz = GpuFluidZ4c::new(&fz).unwrap();
        for _ in 0..steps {
            fz.step(dt).unwrap();
            gz.step(dt).unwrap();
        }
        let (u, q) = gz.download_fluid().unwrap();
        let z = gz.download_z4c().unwrap();
        let dz = fz.grid.raw().iter().zip(&z).filter(|(a, b)| a.to_bits() != b.to_bits()).count();
        let (du, dq) = (diff(&fz.fluid.u, &u), diff(&fz.fluid.q, &q));
        println!("GF13 SLy star, coupled to Z4c, n = {n}, {steps} steps: fluid u {du} differ, q {dq} differ; Z4c {dz} of {} differ", z.len());
        assert_eq!((du, dq, dz), (0, 0, 0));
    }

    /// The tabulated EOS at three table spacings.
    pub(crate) mod convergence;
}
