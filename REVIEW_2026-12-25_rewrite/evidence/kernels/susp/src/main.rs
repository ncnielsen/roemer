//! The open suspicions S1-S3, S5: the emulated kernels beside the processor.
use numerical_relativity::hydro::eos::GammaLaw;
use numerical_relativity::hydro::fluid3d::{Atmosphere, Fluid3d};
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::device::{LaunchConfig, PushKernelArg};
use numerical_relativity_gpu::{Gpu, GpuFluid};
fn main() {
    // S1: one cell that has no primitives (or a very cold one) in a uniform gas, one step on the processor and on the emulated card
    let (n, h) = (13, 0.5);
    let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    for u in g.raw_mut().chunks_exact_mut(22) { u.fill(0.0); for f in [0, 1, 4, 6, 18] { u[f] = 1.0; } }
    let c = (n / 2 * n + n / 2) * n + n / 2;
    let d = Atmosphere::default();
    let bad = |d: f64| { let tau = 0.02 * d; [d, 10.0 * (tau + d), 0.0, 0.0, tau] };
    for (what, atm, cell) in [
        ("default", d, bad(5e-7)),
        ("reset_below = Some(0.0)", Atmosphere { reset_below: Some(0.0), ..d }, bad(5e-7)),
        ("reset_below, cold_below = Some(0.0)", Atmosphere { reset_below: Some(0.0), cold_below: Some(0.0), ..d }, bad(5e-7)),
        ("pressure_floor = Some(0.0)", Atmosphere { pressure_floor: Some(0.0), ..d }, [1e-3, 0.0, 0.0, 0.0, 1e-17]),
        ("profile = Some((0.0, 1.0))", Atmosphere { profile: Some((0.0, 1.0)), ..d }, [1e-3, 0.0, 0.0, 0.0, 1e-7]),
    ] {
        let mut f = Fluid3d::new(&g, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_atmosphere(atm), |_| [1e-9, 0.0, 0.0, 0.0, 1e-16]);
        f.u[c] = cell;
        let mut card = match GpuFluid::new(&f, &g) { Ok(c) => c, Err(e) => { println!("S1 {what}: the card refuses: {e}"); continue; } };
        let (a, b) = (f.step(1e-3), card.step(1e-3));
        let (_, qc) = card.download().unwrap();
        let differ = f.q.iter().zip(&qc).filter(|(a, b)| a.iter().zip(b.iter()).any(|(x, y)| x.to_bits() != y.to_bits())).count();
        println!("S1 {what}:\n   processor {:?} q = {:?}\n   card      {:?} q = {:?}\n   cells that differ: {differ} of {}", a.map_err(|e| e.to_string().chars().take(70).collect::<String>()), f.q[c], b.map_err(|e| e.to_string().chars().take(70).collect::<String>()), qc[c], f.q.len());
    }
    // S2, S5: device functions evaluated on given numbers
    let src = concat!("#define F_CHI 0\n#define F_GT 1\n#define F_KHAT 7\n#define F_AT 8\n#define F_THETA 14\n#define F_ALPHA 18\n#define F_BETA 19\n",
        include_str!("<REPO>/gpu/src/eos.cu"), include_str!("<REPO>/gpu/src/fluid.cu"),
        "\nextern \"C\" __global__ void probe_mc(const double* x, double* o, int* flag) { long i = (long)blockIdx.x * blockDim.x + threadIdx.x; if (i > 0) return; for (int k = 0; k < 6; k++) o[k] = fl_mc(x[3*k], x[3*k+1], x[3*k+2]); const long ps[6] = {0, 2146689000L, 2147483646L, 2147483647L, 2147483648L, 4294967296L}; for (int k = 0; k < 6; k++) fl_note_failure(flag + k, ps[k]); }\n");
    let gpu = Gpu::new().unwrap();
    let k = gpu.load(src, &["probe_mc"]).unwrap();
    let nan = f64::NAN;
    let x = [nan, 1.0, 2.0, 1.0, 2.0, nan, 1.0, nan, 2.0, 1.0, 2.0, 4.0, 0.0, f64::INFINITY, 1.0, -0.0, 0.0, -0.0];
    let (xs, mut o, mut fl) = (gpu.stream.clone_htod(&x[..]).unwrap(), gpu.stream.alloc_zeros::<f64>(6).unwrap(), gpu.stream.alloc_zeros::<i32>(6).unwrap());
    let mut b = gpu.stream.launch_builder(&k[0]);
    b.arg(&xs).arg(&mut o).arg(&mut fl);
    unsafe { b.launch(LaunchConfig { grid_dim: (1, 1, 1), block_dim: (1, 1, 1), shared_mem_bytes: 0 }) }.unwrap();
    // (fluid_scheme::mc, copied: it is private)
    let mc = |a: f64, b: f64, c: f64| { let (dl, dr) = (b - a, c - b); if dl * dr <= 0.0 { 0.0 } else { dl.signum() * (2.0 * dl.abs()).min(2.0 * dr.abs()).min(0.5 * (dl + dr).abs()) } };
    let v = gpu.stream.clone_dtoh(&o).unwrap();
    for k in 0..6 { println!("S2 mc({:?}): processor {:?}, kernel {:?}", &x[3 * k..3 * k + 3], mc(x[3 * k], x[3 * k + 1], x[3 * k + 2]), v[k]); }
    let f = gpu.stream.clone_dtoh(&fl).unwrap();
    for (p, s) in [0i64, 2146689000, 2147483646, 2147483647, 2147483648, 4294967296].iter().zip(&f) { println!("S3 failure at point {p}: slot {s}, host reads {:?}", (*s != 0).then(|| (i32::MAX - s) as usize)); }
}
