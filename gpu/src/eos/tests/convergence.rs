//! GF16 convergence (decision D30): the tabulated EOS on the GPU at three table spacings. The tables of the
//! processor's test (`solver/tests/convergence_tabulated_eos.rs`: a cold polytrope plus a thermal part,
//! [`numerical_relativity::convergence::eos_table`]); at its 2000 points (at rest, Y_e of the point passed per launch
//! as the GPU's `gamma`) the device functions give h and c_s² from (ρ, p, Y_e) (the temperature inversion, then
//! ε, χ, κ interpolated) and the recovery: every value is computationally equivalent to the processor's (identical to the last bit), and the errors of
//! ε = h − 1 − p/ρ and of c_s² against the closed form fall at second order.

use super::*;
use numerical_relativity::convergence::{self, EOS_MODEL};

/// The kernel program of the test below.
pub(crate) fn eval_y_program() -> String {
    format!(
        "{EOS_SRC}\n{EVAL_SRC}\nextern \"C\" __global__ void eos_eval_y(const double* in, double* out, const double* ye, int n) {{\n    int i = blockIdx.x * blockDim.x + threadIdx.x;\n    if (i < n) eos_eval_one(ye[i], in + EVAL_IN * i, out + EVAL_OUT * i);\n}}\n"
    )
}

#[test]
fn gpu_tabulated_eos_converges_at_second_order() {
    if !gpu_available() {
        println!("GF16 convergence skipped: no GPU device");
        return;
    }
    let src = eval_y_program();
    let pts = convergence::eos_table_points();
    let mut errs = Vec::new();
    for s in 0..3 {
        let table: &'static _ = Box::leak(Box::new(convergence::eos_table(s)));
        let e = Eos::Tabulated(eos::Tabulated::new(table, 0.1, -1.0));
        let gpu = Gpu::new().unwrap();
        let k = gpu.load(&src, &["eos_set", "eos_eval_y", "eos_set_table"]).unwrap();
        set_eos(&gpu, &k[0], &e).unwrap();
        let _table = set_table(&gpu, &k[2], &e).unwrap();
        // (ρ, p, D, S, τ, p_guess) at rest: D = ρ, S = 0, τ = ρh − p − D
        let xs: Vec<[f64; 6]> = pts
            .iter()
            .map(|&(rho, t, ye)| {
                let (p, _) = EOS_MODEL.p_eps(rho, t, ye);
                let (h, _) = convergence::eos_model_h_cs2(rho, t, ye);
                [rho, p, rho, 0.0, rho * h - p - rho, 0.7 * p]
            })
            .collect();
        let ye: Vec<f64> = pts.iter().map(|p| p.2).collect();
        let flat: Vec<f64> = xs.iter().flatten().copied().collect();
        let din = gpu.stream.clone_htod(&flat).unwrap();
        let dye = gpu.stream.clone_htod(&ye).unwrap();
        let mut dout = gpu.stream.alloc_zeros::<f64>(12 * xs.len()).unwrap();
        let n = xs.len() as i32;
        let mut b = gpu.stream.launch_builder(&k[1]);
        b.arg(&din).arg(&mut dout).arg(&dye).arg(&n);
        unsafe { b.launch(crate::blocks(xs.len())) }.unwrap();
        let out = gpu.stream.clone_dtoh(&dout).unwrap();
        let (mut differ, mut worst) = (0, [0.0f64; 2]);
        for (i, (x, &(rho, t, y))) in xs.iter().zip(&pts).enumerate() {
            let want = eval_rust(&e, y, x);
            differ += (0..12).filter(|&j| want[j].to_bits() != out[12 * i + j].to_bits()).count();
            let (p, eps) = EOS_MODEL.p_eps(rho, t, y);
            let (_, cs2) = convergence::eos_model_h_cs2(rho, t, y);
            let eps_gpu = out[12 * i] - 1.0 - p / rho;
            worst[0] = worst[0].max((eps_gpu / eps - 1.0).abs());
            worst[1] = worst[1].max((out[12 * i + 1] / cs2 - 1.0).abs());
        }
        println!("GF16 convergence, table {s} (d ln rho = {:.4}): {} values on the GPU, {differ} differ from the processor; largest relative error eps {:.2e}, c_s^2 {:.2e}", 9.21 / (64 << s) as f64, 12 * xs.len(), worst[0], worst[1]);
        assert_eq!(differ, 0);
        errs.push(worst);
    }
    for q in 0..2 {
        let orders: Vec<f64> = errs.windows(2).map(|w| (w[0][q] / w[1][q]).log2()).collect();
        println!("GF16 convergence, {}: orders {:.2}, {:.2} (expected 2)", ["eps(rho, p, Ye)", "c_s^2(rho, p, Ye)"][q], orders[0], orders[1]);
        for o in orders {
            assert!((1.8..2.3).contains(&o), "order {o:.2}, expected 2");
        }
    }
}
