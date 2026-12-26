//! A generalized harmonic tree of three levels on the processor and on the emulated card: with the kernels as they are, and with `long` of 32
//! bits in gh.cu, as NVRTC takes it on Windows (the host uploads its index lists as i64).
use numerical_relativity::spacetime::gh::{tree::GhTree, *};
fn main() {
    let p = GhParams { gamma0: 0.5, ..GhParams::default() };
    let make = || {
        let mut t = GhTree::nested(17, 0.8, 3, [0.0; 3], GhBoundary::Radiative).unwrap();
        t.fill(|x| {
            let mut u = [0.0; 24];
            for (f, v) in [(0, -1.0), (4, 1.0), (7, 1.0), (9, 1.0)] { u[f] = v; }
            let w = 0.05 * (-(x[0] * x[0] + 0.5 * x[1] * x[1] + 0.7 * x[2] * x[2]) / 4.0).exp();
            u[4] += w; u[7] -= w; u[14] = 0.3 * w;
            u
        });
        t
    };
    macro_rules! case { ($what:expr, $krate:ident) => {{
        let (mut cpu, mut back) = (make(), make());
        let mut card = $krate::gh::GpuGhTree::new(&back, &p, 0.1).unwrap();
        for _ in 0..2 { cpu.step(0.2, &p, 0.1); }
        let r = (0..2).try_for_each(|_| card.step(0.2)).and_then(|_| card.download(&mut back));
        print!("{}: {:?};", $what, r);
        for l in 0..3 {
            let (a, b) = (cpu.levels[l][0].grid.raw(), back.levels[l][0].grid.raw());
            let bad = a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
            let worst = a.iter().zip(b).fold(0.0f64, |m, (x, y)| if (x - y).abs() > m || (x - y).is_nan() { (x - y).abs() } else { m });
            print!(" level {l}: {bad} of {} values differ, by up to {worst:.2e};", a.len());
        }
        println!();
    }}; }
    case!("kernels as they are (long: 64 bits)", gpu_as_is);
    case!("long: 32 bits, as on Windows", gpu_long32);
}
