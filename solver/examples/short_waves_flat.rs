//! Short waves trapped in a refined box, on flat space (verification/orbiting-binary/short_waves/PLAN.md, set 1): a burst of
//! narrow pulses in every field near the centre of a coarse box with one refined box, the program's own [`RefinedTree`].
//! Usage: `short_waves_flat OUT H0 N0 N1 EPS T_END [SCALE [KAPPA1 [ETA]]]` (N1 = 0: no refined box; SCALE
//! moves the points measured at, for boxes smaller than ±40 and ±20). Writes a text table: t, then γ̃_xx − 1, γ̃_xy, α − 1,
//! β^x, χ − 1, Γ̃^x, Θ at 24 points with largest coordinate 13 to 15 and 24 with 31 to 33.
use numerical_relativity::analysis::sphere::interpolate;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::{Gauge, Lapse, Shift, Z4cParams, Z4C_FIELDS, Z_ALPHA, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_THETA};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::io::Write;

/// Deterministic numbers in (−1, 1).
fn random(state: &mut u64) -> f64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    (*state >> 33) as f64 / (1u64 << 30) as f64 - 1.0
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let num = |i: usize| a[i].parse::<f64>().expect("a number");
    let (h0, n0, n1, eps, t_end) = (num(2), num(3) as usize, num(4) as usize, num(5), num(6));
    let opt = |i: usize, d: f64| a.get(i).map_or(d, |v| v.parse().expect("a number"));
    let gauge = Gauge { lapse: Lapse::OnePlusLog, shift: Shift::gamma_driver(opt(9, 2.0)) };
    let params = Z4cParams::default().with_damping(opt(8, 0.02), 0.0).with_gauge(gauge);
    let mut seed = 7u64;
    // twelve pulses of width 1 within 3 of the centre: centre and one amplitude for each of the 16 functions
    let pulses: Vec<([f64; 3], [f64; 16])> =
        (0..12).map(|_| (std::array::from_fn(|_| 3.0 * random(&mut seed)), std::array::from_fn(|_| 1e-4 * random(&mut seed)))).collect();
    let adm = |x: [f64; 3]| {
        let mut v = [0.0; 16];
        for (c, amp) in &pulses {
            let g = (-(0..3).map(|i| (x[i] - c[i]).powi(2)).sum::<f64>()).exp();
            v.iter_mut().zip(amp).for_each(|(v, a)| *v += a * g);
        }
        ([1.0 + v[0], v[1], v[2], 1.0 + v[3], v[4], 1.0 + v[5]], [v[6], v[7], v[8], v[9], v[10], v[11]], 1.0 + v[12], [v[13], v[14], v[15]])
    };
    let mut boxes = vec![vec![(Z4cGrid::new(n0, h0, Z4cBoundary::Sommerfeld), [0.0; 3])]];
    if n1 > 0 {
        boxes.push(vec![(Z4cGrid::new(n1, 0.5 * h0, Z4cBoundary::Sommerfeld), [0.0; 3])]);
    }
    let mut tree = RefinedTree::new(boxes).expect("boxes");
    tree.fill_from_adm(adm);
    let points: Vec<[f64; 3]> = (0..48)
        .map(|i| {
            let d: [f64; 3] = std::array::from_fn(|_| random(&mut seed));
            // the larger the largest coordinate, so that every point stays clear of the box's faces
            let r = if i < 24 { 14.0 + random(&mut seed) } else { 32.0 + random(&mut seed) };
            let n = d.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
            d.map(|v| opt(7, 1.0) * r * v / n)
        })
        .collect();
    let fields = [Z_GT, Z_GT + 1, Z_ALPHA, Z_BETA, Z_CHI, Z_GAM, Z_THETA];
    let mut out = std::io::BufWriter::new(std::fs::File::create(&a[1]).expect("OUT"));
    let dt = 0.25 * h0;
    let steps = (t_end / dt).round() as usize;
    for step in 0..=steps {
        write!(out, "{:.4}", step as f64 * dt).expect("write");
        for p in &points {
            let (l, i) = tree.finest_at(*p);
            let g = &tree.levels[l][i].grid;
            for f in fields {
                let flat = if [Z_GT, Z_ALPHA, Z_CHI].contains(&f) { 1.0 } else { 0.0 };
                write!(out, " {:.6e}", interpolate(g.raw(), g.n(), g.h(), Z4C_FIELDS, f, *p).expect("inside") - flat).expect("write");
            }
        }
        writeln!(out).expect("write");
        if step < steps {
            tree.step(dt, &params, eps);
        }
    }
}
