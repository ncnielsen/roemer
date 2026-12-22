//! Which points of the excision closure carry a growing field? One box round a Kerr hole, the outer band fixed, the Proca field from
//! a Gaussian blob. Every EVERY M, per class of evolved point inside Kerr radius 1.5M, the rms of the Gauss-constraint field Z and of
//! all Proca fields:
//!
//! - `bad`: time derivatives copied along a grid direction s that is not one-way, 2H (l·ŝ)² ≤ 1 (l: Kerr's ingoing null direction);
//! - `copied`: the other copied points;
//! - `full`: points with centred stencils.
//!
//! and where |Z| is largest among them (class, Kerr r, cos θ).
//!
//!     superradiance_closure SPIN H POINTS R_EX DISSIPATION T_END EVERY
//!
//! SR_KAPPA: the damping of the Gauss constraint (1). SR_DAMP=SIGMA,R_D: after every step the Proca fields at Kerr radius r < R_D are multiplied by e^{−σ w(r) dt}, w = 1 below R_D − 0.1M and
//! falling as cos² to 0 at R_D (a test: inside the horizon nothing reaches the outside).
use numerical_relativity::fields::proca::{ProcaField, P_FIELDS, P_Z};
use numerical_relativity::fields::superradiance::{blob, flat, ProcaKernel, NF};
use numerical_relativity::spacetime::gh::data::KerrSchild;
use numerical_relativity::spacetime::gh::grid::GhBoundary;
use numerical_relativity::spacetime::gh::tree::GhTree;
use numerical_relativity::spacetime::gh::Excision;

fn kerr_r(x: [f64; 3], a: f64) -> f64 {
    let b = x[0] * x[0] + x[1] * x[1] + x[2] * x[2] - a * a;
    (0.5 * b + (0.25 * b * b + a * a * x[2] * x[2]).sqrt()).sqrt()
}

/// 2H (l·ŝ)² − 1 at x for the grid direction s.
pub fn one_way(x: [f64; 3], a: f64, s: [i64; 3]) -> f64 {
    let r = kerr_r(x, a);
    let w = r * r + a * a;
    let l = [(r * x[0] + a * x[1]) / w, (r * x[1] - a * x[0]) / w, x[2] / r];
    let n = ((s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) as f64).sqrt();
    let c = (0..3).map(|q| l[q] * s[q] as f64).sum::<f64>() / n;
    let h = r * r * r / (r * r * r * r + a * a * x[2] * x[2]);
    2.0 * h * c * c - 1.0
}

fn main() {
    let v: Vec<f64> = std::env::args().skip(1).map(|s| s.parse().unwrap()).collect();
    assert_eq!(v.len(), 7, "superradiance_closure SPIN H POINTS R_EX DISSIPATION T_END EVERY");
    let (spin, h, n, rex, ko, t_end, every) = (v[0], v[1], v[2] as usize, v[3], v[4], v[5], v[6]);
    let ks = KerrSchild { mass: 1.0, spin, position: [0.0; 3], velocity: [0.0; 3] };
    let mut t = GhTree::nested_with(n, h, 1, [0.0; 3], GhBoundary::Fixed, &flat()).unwrap();
    t.fill_with(|x, u| blob(&ks, [1.4, 0.5, 0.4], 0.35, x, u));
    let g = &mut t.levels[0][0].grid;
    g.set_copy_reach(3).unwrap();
    let ex = Excision::spheroid([0.0; 3], rex, spin);
    g.set_excision(Some(ex)).unwrap();
    // class of every point: 0 bad, 1 copied, 2 full, 3 not counted
    let mut class = vec![3u8; g.npts()];
    for p in 0..g.npts() {
        let x = g.point(p / (n * n), (p / n) % n, p % n);
        if g.active(p) && kerr_r(x, spin) < 1.5 {
            class[p] = 2;
        }
    }
    let mut counts = [0usize; 3];
    for c in g.copy_list() {
        let p = c.point;
        let x = g.point(p / (n * n), (p / n) % n, p % n);
        let s = ex.upstream(x).unwrap();
        class[p] = if one_way(x, spin, s) <= 0.0 { 0 } else { 1 };
    }
    for c in &class {
        if *c < 3 {
            counts[*c as usize] += 1;
        }
    }
    println!("# points: bad {} copied {} full {} (inside Kerr r 1.5M)", counts[0], counts[1], counts[2]);
    let k = ProcaKernel(ProcaField::new(0.4, std::env::var("SR_KAPPA").map_or(1.0, |v| v.parse().unwrap())));
    let dt = 0.25 * h;
    let each = (every / dt).round() as usize;
    let damp: Option<Vec<f64>> = std::env::var("SR_DAMP").ok().map(|v| v.split(',').map(|x| x.parse().unwrap()).collect());
    let factor: Vec<f64> = (0..g.npts())
        .map(|p| {
            let Some(d) = &damp else { return 1.0 };
            let r = kerr_r(g.point(p / (n * n), (p / n) % n, p % n), spin);
            let w = if r < d[1] - 0.1 { 1.0 } else if r < d[1] { (0.5 * std::f64::consts::PI * (r - d[1] + 0.1) / 0.1).cos().powi(2) } else { 0.0 };
            (-d[0] * w * dt).exp()
        })
        .collect();
    for st in 1..=(t_end / dt).round() as usize {
        g.step_kernel_with(dt, &k, ko, |_, _| {});
        if damp.is_some() {
            for (u, f) in g.raw_mut().chunks_mut(NF).zip(&factor) {
                if *f < 1.0 {
                    u[..P_FIELDS].iter_mut().for_each(|v| *v *= f);
                }
            }
        }
        if st % each != 0 {
            continue;
        }
        let (mut z2, mut f2) = ([0.0f64; 3], [0.0f64; 3]);
        let (mut m, mut at) = (0.0f64, 0usize);
        for (p, u) in g.raw().chunks(NF).enumerate() {
            let c = class[p];
            if c == 3 {
                continue;
            }
            let z = u[P_Z] * u[P_Z] + u[P_Z + 1] * u[P_Z + 1];
            z2[c as usize] += z;
            f2[c as usize] += u[..P_FIELDS].iter().map(|v| v * v).sum::<f64>();
            if z.sqrt() > m || z.is_nan() {
                (m, at) = (z.sqrt(), p);
            }
        }
        let x = g.point(at / (n * n), (at / n) % n, at % n);
        let r = kerr_r(x, spin);
        print!("t {:6.1}", st as f64 * dt);
        for (name, c) in [("bad", 0), ("copied", 1), ("full", 2)] {
            let k = counts[c].max(1) as f64;
            print!(" | {name} Z {:.3e} all {:.3e}", (z2[c] / k).sqrt(), (f2[c] / k).sqrt());
        }
        println!(" | max Z {m:.2e} in {} r {r:.3} cos {:.2} ({:.3},{:.3},{:.3})", ["bad", "copied", "full"][class[at] as usize], x[2] / r, x[0], x[1], x[2]);
    }
}
