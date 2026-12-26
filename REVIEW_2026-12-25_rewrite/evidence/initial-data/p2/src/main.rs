//! The run file's finite-difference puncture data (level by level) against the spectral solution, through runner::build
use numerical_relativity::initial_data::punctures::{BowenYork};
use numerical_relativity::initial_data::two_punctures::{SpectralResolution, TwoPunctures};
use numerical_relativity::run::runfile::{parse, InitialDataSpec};
use numerical_relativity::run::runner::build;
use rayon::prelude::*;
use std::time::Instant;
type V = [f64; 3];
fn dist(a: V, b: V) -> f64 { ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt() }

fn main() {
    let path = std::env::args().nth(1).expect("run file");
    let stride: usize = std::env::args().nth(2).and_then(|s| s.parse().ok()).unwrap_or(4);
    let text = std::fs::read_to_string(&path).unwrap();
    let rf = parse(&text).unwrap();
    let ps: Vec<BowenYork> = match &rf.initial_data { InitialDataSpec::Punctures(ps, _) => ps.iter().map(|p| BowenYork { mass: p.mass, position: p.position, momentum: p.momentum, spin: p.spin }).collect(), InitialDataSpec::Xcts(x) => x.black_holes.iter().map(|p| BowenYork { mass: p.mass, position: p.position, momentum: p.momentum, spin: p.spin }).collect(), _ => panic!() };
    let t = Instant::now();
    let tree = build(&rf).unwrap();
    println!("{path}: built in {:.1} s", t.elapsed().as_secs_f64());
    let t = Instant::now();
    let tp = TwoPunctures::solve(&ps, SpectralResolution::default()).unwrap();
    let msum: f64 = ps.iter().map(|p| p.mass).sum();
    let mexact = tp.adm_mass();
    println!("spectral: M_ADM = {mexact:.10} (sum of bare masses {msum}), {:.1} s", t.elapsed().as_secs_f64());
    let psi0 = |x: V| 1.0 + ps.iter().map(|p| p.mass / (2.0 * dist(x, p.position))).sum::<f64>();
    let ntr = 0;
    let _ = ntr;
    println!("level  box  n    h         half     max|du|    mean du    max|u|     du/u at the largest du | mean of (u_FD/u_sp) near the outer face | mass from u at the outer third: FD, spectral");
    for (l, level) in tree.levels.iter().enumerate() {
        for (b, node) in level.iter().enumerate() {
            let (n, h, o) = (node.grid.n(), node.grid.h(), node.origin);
            let idx: Vec<usize> = (0..n * n * n).filter(|p| { let (i, j, k) = (p / (n * n), (p / n) % n, p % n); i % stride == 0 && j % stride == 0 && k % stride == 0 }).collect();
            let v: Vec<(V, f64, f64)> = idx.par_iter().map(|&p| {
                let (i, j, k) = (p / (n * n), (p / n) % n, p % n);
                let y = node.grid.point(i, j, k);
                let x = [y[0] + o[0], y[1] + o[1], y[2] + o[2]];
                let u = node.grid.get(i, j, k, 0).powf(-0.25) - psi0(x);
                (x, u, tp.u(x))
            }).collect();
            // points where psi is large lose digits in u: skip psi0 > 1e3
            let v: Vec<_> = v.into_iter().filter(|(x, _, _)| psi0(*x) < 1e3).collect();
            let m = v.iter().fold((0.0f64, 0.0f64), |m, (_, a, b)| if (a - b).abs() > m.0 { ((a - b).abs(), (a - b) / b) } else { m });
            let mean = v.iter().map(|(_, a, b)| a - b).sum::<f64>() / v.len() as f64;
            let umax = v.iter().fold(0.0f64, |m, (_, _, b)| m.max(b.abs()));
            let half = (n - 1) as f64 / 2.0 * h;
            let outer: Vec<_> = v.iter().filter(|(x, _, _)| (0..3).map(|a| (x[a] - o[a]).abs()).fold(0.0f64, f64::max) > 0.8 * half).collect();
            let ratio = outer.iter().map(|(_, a, b)| a / b).sum::<f64>() / outer.len() as f64;
            // monopole estimate: mean of 2 r u over the outer points
            let mm = |f: &dyn Fn(&(V, f64, f64)) -> f64| msum + outer.iter().map(|q| 2.0 * dist(q.0, o) * f(q)).sum::<f64>() / outer.len() as f64;
            println!("{:>5} {b:>4} {n:>4} {h:<9.5} {half:<8.4} {:<10.2e} {mean:<10.2e} {umax:<10.2e} {:<10.3} | {ratio:<8.4} | {:.6} {:.6}", l + 1, m.0, m.1, mm(&|q| q.1), mm(&|q| q.2));
        }
    }
}
