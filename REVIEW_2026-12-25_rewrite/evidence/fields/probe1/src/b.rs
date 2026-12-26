use numerical_relativity::fields::{complex_scalar::*, proca::*};
use numerical_relativity::spacetime::matter::*;
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;
const N: usize = 16;
const A: f64 = 1e-6;
fn grid(m: Arc<dyn Matter>, h: f64, f: &dyn Fn(f64, &mut [f64])) -> Z4cGrid {
    let nm = m.field_names().len();
    let mut g = Z4cGrid::new_with_matter(N, h, Z4cBoundary::Periodic, m);
    g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    for ix in 0..N { for iy in 0..N { for iz in 0..N {
        let b = g.index(ix, iy, iz) + Z4C_FIELDS;
        f(2.0 * std::f64::consts::PI * ix as f64 / N as f64, &mut g.raw_mut()[b..b + nm]);
    } } }
    g
}
fn at(g: &Z4cGrid, ix: usize, f: usize) -> f64 { g.get(ix % N, 3, 5, Z4C_FIELDS + f) }
fn dx(g: &Z4cGrid, ix: usize, f: usize, h: f64) -> f64 { (8.0 * (at(g, ix + 1, f) - at(g, ix + N - 1, f)) - (at(g, ix + 2, f) - at(g, ix + N - 2, f))) / (12.0 * h) }
type Field = Box<dyn Fn(f64, &mut [f64])>;
type Con = Box<dyn Fn(&Z4cGrid) -> f64>;
pub fn main() {
    let h = 0.5;
    let kh = 2.0 * std::f64::consts::PI / N as f64;
    let k = (8.0 * kh.sin() - (2.0 * kh).sin()) / (6.0 * h);
    let p = Z4cParams::default();
    let set = |i: usize| -> Field { Box::new(move |x, u| u[i] = A * x.sin()) };
    let cases: Vec<(&str, Arc<dyn Matter>, Field, Con, Option<(f64, f64)>)> = vec![
        ("real scalar: Psi - grad phi", Arc::new(ScalarField), set(2), Box::new(move |g| at(g, 4, 2) - dx(g, 4, 0, h)), None),
        ("complex scalar: Psi - grad phi", Arc::new(ComplexScalarField::new(Potential::Mini)), set(4), Box::new(move |g| at(g, 4, 4) - dx(g, 4, 0, h)), None),
        ("Maxwell: div E", Arc::new(Maxwell), set(0), Box::new(move |g| dx(g, 0, 0, h)), None),
        ("Maxwell: div B", Arc::new(Maxwell), set(3), Box::new(move |g| dx(g, 0, 3, h)), None),
        ("cleaning, kappa 1: div E", Arc::new(MaxwellCleaning::new(1.0)), set(0), Box::new(move |g| dx(g, 0, 0, h)), Some((0.0, 1.0))),
        ("cleaning, kappa 1: div B", Arc::new(MaxwellCleaning::new(1.0)), set(3), Box::new(move |g| dx(g, 0, 3, h)), Some((0.0, 1.0))),
        ("Proca, mu 0.8 kappa 1: Gauss", Arc::new(ProcaField::new(0.8, 1.0)), set(8), Box::new(move |g| dx(g, 0, 8, h) + 0.64 * at(g, 0, 0)), Some((0.8, 1.0))),
        ("Proca, mu 0.8 kappa 1: b - curl a", Arc::new(ProcaField::new(0.8, 1.0)), set(16), Box::new(move |g| at(g, 4, 16) - dx(g, 4, 3, h)), None),
    ];
    println!("constraint C(t)/C(0) of one violating wave on flat space, no dissipation; second line: telegraph equation");
    for (n, m, f, c, tele) in cases {
        let mut g = grid(m, h, &*f);
        let c0 = c(&g);
        let (mut a, mut b) = (String::new(), String::new());
        for s in 0..=80 {
            let t = s as f64 * 0.25 * h;
            if s % 16 == 0 {
                a += &format!(" {:9.5}", c(&g) / c0);
                if let Some((mu, kap)) = tele { let w = f64::sqrt(k * k + mu * mu - 0.25 * kap * kap); b += &format!(" {:9.5}", (-0.5 * kap * t).exp() * ((w * t).cos() + 0.5 * kap / w * (w * t).sin())); }
            }
            g.step_rk4(0.25 * h, &p, 0.0);
        }
        println!("  {n:<34}{a}"); if !b.is_empty() { println!("  {:<34}{b}", "    exact"); }
    }
    println!("growth of the largest field value per step at dt = 0.25 h, small wave on flat space, dissipation 0.1, 24 steps");
    for h in [4.0, 6.0, 8.0, 9.0, 10.0, 10.5, 11.0, 11.5, 12.0, 16.0] {
        let mut s = String::new();
        for (m, i) in [(Arc::new(ComplexScalarField::new(Potential::Mini)) as Arc<dyn Matter>, 0usize), (Arc::new(ProcaField::new(1.0, 1.0)), 3), (Arc::new(ProcaField::new(1.0, 1.0)), 8), (Arc::new(ProcaField::new(1.0, 0.1)), 8)] {
            let nm = m.field_names().len();
            let mut g = grid(m, h, &*set(i));
            let big = |g: &Z4cGrid| { let mut b = 0.0f64; for ix in 0..N { for f in 0..nm { b = b.max(at(g, ix, f).abs()); } } b };
            let mut v = Vec::new();
            for _ in 0..24 { g.step_rk4(0.25 * h, &p, 0.1); v.push(big(&g)); }
            s += &format!(" {:8.3}", (v[23] / v[11]).powf(1.0 / 12.0));
        }
        println!("  h = {h:5.1}  mu dt = {:5.2}   complex scalar, Proca wave, Proca Gauss mode (kappa 1), (kappa 0.1): {s}", 0.25 * h);
    }
}
