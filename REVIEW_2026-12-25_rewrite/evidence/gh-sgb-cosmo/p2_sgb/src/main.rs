// P2: evaluates the crate's sGB point functions on jets given as text; the check is in Python (own equations).
// line: a_tilde a_hat kappa rho b1 b2, g(16), dg[c][a][b](64), ddg[c][d][a][b](256), dphi(4), ddphi(16), hh(4), dh[c][a](16)
// out: x(11), C(4), GB and Ricci scalar with x put into ddg (if solved) , then GB and R of the jet as given
use numerical_relativity::spacetime::sgb::equations as eq;
use std::io::{Read, Write};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut s = String::new();
    std::fs::File::open(&a[1]).unwrap().read_to_string(&mut s).unwrap();
    let mut out = std::fs::File::create(&a[2]).unwrap();
    for line in s.lines() {
        let v: Vec<f64> = line.split_whitespace().map(|t| t.parse().unwrap()).collect();
        let mut it = v.iter().copied();
        let mut nx = || it.next().unwrap();
        let p = eq::MghParams { a_tilde: nx(), a_hat: nx(), kappa: nx(), rho: nx() };
        let (b1, b2) = (nx(), nx());
        let mut j = eq::Jet { g: [[0.0; 4]; 4], dg: [[[0.0; 4]; 4]; 4], ddg: [[[[0.0; 4]; 4]; 4]; 4], dphi: [0.0; 4], ddphi: [[0.0; 4]; 4], hh: [0.0; 4], dh: [[0.0; 4]; 4] };
        for a in 0..4 { for b in 0..4 { j.g[a][b] = nx(); } }
        for c in 0..4 { for a in 0..4 { for b in 0..4 { j.dg[c][a][b] = nx(); } } }
        for c in 0..4 { for d in 0..4 { for a in 0..4 { for b in 0..4 { j.ddg[c][d][a][b] = nx(); } } } }
        for a in 0..4 { j.dphi[a] = nx(); }
        for a in 0..4 { for b in 0..4 { j.ddphi[a][b] = nx(); } }
        for a in 0..4 { j.hh[a] = nx(); }
        for c in 0..4 { for a in 0..4 { j.dh[c][a] = nx(); } }
        assert!(it.next().is_none());
        let given = eq::curvature(&j);
        let x = eq::second_time_derivatives(&j, b1, b2, &p).unwrap_or([f64::NAN; 11]);
        let c = eq::system(&j, b1, b2, &p).constraint;
        let gb = given.gauss_bonnet().0;
        let r: Vec<String> = x.iter().chain(&c).chain(&[gb, given.r]).map(|x| format!("{x:.17e}")).collect();
        writeln!(out, "{}", r.join(" ")).unwrap();
    }
}
