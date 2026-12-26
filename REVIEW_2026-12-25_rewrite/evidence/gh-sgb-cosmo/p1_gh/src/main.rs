// P1: evaluates the crate's point functions on jets given as text; the check itself is in Python (own equations).
use numerical_relativity::spacetime::gh::equations as eq;
use std::io::{Read, Write};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut s = String::new();
    std::fs::File::open(&a[1]).unwrap().read_to_string(&mut s).unwrap();
    let mut out = std::fs::File::create(&a[2]).unwrap();
    for line in s.lines() {
        let v: Vec<f64> = line.split_whitespace().map(|t| t.parse().unwrap()).collect();
        // 8 params, 24 u, 30 dg, 60 ddg, 30 dq, 12 dh
        assert_eq!(v.len(), 8 + 24 + 30 + 60 + 30 + 12);
        let p = eq::GhParams { gamma0: v[0], mu_l: v[1], mu_s: v[2], exponent: v[3], velocity: [v[4], v[5], v[6]] };
        let u = &v[8..32];
        let mut d = eq::GhDerivs::default();
        let mut k = 32;
        for i in 0..3 { for c in 0..10 { d.dg[i][c] = v[k]; k += 1; } }
        for i in 0..6 { for c in 0..10 { d.ddg[i][c] = v[k]; k += 1; } }
        for i in 0..3 { for c in 0..10 { d.dq[i][c] = v[k]; k += 1; } }
        for i in 0..3 { for c in 0..4 { d.dh[i][c] = v[k]; k += 1; } }
        let r = eq::rhs_point(u, &d, &p);
        let c = eq::constraint(u, &d, &p);
        let hs = eq::gauge_source_at(u, &d, &p);
        let line: Vec<String> = r.iter().chain(&c).chain(&hs).map(|x| format!("{x:.17e}")).collect();
        writeln!(out, "{}", line.join(" ")).unwrap();
    }
}
