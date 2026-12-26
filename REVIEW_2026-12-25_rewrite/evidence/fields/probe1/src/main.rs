use numerical_relativity::fields::{complex_scalar::*, proca::*};
use numerical_relativity::spacetime::matter::*;
use std::collections::BTreeMap;
mod mutate;
mod b;
mod u;
mod t;
mod k;
mod s;
mod m;
mod x;
type Case = BTreeMap<String, Vec<f64>>;
fn read(path: &str) -> Vec<Case> {
    let mut v: Vec<Case> = Vec::new();
    for l in std::fs::read_to_string(path).unwrap().lines() {
        let mut it = l.split_whitespace();
        let k = it.next().unwrap();
        if k == "case" { v.push(Case::new()); continue; }
        v.last_mut().unwrap().insert(k.into(), it.map(|x| x.parse().unwrap()).collect());
    }
    v
}
fn point<'a>(c: &Case, f: &'a [f64]) -> MatterPoint<'a> {
    let g = &c["geo"];
    let mut p = MatterPoint::flat(f);
    p.alpha = g[0]; p.beta = [g[1], g[2], g[3]]; p.gamma.copy_from_slice(&g[4..10]); p.ktr = g[10];
    p
}
fn derivs<'a>(c: &Case, df: &'a [[f64; 3]]) -> MatterDerivs<'a> {
    let g = &c["geo"];
    let mut d = MatterDerivs::flat(df);
    for k in 0..3 { d.dalpha[k] = g[11 + k]; for i in 0..3 { d.dbeta[k][i] = g[14 + 3 * k + i]; } for i in 0..6 { d.dgamma[k][i] = g[23 + 6 * k + i]; } }
    d
}
fn rows(v: &[f64]) -> Vec<[f64; 3]> { v.chunks(3).map(|c| [c[0], c[1], c[2]]).collect() }
fn flat_t(t: &StressEnergy) -> Vec<f64> { let mut v = vec![t.rho]; v.extend(t.s_i); v.extend(t.s_ij); v.push(t.s); v }
#[derive(Default)]
struct Worst(BTreeMap<String, (f64, f64)>);
impl Worst {
    fn add(&mut self, l: &str, got: &[f64], want: &[f64]) {
        assert_eq!(got.len(), want.len(), "{l}");
        let e = self.0.entry(l.into()).or_default();
        for (a, b) in got.iter().zip(want) { e.0 = e.0.max((a - b).abs()); e.1 = e.1.max(b.abs()); }
    }
}
fn all(cases: &[Case]) -> Worst {
    let mut w = Worst::default();
    for c in cases {
        // complex scalar, three potentials
        let (l, s) = (c["cs.par"][0], c["cs.par"][1]);
        for (n, pot) in [("mini", Potential::Mini), ("self", Potential::SelfInteracting { lambda: l }), ("soli", Potential::Solitonic { sigma0: s })] {
            let m = ComplexScalarField::new(pot);
            let (p, df) = (point(c, &c["cs.f"]), rows(&c["cs.d"]));
            let (d, mut o) = (derivs(c, &df), [0.0; 10]);
            let a2 = p.fields[0].powi(2) + p.fields[1].powi(2);
            let (v, vp) = pot.eval(a2);
            m.rhs(&p, &d, &mut o); mutate::complex_rhs(vp, &p, &d, &mut o);
            let mut t = m.stress_energy(&p); mutate::complex_matter(v, &p, &mut t);
            w.add(&format!("complex {n}: rhs"), &o, &c[&format!("cs.rhs.{n}")]);
            w.add(&format!("complex {n}: T"), &flat_t(&t), &c[&format!("cs.T.{n}")]);
        }
        { // real scalar
            let (p, df) = (point(c, &c["rs.f"]), rows(&c["rs.d"]));
            let (d, mut o) = (derivs(c, &df), [0.0; 5]);
            ScalarField.rhs(&p, &d, &mut o); mutate::real_rhs(&p, &d, &mut o);
            let mut t = ScalarField.stress_energy(&p); mutate::real_matter(&p, &mut t);
            w.add("real: rhs", &o, &c["rs.rhs.massless"]); w.add("real: T", &flat_t(&t), &c["rs.T.massless"]);
        }
        { // Maxwell
            let (p, df) = (point(c, &c["mx.f"]), rows(&c["mx.d"]));
            let (d, mut o) = (derivs(c, &df), [0.0; 6]);
            Maxwell.rhs(&p, &d, &mut o);
            w.add("maxwell: rhs", &o, &c["mx.rhs"]); w.add("maxwell: T", &flat_t(&Maxwell.stress_energy(&p)), &c["mx.T"]);
        }
        { // Maxwell with cleaning
            let (al, kap) = (c["geo"][0], c["mc.par"][0]);
            let m = MaxwellCleaning::new(kap);
            let (p, df) = (point(c, &c["mc.f"]), rows(&c["mc.d"]));
            let (d, mut o) = (derivs(c, &df), [0.0; 8]);
            m.rhs(&p, &d, &mut o);
            let mut want = c["mx.rhs"].clone();
            for i in 0..3 { want[i] -= al * c["mc.gradPsi"][i]; want[3 + i] -= al * c["mc.gradphi"][i]; }
            want.push(c["mc.bdPsi"][0] - al * c["mc.divE"][0] - al * kap * p.fields[6]);
            want.push(c["mc.bdPsi"][1] - al * kap * p.fields[7]);
            w.add("cleaning: rhs", &o, &want); w.add("cleaning: T", &flat_t(&m.stress_energy(&p)), &c["mx.T"]);
            let (mut f2, mut df2) = (c["mc.f"].clone(), df.clone());
            let dd = rows(&c["mc.dD"]);
            for i in 0..3 { f2[3 + i] += c["mc.D"][i]; for k in 0..3 { df2[3 + i][k] += dd[i][k]; } }
            let mut o2 = [0.0; 8];
            m.rhs(&point(c, &f2), &derivs(c, &df2), &mut o2);
            w.add("cleaning: d phi with div B", &o2[7..8], &[want[7] - al * c["mc.divD"][0]]);
        }
        { // Proca
            let m = ProcaField::new(c["pr.par"][0], c["pr.par"][1]);
            let (p, df) = (point(c, &c["pr.f"]), rows(&c["pr.d"]));
            let (d, mut o) = (derivs(c, &df), [0.0; 22]);
            m.rhs(&p, &d, &mut o); mutate::proca_rhs(m.kappa, &p, &d, &mut o);
            let mut t = m.stress_energy(&p); mutate::proca_matter(m.mu, &p, &mut t);
            for (n, a, b) in [("Phi", 0, 2), ("a", 2, 8), ("E", 8, 14), ("b", 14, 20), ("Z", 20, 22)] { w.add(&format!("proca: d{n}"), &o[a..b], &c["pr.rhs"][a..b]); }
            w.add("proca: T", &flat_t(&t), &c["pr.T"]);
        }
    }
    w
}
fn main() {
    if std::env::args().nth(1).as_deref() == Some("x") { return x::main(); }
    if std::env::args().nth(1).as_deref() == Some("m") { return m::main(); }
    match std::env::args().nth(1).as_deref() { Some("follow2") => return t::follow2(), Some("u") => return u::main(), Some("long") => return m::long(), Some("follow") => return t::follow(), Some("cost") => return t::cost(), Some("k") => return k::main(), Some("s1") => return s::boson_main(), Some("s2") => return s::proca_main(), Some("p") => return s::parse_main(), _ => {} }
    if std::env::args().nth(1).as_deref() == Some("b") { return b::main(); }
    let cases = read(&std::env::args().nth(1).unwrap());
    mutate::set(0);
    println!("{} random spacetimes with random fields; |code - reference| and |reference|, largest over cases and components", cases.len());
    for (l, (e, s)) in &all(&cases).0 { println!("  {l:<28} {e:9.2e}  of {s:9.3e}   {}", if *e < 1e-12 * s.max(1.0) { "equal" } else { "DIFFERENT" }); }
    println!("control, one wrong term each: blocks where the comparison differs");
    for (k, n) in mutate::PROCA.iter().chain(&mutate::COMPLEX).chain(&mutate::REAL) {
        mutate::set(*k);
        let w = all(&cases);
        let hit: Vec<String> = w.0.iter().filter(|(_, (e, s))| *e > 1e-9 * s.max(1.0)).map(|(l, (e, _))| format!("{l} ({e:.1e})")).collect();
        println!("  {k:>2} {n:<38} {}", if hit.is_empty() { "NOT SEEN".into() } else { hit.join(", ") });
    }
}
