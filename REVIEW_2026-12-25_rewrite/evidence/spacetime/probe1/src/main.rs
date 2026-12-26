//! Point-wise probe: reads cases from a text file and prints the 22 rates of the code's right-hand sides.
//! Line: formulation lapse shift eta coef(0.75|1) k1 k2 divide(0|1) ricci(evolved|from-metric) then
//! u[22] dchi[3] ddchi[9] dgt[3][6] ddgt[9][6] dkhat[3] dtheta[3] dgam[3][3] dalpha[3] ddalpha[9] dbeta[3][3] ddbeta[9][3] adv[22] rho s_i[3] s_ij[6] s
use numerical_relativity::spacetime::z4c::*;
use std::io::{BufRead, Write};
fn main() {
    let path = std::env::args().nth(1).expect("file");
    let f = std::io::BufReader::new(std::fs::File::open(path).unwrap());
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for line in f.lines() {
        let line = line.unwrap();
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.is_empty() { continue; }
        let num = |i: usize| -> f64 { t[i].parse().unwrap() };
        let lapse = Lapse::parse(t[1]).unwrap();
        let coef = if num(4) == 1.0 { DriverCoefficient::One } else { DriverCoefficient::ThreeQuarters };
        let shift = match t[2] { "gamma" => Shift::GammaDriver { eta: num(3), coefficient: coef }, "harmonic" => Shift::Harmonic, "frozen" => Shift::Frozen, _ => panic!() };
        let general = t[0] == "sc10"; // the (s, c) = (1, 0) system through z4_sc_rhs
        let form = if general { Formulation::Z4c } else { Formulation::parse(t[0]).unwrap() };
        let p = Z4cParams::default().with_formulation(form).with_damping(num(5), num(6)).with_damping_divided_by_lapse(num(7) == 1.0)
            .with_gauge(Gauge { lapse, shift }).with_ricci_gamma(RicciGamma::parse(t[8]).unwrap());
        let v: Vec<f64> = t[9..].iter().map(|s| s.parse().unwrap()).collect();
        let mut q = 0usize;
        let mut take = |n: usize| -> Vec<f64> { let r = v[q..q + n].to_vec(); q += n; r };
        let u: [f64; 22] = take(22).try_into().unwrap();
        let mut d = Z4cDerivs::default();
        d.dchi = take(3).try_into().unwrap();
        d.ddchi = take(9).try_into().unwrap();
        for k in 0..3 { d.dgt[k] = take(6).try_into().unwrap(); }
        for k in 0..9 { d.ddgt[k] = take(6).try_into().unwrap(); }
        d.dkhat = take(3).try_into().unwrap();
        d.dtheta = take(3).try_into().unwrap();
        for k in 0..3 { d.dgam[k] = take(3).try_into().unwrap(); }
        d.dalpha = take(3).try_into().unwrap();
        d.ddalpha = take(9).try_into().unwrap();
        for k in 0..3 { d.dbeta[k] = take(3).try_into().unwrap(); }
        for k in 0..9 { d.ddbeta[k] = take(3).try_into().unwrap(); }
        let adv: [f64; 22] = take(22).try_into().unwrap();
        let mut m = Z4cMatter::default();
        m.rho = take(1)[0];
        m.s_i = take(3).try_into().unwrap();
        m.s_ij = take(6).try_into().unwrap();
        m.s = take(1)[0];
        let r = if general { z4_sc_rhs(&u, &d, &adv, &m, &p) } else { z4c_rhs(&u, &d, &adv, &m, &p) };
        for x in r { write!(out, "{:.17e} ", x).unwrap(); }
        writeln!(out).unwrap();
    }
}
