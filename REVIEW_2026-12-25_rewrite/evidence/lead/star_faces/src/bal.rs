// Residual of the discrete equations on exact data, one cell at a time, with the pieces exchanged one by one.
use crate::star::{exact, Adm};
use numerical_relativity::hydro::eos::{Eos, GammaLaw};
use numerical_relativity::hydro::fluid3d::{Atmosphere, Metric, Prim5, Valencia};
use numerical_relativity::hydro::fluid_cells::CellFluid;
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_scheme::{reconstruct, FluidScheme, Reconstruction, Riemann};
use numerical_relativity::spacetime::z4c::{det, inverse};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum How { Code, Corner4, Fourth, Exact, /// the project's option: four cells along the normal, as the cells have it
 FourCells, /// mean of two cells that sit on points and have the exact metric (the fluid on one level)
 MeanExact, /// four such cells
 FourExact }
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Rec { Scheme(Reconstruction), Exact }
#[derive(Clone, Copy, Debug)]
pub struct Var { pub cell: How, pub face: How, pub rec: Rec, pub riemann: Riemann }
pub struct Patch<'a> {
    pub x0: [f64; 3], pub h: f64, pub adm: &'a dyn Fn([f64; 3]) -> Adm, pub prim: &'a (dyn Fn([f64; 3]) -> Prim5 + Sync),
    pub cf: CellFluid, pub grid: Z4cGrid,
}
pub const N: usize = 14; // points; 13 cells, the centre cell index 6
impl<'a> Patch<'a> {
    pub fn new(x0: [f64; 3], h: f64, adm: &'a (dyn Fn([f64; 3]) -> Adm + Sync), prim: &'a (dyn Fn([f64; 3]) -> Prim5 + Sync), scheme: FluidScheme, rho_atm: f64) -> Self {
        let mut grid = Z4cGrid::new(N, h, Z4cBoundary::Sommerfeld);
        grid.fill_from_adm(|y| adm([x0[0] + y[0], x0[1] + y[1], x0[2] + y[2]]));
        let eos: Eos = GammaLaw { gamma: 2.0 }.into();
        let cf = CellFluid::new(&grid, x0, FluidOptions::new(eos, rho_atm).with_scheme(scheme), |x| prim(x));
        Self { x0, h, adm, prim, cf, grid }
    }
    /// metric from vertex data interpolated with weights along each axis; c: position in vertex units (half-integers or integers)
    fn interp(&self, c2: [usize; 3], order4: bool) -> Metric {
        // c2: twice the vertex index (odd = midway)
        let w1 = |c: usize| -> Vec<(usize, f64)> {
            if c % 2 == 0 { vec![(c / 2, 1.0)] } else if order4 { let i = c / 2; vec![(i - 1, -0.0625), (i, 0.5625), (i + 1, 0.5625), (i + 2, -0.0625)] } else { let i = c / 2; vec![(i, 0.5), (i + 1, 0.5)] }
        };
        let w: [Vec<(usize, f64)>; 3] = std::array::from_fn(|a| w1(c2[a]));
        let mut m = Metric { g: [0.0; 6], gi: [0.0; 6], sqrtg: 0.0, k: [0.0; 6], alpha: 0.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] };
        for &(i, wi) in &w[0] { for &(j, wj) in &w[1] { for &(k, wk) in &w[2] {
            let ww = wi * wj * wk;
            let (g, kk, dg) = self.grid.adm_with_derivatives(i, j, k);
            let (al, dal, be, dbe) = self.grid.gauge_with_derivatives(i, j, k);
            for c in 0..6 { m.g[c] += ww * g[c]; m.k[c] += ww * kk[c]; for a in 0..3 { m.dg[a][c] += ww * dg[a][c]; } }
            m.alpha += ww * al;
            for a in 0..3 { m.beta[a] += ww * be[a]; m.dalpha[a] += ww * dal[a]; for b in 0..3 { m.dbeta[a][b] += ww * dbe[a][b]; } }
        } } }
        m.gi = inverse(&m.g); m.sqrtg = det(&m.g).sqrt();
        m
    }
    fn exact_at(&self, x: [f64; 3]) -> Metric { exact(self.adm, x, 0.01) }
    fn four(m: [Metric; 4]) -> Metric {
        let mid = |f: [f64; 4]| (9.0 * (f[1] + f[2]) - (f[0] + f[3])) / 16.0;
        let chi: [f64; 4] = std::array::from_fn(|k| m[k].sqrtg.powf(-2.0 / 3.0));
        let x = mid(chi);
        let g: [f64; 6] = std::array::from_fn(|c| mid(std::array::from_fn(|k| chi[k] * m[k].g[c])) / x);
        let mut r = Valencia::mean(&m[1], &m[2]);
        r.g = g; r.gi = inverse(&g); r.sqrtg = det(&g).sqrt(); r.alpha = mid(m.map(|m| m.alpha)); r.beta = std::array::from_fn(|i| mid(m.map(|m| m.beta[i])));
        r
    }
    fn exact_cell(&self, c: [usize; 3]) -> Metric { self.exact_at(self.cf.centre_of(self.cf.idx(c[0], c[1], c[2]))) }
    fn cell_metric(&self, c: [usize; 3], how: How) -> Metric {
        match how {
            How::Code => self.cf.metric[self.cf.idx(c[0], c[1], c[2])],
            How::Corner4 | How::FourCells | How::MeanExact | How::FourExact => unreachable!(),
            How::Fourth => self.interp(c.map(|i| 2 * i + 1), true),
            How::Exact => self.exact_at(self.cf.centre_of(self.cf.idx(c[0], c[1], c[2]))),
        }
    }
    fn face_metric(&self, c: [usize; 3], a: usize, v: &Var) -> Metric {
        // the lower face of cell c along a
        let mut b = c; b[a] -= 1;
        match v.face {
            How::Code => Valencia::mean(&self.cf.metric[self.cf.idx(b[0], b[1], b[2])], &self.cf.metric[self.cf.idx(c[0], c[1], c[2])]),
            How::Corner4 | How::Fourth => { let mut c2 = c.map(|i| 2 * i + 1); c2[a] -= 1; self.interp(c2, v.face == How::Fourth) }
            How::Exact => { let mut x = self.cf.centre_of(self.cf.idx(c[0], c[1], c[2])); x[a] -= 0.5 * self.h; self.exact_at(x) }
            How::FourCells => Self::four(std::array::from_fn(|k| { let mut d = c; d[a] = d[a] + k - 2; self.cf.metric[self.cf.idx(d[0], d[1], d[2])] })),
            How::MeanExact => Valencia::mean(&self.exact_cell(b), &self.exact_cell(c)),
            How::FourExact => Self::four(std::array::from_fn(|k| { let mut d = c; d[a] = d[a] + k - 2; self.exact_cell(d) })),
        }
    }
    pub fn flux(&self, c: [usize; 3], a: usize, v: &Var) -> [f64; 5] {
        let m = self.face_metric(c, a, v);
        let (l, r) = match v.rec {
            Rec::Exact => { let mut x = self.cf.centre_of(self.cf.idx(c[0], c[1], c[2])); x[a] -= 0.5 * self.h; let q = (self.prim)(x); (q, q) }
            Rec::Scheme(rec) => {
                let st: [Prim5; 6] = std::array::from_fn(|k| { let mut b = c; b[a] = b[a] + k - 3; self.cf.q[self.cf.idx(b[0], b[1], b[2])] });
                reconstruct(rec, &st, a)
            }
        };
        let eos: Eos = GammaLaw { gamma: 2.0 }.into();
        let val = Atmosphere::default().valencia(&eos, 1e-300);
        // the guard of face_flux_ye
        match v.riemann { Riemann::Hlle => val.hlle(&m, &l, &r, a), Riemann::Hllc => val.hllc(&m, &l, &r, a) }
    }
    pub fn rate(&self, c: [usize; 3], v: &Var) -> ([f64; 5], [f64; 5], Metric) {
        let eos: Eos = GammaLaw { gamma: 2.0 }.into();
        let val = Atmosphere::default().valencia(&eos, 1e-300);
        let m = self.cell_metric(c, v.cell);
        let q = self.cf.q[self.cf.idx(c[0], c[1], c[2])];
        let u = val.to_cons(&m, &q);
        let s = val.source(&m, &q, &u);
        let mut o = s;
        for a in 0..3 {
            let mut d = c; d[a] += 1;
            let (f0, f1) = (self.flux(c, a, v), self.flux(d, a, v));
            for k in 0..5 { o[k] -= (f1[k] - f0[k]) / self.h; }
        }
        (o, u, m)
    }
}
pub const MC: Rec = Rec::Scheme(Reconstruction::Mc);
pub const WZ: Rec = Rec::Scheme(Reconstruction::WenoZ);
pub fn run() {
    let star = crate::star::Star::new(1.28e-3);
    println!("# star: M {:.6} R {:.5} isotropic radius {:.5}", star.t.mass, star.t.radius, star.t.radius_isotropic);
    let adm = |x: [f64; 3]| star.at(x).0;
    let prim = |x: [f64; 3]| star.at(x).1;
    let hl = Riemann::Hlle;
    let mut vars: Vec<(String, Var)> = Vec::new();
    for (n, rec) in [("MC", MC), ("WENO-Z", WZ)] {
        for (what, cell, face) in [
            ("boxes: today", How::Code, How::Code), ("boxes: four cells at faces", How::Code, How::FourCells), ("boxes: 4th order, faces only", How::Code, How::Fourth),
            ("boxes: 4th order, cells only", How::Fourth, How::Code), ("boxes: 4th order, both", How::Fourth, How::Fourth),
            ("one level: today", How::Exact, How::MeanExact), ("one level: four cells", How::Exact, How::FourExact), ("exact metric", How::Exact, How::Exact)] {
            vars.push((format!("{n:6} {what}"), Var { cell, face, rec, riemann: hl }));
        }
    }
    let dirs = [[0.36, 0.48, 0.8], [1.0, 0.0, 0.0], [0.6, 0.0, 0.8], [0.57735026918962576; 3]];
    let hs = [1.0, 0.5, 0.25, 0.125, 0.0625];
    // the crate's own rates against this assembly
    let mut worst = 0.0f64;
    for (scheme, rec) in [(FluidScheme::default(), MC), (FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hlle, positivity: false }, WZ)] {
        for r in [1.0, 4.0, 7.0] {
            let x0 = [0.36 * r, 0.48 * r, 0.8 * r];
            let mut p = Patch::new(x0, 0.25, &adm, &prim, scheme, 1e-300);
            let u = p.cf.u.clone();
            let (k, _) = p.cf.rhs(&u).unwrap();
            let c = p.cf.idx(6, 6, 6);
            let (mine, _, _) = p.rate([6, 6, 6], &Var { cell: How::Code, face: How::Code, rec, riemann: hl });
            let sc = k[c].iter().fold(0.0f64, |m, v| m.max(v.abs()));
            for v in 0..5 { worst = worst.max((k[c][v] - mine[v]).abs() / sc); }
        }
    }
    println!("# own assembly against CellFluid::rhs: largest difference {worst:.1e} of the largest rate");
    // points spread evenly over the ball r < 6.5 (golden angle), the same for every spacing and variant; one part in the middle is left out (weight -> 0)
    let n = 400usize;
    let pts: Vec<[f64; 3]> = (0..n).map(|i| { let u = (i as f64 + 0.5) / n as f64; let r = 0.6 + 5.9 * u.cbrt(); let c = 1.0 - 2.0 * ((i as f64 * 0.6180339887498949) % 1.0); let ph = i as f64 * 2.399963229728653; let s = (1.0 - c * c).sqrt(); [r * s * ph.cos(), r * s * ph.sin(), r * c] }).collect();
    println!("## root mean square over {n} points with 0.6 < r < 6.5 of the force left / weight there; order; ratio to today's way of the same block");
    use rayon::prelude::*;
    let hs3 = [0.5, 0.25, 0.125];
    let mut base: Vec<f64> = vec![0.0; 3];
    for (name, v) in &vars {
        let row: Vec<f64> = hs3.iter().map(|&h| {
            let s: f64 = pts.par_iter().map(|&x0| {
                let adm = |x: [f64; 3]| star.at(x).0; let prim = |x: [f64; 3]| star.at(x).1;
                let p = Patch::new(x0, h, &adm, &prim, FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hlle, positivity: false }, 1e-300);
                let (o, _, _) = p.rate([6, 6, 6], v); let me = p.exact_at(x0); let q = prim(x0);
                let da = (0..3).map(|a| me.dalpha[a].powi(2)).sum::<f64>().sqrt();
                let w = me.sqrtg * (q[0] + 2.0 * q[4]) * da;
                (0..3).map(|a| (o[1 + a] / w).powi(2)).sum::<f64>()
            }).collect::<Vec<f64>>().iter().sum();
            (s / n as f64).sqrt() }).collect();
        if name.contains("today") { base = row.clone(); }
        println!("{name:36} {} | {} | {}", row.iter().map(|x| format!("{x:.3e}")).collect::<Vec<_>>().join(" "), row.windows(2).map(|w| format!("{:5.2}", (w[0] / w[1]).log2())).collect::<Vec<_>>().join(" "),
            row.iter().zip(&base).map(|(a, b)| format!("{:5.3}", a / b)).collect::<Vec<_>>().join(" "));
    }
    for r in [1.0, 2.0, 4.0, 6.0, 7.5] {
        println!("## r = {r}: radial residual force / weight (weight = sqrt(g) rho h |d alpha|), mean over 4 directions; order between spacings");
        for (name, v) in &vars {
            let mut row = Vec::new();
            for &h in &hs {
                let mut acc = 0.0;
                for d in &dirs {
                    let x0 = [d[0] * r, d[1] * r, d[2] * r];
                    let p = Patch::new(x0, h, &adm, &prim, FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hlle, positivity: false }, 1e-300);
                    let (o, _, _) = p.rate([6, 6, 6], v);
                    let me = p.exact_at(x0);
                    let q = prim(x0);
                    let da: f64 = (0..3).map(|a| me.dalpha[a] * d[a]).sum();
                    let w = me.sqrtg * (q[0] + 2.0 * q[4]) * da;
                    acc += (0..3).map(|a| o[1 + a] * d[a]).sum::<f64>() / w / dirs.len() as f64;
                }
                row.push(acc);
            }
            let ord: Vec<String> = row.windows(2).map(|w| format!("{:5.2}", (w[0] / w[1]).abs().log2())).collect();
            println!("{name:36} {} | {}", row.iter().map(|x| format!("{x:+.3e}")).collect::<Vec<_>>().join(" "), ord.join(" "));
        }
    }
}
