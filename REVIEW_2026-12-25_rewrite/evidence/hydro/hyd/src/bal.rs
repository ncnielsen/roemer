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
pub enum How { Code, Corner4, Fourth, Exact }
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
    fn cell_metric(&self, c: [usize; 3], how: How) -> Metric {
        match how {
            How::Code => self.cf.metric[self.cf.idx(c[0], c[1], c[2])],
            How::Corner4 => unreachable!(),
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
    let vars: Vec<(&str, Var)> = vec![
        ("code (MC, code metric)", Var { cell: How::Code, face: How::Code, rec: MC, riemann: hl }),
        ("MC, exact metric at faces", Var { cell: How::Code, face: How::Exact, rec: MC, riemann: hl }),
        ("MC, exact metric at cells", Var { cell: How::Exact, face: How::Code, rec: MC, riemann: hl }),
        ("MC, exact metric at both", Var { cell: How::Exact, face: How::Exact, rec: MC, riemann: hl }),
        ("MC, 4 corners at faces", Var { cell: How::Code, face: How::Corner4, rec: MC, riemann: hl }),
        ("MC, 4th order at faces", Var { cell: How::Code, face: How::Fourth, rec: MC, riemann: hl }),
        ("MC, 4th order at both", Var { cell: How::Fourth, face: How::Fourth, rec: MC, riemann: hl }),
        ("exact states, code metric", Var { cell: How::Code, face: How::Code, rec: Rec::Exact, riemann: hl }),
        ("exact states, exact metric", Var { cell: How::Exact, face: How::Exact, rec: Rec::Exact, riemann: hl }),
        ("WENO-Z, code metric", Var { cell: How::Code, face: How::Code, rec: WZ, riemann: hl }),
        ("WENO-Z, exact metric", Var { cell: How::Exact, face: How::Exact, rec: WZ, riemann: hl }),
        ("WENO-Z, 4th order at both", Var { cell: How::Fourth, face: How::Fourth, rec: WZ, riemann: hl }),
    ];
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
            println!("{name:28} {} | {}", row.iter().map(|x| format!("{x:+.3e}")).collect::<Vec<_>>().join(" "), ord.join(" "));
        }
    }
}
