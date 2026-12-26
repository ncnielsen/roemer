//! Own Berger-Oliger driver over the program's right-hand side (Z4cGrid::rhs on a periodic box whose outermost three
//! points along each refined axis are overwritten by the band), in 1, 2 or 3 dimensions, with selectable interface schemes.
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::Z4cGrid;
use std::cell::RefCell;

pub const B: usize = 3;

/// A system of equations: fields per point and its right-hand side on a block (the outermost three points along a refined
/// axis are not used).
pub trait Sys {
    fn fields(&self) -> usize;
    fn rhs(&self, u: &[f64], n: [usize; 3], h: f64) -> Vec<f64>;
}

/// phi_t = pi, pi_t = laplacian(phi), fourth order as in Z4cGrid::d2, with its sixth-order dissipation: what the program's
/// right-hand side is for a transverse traceless wave (phi = conformal metric, pi = -2 A)
pub struct Scalar {
    pub eps: f64,
}
impl Sys for Scalar {
    fn fields(&self) -> usize {
        2
    }
    fn rhs(&self, u: &[f64], n: [usize; 3], h: f64) -> Vec<f64> {
        let mut r = vec![0.0; u.len()];
        let st = [n[1] * n[2] * 2, n[2] * 2, 2];
        let rg = |a: usize| if n[a] == 1 { 0..1 } else { B..n[a] - B };
        let (c2, ck) = (1.0 / (12.0 * h * h), self.eps / (64.0 * h));
        for i in rg(0) {
            for j in rg(1) {
                for k in rg(2) {
                    let b = ((i * n[1] + j) * n[2] + k) * 2;
                    let (mut lap, mut d0, mut d1) = (0.0, 0.0, 0.0);
                    for a in 0..3 {
                        if n[a] == 1 {
                            continue;
                        }
                        let s = st[a];
                        lap += -u[b + 2 * s] + 16.0 * u[b + s] - 30.0 * u[b] + 16.0 * u[b - s] - u[b - 2 * s];
                        let ko = |b: usize| u[b + 3 * s] - 6.0 * u[b + 2 * s] + 15.0 * u[b + s] - 20.0 * u[b] + 15.0 * u[b - s] - 6.0 * u[b - 2 * s] + u[b - 3 * s];
                        d0 += ko(b);
                        d1 += ko(b + 1);
                    }
                    r[b] = u[b + 1] + ck * d0;
                    r[b + 1] = c2 * lap + ck * d1;
                }
            }
        }
        r
    }
}

/// the program's right-hand side
pub struct Z4c {
    pub params: Z4cParams,
    pub eps: f64,
    pub grids: RefCell<Vec<Z4cGrid>>,
}
impl Sys for Z4c {
    fn fields(&self) -> usize {
        22
    }
    fn rhs(&self, u: &[f64], n: [usize; 3], h: f64) -> Vec<f64> {
        let mut gs = self.grids.borrow_mut();
        let at = gs.iter().position(|g| g.dims() == n && g.h() == h).unwrap_or_else(|| {
            gs.push(Z4cGrid::new_box(n, h));
            gs.len() - 1
        });
        let g = &mut gs[at];
        g.raw_mut().copy_from_slice(u);
        let mut r = g.rhs(&self.params, self.eps);
        for i in 0..n[0] {
            for j in 0..n[1] {
                for k in 0..n[2] {
                    let i3 = [i, j, k];
                    if (0..3).any(|a| n[a] > 1 && (i3[a] < B || i3[a] >= n[a] - B)) {
                        let b = ((i * n[1] + j) * n[2] + k) * 22;
                        r[b..b + 22].fill(0.0);
                    }
                }
            }
        }
        r
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum T {
    Linear,
    /// the program's scheme: quadratic in time from older, old, new
    Quad,
    /// same data, but the band holds the Runge-Kutta stage values made from the quadratic polynomial's derivatives
    QuadStages,
    Hermite,
    Dense,
    /// stage values from the parent's k1..k4
    Stages,
    Exact,
    ExactStages,
    /// 24 extra points per side, filled once per parent step; no interpolation in time
    Taper,
}

#[derive(Clone, Copy, Debug)]
pub struct Scheme {
    pub t: T,
    pub sp: usize,
    pub margin: usize,
    /// drop the history every so many parent steps (0: never)
    pub reset_every: usize,
}

pub struct Lev {
    pub u: Vec<f64>,
    pub nf: usize,
    pub n: [usize; 3],
    pub h: f64,
    pub x0: [f64; 3],
    pub older: Option<Vec<f64>>,
    pub parent_steps: usize,
}

/// value and three time derivatives, each of `fields` values
pub type Exact<'a> = &'a dyn Fn([f64; 3], f64) -> [Vec<f64>; 4];

impl Lev {
    pub fn new(nf: usize, n: [usize; 3], h: f64, centre: [f64; 3]) -> Self {
        let x0 = std::array::from_fn(|a| centre[a] - 0.5 * (n[a] - 1) as f64 * h);
        Self { u: vec![0.0; n[0] * n[1] * n[2] * nf], nf, n, h, x0, older: None, parent_steps: 0 }
    }
    pub fn x(&self, i: [usize; 3]) -> [f64; 3] {
        std::array::from_fn(|a| self.x0[a] + i[a] as f64 * self.h)
    }
    pub fn base(&self, i: [usize; 3]) -> usize {
        ((i[0] * self.n[1] + i[1]) * self.n[2] + i[2]) * self.nf
    }
    pub fn each(&self, mut f: impl FnMut([usize; 3])) {
        for i in 0..self.n[0] {
            for j in 0..self.n[1] {
                for k in 0..self.n[2] {
                    f([i, j, k]);
                }
            }
        }
    }
    pub fn is_band(&self, i: [usize; 3], w: usize) -> bool {
        (0..3).any(|a| self.n[a] > 1 && (i[a] < w || i[a] >= self.n[a] - w))
    }
    pub fn set(&mut self, e: Exact, t: f64) {
        let mut v = vec![];
        self.each(|i| v.extend_from_slice(&e(self.x(i), t)[0]));
        self.u = v;
    }
}

pub struct PView {
    pub n: [usize; 3],
    pub h: f64,
    pub x0: [f64; 3],
    pub old: Vec<f64>,
    pub new: Vec<f64>,
    pub k: [Vec<f64>; 4],
    pub k1new: Vec<f64>,
    pub dt: f64,
}

fn weights(s: f64, n: usize, sp: usize) -> (usize, Vec<f64>) {
    if n == 1 {
        return (0, vec![1.0]);
    }
    let r = s.round();
    if (s - r).abs() < 1e-7 {
        return (r as usize, vec![1.0]);
    }
    let i0 = (s.floor() as i64 - (sp as i64 / 2 - 1)).clamp(0, n as i64 - sp as i64);
    let w = (0..sp)
        .map(|j| (0..sp).filter(|m| *m != j).map(|m| (s - (i0 + m as i64) as f64) / (j as f64 - m as f64)).product())
        .collect();
    (i0 as usize, w)
}

/// child band (width w) = sum of c_m * (parent state m interpolated in space)
pub fn fill(child: &mut Lev, pv: &PView, terms: &[(f64, &[f64])], sp: usize, w: usize) {
    let nf = child.nf;
    let per_axis: [Vec<(usize, Vec<f64>)>; 3] = std::array::from_fn(|a| (0..child.n[a]).map(|i| if child.n[a] > 1 && pv.n[a] > 1 { weights((child.x0[a] + i as f64 * child.h - pv.x0[a]) / pv.h, pv.n[a], sp) } else { (0, vec![1.0]) }).collect());
    let mut out: Vec<(usize, Vec<f64>)> = vec![];
    child.each(|i| {
        if !child.is_band(i, w) {
            return;
        }
        let st: [&(usize, Vec<f64>); 3] = std::array::from_fn(|a| &per_axis[a][i[a]]);
        let mut v = vec![0.0; nf];
        for (a, wa) in st[0].1.iter().enumerate() {
            for (b, wb) in st[1].1.iter().enumerate() {
                for (c, wc) in st[2].1.iter().enumerate() {
                    let p = (((st[0].0 + a) * pv.n[1] + st[1].0 + b) * pv.n[2] + st[2].0 + c) * nf;
                    let ww = wa * wb * wc;
                    for (cm, s) in terms {
                        let q = ww * cm;
                        for f in 0..nf {
                            v[f] += q * s[p + f];
                        }
                    }
                }
            }
        }
        out.push((child.base(i), v));
    });
    for (b, v) in out {
        child.u[b..b + nf].copy_from_slice(&v);
    }
}

pub fn restrict(parent: &mut Lev, child: &Lev, margin: usize) {
    let mut out: Vec<(usize, usize)> = vec![];
    child.each(|i| {
        if child.is_band(i, margin) {
            return;
        }
        let x = child.x(i);
        let mut p = [0usize; 3];
        for a in 0..3 {
            if child.n[a] == 1 {
                continue;
            }
            let s = (x[a] - parent.x0[a]) / parent.h;
            if (s - s.round()).abs() > 1e-6 {
                return;
            }
            p[a] = s.round() as usize;
        }
        out.push((parent.base(p), child.base(i)));
    });
    let nf = child.nf;
    for (p, b) in out {
        parent.u[p..p + nf].copy_from_slice(&child.u[b..b + nf]);
    }
}

pub struct Run<'a> {
    pub levs: Vec<Lev>,
    pub sc: Scheme,
    pub sys: &'a dyn Sys,
    pub t: f64,
    /// exact solution (value and three time derivatives) for the outer band (None: the outer band keeps its values)
    pub outer: Option<Exact<'a>>,
    pub exact: Option<Exact<'a>>,
}

fn exact_band(lev: &mut Lev, e: Exact, t: f64, dt: f64, stage: usize, consistent: bool) {
    let nf = lev.nf;
    let mut out: Vec<(usize, Vec<f64>)> = vec![];
    let frac = [0.0, 0.5, 0.5, 1.0, 1.0][stage];
    lev.each(|i| {
        if !lev.is_band(i, B) {
            return;
        }
        let x = lev.x(i);
        let v = if !consistent || stage == 0 || stage == 4 {
            e(x, t + frac * dt)[0].clone()
        } else {
            let d = e(x, t);
            let g = |f: usize| match stage {
                1 => d[0][f] + 0.5 * dt * d[1][f],
                2 => d[0][f] + 0.5 * dt * d[1][f] + 0.25 * dt * dt * d[2][f],
                _ => d[0][f] + dt * d[1][f] + 0.5 * dt * dt * d[2][f] + 0.25 * dt * dt * dt * d[3][f],
            };
            (0..nf).map(g).collect()
        };
        out.push((lev.base(i), v));
    });
    for (b, v) in out {
        lev.u[b..b + nf].copy_from_slice(&v);
    }
}

/// coefficients of (older, old, new, K1..K4, K1new) with K = dt k, for the band at `stage` of a fine step starting at chi0
pub fn coefficients(t: T, have_older: bool, chi0: f64, r: f64, stage: usize) -> [f64; 8] {
    let frac = [0.0, 0.5, 0.5, 1.0, 1.0][stage];
    let s = chi0 + frac * r;
    let mut c = [0.0; 8];
    match t {
        T::Quad | T::Linear => {
            if have_older && t == T::Quad {
                c[0] = 0.5 * s * (s - 1.0);
                c[1] = 1.0 - s * s;
                c[2] = 0.5 * s * (s + 1.0);
            } else {
                c[1] = 1.0 - s;
                c[2] = s;
            }
        }
        T::QuadStages => {
            let l = |s: f64| if have_older { [0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0)] } else { [0.0, 1.0 - s, s] };
            if stage == 0 || stage == 4 {
                let v = l(s);
                c[..3].copy_from_slice(&v);
            } else {
                let x = chi0;
                let v = l(x);
                let d1 = if have_older { [x - 0.5, -2.0 * x, x + 0.5] } else { [0.0, -1.0, 1.0] };
                let d2 = if have_older { [1.0, -2.0, 1.0] } else { [0.0; 3] };
                let (a1, a2) = [(0.5 * r, 0.0), (0.5 * r, 0.25 * r * r), (r, 0.5 * r * r)][stage - 1];
                for m in 0..3 {
                    c[m] = v[m] + a1 * d1[m] + a2 * d2[m];
                }
            }
        }
        T::Hermite => {
            let (s2, s3) = (s * s, s * s * s);
            c[1] = 2.0 * s3 - 3.0 * s2 + 1.0;
            c[3] = s3 - 2.0 * s2 + s;
            c[2] = -2.0 * s3 + 3.0 * s2;
            c[7] = s3 - s2;
        }
        T::Dense | T::Stages => {
            // U and the scaled derivatives at x, as coefficients of (K1, K2, K3, K4)
            let a = [-3.0, 2.0, 2.0, -1.0];
            let b = [1.0, -1.0, -1.0, 1.0];
            let u = |x: f64| -> [f64; 4] { std::array::from_fn(|m| (if m == 0 { x } else { 0.0 }) + 0.5 * x * x * a[m] + 2.0 / 3.0 * x * x * x * b[m]) };
            if t == T::Dense || stage == 0 || stage == 4 {
                c[1] = 1.0;
                c[3..7].copy_from_slice(&u(s));
            } else {
                let x = chi0;
                let u0 = u(x);
                let d1: [f64; 4] = std::array::from_fn(|m| (if m == 0 { 1.0 } else { 0.0 }) + x * a[m] + 2.0 * x * x * b[m]);
                let d2: [f64; 4] = std::array::from_fn(|m| a[m] + 4.0 * x * b[m]);
                let d3: [f64; 4] = std::array::from_fn(|m| 4.0 * b[m]);
                let g = [0.0, -4.0, 4.0, 0.0];
                c[1] = 1.0;
                for m in 0..4 {
                    c[3 + m] = u0[m]
                        + match stage {
                            1 => 0.5 * r * d1[m],
                            2 => 0.5 * r * d1[m] + 0.25 * r * r * d2[m] + r * r * r / 16.0 * (d3[m] - g[m]),
                            _ => r * d1[m] + 0.5 * r * r * d2[m] + r * r * r / 8.0 * (d3[m] + g[m]),
                        };
                }
            }
        }
        _ => unreachable!(),
    }
    c
}

impl Run<'_> {
    pub fn step(&mut self, dt: f64) {
        let mut levs = std::mem::take(&mut self.levs);
        self.advance(&mut levs, dt, self.t, None);
        self.levs = levs;
        self.t += dt;
    }

    fn advance(&self, levs: &mut [Lev], dt: f64, t: f64, parent: Option<(&PView, f64)>) {
        let (lev, rest) = levs.split_first_mut().unwrap();
        let sc = self.sc;
        if let (Some((pv, chi0)), T::Taper) = (parent, sc.t) {
            if chi0 == 0.0 {
                fill(lev, pv, &[(1.0, &pv.old)], sc.sp, 24);
            }
        }
        let old = lev.u.clone();
        let older = lev.older.clone();
        let band = |lev: &mut Lev, stage: usize| match parent {
            None => {
                if let Some(e) = self.outer {
                    exact_band(lev, e, t, dt, stage, true);
                }
            }
            Some((pv, chi0)) => match sc.t {
                T::Exact | T::ExactStages => exact_band(lev, self.exact.unwrap(), t, dt, stage, sc.t == T::ExactStages),
                T::Taper => {}
                _ => {
                    let c = coefficients(sc.t, older.is_some(), chi0, 0.5, stage);
                    let empty: Vec<f64> = vec![];
                    let scaled: Vec<(f64, &[f64])> = vec![
                        (c[0], older.as_deref().unwrap_or(&empty)),
                        (c[1], &pv.old),
                        (c[2], &pv.new),
                        (c[3] * pv.dt, &pv.k[0]),
                        (c[4] * pv.dt, &pv.k[1]),
                        (c[5] * pv.dt, &pv.k[2]),
                        (c[6] * pv.dt, &pv.k[3]),
                        (c[7] * pv.dt, &pv.k1new),
                    ];
                    let terms: Vec<(f64, &[f64])> = scaled.into_iter().filter(|(c, s)| *c != 0.0 && !s.is_empty()).collect();
                    fill(lev, pv, &terms, sc.sp, B);
                }
            },
        };
        let rhs = |lev: &Lev| self.sys.rhs(&lev.u, lev.n, lev.h);
        let set = |lev: &mut Lev, k: &[f64], c: f64| lev.u.iter_mut().zip(&old).zip(k).for_each(|((v, y), k)| *v = y + c * k);
        let k1 = rhs(lev);
        set(lev, &k1, 0.5 * dt);
        band(lev, 1);
        let k2 = rhs(lev);
        set(lev, &k2, 0.5 * dt);
        band(lev, 2);
        let k3 = rhs(lev);
        set(lev, &k3, dt);
        band(lev, 3);
        let k4 = rhs(lev);
        lev.u.iter_mut().enumerate().for_each(|(i, v)| *v = old[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
        band(lev, 4);
        if !rest.is_empty() {
            let k1new = if sc.t == T::Hermite { rhs(lev) } else { vec![] };
            let pv = PView { n: lev.n, h: lev.h, x0: lev.x0, old, new: lev.u.clone(), k: [k1, k2, k3, k4], k1new, dt };
            let c = &mut rest[0];
            c.parent_steps += 1;
            if sc.reset_every > 0 && c.parent_steps % sc.reset_every == 0 {
                c.older = None;
            }
            for half in 0..2 {
                self.advance(rest, 0.5 * dt, t + 0.5 * dt * half as f64, Some((&pv, 0.5 * half as f64)));
            }
            rest[0].older = Some(pv.old);
            let margin = if sc.t == T::Taper { 24 + sc.margin } else { sc.margin };
            restrict(lev, &rest[0], margin);
        }
    }
}
