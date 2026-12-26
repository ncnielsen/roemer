//! One stepper for every system on a tree of boxes: the time step is a list of operations (data), made once per
//! layout, executed by one executor and checked by one checker. Physics is behind `Physics` (three functions).
use numerical_relativity::analysis::sphere::axis_stencil;
use rayon::prelude::*;

pub const BAND: usize = 3;
pub const MARGIN: usize = 6; // restriction keeps this distance from the child's edge

/// A cubic box; parents come before their children in `Layout::boxes`.
#[derive(Clone, Debug)]
pub struct Geom { pub n: usize, pub h: f64, pub origin: [f64; 3], pub parent: Option<usize> }

#[derive(Clone, Debug)]
pub struct Layout { pub boxes: Vec<Geom> }

impl Layout {
    pub fn children(&self, b: usize) -> Vec<usize> {
        (0..self.boxes.len()).filter(|&c| self.boxes[c].parent == Some(b)).collect()
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Op {
    /// Y0 takes the state (by exchange of buffers).
    Begin { b: usize },
    /// K[k] = du/dt of Y0 (first stage) or U.
    Rhs { b: usize, k: usize, of_y0: bool },
    /// U = Y0 + c K[k].
    Stage { b: usize, k: usize, c: f64 },
    /// U = Y0 + dt/6 (K0 + 2 K1 + 2 K2 + K3).
    Finish { b: usize, dt: f64 },
    /// The band of U from the parent at the fraction `s` of the parent's step.
    Band { b: usize, s: f64, history: bool },
    EndStep { b: usize },
    /// The parent's U takes the child's values.
    Restrict { b: usize },
    /// Y0 becomes the older state for the children's interpolation in time (by exchange of buffers).
    Retire { b: usize },
}

/// Berger-Oliger with RK4. `history[b]`: box b's parent still has its state of one parent step ago (updated).
pub fn plan(l: &Layout, history: &mut [bool], dt: f64) -> Vec<Op> {
    fn advance(l: &Layout, history: &mut [bool], b: usize, dt: f64, within: Option<(f64, f64)>, ops: &mut Vec<Op>) {
        let known = history[b];
        let band = |frac: f64, ops: &mut Vec<Op>| if let Some((s0, ds)) = within { ops.push(Op::Band { b, s: s0 + frac * ds, history: known }) };
        ops.push(Op::Begin { b });
        for (k, (c, frac)) in [(0.5 * dt, 0.5), (0.5 * dt, 0.5), (dt, 1.0)].into_iter().enumerate() {
            ops.push(Op::Rhs { b, k, of_y0: k == 0 });
            ops.push(Op::Stage { b, k, c });
            band(frac, ops);
        }
        ops.push(Op::Rhs { b, k: 3, of_y0: false });
        ops.push(Op::Finish { b, dt });
        band(1.0, ops);
        ops.push(Op::EndStep { b });
        let kids = l.children(b);
        for &c in &kids {
            for half in 0..2 {
                advance(l, history, c, 0.5 * dt, Some((0.5 * half as f64, 0.5)), ops);
            }
        }
        for &c in &kids {
            ops.push(Op::Restrict { b: c });
        }
        if !kids.is_empty() {
            ops.push(Op::Retire { b });
            kids.iter().for_each(|&c| history[c] = true);
        }
    }
    let mut ops = Vec::new();
    advance(l, history, 0, dt, None, &mut ops);
    ops
}

/// What a system of equations must give the stepper.
pub trait Physics: Sync {
    fn fields(&self) -> usize;
    fn rhs(&self, b: usize, u: &[f64]) -> Vec<f64>;
    fn end_step(&self, b: usize, u: &mut [f64]);
}

#[derive(Default)]
struct Data { u: Vec<f64>, y0: Vec<f64>, k: [Vec<f64>; 4], older: Vec<f64> }

/// Points of a band with their interpolation from the parent: one weight table per axis, shared by all fields and states.
struct BandPlan { points: Vec<[usize; 3]>, axis: [Vec<Option<(usize, [f64; 4])>>; 3] }

pub struct Stepper<'a, P: Physics> { pub layout: Layout, physics: &'a P, data: Vec<Data>, bands: Vec<BandPlan>, pub history: Vec<bool> }

fn coord(g: &Geom, i: usize) -> f64 { (i as f64 - (g.n - 1) as f64 / 2.0) * g.h }

/// The parent's index under child index 0, per axis.
fn offset(l: &Layout, b: usize) -> [usize; 3] {
    let (c, p) = (&l.boxes[b], &l.boxes[l.boxes[b].parent.expect("child")]);
    std::array::from_fn(|a| (((p.n - 1) / 2) as i64 + ((c.origin[a] - p.origin[a]) / p.h).round() as i64 - ((c.n - 1) / 4) as i64) as usize)
}

fn band_points(n: usize) -> Vec<[usize; 3]> {
    let e = |i: usize| i < BAND || i >= n - BAND;
    (0..n * n * n).map(|p| [p / (n * n), p / n % n, p % n]).filter(|c| c.iter().any(|&i| e(i))).collect()
}

fn axis_tables(l: &Layout, b: usize) -> [Vec<Option<(usize, [f64; 4])>>; 3] {
    let (c, p) = (&l.boxes[b], &l.boxes[l.boxes[b].parent.expect("child")]);
    std::array::from_fn(|a| (0..c.n).map(|i| axis_stencil(coord(c, i) + (c.origin[a] - p.origin[a]), p.n, p.h)).collect())
}

impl<'a, P: Physics> Stepper<'a, P> {
    pub fn new(layout: Layout, states: Vec<Vec<f64>>, physics: &'a P) -> Self {
        let bands = (0..layout.boxes.len()).map(|b| if layout.boxes[b].parent.is_some() { BandPlan { points: band_points(layout.boxes[b].n), axis: axis_tables(&layout, b) } } else { BandPlan { points: Vec::new(), axis: Default::default() } }).collect();
        let history = vec![false; layout.boxes.len()];
        Self { data: states.into_iter().map(|u| Data { y0: vec![0.0; u.len()], u, ..Default::default() }).collect(), layout, physics, bands, history }
    }
    pub fn state(&self, b: usize) -> &[f64] { &self.data[b].u }

    pub fn step(&mut self, dt: f64) {
        for op in plan(&self.layout, &mut self.history, dt) { self.run(op); }
    }

    pub fn run(&mut self, op: Op) {
        const CHUNK: usize = 1 << 14;
        match op {
            Op::Begin { b } => { let d = &mut self.data[b]; std::mem::swap(&mut d.u, &mut d.y0); }
            Op::Rhs { b, k, of_y0 } => { let d = &mut self.data[b]; d.k[k] = self.physics.rhs(b, if of_y0 { &d.y0 } else { &d.u }); }
            Op::Stage { b, k, c } => {
                let Data { u, y0, k: ks, .. } = &mut self.data[b];
                u.par_chunks_mut(CHUNK).zip(y0.par_chunks(CHUNK)).zip(ks[k].par_chunks(CHUNK)).for_each(|((u, y), k)| for i in 0..u.len() { u[i] = y[i] + c * k[i]; });
            }
            Op::Finish { b, dt } => {
                let Data { u, y0, k: [k0, k1, k2, k3], .. } = &mut self.data[b];
                u.par_chunks_mut(CHUNK).enumerate().for_each(|(j, u)| {
                    let r = j * CHUNK..j * CHUNK + u.len();
                    let (y, a, b, c, d) = (&y0[r.clone()], &k0[r.clone()], &k1[r.clone()], &k2[r.clone()], &k3[r]);
                    for i in 0..u.len() { u[i] = y[i] + dt / 6.0 * (a[i] + 2.0 * b[i] + 2.0 * c[i] + d[i]); }
                });
            }
            Op::Band { b, s, history } => self.band(b, s, history),
            Op::EndStep { b } => self.physics.end_step(b, &mut self.data[b].u),
            Op::Restrict { b } => {
                let p = self.layout.boxes[b].parent.expect("child");
                let (off, nc, np, nf) = (offset(&self.layout, b), self.layout.boxes[b].n, self.layout.boxes[p].n, self.physics.fields());
                let (lo, hi) = self.data.split_at_mut(b);
                let (pu, cu) = (&mut lo[p].u, &hi[0].u);
                pu.par_chunks_mut(np * np * nf).enumerate().for_each(|(px, plane)| {
                    let Some(cx) = px.checked_sub(off[0]).map(|i| 2 * i).filter(|i| (MARGIN..nc - MARGIN).contains(i)) else { return };
                    for cy in (MARGIN..nc - MARGIN).step_by(2) { for cz in (MARGIN..nc - MARGIN).step_by(2) {
                        let (q, c) = (((off[1] + cy / 2) * np + off[2] + cz / 2) * nf, ((cx * nc + cy) * nc + cz) * nf);
                        plane[q..q + nf].copy_from_slice(&cu[c..c + nf]);
                    } }
                });
            }
            Op::Retire { b } => { let d = &mut self.data[b]; std::mem::swap(&mut d.older, &mut d.y0); if d.y0.is_empty() { d.y0 = vec![0.0; d.u.len()]; } }
        }
    }

    fn band(&mut self, b: usize, s: f64, history: bool) {
        let p = self.layout.boxes[b].parent.expect("child");
        let (nc, np, nf) = (self.layout.boxes[b].n, self.layout.boxes[p].n, self.physics.fields());
        let plan = &self.bands[b];
        let (lo, hi) = self.data.split_at_mut(b);
        let (parent, child) = (&lo[p], &mut hi[0].u);
        // the same weights and the same order of operations as today's two band fills
        let states: Vec<(&[f64], f64)> = if history { vec![(&parent.y0, 1.0 - s * s), (&parent.u, 0.5 * s * (s + 1.0)), (&parent.older, 0.5 * s * (s - 1.0))] } else { vec![(&parent.y0, 1.0 - s), (&parent.u, s)] };
        let values: Vec<f64> = plan.points.par_chunks(256).flat_map_iter(|part| {
            let mut out = vec![0.0; part.len() * nf];
            let (mut at, mut sy, mut sz) = (vec![0.0; nf], vec![0.0; nf], vec![0.0; nf]);
            for (c, v) in part.iter().zip(out.chunks_exact_mut(nf)) {
                let [(ix, wx), (iy, wy), (iz, wz)] = std::array::from_fn(|a| plan.axis[a][c[a]].expect("a box must lie inside its parent"));
                for (j, (state, w)) in states.iter().enumerate() {
                    at.fill(0.0);
                    for i in 0..4 {
                        sy.fill(0.0);
                        for k in 0..4 {
                            sz.fill(0.0);
                            let row = (((ix + i) * np + iy + k) * np + iz) * nf;
                            for m in 0..4 { let r = &state[row + m * nf..row + (m + 1) * nf]; for f in 0..nf { sz[f] += wz[m] * r[f]; } }
                            for f in 0..nf { sy[f] += wy[k] * sz[f]; }
                        }
                        for f in 0..nf { at[f] += wx[i] * sy[f]; }
                    }
                    if j == 0 { for f in 0..nf { v[f] = w * at[f]; } } else { for f in 0..nf { v[f] += w * at[f]; } }
                }
            }
            out
        }).collect();
        for (c, v) in plan.points.iter().zip(values.chunks_exact(nf)) { let q = ((c[0] * nc + c[1]) * nc + c[2]) * nf; child[q..q + nf].copy_from_slice(v); }
    }
}

/// Runs the plan on tags instead of fields: every point carries the time its value belongs to and what it is (a finished
/// state, or the state of Runge-Kutta stage 1 to 3, or a state before the end of its step); NaN: not valid. An operation that
/// would read a value of another time or kind, or a point nobody filled, is an error. Needs no physics and no card.
pub fn check(l: &Layout, ops: &[Op], history: &[bool], dt: f64) -> Result<(), String> {
    // a tag is time + 1024 kind, exact because all times are binary fractions of dt = 1
    const KIND: f64 = 1024.0;
    const BEFORE_END: f64 = 4.0 * KIND;
    struct Tags { u: Vec<f64>, y0: Vec<f64>, older: Vec<f64>, k: [f64; 4] }
    let mut t: Vec<Tags> = l.boxes.iter().map(|g| { let m = g.n.pow(3); Tags { u: vec![0.0; m], y0: vec![f64::NAN; m], older: vec![f64::NAN; m], k: [f64::NAN; 4] } }).collect();
    let length = |b: usize| dt / (1u64 << depth(l, b)) as f64;
    for (b, g) in l.boxes.iter().enumerate() { if let (Some(p), true) = (g.parent, history[b]) { t[p].older.fill(-length(p)); } }
    let one = |v: &[f64], what: &str| -> Result<f64, String> { let a = v[0]; if v.iter().all(|x| *x == a) { Ok(a) } else { Err(format!("{what}: points of different times or never filled")) } };
    let state = |v: &[f64], what: &str| one(v, what).and_then(|a| if a < 0.5 * KIND { Ok(a) } else { Err(format!("{what} is not a finished state")) });
    let bands: Vec<_> = (0..l.boxes.len()).map(|b| l.boxes[b].parent.map(|_| (band_points(l.boxes[b].n), axis_tables(l, b)))).collect();
    for (i, op) in ops.iter().enumerate() {
        let at = |m: String| format!("operation {i} {op:?}: {m}");
        match *op {
            Op::Begin { b } => { state(&t[b].u, "the state").map_err(at)?; let d = &mut t[b]; std::mem::swap(&mut d.u, &mut d.y0); d.u.fill(f64::NAN); d.k = [f64::NAN; 4]; }
            Op::Rhs { b, k, of_y0 } => {
                let a = one(if of_y0 { &t[b].y0 } else { &t[b].u }, "the stencil").map_err(at)?;
                if (a / KIND).round() != k as f64 { return Err(at("a state of another stage".into())); }
                t[b].k[k] = a - k as f64 * KIND;
            }
            Op::Stage { b, k, c } => {
                let t0 = state(&t[b].y0, "Y0").map_err(at)?;
                if t[b].k[k].is_nan() { return Err(at("a right-hand side nobody computed".into())); }
                fill(l, b, &mut t[b].u, t0 + c + (k + 1) as f64 * KIND);
            }
            Op::Finish { b, dt } => {
                let t0 = state(&t[b].y0, "Y0").map_err(at)?;
                if t[b].k != [t0, t0 + 0.5 * dt, t0 + 0.5 * dt, t0 + dt] { return Err(at(format!("right-hand sides at {:?}, not at the RK4 times from {t0}", t[b].k))); }
                fill(l, b, &mut t[b].u, t0 + dt + BEFORE_END);
            }
            Op::Band { b, s, history } => {
                let p = l.boxes[b].parent.expect("child");
                let (points, axis) = bands[b].as_ref().expect("child");
                let (np, nc) = (l.boxes[p].n, l.boxes[b].n);
                // the band becomes part of what the inner points are
                let inner = t[b].u[(nc / 2 * nc + nc / 2) * nc + nc / 2];
                for c in points {
                    let Some(st) = (0..3).map(|a| axis[a][c[a]].map(|v| v.0)).collect::<Option<Vec<_>>>() else { return Err(at("a stencil leaves the parent".into())) };
                    let (mut a, mut z, mut o) = (f64::NAN, f64::NAN, f64::NAN);
                    for m in 0..64 {
                        let q = ((st[0] + m / 16) * np + st[1] + m / 4 % 4) * np + st[2] + m % 4;
                        let (x, y, w) = (t[p].y0[q], t[p].u[q], t[p].older[q]);
                        if m == 0 { (a, z, o) = (x, y, w); }
                        if x.is_nan() || y.is_nan() || x != a || y != z || history && w != o || y >= 0.5 * KIND { return Err(at(format!("the parent's point {q} is of another time, not valid or not finished"))); }
                    }
                    if z <= a || history && !(a - o == z - a) { return Err(at(format!("the parent's states are at {o}, {a}, {z}"))); }
                    if !history && !o.is_nan() { return Err(at("linear in time although the parent keeps an older state".into())); }
                    let v = a + s * (z - a);
                    if v != inner % KIND { return Err(at(format!("the band is of time {v}, the box of {}", inner % KIND))); }
                    t[b].u[(c[0] * nc + c[1]) * nc + c[2]] = inner;
                }
            }
            Op::EndStep { b } => { let a = one(&t[b].u, "the state").map_err(at)?; if a < BEFORE_END { return Err(at("the step is not finished".into())); } t[b].u.fill(a - BEFORE_END); }
            Op::Restrict { b } => {
                let p = l.boxes[b].parent.expect("child");
                let (off, nc, np) = (offset(l, b), l.boxes[b].n, l.boxes[p].n);
                for cx in (MARGIN..nc - MARGIN).step_by(2) { for cy in (MARGIN..nc - MARGIN).step_by(2) { for cz in (MARGIN..nc - MARGIN).step_by(2) {
                    let (v, q) = (t[b].u[(cx * nc + cy) * nc + cz], ((off[0] + cx / 2) * np + off[1] + cy / 2) * np + off[2] + cz / 2);
                    if v != t[p].u[q] || !(v < 0.5 * KIND) { return Err(at(format!("the child is at {v}, its parent at {}", t[p].u[q]))); }
                } } }
            }
            Op::Retire { b } => { state(&t[b].y0, "Y0").map_err(at)?; let d = &mut t[b]; std::mem::swap(&mut d.older, &mut d.y0); d.y0.fill(f64::NAN); }
        }
    }
    for (b, d) in t.iter().enumerate() {
        if d.u.iter().any(|v| *v != dt) { return Err(format!("box {b} does not end the step at {dt}")); }
        if !l.children(b).is_empty() && d.older.iter().any(|v| *v != dt - length(b)) { return Err(format!("box {b} keeps no older state for the next step")); }
        // every refined box must have been restricted after its last step: counted, because the times agree either way
        if l.boxes[b].parent.is_some() {
            let last = ops.iter().rposition(|o| *o == Op::EndStep { b });
            let given = ops.iter().rposition(|o| *o == Op::Restrict { b });
            if given < last { return Err(format!("box {b} is not restricted after its last step")); }
        }
    }
    let steps = |b: usize| ops.iter().filter(|o| **o == Op::EndStep { b }).count();
    for b in 0..l.boxes.len() {
        if l.boxes[b].parent.is_some() && 2 * ops.iter().filter(|o| **o == Op::Restrict { b }).count() != steps(b) { return Err(format!("box {b}: {} steps need half as many restrictions", steps(b))); }
    }
    Ok(())
}

fn depth(l: &Layout, mut b: usize) -> usize { let mut d = 0; while let Some(p) = l.boxes[b].parent { b = p; d += 1; } d }

/// A stage's update is valid inside; the band of a refined box waits for its parent.
fn fill(l: &Layout, b: usize, u: &mut [f64], v: f64) {
    let n = l.boxes[b].n;
    u.fill(v);
    if l.boxes[b].parent.is_some() { for c in band_points(n) { u[(c[0] * n + c[1]) * n + c[2]] = f64::NAN; } }
}

/// A wave equation, cheap: to see whether a changed schedule changes the result.
pub struct Wave { pub n: Vec<usize>, pub h: Vec<f64> }
impl Physics for Wave {
    fn fields(&self) -> usize { 2 }
    fn rhs(&self, b: usize, u: &[f64]) -> Vec<f64> {
        let (n, h) = (self.n[b], self.h[b]);
        let mut r = vec![0.0; u.len()];
        for x in BAND..n - BAND { for y in BAND..n - BAND { for z in BAND..n - BAND {
            let q = ((x * n + y) * n + z) * 2;
            let around: f64 = [2, 2 * n, 2 * n * n].iter().map(|s| u[q + s] + u[q - s] - 2.0 * u[q]).sum();
            r[q] = u[q + 1];
            r[q + 1] = around / (h * h);
        } } }
        r
    }
    /// (something that shows when it is left out)
    fn end_step(&self, _: usize, u: &mut [f64]) { for v in u.iter_mut() { *v *= 1.0 - 1e-9; } }
}
