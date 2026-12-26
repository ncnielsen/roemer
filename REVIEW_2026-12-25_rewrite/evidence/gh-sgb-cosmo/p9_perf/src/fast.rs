//! The same operations as `GhGrid::rhs` / `gh::equations::rhs_point`, component for component in the same order, written
//! without the indirections: no kernel object, no `PointDerivs` -> `GhDerivs` copy, strides instead of index division,
//! loops over the ten components innermost so that the compiler can use its vector registers. Bits checked in main.rs.
//! (Private functions of the crate - `shift`, `christoffel`, `gauge_source` - are copied from its text and rearranged.)
use numerical_relativity::spacetime::gh::{equations as eq, equations::GhParams, grid::{GhBoundary, GhGrid, BAND}, stencils::{self, ACTIVE, FULL}};
use rayon::prelude::*;
pub const NF: usize = 24;
const S4: [[usize; 4]; 4] = eq::SYM4;
const D1W: [f64; 4] = [1.0, -8.0, 8.0, -1.0];
const D1O: [isize; 4] = [-2, -1, 1, 2];
const D2W: [f64; 5] = [-1.0, 16.0, -30.0, 16.0, -1.0];

/// Points whose whole stencil is centred (their neighbours' first differences too): the fast path.
pub fn fast_points(g: &GhGrid) -> Vec<bool> {
    let [nx, ny, nz] = g.dims();
    let st = [(ny * nz) as isize, nz as isize, 1];
    let mut out = vec![false; nx * ny * nz];
    if g.boundary() == GhBoundary::Periodic { return out; }
    for ix in BAND..nx - BAND { for iy in BAND..ny - BAND { for iz in BAND..nz - BAND {
        let p = (ix * ny + iy) * nz + iz;
        out[p] = match g.codes() {
            None => true,
            Some(c) => c[p] == FULL && (0..3).all(|a| (a + 1..3).all(|b| D1O.iter().all(|o| { let q = c[(p as isize + o * st[a]) as usize]; stencils::left(q, b) >= 2 && stencils::right(q, b) >= 2 }))),
        };
    } } }
    out
}

#[inline(always)]
fn row<const N: usize>(u: &[f64], p: isize) -> &[f64; N] { let b = p as usize; u[b..b + N].try_into().unwrap() }

#[inline(always)]
fn shift(g: &[f64]) -> [f64; 3] {
    let (gxx, gxy, gxz, gyy, gyz, gzz) = (g[4], g[5], g[6], g[7], g[8], g[9]);
    let cxx = gyy * gzz - gyz * gyz; let cxy = gxz * gyz - gxy * gzz; let cxz = gxy * gyz - gxz * gyy;
    let cyy = gxx * gzz - gxz * gxz; let cyz = gxy * gxz - gxx * gyz; let czz = gxx * gyy - gxy * gxy;
    let idet = 1.0 / (gxx * cxx + gxy * cxy + gxz * cxz);
    [(cxx * g[1] + cxy * g[2] + cxz * g[3]) * idet, (cxy * g[1] + cyy * g[2] + cyz * g[3]) * idet, (cxz * g[1] + cyz * g[2] + czz * g[3]) * idet]
}

/// The point right-hand side, in the crate's order of operations (undamped-wave gauge part left to the crate: mu = 0 here).
#[inline(always)]
pub fn point_rhs(u: &[f64; NF], d1: &[[f64; NF]; 3], d2: &[[f64; 10]; 6], p: &GhParams, out: &mut [f64; NF]) {
    let psi: &[f64; 10] = u[..10].try_into().unwrap();
    let s = eq::split(psi);
    let gi = &s.gi;
    let mut dg = [[[0.0; 4]; 4]; 4];
    for a in 0..4 { for b in 0..4 { let k = S4[a][b]; dg[0][a][b] = u[10 + k]; for i in 0..3 { dg[i + 1][a][b] = d1[i][k]; } } }
    // gam[c][a][b]; gt[a][b][c] the same with c last
    let mut gam = [[[0.0; 4]; 4]; 4];
    let mut gt = [[[0.0; 4]; 4]; 4];
    for c in 0..4 { for a in 0..4 { for b in 0..4 { let v = 0.5 * (dg[a][c][b] + dg[b][c][a] - dg[c][a][b]); gam[c][a][b] = v; gt[a][b][c] = v; } } }
    let mut trace = [0.0; 4];
    for a in 0..4 { for b in 0..4 { for c in 0..4 { trace[c] += gi[a][b] * gt[a][b][c]; } } }
    let hh: [f64; 4] = u[20..24].try_into().unwrap();
    let mut dh = [[0.0; 4]; 4];
    for a in 0..4 { let mut adv = 0.0; for k in 0..3 { adv -= p.velocity[k] * d1[k][20 + a]; } dh[0][a] = adv; for k in 0..3 { dh[k + 1][a] = d1[k][20 + a]; } }
    let mut gup3 = [[[0.0; 4]; 4]; 4];
    for c in 0..4 { for a in 0..4 { let r = &mut gup3[c][a]; for e in 0..4 { let q = gi[c][e]; for b in 0..4 { r[b] += q * gam[e][a][b]; } } } }
    let mut m = [[[0.0; 4]; 4]; 4];
    let mut w = [[[0.0; 4]; 4]; 4];
    for c in 0..4 { for e in 0..4 {
        let (mut mr, mut wr) = ([0.0; 4], [0.0; 4]);
        for dd in 0..4 { for f in 0..4 { let gg = gi[c][dd] * gi[e][f]; for b in 0..4 { mr[b] += gg * dg[f][dd][b]; wr[b] += gg * gt[dd][f][b]; } } }
        m[c][e] = mr; w[c][e] = wr;
    } }
    let mut cc = [0.0; 4];
    for a in 0..4 { cc[a] = hh[a] + trace[a]; }
    let ia = 1.0 / s.alpha;
    let tu = [ia, -s.beta_up[0] * ia, -s.beta_up[1] * ia, -s.beta_up[2] * ia];
    let td = [-s.alpha, 0.0, 0.0, 0.0];
    let tc = tu[0] * cc[0] + tu[1] * cc[1] + tu[2] * cc[2] + tu[3] * cc[3];
    let mut quad = [[0.0; 4]; 4];
    for a in 0..4 { let r = &mut quad[a]; for c in 0..4 { for e in 0..4 { let (x, y) = (dg[e][c][a], gam[a][c][e]); for b in 0..4 { r[b] += x * m[c][e][b] - y * w[c][e][b]; } } } }
    let mut pr = [0.0; 10];
    for k in 0..10 {
        let mut v = 2.0 * (gi[0][1] * d1[0][10 + k] + gi[0][2] * d1[1][10 + k] + gi[0][3] * d1[2][10 + k]);
        v += gi[1][1] * d2[0][k] + 2.0 * gi[1][2] * d2[1][k] + 2.0 * gi[1][3] * d2[2][k] + gi[2][2] * d2[3][k] + 2.0 * gi[2][3] * d2[4][k] + gi[3][3] * d2[5][k];
        pr[k] = v;
    }
    for (k, &(a, b)) in eq::PAIRS.iter().enumerate() {
        let mut src = -(dh[a][b] + dh[b][a]);
        let mut gh = 0.0;
        for c in 0..4 { gh += gup3[c][a][b] * hh[c]; }
        src += 2.0 * gh;
        src += 2.0 * quad[a][b];
        src += p.gamma0 * (td[a] * cc[b] + td[b] * cc[a] - s.g[a][b] * tc);
        out[10 + k] = -s.alpha2 * (src - pr[k]);
        out[k] = u[10 + k];
    }
    out[20..24].copy_from_slice(&dh[0]);
}

/// The derivatives at a fast point, in `point_derivs`'s order of operations.
#[inline(always)]
pub fn centred<const N: usize, const S: usize>(u: &[f64], p: isize, st: [isize; 3], i12h: f64, i12h2: f64, d1: &mut [[f64; N]; 3], d2: &mut [[f64; S]; 6]) {
    const DIAG: [usize; 3] = [0, 3, 5];
    for a in 0..3 {
        let mut v = [0.0; N];
        for k in 0..4 { let r = row::<N>(u, p + D1O[k] * st[a]); let w = D1W[k]; for c in 0..N { v[c] += w * r[c]; } }
        for c in 0..N { d1[a][c] = v[c] * i12h; }
        let mut v = [0.0; S];
        for k in 0..5 { let r = row::<S>(u, p + (k as isize - 2) * st[a]); let w = D2W[k]; for c in 0..S { v[c] += w * r[c]; } }
        for c in 0..S { d2[DIAG[a]][c] = v[c] * i12h2; }
    }
    for (pair, a, b) in [(1usize, 0usize, 1usize), (2, 0, 2), (4, 1, 2)] {
        let mut v = [0.0; S];
        for k in 0..4 {
            let q = p + D1O[k] * st[a];
            let mut x = [0.0; S];
            for l in 0..4 { let r = row::<S>(u, q + D1O[l] * st[b]); let w = D1W[l]; for c in 0..S { x[c] += w * r[c]; } }
            let w = D1W[k];
            for c in 0..S { v[c] += w * (x[c] * i12h); }
        }
        for c in 0..S { d2[pair][c] = v[c] * i12h; }
    }
}

/// `GhGrid::rhs` into `rhs` (no allocation); `fast` from [`fast_points`].
pub fn rhs_into(g: &GhGrid, fast: &[bool], p: &GhParams, eps: f64, rhs: &mut [f64]) {
    let [_, ny, nz] = g.dims();
    let u = g.raw();
    let h = g.h();
    let (i12h, i12h2, scale) = (1.0 / (12.0 * h), 1.0 / (12.0 * h * h), eps / (64.0 * h));
    let st = [(ny * nz * NF) as isize, (nz * NF) as isize, NF as isize];
    let nx = g.dims()[0];
    let shift_term = g.shift_term();
    rhs.par_chunks_mut(ny * nz * NF).enumerate().for_each(|(ix, slab)| {
        if ix < BAND || ix >= nx - BAND { slab.fill(0.0); return; }
        for iy in 0..ny { for iz in 0..nz {
            let p0 = (ix * ny + iy) * nz + iz;
            let o: &mut [f64; NF] = (&mut slab[(iy * nz + iz) * NF..(iy * nz + iz + 1) * NF]).try_into().unwrap();
            if iy < BAND || iy >= ny - BAND || iz < BAND || iz >= nz - BAND || !g.active(p0) { o.fill(0.0); continue; }
            let ur: &[f64; NF] = u[p0 * NF..p0 * NF + NF].try_into().unwrap();
            if !fast[p0] { slow_point(g, [ix, iy, iz], p, eps, o); continue; }
            let q = (p0 * NF) as isize;
            let (mut d1, mut d2) = ([[0.0; NF]; 3], [[0.0; 10]; 6]);
            centred(u, q, st, i12h, i12h2, &mut d1, &mut d2);
            point_rhs(ur, &d1, &d2, p, o);
            if shift_term || eps != 0.0 {
                // one pass over the seven points of each axis for both sixth differences
                let mut six = [[0.0; 20]; 3];
                for a in 0..3 {
                    let r = |k: isize| row::<20>(u, q + k * st[a]);
                    let (r3, r2, r1, r0, m1, m2, m3) = (r(3), r(2), r(1), r(0), r(-1), r(-2), r(-3));
                    for f in 0..20 { six[a][f] = r3[f] - 6.0 * r2[f] + 15.0 * r1[f] - 20.0 * r0[f] + 15.0 * m1[f] - 6.0 * m2[f] + m3[f]; }
                }
                if shift_term { let b = shift(ur); for f in 0..10 { let mut s = 0.0; for a in 0..3 { s += b[a] * b[a] * six[a][f]; } o[10 + f] += i12h2 * s; } }
                if eps != 0.0 { for f in 0..20 { let mut s = 0.0; for a in 0..3 { s += six[a][f]; } o[f] += scale * s; } }
            }
        } }
    });
    for c in g.copy_list() { for f in 0..NF { rhs[c.point * NF + f] = c.w[0] * rhs[c.src[0] * NF + f] + c.w[1] * rhs[c.src[1] * NF + f]; } }
    if g.boundary() == GhBoundary::Radiative { band(g, rhs); }
}

fn slow_point(g: &GhGrid, i: [usize; 3], p: &GhParams, eps: f64, o: &mut [f64; NF]) {
    let [_, ny, nz] = g.dims(); let u = g.raw(); let h = g.h(); let (i12h2, scale) = (1.0 / (12.0 * h * h), eps / (64.0 * h));
    let p0 = (i[0] * ny + i[1]) * nz + i[2];
    let code = g.codes().map_or(FULL, |c| c[p0]);
    let _ = ACTIVE;
    let ur = &u[p0 * NF..p0 * NF + NF];
    *o = eq::rhs_point(ur, &g.derivs(i[0], i[1], i[2]), p);
    let st = [(ny * nz) as isize, nz as isize, 1isize];
    let v = |a: usize, k: isize, f: usize| u[(p0 as isize + k * st[a]) as usize * NF + f];
    let ok = |a: usize| stencils::left(code, a) == 3 && stencils::right(code, a) == 3;
    let six = |a: usize, f: usize| v(a, 3, f) - 6.0 * v(a, 2, f) + 15.0 * v(a, 1, f) - 20.0 * v(a, 0, f) + 15.0 * v(a, -1, f) - 6.0 * v(a, -2, f) + v(a, -3, f);
    if g.shift_term() { let b = shift(ur); for f in 0..10 { let mut s = 0.0; for a in 0..3 { if ok(a) { s += b[a] * b[a] * six(a, f); } } o[10 + f] += i12h2 * s; } }
    if eps != 0.0 { for f in 0..20 { let mut s = 0.0; for a in 0..3 { if ok(a) { s += six(a, f); } } o[f] += scale * s; } }
}

/// The radiative band over the band's points only (the crate walks the whole grid, one thread), in parallel.
pub fn band(g: &GhGrid, rhs: &mut [f64]) {
    let dims = g.dims(); let [_, ny, nz] = dims; let u = g.raw(); let h = g.h(); let i12h = 1.0 / (12.0 * h);
    let st = [(ny * nz) as isize, nz as isize, 1isize];
    let flat: [f64; NF] = std::array::from_fn(GhGrid::flat);
    rhs.par_chunks_mut(ny * nz * NF).enumerate().for_each(|(ix, slab)| for iy in 0..ny {
        let whole = ix < BAND || ix + BAND >= dims[0] || iy < BAND || iy + BAND >= ny;
        for iz in 0..nz {
            if !whole && iz >= BAND && iz + BAND < nz { continue; }
            let idx = [ix, iy, iz];
            let x: [f64; 3] = std::array::from_fn(|a| (idx[a] as f64 - 0.5 * (dims[a] as f64 - 1.0)) * h);
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            let p = (ix * ny + iy) * nz + iz;
            let mut adv = [0.0; NF];
            for a in 0..3 {
                let s = stencils::first(idx[a].min(3) as u32, (dims[a] - 1 - idx[a]).min(3) as u32);
                let mut v = [0.0; NF];
                for k in 0..s.len { let q = row::<NF>(u, ((p as isize + s.off[k] as isize * st[a]) as usize * NF) as isize); for f in 0..NF { v[f] += s.w[k] * q[f]; } }
                let c = x[a] / r;
                for f in 0..NF { adv[f] += c * (v[f] * i12h); }
            }
            let o = &mut slab[(iy * nz + iz) * NF..(iy * nz + iz + 1) * NF];
            for f in 0..NF { o[f] = -adv[f] - (u[p * NF + f] - flat[f]) / r; }
        }
    });
}

/// RK4 with three grid arrays reused between steps (k, sum, stage start), the same operations as `step_kernel_with`:
/// y0 + dt/6 (k1 + 2 k2 + 2 k3 + k4) needs the four slopes in that order, so the sum is kept as ((k1 + 2 k2) + 2 k3) + k4.
pub struct Work { y0: Vec<f64>, k: Vec<f64>, sum: Vec<f64> }
impl Work { pub fn new(g: &GhGrid) -> Self { let n = g.raw().len(); Self { y0: vec![0.0; n], k: vec![0.0; n], sum: vec![0.0; n] } } }
pub fn step(g: &mut GhGrid, w: &mut Work, fast: &[bool], dt: f64, p: &GhParams, eps: f64, mut stage: impl FnMut(&mut GhGrid, f64)) {
    w.y0.copy_from_slice(g.raw());
    let c = [0.5 * dt, 0.5 * dt, dt];
    for s in 0..4 {
        rhs_into(g, fast, p, eps, &mut w.k);
        if s < 3 {
            let (y0, k) = (&w.y0, &w.k);
            g.raw_mut().par_chunks_mut(4096).zip(w.sum.par_chunks_mut(4096)).enumerate().for_each(|(b, (v, sm))| { let o = b * 4096; for i in 0..v.len() { let ki = k[o + i]; v[i] = y0[o + i] + c[s] * ki; if s == 0 { sm[i] = ki } else { sm[i] += 2.0 * ki } } });
            stage(g, if s == 2 { 1.0 } else { 0.5 });
        } else {
            let (y0, k, sm) = (&w.y0, &w.k, &w.sum);
            g.raw_mut().par_chunks_mut(4096).enumerate().for_each(|(b, v)| { let o = b * 4096; for i in 0..v.len() { v[i] = y0[o + i] + dt / 6.0 * (sm[o + i] + k[o + i]); } });
            stage(g, 1.0);
        }
    }
    g.refill();
}
/// `step` with R(u0) of the band subtracted from the band's rates (r0: a whole array, zero off the band).
pub fn step_minus(g: &mut GhGrid, w: &mut Work, fast: &[bool], dt: f64, p: &GhParams, eps: f64, pts: &[usize], r0: &[f64]) {
    w.y0.copy_from_slice(g.raw());
    let c = [0.5 * dt, 0.5 * dt, dt];
    for s in 0..4 {
        rhs_into(g, fast, p, eps, &mut w.k);
        for &q in pts { for f in 0..NF { w.k[q * NF + f] -= r0[q * NF + f]; } }
        let n = w.k.len();
        if s < 3 {
            for i in 0..n { let k = w.k[i]; g.raw_mut()[i] = w.y0[i] + c[s] * k; if s == 0 { w.sum[i] = k } else { w.sum[i] += 2.0 * k } }
        } else {
            for i in 0..n { g.raw_mut()[i] = w.y0[i] + dt / 6.0 * (w.sum[i] + w.k[i]); }
        }
    }
    g.refill();
}
