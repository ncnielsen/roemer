//! What a refined step costs: right-hand side against band fill, restriction, updates and copies; and the same step with a parallel band fill
//! (weights once per axis, all fields together) and parallel updates, to the same bits.
use numerical_relativity::analysis::sphere::{axis_stencil, interpolate};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use rayon::prelude::*;
use std::hint::black_box;
use std::time::Instant;

type W = (f64, f64, f64);
fn time_weights(older: bool, s: f64) -> W {
    if older { (0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0)) } else { (0.0, 1.0 - s, s) }
}

/// text of Refined::fill_band (solver/src/mesh/refinement.rs:104-134)
fn fill_now(child: &mut Z4cGrid, parent_n: usize, parent_h: f64, offset: [f64; 3], old: &[f64], new: &[f64], older: Option<&[f64]>, s: f64) {
    let (n, h, st) = (child.n(), child.h(), child.raw().len() / (child.n() * child.n() * child.n()));
    let band = 3usize;
    let (w_older, w_old, w_new) = time_weights(older.is_some(), s);
    let coord = |i: usize| (i as f64 - (n - 1) as f64 / 2.0) * h;
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let edge = ix < band || iy < band || iz < band || ix >= n - band || iy >= n - band || iz >= n - band;
                if !edge {
                    continue;
                }
                let x = [coord(ix) + offset[0], coord(iy) + offset[1], coord(iz) + offset[2]];
                let b = child.index(ix, iy, iz);
                for f in 0..st {
                    let at = |state: &[f64]| interpolate(state, parent_n, parent_h, st, f, x).expect("inside");
                    let mut v = w_old * at(old) + w_new * at(new);
                    if let Some(o) = older {
                        v += w_older * at(o);
                    }
                    child.raw_mut()[b + f] = v;
                }
            }
        }
    }
}

/// the same values: weights once per axis, all fields of a point together, slabs in parallel
fn fill_fast(child: &mut Z4cGrid, pn: usize, ph: f64, offset: [f64; 3], old: &[f64], new: &[f64], older: Option<&[f64]>, s: f64) {
    const F: usize = 22;
    let (n, h) = (child.n(), child.h());
    let (w_older, w_old, w_new) = time_weights(older.is_some(), s);
    let sten: [Vec<(usize, [f64; 4])>; 3] = std::array::from_fn(|a| (0..n).map(|i| axis_stencil((i as f64 - (n - 1) as f64 / 2.0) * h + offset[a], pn, ph).expect("inside")).collect());
    let at = |state: &[f64], ix: usize, iy: usize, iz: usize| -> [f64; F] {
        let ((bx, wx), (by, wy), (bz, wz)) = (&sten[0][ix], &sten[1][iy], &sten[2][iz]);
        let mut sum = [0.0; F];
        for a in 0..4 {
            if wx[a] == 0.0 {
                continue;
            }
            let mut sy = [0.0; F];
            for b in 0..4 {
                if wy[b] == 0.0 {
                    continue;
                }
                let row = (((bx + a) * pn + by + b) * pn + bz) * F;
                let mut sz = [0.0; F];
                for c in 0..4 {
                    if wz[c] == 0.0 {
                        continue;
                    }
                    let p = &state[row + c * F..row + (c + 1) * F];
                    for f in 0..F {
                        sz[f] += wz[c] * p[f];
                    }
                }
                for f in 0..F {
                    sy[f] += wy[b] * sz[f];
                }
            }
            for f in 0..F {
                sum[f] += wx[a] * sy[f];
            }
        }
        sum
    };
    child.raw_mut().par_chunks_mut(n * n * F).enumerate().for_each(|(ix, slab)| {
        let ex = ix < 3 || ix >= n - 3;
        for iy in 0..n {
            let ey = ex || iy < 3 || iy >= n - 3;
            for iz in 0..n {
                if !(ey || iz < 3 || iz >= n - 3) {
                    continue;
                }
                let (a, b) = (at(old, ix, iy, iz), at(new, ix, iy, iz));
                let c = older.map(|o| at(o, ix, iy, iz));
                let row = &mut slab[(iy * n + iz) * F..(iy * n + iz + 1) * F];
                for f in 0..F {
                    let mut v = w_old * a[f] + w_new * b[f];
                    if let Some(c) = &c {
                        v += w_older * c[f];
                    }
                    row[f] = v;
                }
            }
        }
    });
}

/// text of Refined::restrict (:137-153)
fn restrict_now(parent: &mut Z4cGrid, child: &Z4cGrid, offset: [f64; 3]) {
    let (nc, np) = (child.n(), parent.n());
    let st = child.raw().len() / (nc * nc * nc);
    let off: [usize; 3] = std::array::from_fn(|a| ((np - 1) / 2) as i64 + (offset[a] / parent.h()).round() as i64 - ((nc - 1) / 4) as i64).map(|v| v as usize);
    for cx in (6..nc - 6).step_by(2) {
        for cy in (6..nc - 6).step_by(2) {
            for cz in (6..nc - 6).step_by(2) {
                let (px, py, pz) = (off[0] + cx / 2, off[1] + cy / 2, off[2] + cz / 2);
                let (bc, bp) = (child.index(cx, cy, cz), parent.index(px, py, pz));
                let vals: Vec<f64> = child.raw()[bc..bc + st].to_vec();
                parent.raw_mut()[bp..bp + st].copy_from_slice(&vals);
            }
        }
    }
}

const CH: usize = 1 << 14;
fn set_par(v: &mut [f64], y: &[f64], k: &[f64], c: f64) {
    v.par_chunks_mut(CH).zip(y.par_chunks(CH)).zip(k.par_chunks(CH)).for_each(|((v, y), k)| v.iter_mut().zip(y).zip(k).for_each(|((v, y), k)| *v = y + c * k));
}
fn clone_par(y: &[f64]) -> Vec<f64> {
    y.par_chunks(CH).flat_map_iter(|c| c.iter().copied()).collect()
}

struct Fast {
    g: Vec<Z4cGrid>,
    older: Vec<Option<Vec<f64>>>,
}
struct P<'a> {
    old: &'a [f64],
    new: &'a [f64],
    older: Option<&'a [f64]>,
    s0: f64,
    n: usize,
    h: f64,
}
impl Fast {
    /// one box per level, all centred at 0
    fn advance(&mut self, l: usize, dt: f64, p: &Z4cParams, eps: f64, parent: Option<P>) {
        let old = clone_par(self.g[l].raw());
        let g = &mut self.g[l];
        let fill = |g: &mut Z4cGrid, frac: f64| {
            if let Some(q) = &parent {
                fill_fast(g, q.n, q.h, [0.0; 3], q.old, q.new, q.older, q.s0 + frac * 0.5);
            }
        };
        let k1 = g.rhs(p, eps);
        set_par(g.raw_mut(), &old, &k1, 0.5 * dt);
        fill(g, 0.5);
        let k2 = g.rhs(p, eps);
        set_par(g.raw_mut(), &old, &k2, 0.5 * dt);
        fill(g, 0.5);
        let k3 = g.rhs(p, eps);
        set_par(g.raw_mut(), &old, &k3, dt);
        fill(g, 1.0);
        let k4 = g.rhs(p, eps);
        g.raw_mut().par_chunks_mut(CH).enumerate().for_each(|(c, v)| {
            let b = c * CH;
            v.iter_mut().enumerate().for_each(|(i, v)| {
                let i = b + i;
                *v = old[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
            });
        });
        fill(g, 1.0);
        g.end_step(p);
        if l + 1 < self.g.len() {
            let new = clone_par(self.g[l].raw());
            let older = self.older[l + 1].take();
            let (n, h) = (self.g[l].n(), self.g[l].h());
            for half in 0..2 {
                self.advance(l + 1, 0.5 * dt, p, eps, Some(P { old: &old, new: &new, older: older.as_deref(), s0: 0.5 * half as f64, n, h }));
            }
            self.older[l + 1] = Some(old);
            let (lo, hi) = self.g.split_at_mut(l + 1);
            restrict_now(&mut lo[l], &hi[0], [0.0; 3]);
        }
    }
}

fn adm(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    let g = 0.05 * (-0.3 * r2).exp();
    ([1.0 + g, 0.3 * g, 0.0, 1.0 - 0.5 * g, 0.1 * g, 1.0], [0.1 * g, 0.0, 0.05 * g, 0.0, 0.0, -0.1 * g], 1.0 - g, [0.2 * g, -0.1 * g, 0.05 * g])
}

/// processor time of this thread, ms (not disturbed by other programs' share of the machine)
fn cpu() -> f64 {
    let s = std::fs::read_to_string("/proc/thread-self/schedstat").unwrap();
    1e-6 * s.split_whitespace().next().unwrap().parse::<f64>().unwrap()
}
/// best and 4th of five, processor time in ms
fn t(mut f: impl FnMut()) -> (f64, f64) {
    let mut v: Vec<f64> = (0..5).map(|_| { let s = cpu(); f(); cpu() - s }).collect();
    v.sort_by(f64::total_cmp);
    (v[0], v[3])
}

fn main() {
    let p = Z4cParams::default();
    let pool = |k: usize| rayon::ThreadPoolBuilder::new().num_threads(k).build().unwrap();
    println!("parts of one step, ONE thread, processor time in ms, best (4th of 5); child of n points in a parent of n points");
    for n in [33usize, 45, 65, 81] {
        let mut parent = Z4cGrid::new(n, 0.2, Z4cBoundary::Sommerfeld);
        parent.fill_from_adm(adm);
        let mut child = Z4cGrid::new(n, 0.1, Z4cBoundary::Sommerfeld);
        child.set_prescribed_boundary(true);
        child.fill_from_adm(adm);
        let (old, new, older) = (parent.raw().to_vec(), parent.raw().iter().map(|v| v * 1.01).collect::<Vec<_>>(), parent.raw().iter().map(|v| v * 0.99).collect::<Vec<_>>());
        let mut a = child.clone();
        pool(1).install(|| {
            let rhs = t(|| { black_box(child.rhs(&p, 0.1)); });
            let k1 = child.rhs(&p, 0.1);
            let now = t(|| fill_now(&mut a, n, 0.2, [0.0; 3], &old, &new, Some(&older), 0.25));
            let fast = t(|| fill_fast(&mut a, n, 0.2, [0.0; 3], &old, &new, Some(&older), 0.25));
            let set = t(|| a.raw_mut().iter_mut().zip(&old).zip(&k1).for_each(|((v, y), k)| *v = y + 0.01 * k));
            let cl = t(|| { black_box(old.clone()); });
            let re = t(|| restrict_now(&mut parent, &child, [0.0; 3]));
            let serial = 4.0 * now.0 + 4.5 * set.0 + 3.5 * cl.0 + 0.5 * re.0;
            let left = 4.0 * fast.0 + 4.5 * set.0 + 3.5 * cl.0 + 0.5 * re.0;
            let r = 4.0 * rhs.0;
            println!("n {n}: rhs {:.1} ({:.1}); band fill now {:.1} ({:.1}), fast {:.2} ({:.2}); update {:.2} ({:.2}); copy of a state {:.2} ({:.2}); restriction {:.3}", rhs.0, rhs.1, now.0, now.1, fast.0, fast.1, set.0, set.1, cl.0, cl.1, re.0);
            println!("   one step (4 rhs, 4 fills, 4.5 updates, 3.5 copies, half a restriction): {:.0} ms, serial part {:.0} %; if the rhs scales perfectly and the rest not at all: serial part on 4 threads {:.0} %, on 16 {:.0} %; speed-up of a step by a parallel fill (updates and copies left serial): 1 thread {:.2}, 4 threads {:.2}, 16 threads {:.2}", r + serial, 100.0 * serial / (r + serial), 100.0 * serial / (r / 4.0 + serial), 100.0 * serial / (r / 16.0 + serial), (r + serial) / (r + left), (r / 4.0 + serial) / ((r + 4.0 * fast.0) / 4.0 + left - 4.0 * fast.0), (r / 16.0 + serial) / ((r + 4.0 * fast.0) / 16.0 + left - 4.0 * fast.0));
        });
    }
    println!("whole coarse step of three levels of 33 points: RefinedTree::step against the same scheme with parallel fill, updates and copies (interleaved, wall time in s, sorted)");
    let make = || {
        let lay = (0..3).map(|l| vec![(Z4cGrid::new(33, 0.4 / (1 << l) as f64, Z4cBoundary::Sommerfeld), [0.0; 3])]).collect();
        let mut t = RefinedTree::new(lay).unwrap();
        t.fill_from_adm(adm);
        t
    };
    for k in [1usize, 2, 4] {
        pool(k).install(|| {
            let mut tr = make();
            let mut f = Fast { g: tr.levels.iter().map(|l| l[0].grid.clone()).collect(), older: vec![None; 3] };
            let (mut a, mut b, mut ca, mut cb) = (vec![], vec![], vec![], vec![]);
            for _ in 0..7 {
                let (s, c) = (Instant::now(), cpu());
                tr.step(0.1, &p, 0.1);
                a.push(s.elapsed().as_secs_f64());
                ca.push(1e-3 * (cpu() - c));
                let (s, c) = (Instant::now(), cpu());
                f.advance(0, 0.1, &p, 0.1, None);
                b.push(s.elapsed().as_secs_f64());
                cb.push(1e-3 * (cpu() - c));
            }
            let same = tr.levels.iter().zip(&f.g).all(|(x, y)| x[0].grid.raw().iter().zip(y.raw()).all(|(u, v)| u.to_bits() == v.to_bits()));
            for v in [&mut a, &mut b, &mut ca, &mut cb] { v.sort_by(f64::total_cmp) }
            println!("threads {k}: now {a:.2?}\n           parallel {b:.2?}, same bits: {same}{}", if k == 1 { format!("\n           processor time: now {:.2}, parallel {:.2} (medians)", ca[3], cb[3]) } else { String::new() });
        });
    }
}
