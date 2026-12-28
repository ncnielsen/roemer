//! The list and the generic functions against the functions as they were before them: the same bits, for points and for whole grids.

use super::equations::{self, GhDerivs, GhParams, G, H, NF, PAIRS, Q, SYM4};
use super::excision::Excision;
use super::grid::{GhBoundary, GhGrid, GhKernel, PointDerivs, PointKernel, BAND};
use super::stencils::{self, ACTIVE, FULL};

/// The functions as they were, point by point.
mod before {
    use super::{GhDerivs, GhParams, G, H, NF, PAIRS, Q, SYM4};
    use crate::hydro::eos::ln;

    /// The 3+1 split of ψ_ab and the inverse 4-metric.
    #[derive(Clone, Copy, Debug)]
    struct Split {
        /// g_ab (full 4 × 4).
        g: [[f64; 4]; 4],
        /// g^ab.
        gi: [[f64; 4]; 4],
        /// γ^ij.
        gup: [[f64; 3]; 3],
        /// det γ_ij.
        det: f64,
        /// β^i.
        beta_up: [f64; 3],
        /// N² and N.
        alpha2: f64,
        alpha: f64,
    }

    /// The 3+1 split at a point (ψ from `u[G..G + 10]`).
    fn split(psi: &[f64]) -> Split {
        let mut g = [[0.0; 4]; 4];
        for a in 0..4 {
            for b in 0..4 {
                g[a][b] = psi[SYM4[a][b]];
            }
        }
        let (gxx, gxy, gxz, gyy, gyz, gzz) = (g[1][1], g[1][2], g[1][3], g[2][2], g[2][3], g[3][3]);
        let cxx = gyy * gzz - gyz * gyz;
        let cxy = gxz * gyz - gxy * gzz;
        let cxz = gxy * gyz - gxz * gyy;
        let cyy = gxx * gzz - gxz * gxz;
        let cyz = gxy * gxz - gxx * gyz;
        let czz = gxx * gyy - gxy * gxy;
        let det = gxx * cxx + gxy * cxy + gxz * cxz;
        let idet = 1.0 / det;
        let gup = [[cxx * idet, cxy * idet, cxz * idet], [cxy * idet, cyy * idet, cyz * idet], [cxz * idet, cyz * idet, czz * idet]];
        let beta = [g[0][1], g[0][2], g[0][3]];
        let mut beta_up = [0.0; 3];
        for i in 0..3 {
            beta_up[i] = gup[i][0] * beta[0] + gup[i][1] * beta[1] + gup[i][2] * beta[2];
        }
        let bb = beta_up[0] * beta[0] + beta_up[1] * beta[1] + beta_up[2] * beta[2];
        let alpha2 = bb - g[0][0];
        let alpha = alpha2.sqrt();
        let ia2 = 1.0 / alpha2;
        let mut gi = [[0.0; 4]; 4];
        gi[0][0] = -ia2;
        for i in 0..3 {
            gi[0][i + 1] = beta_up[i] * ia2;
            gi[i + 1][0] = beta_up[i] * ia2;
            for j in 0..3 {
                gi[i + 1][j + 1] = gup[i][j] - beta_up[i] * beta_up[j] * ia2;
            }
        }
        Split { g, gi, gup, det, beta_up, alpha2, alpha }
    }

    /// ∂_c g_ab as a 4 × 4 × 4 array: c = 0 from Q, c = i from the differences.
    fn dg4(u: &[f64], d: &GhDerivs) -> [[[f64; 4]; 4]; 4] {
        let mut out = [[[0.0; 4]; 4]; 4];
        for a in 0..4 {
            for b in 0..4 {
                let s = SYM4[a][b];
                out[0][a][b] = u[Q + s];
                for i in 0..3 {
                    out[i + 1][a][b] = d.dg[i][s];
                }
            }
        }
        out
    }

    /// Γ_cab = ½(∂_a g_cb + ∂_b g_ca − ∂_c g_ab) (Lindblom et al. 2006, Eq. 3: first index lowered).
    fn christoffel(dg: &[[[f64; 4]; 4]; 4]) -> [[[f64; 4]; 4]; 4] {
        let mut gam = [[[0.0; 4]; 4]; 4];
        for c in 0..4 {
            for a in 0..4 {
                for b in 0..4 {
                    gam[c][a][b] = 0.5 * (dg[a][c][b] + dg[b][c][a] - dg[c][a][b]);
                }
            }
        }
        gam
    }

    /// The gauge source H_a = stored + F_a and its derivatives ∂_c H_a (`dh[c][a]`).
    fn gauge_source(u: &[f64], d: &GhDerivs, p: &GhParams, s: &Split, dg: &[[[f64; 4]; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
        let mut hh = [0.0; 4];
        let mut dh = [[0.0; 4]; 4];
        for a in 0..4 {
            hh[a] = u[H + a];
            let mut adv = 0.0;
            for k in 0..3 {
                adv -= p.velocity[k] * d.dh[k][a];
            }
            dh[0][a] = adv;
            for k in 0..3 {
                dh[k + 1][a] = d.dh[k][a];
            }
        }
        if p.mu_l != 0.0 || p.mu_s != 0.0 {
            let (alpha, alpha2) = (s.alpha, s.alpha2);
            // ∂_c N = ½ N³ ∂_c g^tt, ∂_c g^tt = −g^ta g^tb ∂_c g_ab
            let mut dalpha = [0.0; 4];
            for c in 0..4 {
                let mut dgtt = 0.0;
                for a in 0..4 {
                    for b in 0..4 {
                        dgtt -= s.gi[0][a] * s.gi[0][b] * dg[c][a][b];
                    }
                }
                dalpha[c] = 0.5 * alpha * alpha2 * dgtt;
            }
            // β_i β^i = g_tt + N²
            let bb = s.g[0][0] + alpha2;
            let mut lterm = 0.0;
            let mut dl = [0.0; 4];
            if p.mu_l != 0.0 {
                lterm = p.exponent * ln(s.det) - ln(alpha);
                for c in 0..4 {
                    let mut dlndet = 0.0;
                    for i in 0..3 {
                        for j in 0..3 {
                            dlndet += s.gup[i][j] * dg[c][i + 1][j + 1];
                        }
                    }
                    dl[c] = p.exponent * dlndet - dalpha[c] / alpha;
                }
            }
            hh[0] += -p.mu_l * lterm * alpha - p.mu_s * bb / alpha;
            for c in 0..4 {
                dh[c][0] += -p.mu_l * (dl[c] * alpha + lterm * dalpha[c]) - p.mu_s * ((dg[c][0][0] + 2.0 * alpha * dalpha[c]) / alpha - bb * dalpha[c] / alpha2);
            }
            for j in 1..4 {
                hh[j] += -p.mu_s * s.g[0][j] / alpha;
                for c in 0..4 {
                    dh[c][j] += -p.mu_s * (dg[c][0][j] / alpha - s.g[0][j] * dalpha[c] / alpha2);
                }
            }
        }
        (hh, dh)
    }

    /// Everything the right-hand side and the constraint monitors share.
    struct Point {
        s: Split,
        dg: [[[f64; 4]; 4]; 4],
        gam: [[[f64; 4]; 4]; 4],
        /// Γ_c = g^ab Γ_cab.
        trace: [f64; 4],
        hh: [f64; 4],
        dh: [[f64; 4]; 4],
    }

    fn point(u: &[f64], d: &GhDerivs, p: &GhParams) -> Point {
        let s = split(&u[G..G + 10]);
        let dg = dg4(u, d);
        let gam = christoffel(&dg);
        let mut trace = [0.0; 4];
        for c in 0..4 {
            let mut t = 0.0;
            for a in 0..4 {
                for b in 0..4 {
                    t += s.gi[a][b] * gam[c][a][b];
                }
            }
            trace[c] = t;
        }
        let (hh, dh) = gauge_source(u, d, p, &s, &dg);
        Point { s, dg, gam, trace, hh, dh }
    }

    /// The constraint C_a = H_a + Γ_a at a point.
    pub fn constraint(u: &[f64], d: &GhDerivs, p: &GhParams) -> [f64; 4] {
        let pt = point(u, d, p);
        let mut c = [0.0; 4];
        for a in 0..4 {
            c[a] = pt.hh[a] + pt.trace[a];
        }
        c
    }

    /// The time derivative of the [`NF`] fields at a point (without dissipation and boundary conditions).
    pub fn rhs_point(u: &[f64], d: &GhDerivs, p: &GhParams) -> [f64; NF] {
        let pt = point(u, d, p);
        let s = &pt.s;
        let (gi, dg, gam) = (&s.gi, &pt.dg, &pt.gam);
        // Γ^c_ab = g^cd Γ_dab
        let mut gup3 = [[[0.0; 4]; 4]; 4];
        for c in 0..4 {
            for a in 0..4 {
                for b in 0..4 {
                    let mut v = 0.0;
                    for e in 0..4 {
                        v += gi[c][e] * gam[e][a][b];
                    }
                    gup3[c][a][b] = v;
                }
            }
        }
        // m[c][e][b] = g^cd g^ef ∂_f g_db, w[c][e][b] = g^cd g^ef Γ_bdf
        let mut m = [[[0.0; 4]; 4]; 4];
        let mut w = [[[0.0; 4]; 4]; 4];
        for c in 0..4 {
            for e in 0..4 {
                for b in 0..4 {
                    let (mut mv, mut wv) = (0.0, 0.0);
                    for dd in 0..4 {
                        for f in 0..4 {
                            let gg = gi[c][dd] * gi[e][f];
                            mv += gg * dg[f][dd][b];
                            wv += gg * gam[b][dd][f];
                        }
                    }
                    m[c][e][b] = mv;
                    w[c][e][b] = wv;
                }
            }
        }
        let mut cc = [0.0; 4];
        for a in 0..4 {
            cc[a] = pt.hh[a] + pt.trace[a];
        }
        let ialpha = 1.0 / s.alpha;
        let t_up = [ialpha, -s.beta_up[0] * ialpha, -s.beta_up[1] * ialpha, -s.beta_up[2] * ialpha];
        let t_dn = [-s.alpha, 0.0, 0.0, 0.0];
        let tc = t_up[0] * cc[0] + t_up[1] * cc[1] + t_up[2] * cc[2] + t_up[3] * cc[3];
        let mut out = [0.0; NF];
        for (k, &(a, b)) in PAIRS.iter().enumerate() {
            // −2∇_(a H_b) = −(∂_a H_b + ∂_b H_a) + 2 Γ^c_ab H_c
            let mut src = -(pt.dh[a][b] + pt.dh[b][a]);
            let mut gh = 0.0;
            for c in 0..4 {
                gh += gup3[c][a][b] * pt.hh[c];
            }
            src += 2.0 * gh;
            // 2 g^cd g^ef (∂_e g_ca ∂_f g_db − Γ_ace Γ_bdf)
            let mut quad = 0.0;
            for c in 0..4 {
                for e in 0..4 {
                    quad += dg[e][c][a] * m[c][e][b] - gam[a][c][e] * w[c][e][b];
                }
            }
            src += 2.0 * quad;
            // γ₀ (t_a C_b + t_b C_a − g_ab t^c C_c)
            src += p.gamma0 * (t_dn[a] * cc[b] + t_dn[b] * cc[a] - s.g[a][b] * tc);
            // the principal terms besides ∂_t Q: 2 g^ti ∂_i Q_ab + g^ij ∂_i∂_j g_ab
            let mut pr = 2.0 * (gi[0][1] * d.dq[0][k] + gi[0][2] * d.dq[1][k] + gi[0][3] * d.dq[2][k]);
            pr += gi[1][1] * d.ddg[0][k] + 2.0 * gi[1][2] * d.ddg[1][k] + 2.0 * gi[1][3] * d.ddg[2][k] + gi[2][2] * d.ddg[3][k] + 2.0 * gi[2][3] * d.ddg[4][k] + gi[3][3] * d.ddg[5][k];
            // g^tt = −1/N²
            out[Q + k] = -s.alpha2 * (src - pr);
            out[G + k] = u[Q + k];
        }
        // the stored part only is evolved: ∂_t H_a = −v^k ∂_k H_a
        for a in 0..4 {
            let mut adv = 0.0;
            for k in 0..3 {
                adv -= p.velocity[k] * d.dh[k][a];
            }
            out[H + a] = adv;
        }
        out
    }
}

/// The equations before in the grid's sweep of today, for a kernel without a list: with today's quicker dissipation, so that the time before is not
/// taken too long.
struct Before<'a>(&'a GhParams);

impl PointKernel for Before<'_> {
    fn nf(&self) -> usize {
        NF
    }
    fn second_order(&self) -> usize {
        10
    }
    fn dissipated(&self) -> usize {
        H
    }
    fn rhs(&self, u: &[f64], d: &PointDerivs, out: &mut [f64]) {
        out.copy_from_slice(&before::rhs_point(u, &GhKernel::derivs(d), self.0));
    }
}

/// The shift, by the grid's own function before (its operations are not those of `split`).
fn shift_before(g: &[f64]) -> [f64; 3] {
    let (gxx, gxy, gxz, gyy, gyz, gzz) = (g[4], g[5], g[6], g[7], g[8], g[9]);
    let cxx = gyy * gzz - gyz * gyz;
    let cxy = gxz * gyz - gxy * gzz;
    let cxz = gxy * gyz - gxz * gyy;
    let cyy = gxx * gzz - gxz * gxz;
    let cyz = gxy * gxz - gxx * gyz;
    let czz = gxx * gyy - gxy * gxy;
    let idet = 1.0 / (gxx * cxx + gxy * cxy + gxz * cxz);
    [(cxx * g[1] + cxy * g[2] + cxz * g[3]) * idet, (cxy * g[1] + cyy * g[2] + cyz * g[3]) * idet, (cxz * g[1] + cyz * g[2] + czz * g[3]) * idet]
}

/// The rates of the evolved points as a grid computed them before, one point after the other, with the copies of simple excision. The band is left out: its
/// function has not changed.
fn rhs_before(g: &GhGrid, p: &GhParams, eps_ko: f64) -> Vec<f64> {
    let [_, ny, nz] = g.dims();
    let h = g.h();
    let periodic = g.boundary() == GhBoundary::Periodic;
    let inside = |idx: [usize; 3]| periodic || (0..3).all(|a| (BAND..g.dims()[a] - BAND).contains(&idx[a]));
    let nb = |idx: [usize; 3], a: usize, o: i64| {
        let mut j = idx;
        let v = idx[a] as i64 + o;
        j[a] = if periodic { v.rem_euclid(g.dims()[a] as i64) as usize } else { v as usize };
        g.index(j[0], j[1], j[2])
    };
    let mut rhs = vec![0.0; g.raw().len()];
    let scale = eps_ko / (64.0 * h);
    let i12h2 = 1.0 / (12.0 * h * h);
    for q in 0..g.npts() {
        let idx = [q / (ny * nz), (q / nz) % ny, q % nz];
        let code = g.codes().map_or(FULL, |c| c[q]);
        if !inside(idx) || code & ACTIVE == 0 {
            continue;
        }
        let row = &mut rhs[q * NF..(q + 1) * NF];
        let u = &g.raw()[q * NF..(q + 1) * NF];
        row.copy_from_slice(&before::rhs_point(u, &g.derivs(idx[0], idx[1], idx[2]), p));
        let sixth = |f: usize, a: usize| {
            let v = |k: i64| g.raw()[nb(idx, a, k) * NF + f];
            v(3) - 6.0 * v(2) + 15.0 * v(1) - 20.0 * v(0) + 15.0 * v(-1) - 6.0 * v(-2) + v(-3)
        };
        let full = |a: usize| stencils::left(code, a) == 3 && stencils::right(code, a) == 3;
        if g.shift_term() {
            let b = shift_before(u);
            for f in 0..10 {
                let mut s = 0.0;
                for a in (0..3).filter(|a| full(*a)) {
                    s += b[a] * b[a] * sixth(f, a);
                }
                row[Q + f] += i12h2 * s;
            }
        }
        if eps_ko != 0.0 {
            for (f, r) in row.iter_mut().enumerate().take(H) {
                let mut s = 0.0;
                for a in (0..3).filter(|a| full(*a)) {
                    s += sixth(f, a);
                }
                *r += scale * s;
            }
        }
    }
    for c in g.copy_list() {
        for f in 0..NF {
            rhs[c.point * NF + f] = c.w[0] * rhs[c.src[0] * NF + f] + c.w[1] * rhs[c.src[1] * NF + f];
        }
    }
    rhs
}

/// The rates of `r` without those of the band.
fn without_band(g: &GhGrid, mut r: Vec<f64>) -> Vec<f64> {
    let [_, ny, nz] = g.dims();
    if g.boundary() != GhBoundary::Periodic {
        for (q, r) in r.chunks_mut(NF).enumerate() {
            if ![q / (ny * nz), (q / nz) % ny, q % nz].iter().zip(g.dims()).all(|(i, n)| (BAND..n - BAND).contains(i)) {
                r.fill(0.0);
            }
        }
    }
    r
}

fn random() -> impl FnMut() -> f64 {
    let mut x = 0x2545_f491_4f6c_dd1du64;
    move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Fields without any smoothness round flat space; `far`: also numbers of 10^−310 to 10^290, a spatial metric that is none, a lapse² below zero,
/// no shift and zeros of either sign.
fn fill(data: &mut [f64], far: bool) {
    let mut r = random();
    let points = data.len() / NF;
    for (p, u) in data.chunks_mut(NF).enumerate() {
        for (f, v) in u.iter_mut().enumerate() {
            *v = GhGrid::flat(f) + 0.2 * r() - 0.1;
        }
        if far {
            match (r() * 40.0) as usize {
                0 => u[G] = 0.3 * r(),
                1 => u[G + 4] = -r(),
                2 => u[G + 4..G + 10].fill(0.0),
                3 | 4 => u[(r() * NF as f64) as usize] *= [1e-290, 1e-310, 1e200, 1e290][(r() * 4.0) as usize],
                _ => {}
            }
            if p < points / 3 {
                (1..4).for_each(|i| u[G + i] = if i == 2 { -0.0 } else { 0.0 });
                u[Q + 5] = -0.0;
                u[H + 1] = 1e-295;
            }
        }
    }
}

/// Every set of options that changes the operations, and numbers that do not.
fn options() -> Vec<GhParams> {
    let p = GhParams::default();
    vec![
        p,
        GhParams { gamma0: 0.9, velocity: [0.3, -0.2, 0.1], ..p },
        GhParams { mu_s: 0.7, ..p },
        GhParams { gamma0: 1.3, mu_l: 0.4, ..p },
        GhParams { gamma0: 0.9, mu_l: 0.4, mu_s: 0.7, exponent: 0.3, velocity: [0.0, 0.5, -0.0] },
    ]
}

/// (values that differ, values, those that are finite and not zero)
fn compare(count: &mut [usize; 3], a: &[f64], b: &[f64]) {
    assert_eq!(a.len(), b.len());
    count[0] += a.iter().zip(b).filter(|(a, b)| a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan())).count();
    count[1] += a.len();
    count[2] += a.iter().filter(|a| a.is_finite() && **a != 0.0).count();
}

/// Periodic, radiative and fixed grids, with a sphere cut out and both ways to treat its surface.
fn grids(far: bool) -> Vec<(&'static str, GhGrid)> {
    let grid = |mut g: GhGrid| {
        fill(g.raw_mut(), far);
        g
    };
    let cut = |copies: bool, reach: u32| {
        let mut g = grid(GhGrid::new(25, 0.2, GhBoundary::Radiative, [0.0; 3]));
        g.set_copy_reach(reach).unwrap();
        g.set_copy_rhs(copies).unwrap();
        g.set_excision(Some(Excision::sphere([0.1, 0.0, -0.05], 0.75))).unwrap();
        g
    };
    let mut channel = grid(GhGrid::new_box([90, 1, 1], 0.01));
    channel.set_shift_term(true);
    let mut term = cut(true, 3);
    term.set_shift_term(true);
    vec![
        ("periodic channel", channel),
        ("periodic box", grid(GhGrid::new_box([5, 6, 70], 0.3))),
        ("fixed band", grid(GhGrid::new(17, 0.37, GhBoundary::Fixed, [1.0, 0.0, 0.0]))),
        ("radiative band", grid(GhGrid::new(17, 0.37, GhBoundary::Radiative, [0.0; 3]))),
        ("excision, copied", cut(true, 2)),
        ("excision, one-sided", cut(false, 2)),
        ("excision, shift term", term),
    ]
}

#[test]
fn the_list_gives_the_bits_of_the_functions_before() {
    let mut all = [0; 3];
    for far in [false, true] {
        for (name, g) in grids(far) {
            for p in options() {
                for eps in [0.0, 0.3] {
                    let mut count = [0; 3];
                    compare(&mut count, &rhs_before(&g, &p, eps), &without_band(&g, g.rhs(&p, eps)));
                    assert_eq!(count[0], 0, "{name}, far {far}, {p:?}, {eps}: {count:?}");
                    (0..3).for_each(|k| all[k] += count[k]);
                }
            }
        }
    }
    println!("rates on grids: {} of {} values differ ({} finite and not zero)", all[0], all[1], all[2]);
    assert!(all[2] > 1_000_000);
}

#[test]
fn a_point_gives_the_bits_of_the_functions_before() {
    let mut count = [0; 3];
    for far in [false, true] {
        let mut g = GhGrid::new(17, 0.37, GhBoundary::Fixed, [0.0; 3]);
        fill(g.raw_mut(), far);
        for p in options() {
            for i in 3..14 * 11 * 11 {
                let (ix, iy, iz) = (3 + i % 11, 3 + i / 11 % 11, 3 + i / 121 % 11);
                let (u, d) = (g.at(ix, iy, iz), g.derivs(ix, iy, iz));
                compare(&mut count, &before::rhs_point(u, &d, &p), &equations::rhs_point(u, &d, &p));
                compare(&mut count, &before::constraint(u, &d, &p), &equations::constraint(u, &d, &p));
            }
        }
    }
    println!("at points: {} of {} values differ ({} finite and not zero)", count[0], count[1], count[2]);
    assert!(count[0] == 0 && count[2] > 100_000);
}

/// Seconds on one thread, in turns.
#[test]
#[ignore = "a measurement: run it alone, with RAYON_NUM_THREADS=1"]
fn gh_speed() {
    let mut g = GhGrid::new(65, 0.1, GhBoundary::Fixed, [0.0; 3]);
    fill(g.raw_mut(), false);
    let load = || std::fs::read_to_string("/proc/loadavg").unwrap_or_default().trim().to_string();
    println!("load before: {}", load());
    for (name, p) in [("no damped wave", GhParams { gamma0: 0.9, ..Default::default() }), ("damped wave", options()[4])] {
        let mut t = [vec![], vec![], vec![]];
        for _ in 0..7 {
            for (k, t) in t.iter_mut().enumerate() {
                let start = std::time::Instant::now();
                match k {
                    0 => drop(std::hint::black_box(g.rhs_kernel(&Before(&p), 0.1))),
                    1 => drop(std::hint::black_box(g.rhs(&p, 0.1))),
                    _ => {
                        let mut s = 0.0;
                        for i in 0..59usize.pow(3) {
                            s += std::hint::black_box(g.point_derivs(3 + i / 3481, 3 + i / 59 % 59, 3 + i % 59, 10)).d1[0][0];
                        }
                        std::hint::black_box(s);
                    }
                }
                t.push(start.elapsed().as_secs_f64() / 59f64.powi(3) * 1e9);
            }
        }
        let [a, b, c] = t.map(|mut t| {
            t.sort_by(f64::total_cmp);
            t[3]
        });
        println!("{name}: before {a:.0} ns, list {b:.0} ns a point: {:.2} times (the differences point by point alone: {c:.0} ns); load {}", a / b, load());
    }
}
