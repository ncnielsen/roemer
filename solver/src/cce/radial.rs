//! The compactified radial direction y ∈ [−1, 1] (y = −1 the worldtube, y = 1 null infinity): Legendre–Gauss–Lobatto
//! collocation, differentiation, the radial integrals of the hypersurface equations and the radial filter.
//!
//! The hypersurface equations of Moxon, Scheel & Teukolsky 2020 (arXiv:2007.01339, Sec. IV A) come in three forms:
//!
//! - ∂_y F = S (β and U, eq. 48),
//! - (1 − y) ∂_y F + 2 F = S (Q and W, eq. 49; the right-hand side is "pole part + (1 − y) regular part"),
//! - (1 − y) ∂_y H + L H + L̄ H̄ = S (H, eqs. 50–51; complex, coupled to its conjugate),
//!
//! each with its value at the worldtube given. They are solved here by collocation at the Gauss–Lobatto nodes, the
//! equation's row at y = −1 replaced by the boundary value (as the SpECTRE implementation does for H,
//! arXiv:2110.08635 and its `LinearSolve.cpp`). For the second form the homogeneous solution (1 − y)² is fixed by the
//! boundary value; a source whose (1 − y)² part does not vanish would need a logarithm (the regularity condition,
//! eq. 69), which the partially flat gauge avoids.
//!
//! Volume data are stored shell by shell: index i_y × n_angular + p, i_y = 0 at the worldtube.

use super::complex::C64;

/// Legendre–Gauss–Lobatto nodes on [−1, 1] (ascending, both ends included) and weights, n ≥ 2 points.
pub fn lgl_nodes(n: usize) -> (Vec<f64>, Vec<f64>) {
    assert!(n >= 2);
    let nn = n - 1;
    let mut x: Vec<f64> = (0..n).map(|k| -(std::f64::consts::PI * k as f64 / nn as f64).cos()).collect();
    let legendre = |z: f64| {
        // (P_nn(z), P_{nn−1}(z))
        let (mut p0, mut p1) = (1.0, z);
        if nn == 0 {
            return (1.0, 0.0);
        }
        for j in 2..=nn {
            let p2 = ((2 * j - 1) as f64 * z * p1 - (j - 1) as f64 * p0) / j as f64;
            p0 = p1;
            p1 = p2;
        }
        (p1, p0)
    };
    for k in 1..nn {
        for _ in 0..100 {
            let (p, pm) = legendre(x[k]);
            let dx = (x[k] * p - pm) / (n as f64 * p);
            x[k] -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
    }
    let w = x.iter().map(|&z| 2.0 / (n as f64 * nn as f64 * legendre(z).0.powi(2))).collect();
    (x, w)
}

/// A small dense real matrix (row-major).
#[derive(Clone, Debug)]
pub struct Matrix {
    pub n: usize,
    pub a: Vec<f64>,
}

impl Matrix {
    pub fn zeros(n: usize) -> Self {
        Self { n, a: vec![0.0; n * n] }
    }
    pub fn identity(n: usize) -> Self {
        let mut m = Self::zeros(n);
        for i in 0..n {
            m.a[i * n + i] = 1.0;
        }
        m
    }
    #[inline]
    pub fn at(&self, i: usize, j: usize) -> f64 {
        self.a[i * self.n + j]
    }
    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        self.a[i * self.n + j] = v;
    }
    pub fn mul(&self, o: &Matrix) -> Matrix {
        let n = self.n;
        let mut r = Matrix::zeros(n);
        for i in 0..n {
            for k in 0..n {
                let v = self.at(i, k);
                if v != 0.0 {
                    for j in 0..n {
                        r.a[i * n + j] += v * o.at(k, j);
                    }
                }
            }
        }
        r
    }
    /// The inverse, by Gauss–Jordan elimination with partial pivoting.
    pub fn inverse(&self) -> Matrix {
        let n = self.n;
        let mut m = self.clone();
        let mut inv = Matrix::identity(n);
        for c in 0..n {
            let p = (c..n).max_by(|&i, &j| m.at(i, c).abs().total_cmp(&m.at(j, c).abs())).unwrap();
            if p != c {
                for j in 0..n {
                    m.a.swap(c * n + j, p * n + j);
                    inv.a.swap(c * n + j, p * n + j);
                }
            }
            let d = m.at(c, c);
            assert!(d != 0.0, "singular matrix");
            for j in 0..n {
                m.a[c * n + j] /= d;
                inv.a[c * n + j] /= d;
            }
            for i in 0..n {
                if i != c {
                    let f = m.at(i, c);
                    if f != 0.0 {
                        for j in 0..n {
                            m.a[i * n + j] -= f * m.at(c, j);
                            inv.a[i * n + j] -= f * inv.at(c, j);
                        }
                    }
                }
            }
        }
        inv
    }
    /// y = M x for complex x.
    pub fn apply(&self, x: &[C64]) -> Vec<C64> {
        (0..self.n).map(|i| (0..self.n).map(|j| x[j] * self.at(i, j)).sum()).collect()
    }
}

/// Solve the dense real system `a x = b` (n × n, row-major, destroyed) by Gaussian elimination with partial pivoting.
pub fn solve_dense(a: &mut [f64], b: &mut [f64], n: usize) {
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| a[i * n + c].abs().total_cmp(&a[j * n + c].abs())).unwrap();
        if p != c {
            for j in 0..n {
                a.swap(c * n + j, p * n + j);
            }
            b.swap(c, p);
        }
        let d = a[c * n + c];
        for i in (c + 1)..n {
            let f = a[i * n + c] / d;
            if f != 0.0 {
                for j in c..n {
                    a[i * n + j] -= f * a[c * n + j];
                }
                b[i] -= f * b[c];
            }
        }
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= a[i * n + j] * b[j];
        }
        b[i] = s / a[i * n + i];
    }
}

/// The radial operators of one resolution.
pub struct Radial {
    pub n: usize,
    /// The nodes y_i (ascending: y_0 = −1 the worldtube, y_{n−1} = 1 null infinity).
    pub y: Vec<f64>,
    pub weights: Vec<f64>,
    /// ∂_y at the nodes.
    pub d: Matrix,
    /// ∂_y F = S with F(−1) given: F = int_plain · (F(−1), S_1, …, S_{n−1}).
    int_plain: Matrix,
    /// (1 − y) ∂_y F + 2F = S with F(−1) given.
    int_pole: Matrix,
    /// The exponential filter on the Legendre modes.
    filter: Matrix,
}

impl Radial {
    /// Operators for `n` points, the filter exp(−α (k/(n−1))^{2p}) on Legendre mode k (SpECTRE's defaults α = 35,
    /// p = 64 leave every mode but the highest essentially untouched).
    pub fn new(n: usize, filter_alpha: f64, filter_half_power: u32) -> Self {
        let (y, weights) = lgl_nodes(n);
        let nn = n - 1;
        let leg = |k: usize, z: f64| {
            let (mut p0, mut p1) = (1.0, z);
            if k == 0 {
                return 1.0;
            }
            for j in 2..=k {
                let p2 = ((2 * j - 1) as f64 * z * p1 - (j - 1) as f64 * p0) / j as f64;
                p0 = p1;
                p1 = p2;
            }
            p1
        };
        let mut d = Matrix::zeros(n);
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    d.set(i, j, leg(nn, y[i]) / (leg(nn, y[j]) * (y[i] - y[j])));
                }
            }
        }
        d.set(0, 0, -((n * nn) as f64) / 4.0);
        d.set(nn, nn, (n * nn) as f64 / 4.0);
        let mut plain = d.clone();
        let mut pole = Matrix::zeros(n);
        for i in 0..n {
            for j in 0..n {
                pole.set(i, j, (1.0 - y[i]) * d.at(i, j) + if i == j { 2.0 } else { 0.0 });
            }
        }
        for j in 0..n {
            plain.set(0, j, if j == 0 { 1.0 } else { 0.0 });
            pole.set(0, j, if j == 0 { 1.0 } else { 0.0 });
        }
        let mut v = Matrix::zeros(n);
        for i in 0..n {
            for k in 0..n {
                v.set(i, k, leg(k, y[i]));
            }
        }
        let mut sigma = Matrix::zeros(n);
        for k in 0..n {
            sigma.set(k, k, (-filter_alpha * (k as f64 / nn as f64).powi(2 * filter_half_power as i32)).exp());
        }
        let filter = v.mul(&sigma).mul(&v.inverse());
        Self { n, y, weights, d, int_plain: plain.inverse(), int_pole: pole.inverse(), filter }
    }

    /// 1 − y at each node.
    pub fn one_minus_y(&self) -> Vec<f64> {
        self.y.iter().map(|y| 1.0 - y).collect()
    }

    /// ∂_y of volume data (n_ang points per shell).
    pub fn dy(&self, f: &[C64], n_ang: usize) -> Vec<C64> {
        let n = self.n;
        let mut out = vec![C64::ZERO; f.len()];
        for i in 0..n {
            for j in 0..n {
                let dij = self.d.at(i, j);
                if dij == 0.0 {
                    continue;
                }
                let (o, src) = (&mut out[i * n_ang..(i + 1) * n_ang], &f[j * n_ang..(j + 1) * n_ang]);
                for p in 0..n_ang {
                    o[p] += src[p] * dij;
                }
            }
        }
        out
    }

    fn apply_columns(&self, m: &Matrix, rhs: &[C64], boundary: &[C64], n_ang: usize) -> Vec<C64> {
        let n = self.n;
        let mut out = vec![C64::ZERO; rhs.len()];
        for i in 0..n {
            for j in 0..n {
                let mij = m.at(i, j);
                if mij == 0.0 {
                    continue;
                }
                let o = &mut out[i * n_ang..(i + 1) * n_ang];
                if j == 0 {
                    for p in 0..n_ang {
                        o[p] += boundary[p] * mij;
                    }
                } else {
                    let src = &rhs[j * n_ang..(j + 1) * n_ang];
                    for p in 0..n_ang {
                        o[p] += src[p] * mij;
                    }
                }
            }
        }
        out
    }

    /// ∂_y F = S, F(−1) = boundary.
    pub fn integrate(&self, s: &[C64], boundary: &[C64], n_ang: usize) -> Vec<C64> {
        self.apply_columns(&self.int_plain, s, boundary, n_ang)
    }

    /// (1 − y) ∂_y F + 2F = S, F(−1) = boundary.
    pub fn integrate_pole(&self, s: &[C64], boundary: &[C64], n_ang: usize) -> Vec<C64> {
        self.apply_columns(&self.int_pole, s, boundary, n_ang)
    }

    /// (1 − y) ∂_y H + L H + Lc H̄ = S, H(−1) = boundary, at each angular point: a real 2n × 2n system for
    /// (Re H, Im H) (Moxon et al. 2020, eq. 51), with L H + Lc H̄ = (Re(L+Lc) Re H − Im(L−Lc) Im H) +
    /// i (Im(L+Lc) Re H + Re(L−Lc) Im H).
    pub fn integrate_h(&self, s: &[C64], l: &[C64], lc: &[C64], boundary: &[C64], n_ang: usize) -> Vec<C64> {
        use rayon::prelude::*;
        let n = self.n;
        let m = 2 * n;
        let omy = self.one_minus_y();
        let cols: Vec<Vec<C64>> = (0..n_ang)
            .into_par_iter()
            .map(|p| {
                let mut a = vec![0.0; m * m];
                let mut b = vec![0.0; m];
                for i in 0..n {
                    for j in 0..n {
                        let v = omy[i] * self.d.at(i, j);
                        a[i * m + j] = v;
                        a[(n + i) * m + n + j] = v;
                    }
                    let k = i * n_ang + p;
                    let (sum, diff) = (l[k] + lc[k], l[k] - lc[k]);
                    a[i * m + i] += sum.re;
                    a[i * m + n + i] -= diff.im;
                    a[(n + i) * m + i] += sum.im;
                    a[(n + i) * m + n + i] += diff.re;
                    b[i] = s[k].re;
                    b[n + i] = s[k].im;
                }
                for j in 0..m {
                    a[j] = 0.0;
                    a[n * m + j] = 0.0;
                }
                a[0] = 1.0;
                a[n * m + n] = 1.0;
                b[0] = boundary[p].re;
                b[n] = boundary[p].im;
                solve_dense(&mut a, &mut b, m);
                (0..n).map(|i| C64::new(b[i], b[n + i])).collect()
            })
            .collect();
        let mut out = vec![C64::ZERO; n * n_ang];
        for (p, c) in cols.iter().enumerate() {
            for i in 0..n {
                out[i * n_ang + p] = c[i];
            }
        }
        out
    }

    /// The radial filter applied to volume data.
    pub fn filter(&self, f: &mut [C64], n_ang: usize) {
        let out = self.apply_columns(&self.filter, f, &f[..n_ang].to_vec(), n_ang);
        f.copy_from_slice(&out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The three radial integrals reproduce polynomial solutions to round-off.
    #[test]
    fn radial_integrals_are_exact_for_polynomials() {
        let r = Radial::new(9, 35.0, 64);
        let n_ang = 2;
        let poly = |y: f64, k: usize| (1.0 - y).powi(k as i32);
        // F = 0.3 + (1−y) − 0.2 (1−y)^3 + 0.05 (1−y)^5
        let f = |y: f64| 0.3 + poly(y, 1) - 0.2 * poly(y, 3) + 0.05 * poly(y, 5);
        let df = |y: f64| -1.0 + 0.6 * poly(y, 2) - 0.25 * poly(y, 4);
        let vol = |g: &dyn Fn(f64) -> f64| -> Vec<C64> { r.y.iter().flat_map(|&y| vec![C64::new(g(y), 0.5 * g(y)); n_ang]).collect() };
        let b = vec![C64::new(f(-1.0), 0.5 * f(-1.0)); n_ang];
        let err = |a: &[C64], e: &[C64]| a.iter().zip(e).map(|(x, y)| (*x - *y).abs()).fold(0.0, f64::max);
        let exact = vol(&f);
        assert!(err(&r.integrate(&vol(&df), &b, n_ang), &exact) < 1e-12);
        assert!(err(&r.dy(&exact, n_ang), &vol(&df)) < 1e-11);
        // (1−y) F' + 2F: F with a (1−y)² part, which the boundary value fixes
        let g = |y: f64| f(y) + 0.7 * poly(y, 2);
        let rhs = |y: f64| (1.0 - y) * (df(y) - 1.4 * (1.0 - y)) + 2.0 * g(y);
        let bg = vec![C64::new(g(-1.0), 0.5 * g(-1.0)); n_ang];
        assert!(err(&r.integrate_pole(&vol(&rhs), &bg, n_ang), &vol(&g)) < 1e-11);
        // H: (1−y) H' + L H + Lc H̄ = S with complex L, Lc
        let hh = |y: f64| C64::new(f(y), -0.3 * poly(y, 2) + 0.1);
        let dh = |y: f64| C64::new(df(y), 0.6 * (1.0 - y));
        let (lv, lcv) = (C64::new(1.2, 0.3), C64::new(-0.1, 0.4));
        let mut s = Vec::new();
        let mut ex = Vec::new();
        for &y in &r.y {
            for _ in 0..n_ang {
                s.push(dh(y) * (1.0 - y) + lv * hh(y) + lcv * hh(y).conj());
                ex.push(hh(y));
            }
        }
        let lvec = vec![lv; s.len()];
        let lcvec = vec![lcv; s.len()];
        let bh = vec![hh(-1.0); n_ang];
        assert!(err(&r.integrate_h(&s, &lvec, &lcvec, &bh, n_ang), &ex) < 1e-11);
        // the filter leaves low polynomials untouched
        let mut fl = exact.clone();
        r.filter(&mut fl, n_ang);
        assert!(err(&fl, &exact) < 1e-12);
    }
}
