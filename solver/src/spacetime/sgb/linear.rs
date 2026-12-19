//! The dense linear system solved at every point.

/// The number of unknowns: ∂_t² g_ab (10) and ∂_t² φ.
pub const NU: usize = 11;

/// Solves m x = r by Gaussian elimination with partial pivoting. `None` if a pivot is zero or not finite (the equations
/// cannot be solved for the second time derivatives there).
pub fn solve(m: &mut [[f64; NU]; NU], r: &mut [f64; NU]) -> Option<[f64; NU]> {
    for c in 0..NU {
        let mut p = c;
        for i in c + 1..NU {
            if m[i][c].abs() > m[p][c].abs() {
                p = i;
            }
        }
        if m[p][c] == 0.0 || !m[p][c].is_finite() {
            return None;
        }
        if p != c {
            m.swap(p, c);
            r.swap(p, c);
        }
        let inv = 1.0 / m[c][c];
        for i in c + 1..NU {
            let f = m[i][c] * inv;
            if f != 0.0 {
                for k in c + 1..NU {
                    m[i][k] -= f * m[c][k];
                }
                r[i] -= f * r[c];
            }
        }
    }
    let mut x = [0.0; NU];
    for c in (0..NU).rev() {
        let mut s = r[c];
        for k in c + 1..NU {
            s -= m[c][k] * x[k];
        }
        x[c] = s / m[c][c];
    }
    Some(x)
}
