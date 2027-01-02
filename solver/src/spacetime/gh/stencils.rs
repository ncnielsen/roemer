//! The finite-difference stencils of the GH grids: fourth-order centred differences in the interior, fourth-order
//! biased and one-sided differences where a side has fewer than two points (the excision boundary, the outer band of
//! a radiative grid), Kreiss–Oliger dissipation only where three points lie on both sides.
//!
//! A stencil is a list of (offset, weight); the derivative is (Σ weight · u(offset)) / (12 h) for first and
//! (Σ weight · u(offset)) / (12 h²) for second derivatives, summed in the list's order. The GPU kernels
//! (gpu/src/gh.cu) hold the same lists in the same order.

/// A stencil: offsets and weights (unused entries have weight 0 and are skipped by the length).
#[derive(Clone, Copy, Debug)]
pub struct Stencil {
    pub len: usize,
    pub off: [i32; 6],
    pub w: [f64; 6],
}

const fn st(len: usize, off: [i32; 6], w: [f64; 6]) -> Stencil {
    Stencil { len, off, w }
}

/// First derivative, centred.
pub const D1_C: Stencil = st(4, [-2, -1, 1, 2, 0, 0], [1.0, -8.0, 8.0, -1.0, 0.0, 0.0]);
/// First derivative, one point on the left.
pub const D1_B: Stencil = st(5, [-1, 0, 1, 2, 3, 0], [-3.0, -10.0, 18.0, -6.0, 1.0, 0.0]);
/// First derivative, no point on the left.
pub const D1_F: Stencil = st(5, [0, 1, 2, 3, 4, 0], [-25.0, 48.0, -36.0, 16.0, -3.0, 0.0]);
/// Second derivative, centred.
pub const D2_C: Stencil = st(
    5,
    [-2, -1, 0, 1, 2, 0],
    [-1.0, 16.0, -30.0, 16.0, -1.0, 0.0],
);
/// Second derivative, one point on the left.
pub const D2_B: Stencil = st(6, [-1, 0, 1, 2, 3, 4], [10.0, -15.0, -4.0, 14.0, -6.0, 1.0]);
/// Second derivative, no point on the left.
pub const D2_F: Stencil = st(
    6,
    [0, 1, 2, 3, 4, 5],
    [45.0, -154.0, 214.0, -156.0, 61.0, -10.0],
);

/// First derivative of sixth order: the weights of u(k) − u(−k) for k = 1, 2, 3; divide by 60 h.
///
/// From the Taylor expansion: Σ k w = 30, Σ k³ w = Σ k⁵ w = 0.
pub const D1_SIXTH: [f64; 3] = [45.0, -9.0, 1.0];
/// Second derivative of sixth order: the weights of u(k) − 2u(0) + u(−k) for k = 1, 2, 3; divide by 180 h².
///
/// From the Taylor expansion: Σ k² w = 180, Σ k⁴ w = Σ k⁶ w = 0.
pub const D2_SIXTH: [f64; 3] = [270.0, -27.0, 2.0];
/// The eighth difference (D₊D₋)⁴ h⁸: the weights of u(k) − 2u(0) + u(−k) for k = 1 to 4.
///
/// Its symbol is (−4 sin²(kh/2))⁴ = 256 sin⁸(kh/2), which is never negative, so dissipation subtracts it.
pub const EIGHTH_DIFFERENCE: [f64; 4] = [-56.0, 28.0, -8.0, 1.0];

/// The shift term of sixth-order grids: this times (β^i)² times the eighth difference, over h², is subtracted from ∂_t²u.
///
/// With s = sin²(kh/2) the second difference along x^i has the symbol −4s(1 + s/3 + 8s²/45)/h², the square of the first
/// −4s(1 − s)(1 + 2s/3 + 8s²/15)²/h². The term adds −68s³/45 to the first bracket, which then vanishes at the shortest wave. The
/// square is larger in size by 4s (32/225) s³(1 − s)(5 + 2s)/h², never negative.
pub const SHIFT_TERM_SIXTH: f64 = 17.0 / 720.0;

/// The constraint-preserving edge: differences that sum by parts (Strand 1994; Mattsson & Nordström 2004), of second order at the four points
/// next to the edge and fourth order inside. With the weights `EDGE_WEIGHTS` h of these points (h for all others) ∫ u ∂u is a difference
/// of edge values, and ∫ u ∂²u is one less a sum of squares.
pub const EDGE_WEIGHTS: [f64; 4] = [17.0 / 48.0, 59.0 / 48.0, 43.0 / 48.0, 49.0 / 48.0];
/// How many points next to an edge have differences of their own there.
pub const EDGE_ROWS: usize = EDGE_WEIGHTS.len();
/// Their first derivatives, counted from a lower edge.
const D1_EDGE: [Stencil; EDGE_ROWS] = [
    st(4, [0, 1, 2, 3, 0, 0], [-288.0 / 17.0, 354.0 / 17.0, -48.0 / 17.0, -18.0 / 17.0, 0.0, 0.0]),
    st(2, [-1, 1, 0, 0, 0, 0], [-6.0, 6.0, 0.0, 0.0, 0.0, 0.0]),
    st(4, [-2, -1, 1, 2, 0, 0], [48.0 / 43.0, -354.0 / 43.0, 354.0 / 43.0, -48.0 / 43.0, 0.0, 0.0]),
    st(4, [-3, -1, 1, 2, 0, 0], [18.0 / 49.0, -354.0 / 49.0, 384.0 / 49.0, -48.0 / 49.0, 0.0, 0.0]),
];
/// Their second derivatives.
const D2_EDGE: [Stencil; EDGE_ROWS] = [
    st(4, [0, 1, 2, 3, 0, 0], [24.0, -60.0, 48.0, -12.0, 0.0, 0.0]),
    st(3, [-1, 0, 1, 0, 0, 0], [12.0, -24.0, 12.0, 0.0, 0.0, 0.0]),
    st(5, [-2, -1, 0, 1, 2, 0], [-48.0 / 43.0, 708.0 / 43.0, -1320.0 / 43.0, 708.0 / 43.0, -48.0 / 43.0, 0.0]),
    st(5, [-3, -1, 0, 1, 2, 0], [-12.0 / 49.0, 708.0 / 49.0, -1416.0 / 49.0, 768.0 / 49.0, -48.0 / 49.0, 0.0]),
];
/// The first derivative at the edge itself that belongs to [`D2_EDGE`]: of third order.
const AT_EDGE: Stencil = st(4, [0, 1, 2, 3, 0, 0], [-22.0, 36.0, -18.0, 4.0, 0.0, 0.0]);

/// The dissipation at the first, second and third point from the edge, and at the fourth: the weights of u(0) to u(6), counted from the edge.
///
/// They are −ΔᵀΔ of the third differences Δ that fit on the grid, over [`EDGE_WEIGHTS`], so that it takes energy away in the same sum.
pub const EDGE_DISSIPATION: [[f64; 7]; EDGE_ROWS] = {
    let mut w = [
        [-1.0, 3.0, -3.0, 1.0, 0.0, 0.0, 0.0],
        [3.0, -10.0, 12.0, -6.0, 1.0, 0.0, 0.0],
        [-3.0, 12.0, -19.0, 15.0, -6.0, 1.0, 0.0],
        [1.0, -6.0, 15.0, -20.0, 15.0, -6.0, 1.0],
    ];
    let mut i = 0;
    while i < EDGE_ROWS {
        let mut j = 0;
        while j < 7 {
            w[i][j] /= EDGE_WEIGHTS[i];
            j += 1;
        }
        i += 1;
    }
    w
};

/// The first and the second derivative of a constraint-preserving edge at point `i` of `n` along an axis.
pub fn at_edge(i: usize, n: usize) -> (Stencil, Stencil) {
    if i < EDGE_ROWS {
        (D1_EDGE[i], D2_EDGE[i])
    } else if i + EDGE_ROWS >= n {
        (mirror(D1_EDGE[n - 1 - i], true), mirror(D2_EDGE[n - 1 - i], false))
    } else {
        (D1_C, D2_C)
    }
}

/// The first derivative at the edge itself, lower or upper.
pub fn through_edge(upper: bool) -> Stencil {
    if upper { mirror(AT_EDGE, true) } else { AT_EDGE }
}

/// The mirror image (fewer points on the right): offsets negated; first derivatives also change sign.
const fn mirror(s: Stencil, odd: bool) -> Stencil {
    let mut off = [0i32; 6];
    let mut w = [0.0f64; 6];
    let mut i = 0;
    while i < 6 {
        off[i] = -s.off[i];
        w[i] = if odd { -s.w[i] } else { s.w[i] };
        i += 1;
    }
    Stencil { len: s.len, off, w }
}

pub const D1_BR: Stencil = mirror(D1_B, true);
pub const D1_FR: Stencil = mirror(D1_F, true);
pub const D2_BR: Stencil = mirror(D2_B, false);
pub const D2_FR: Stencil = mirror(D2_F, false);

/// The first-derivative stencil for `l` points available on the left and `r` on the right (each capped at 3).
#[inline]
pub fn first(l: u32, r: u32) -> &'static Stencil {
    if l >= 2 && r >= 2 {
        &D1_C
    } else if l <= r {
        if l == 1 { &D1_B } else { &D1_F }
    } else if r == 1 {
        &D1_BR
    } else {
        &D1_FR
    }
}

/// The second-derivative stencil for `l` and `r` points available on the left and right.
#[inline]
pub fn second(l: u32, r: u32) -> &'static Stencil {
    if l >= 2 && r >= 2 {
        &D2_C
    } else if l <= r {
        if l == 1 { &D2_B } else { &D2_F }
    } else if r == 1 {
        &D2_BR
    } else {
        &D2_FR
    }
}

/// The availability code of a point: per axis the points available on the left and right (0..=3, two bits each:
/// lx | rx << 2 | ly << 4 | ry << 6 | lz << 8 | rz << 10) and bit 12 for an evolved (not excised) point.
pub const FULL: u32 = 0xfff | ACTIVE;
pub const ACTIVE: u32 = 1 << 12;
/// On a sixth-order grid: an evolved point that reads no excised one, so that it has time derivatives of its own.
pub const CENTRED: u32 = 1 << 13;

#[inline]
pub fn left(code: u32, axis: usize) -> u32 {
    (code >> (4 * axis)) & 3
}

#[inline]
pub fn right(code: u32, axis: usize) -> u32 {
    (code >> (4 * axis + 2)) & 3
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Σ w (x(k)^degree ± x(−k)^degree − 2·0^degree), as the sixth-order weights are applied.
    fn applied(w: &[f64], degree: i32, odd: bool) -> f64 {
        w.iter()
            .zip(1..)
            .map(|(w, k)| {
                let (right, left) = ((k as f64).powi(degree), (-k as f64).powi(degree));
                w * if odd {
                    right - left
                } else {
                    right - 2.0 * 0f64.powi(degree) + left
                }
            })
            .sum()
    }

    /// The sixth-order weights are exact up to degree 6 (first) and 7 (second derivative), and not one degree of their parity further;
    /// the eighth difference is zero up to degree 7 and 8! for degree 8.
    #[test]
    fn sixth_order_weights_are_exact_for_polynomials() {
        for degree in 0..=6 {
            assert_eq!(
                applied(&D1_SIXTH, degree, true),
                if degree == 1 { 60.0 } else { 0.0 },
                "first, degree {degree}"
            );
        }
        for degree in 0..=7 {
            assert_eq!(
                applied(&D2_SIXTH, degree, false),
                if degree == 2 { 360.0 } else { 0.0 },
                "second, degree {degree}"
            );
            assert_eq!(
                applied(&EIGHTH_DIFFERENCE, degree, false),
                0.0,
                "eighth, degree {degree}"
            );
        }
        assert_ne!(applied(&D1_SIXTH, 7, true), 0.0);
        assert_ne!(applied(&D2_SIXTH, 8, false), 0.0);
        assert_eq!(applied(&EIGHTH_DIFFERENCE, 8, false), 40320.0);
    }

    /// With the shift term the second difference is at no wavelength larger than the square of the first one, so that the
    /// frequencies of the shifted wave equation are real; without it, it is.
    #[test]
    fn the_sixth_order_shift_term_keeps_frequencies_real() {
        let symbol = |w: &[f64], k: f64| -> f64 {
            w.iter()
                .zip(1..)
                .map(|(w, n)| w * 2.0 * ((n as f64 * k).cos() - 1.0))
                .sum()
        };
        let mut without = 0.0f64;
        for step in 1..=1000 {
            let k = std::f64::consts::PI * step as f64 / 1000.0;
            let first: f64 = D1_SIXTH
                .iter()
                .zip(1..)
                .map(|(w, n)| w * 2.0 * (n as f64 * k).sin())
                .sum::<f64>()
                / 60.0;
            let second = -symbol(&D2_SIXTH, k) / 180.0;
            let term = SHIFT_TERM_SIXTH * symbol(&EIGHTH_DIFFERENCE, k);
            assert!(
                second - term <= first * first + 1e-13,
                "k h = {k}: {} over {}",
                second - term,
                first * first
            );
            without = without.max(second - first * first);
        }
        assert!(without > 1.0);
    }

    /// Every stencil is fourth order: first derivatives exact for polynomials up to degree 4, second derivatives up
    /// to degree 5.
    #[test]
    fn stencils_are_exact_for_quartics() {
        for (s, second_d) in [
            (D1_C, false),
            (D1_B, false),
            (D1_F, false),
            (D1_BR, false),
            (D1_FR, false),
            (D2_C, true),
            (D2_B, true),
            (D2_F, true),
            (D2_BR, true),
            (D2_FR, true),
        ] {
            for deg in 0..=(if second_d { 5 } else { 4 }) {
                // derivative at 0 of x^deg (unit spacing)
                let mut v = 0.0;
                for k in 0..s.len {
                    v += s.w[k] * (s.off[k] as f64).powi(deg);
                }
                v /= 12.0;
                let exact = if second_d {
                    if deg == 2 { 2.0 } else { 0.0 }
                } else if deg == 1 {
                    1.0
                } else {
                    0.0
                };
                assert!(
                    (v - exact).abs() < 1e-12,
                    "{s:?} degree {deg}: {v} vs {exact}"
                );
            }
        }
    }
}
