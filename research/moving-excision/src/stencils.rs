//! The finite-difference stencils of the GH branch (`feat/gh-excision`, `solver/src/spacetime/gh/stencils.rs`),
//! copied unchanged: fourth-order centred differences in the interior, fourth-order biased and one-sided differences
//! where a side has fewer than two points. A stencil is a list of (offset, weight); the derivative is
//! (Σ weight · u(offset)) / (12 h) for first and (Σ weight · u(offset)) / (12 h²) for second derivatives.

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
pub const D2_C: Stencil = st(5, [-2, -1, 0, 1, 2, 0], [-1.0, 16.0, -30.0, 16.0, -1.0, 0.0]);
/// Second derivative, one point on the left.
pub const D2_B: Stencil = st(6, [-1, 0, 1, 2, 3, 4], [10.0, -15.0, -4.0, 14.0, -6.0, 1.0]);
/// Second derivative, no point on the left.
pub const D2_F: Stencil = st(6, [0, 1, 2, 3, 4, 5], [45.0, -154.0, 214.0, -156.0, 61.0, -10.0]);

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

#[inline]
pub fn left(code: u32, axis: usize) -> u32 {
    (code >> (4 * axis)) & 3
}

#[inline]
pub fn right(code: u32, axis: usize) -> u32 {
    (code >> (4 * axis + 2)) & 3
}

