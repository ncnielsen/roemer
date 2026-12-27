//! The decisions in whole cells against the ones with positions, which they replaced.

use super::*;

/// Pseudo-random numbers (xorshift).
struct Dice(u64);

impl Dice {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    /// One of `lo..=hi`.
    fn of(&mut self, lo: i64, hi: i64) -> i64 {
        lo + (self.next() % (hi - lo + 1) as u64) as i64
    }
    fn cells(&mut self, reach: i64) -> Cells {
        std::array::from_fn(|_| self.of(-reach, reach))
    }
}

fn half_width(n: usize, h: f64) -> f64 {
    (n - 1) as f64 / 2.0 * h
}

/// With positions and a tolerance of 10⁻¹²: `d` from the parent's centre, the half-width `hc`, the parent's `hp_half` and its spacing.
fn fits_by_position(margin: usize, hc: f64, d: [f64; 3], hp_half: f64, hp: f64) -> bool {
    d.iter().all(|x| x.abs() + hc <= hp_half - margin as f64 * hp + 1e-12)
}

fn overlap_by_position(a: [f64; 3], ha: f64, b: [f64; 3], hb: f64) -> bool {
    (0..3).all(|k| (a[k] - b[k]).abs() <= ha + hb + 1e-12)
}

const SPACINGS: [f64; 6] = [1.0, 0.8, 0.4, 4.0 / 3.0, 2.5, 0.1];

/// A box of `n` points and a place for it that touches the margin on one axis or misses it by one cell, on the others anywhere inside.
fn at_the_margin(dice: &mut Dice, parent_n: usize, margin: usize, out: i64) -> (usize, Cells) {
    let room = (parent_n as i64 - 1) / 2 - margin as i64;
    let quarter = dice.of(1, (room - 1).min(40));
    let reach = room - quarter;
    let mut d = dice.cells(reach);
    d[dice.of(0, 2) as usize] = if dice.next().is_multiple_of(2) { reach + out } else { -reach - out };
    (4 * quarter as usize + 1, d)
}

/// The same answers as with positions, within 10,000 of the centre: boxes anywhere, exactly at the margin, one cell farther, exactly touching.
#[test]
fn the_same_decisions_as_with_positions() {
    let mut dice = Dice(20261227);
    let (mut pairs, mut differ, mut yes) = (0u64, [0u64; 3], [0u64; 2]);
    let mut farthest = 0.0f64;
    while pairs < 150_000 {
        let h0 = SPACINGS[dice.of(0, 5) as usize];
        let level = dice.of(0, 6);
        let hp = h0 / (1u64 << level) as f64;
        let parent_n = 2 * dice.of(20, 200) as usize + 1;
        let margin = dice.of(4, 5) as usize;
        // the parent anywhere on its lattice, so that the child stays within 10,000
        let parent = dice.cells((9_000.0 / (2.0 * hp)) as i64);
        let up: [f64; 3] = parent.map(|c| c as f64 * 2.0 * hp);
        if half_width(parent_n, hp) > 1000.0 {
            continue;
        }
        let (n, d) = match pairs % 3 {
            0 => (4 * dice.of(1, 40) as usize + 1, dice.cells(parent_n as i64 / 2)),
            1 => at_the_margin(&mut dice, parent_n, margin, 0),
            _ => at_the_margin(&mut dice, parent_n, margin, 1),
        };
        let place: Cells = std::array::from_fn(|a| 2 * parent[a] + d[a]);
        let origin: [f64; 3] = std::array::from_fn(|a| up[a] + d[a] as f64 * hp);
        farthest = origin.iter().fold(farthest, |f, v| f.max(v.abs()));
        let (hc, h) = (half_width(n, 0.5 * hp), 0.5 * hp);
        // fits
        let new = fits(n, offset(place, parent), parent_n, margin);
        let old = fits_by_position(margin, hc, std::array::from_fn(|a| origin[a] - up[a]), half_width(parent_n, hp), hp);
        differ[0] += (new != old) as u64;
        yes[0] += new as u64;
        // overlaps: a second box anywhere near, exactly touching on one axis, or one cell apart
        let m = 4 * dice.of(1, 40) as usize + 1;
        let touching = (n + m - 2) as i64 / 4;
        let mut by = dice.cells(touching);
        if !pairs.is_multiple_of(4) {
            by[dice.of(0, 2) as usize] = touching + (pairs % 2) as i64;
        }
        let other = moved(place, by);
        let there: [f64; 3] = std::array::from_fn(|a| origin[a] + by[a] as f64 * hp);
        let new = overlap(place, n, other, m);
        let old = overlap_by_position(origin, hc, there, half_width(m, h));
        differ[1] += (new != old) as u64;
        yes[1] += new as u64;
        // coincides: the parent's point under the child's first, and a point of the box in the other one
        let first: Cells = std::array::from_fn(|a| ((parent_n - 1) / 2) as i64 + ((origin[a] - up[a]) / hp).round() as i64 - ((n - 1) / 4) as i64);
        let i: [usize; 3] = std::array::from_fn(|_| dice.of(0, n as i64 - 1) as usize);
        let x: [f64; 3] = std::array::from_fn(|a| (i[a] as f64 - (n - 1) as f64 / 2.0) * h + origin[a]);
        let at: Cells = std::array::from_fn(|a| ((x[a] - there[a]) / h + (m - 1) as f64 / 2.0).round() as i64);
        let old = at.iter().all(|&v| v >= 0 && (v as usize) < m).then(|| at.map(|v| v as usize));
        differ[2] += (first != first_point(parent_n, n, offset(place, parent)) || old != point_in(i, between(place, n, other, m), m)) as u64;
        assert_eq!(read(origin, up, parent, hp), Some(place));
        pairs += 1;
    }
    println!("{pairs} pairs up to {farthest:.0} from the centre; other answers: fits {}, overlaps {}, coincides {}; {} fit, {} overlap", differ[0], differ[1], differ[2], yes[0], yes[1]);
    assert!(yes.iter().all(|&y| y > pairs / 10 && y < pairs * 9 / 10), "both answers occur");
    assert_eq!(differ, [0; 3]);
}

/// Far out: with half-widths of the coarsest box up to 1,000,000 a box exactly at the margin is taken, one cell farther it is refused; with
/// positions and a fixed tolerance some of the former were refused.
#[test]
fn boxes_at_the_margin_far_out() {
    let mut dice = Dice(7);
    for half in [1e4, 3e4, 1e5, 1e6] {
        let (mut refused, mut taken, mut by_position) = (0, 0, 0);
        for k in 0..2000 {
            let parent_n = 2 * dice.of(20, 200) as usize + 1;
            // (spacings with many digits)
            let hp = half / ((parent_n - 1) as f64 / 2.0) * (1.0 - 0.1 * (k % 7) as f64 / 7.0);
            let (n, d) = at_the_margin(&mut dice, parent_n, 4, 0);
            refused += !fits(n, d, parent_n, 4) as u32;
            by_position += !fits_by_position(4, half_width(n, 0.5 * hp), d.map(|c| c as f64 * hp), half_width(parent_n, hp), hp) as u32;
            assert_eq!(read(d.map(|c| c as f64 * hp), [0.0; 3], [0; 3], hp), Some(d));
            let (n, d) = at_the_margin(&mut dice, parent_n, 4, 1);
            taken += fits(n, d, parent_n, 4) as u32;
        }
        println!("half-width {half:e}: of 2000 at the margin {refused} refused (with positions {by_position}); of 2000 one cell farther {taken} taken");
        assert_eq!((refused, taken), (0, 0));
    }
}

/// A position off the parent's points is not read.
#[test]
fn a_position_between_the_points_is_not_read() {
    assert_eq!(read([1.6, -0.8, 0.0], [0.8, 0.0, 0.0], [1, 0, 0], 0.8), Some([3, -1, 0]));
    assert_eq!(read([1.7, -0.8, 0.0], [0.8, 0.0, 0.0], [1, 0, 0], 0.8), None);
    assert_eq!(read([f64::NAN, 0.0, 0.0], [0.0; 3], [0; 3], 0.8), None);
}
