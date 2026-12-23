//! What the outer boundary costs. Threads run in groups that wait for each other: one boundary point in a group, and all of it takes the
//! boundary's path too. A stage's threads go through a block along z first, so a row of points along z ends in such a group.

use super::cuts::Brick;
use crate::BAND;

/// Threads that wait for each other on the cards supported.
const GROUP: usize = 32;

/// Of the rows' starts within a group, all this far apart are equally often: rows of `row` points follow each other.
fn step(row: usize) -> usize {
    (0..).map(|k| GROUP >> k).find(|g| row.is_multiple_of(*g)).expect("1 divides all")
}

/// How many groups a run of `run` points (at most a group) touches that starts `first` points into a row of `row` points: the mean over
/// all rows.
fn touched(row: usize, first: usize, run: usize) -> f64 {
    let step = step(row);
    let split = (GROUP + 1 - run..GROUP).filter(|at| at % step == first % step).count();
    1.0 + (split * step) as f64 / GROUP as f64
}

/// Points of the groups of a stage of `points` of a box of `n` points per side: of those with an inner point, and of those with
/// one of the box's outer band. A group with both counts twice.
pub(super) fn groups(points: &Brick, n: usize) -> [f64; 2] {
    let all = points.points() as f64;
    let inner = points.common(&Brick { lo: [BAND; 3], hi: [n - BAND; 3] });
    if inner == *points {
        return [all, 0.0];
    }
    let ([x, y, row], [ix, iy, inside]) = (points.size(), inner.size());
    let rows = if inside == 0 { 0 } else { ix * iy };
    let edge = (x * y - rows) as f64 * row as f64;
    if rows == 0 {
        return [0.0, all];
    }
    let (low, high) = (inner.lo[2] - points.lo[2], points.hi[2] - inner.hi[2]);
    // the end of a row and the start of the next lie together
    let run = low + high;
    let ends = if run == 0 { 0.0 } else { GROUP as f64 * touched(row, if high > 0 { row - high } else { 0 }, run) };
    // runs of rows that lie wholly in the band, one in every plane or one at a face, begin and end within a group
    let part = (GROUP - step(row)) as f64;
    let runs = if iy < y { ix as f64 } else { 1.0 };
    let more = if iy < y { ix as f64 * (part - run as f64) } else { 0.0 };
    let outer = edge + rows as f64 * ends.min(row as f64) + if run == 0 { runs * part } else { 0.0 };
    let most = points.points().next_multiple_of(GROUP) as f64;
    [(rows as f64 * row as f64 + more).min(most), outer.min(most)]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::multi::cuts::Cuts;

    /// O-b: the formula against every thread.
    #[test]
    fn groups_are_counted_as_the_threads_run() {
        // blocks at least 16 points thick, and thinner ones
        let mut worst = [0.0f64; 2];
        for n in [24, 33, 48, 64, 65, 81, 97, 128, 161, 193] {
            for k in [[1, 1, 1], [2, 1, 1], [1, 1, 2], [2, 2, 2], [3, 3, 3], [4, 4, 4], [1, 1, 4]].into_iter().filter(|k| k.iter().all(|k| *k <= Cuts::most(n))) {
                let (mut found, mut counted) = ([0.0; 2], [0.0; 2]);
                for b in Cuts::in_pieces(n, k).blocks() {
                    let mut held = vec![[false; 2]; b.points().div_ceil(GROUP)];
                    b.iter().enumerate().for_each(|(t, i)| held[t / GROUP][i.iter().any(|&i| i < BAND || i >= n - BAND) as usize] = true);
                    for (w, g) in groups(&b, n).into_iter().enumerate() {
                        found[w] += g;
                        counted[w] += (GROUP * held.iter().filter(|h| h[w]).count()) as f64;
                    }
                }
                let thin = k.iter().any(|k| n / k < 16) as usize;
                let off = (0..2).map(|w| (found[w] / counted[w] - 1.0).abs()).fold(0.0, f64::max);
                worst[thin] = worst[thin].max(off);
                assert!(off < [0.03, 0.08][thin], "{n}, {k:?}: {found:?} by the formula, {counted:?} counted");
            }
        }
        println!("O-b: at most {:.2} % off for blocks at least 16 points thick, {:.2} % for thinner ones", 100.0 * worst[0], 100.0 * worst[1]);
    }
}
