//! The windows of a sweep: which planes of a box are on the card when, and which each stage computes. Index arithmetic only.

use super::super::cuts::HALO;

/// Planes `lo..hi` along x.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Planes {
    pub lo: usize,
    pub hi: usize,
}

impl Planes {
    pub fn new(lo: usize, hi: usize) -> Self {
        Self { lo, hi: hi.max(lo) }
    }

    pub fn len(&self) -> usize {
        self.hi - self.lo
    }

    pub fn is_empty(&self) -> bool {
        self.hi == self.lo
    }

    pub fn common(&self, other: Planes) -> Self {
        Self::new(self.lo.max(other.lo), self.hi.min(other.hi))
    }
}

/// One window of a sweep.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Window {
    /// The planes that arrive.
    pub load: Planes,
    /// All planes on the card once they have.
    pub stored: Planes,
    /// What each of the four stages computes.
    pub stages: [Planes; 4],
}

impl Window {
    /// The planes that stay from the window before.
    pub fn kept(&self) -> Planes {
        Planes::new(self.stored.lo, self.load.lo)
    }

    /// The planes of the new state.
    pub fn save(&self) -> Planes {
        self.stages[3]
    }
}

/// A band point at the low faces reads up to this many planes (its inner neighbour's stencils, for NewRad).
const LOW_FACE: usize = 2 * HALO + 1;

/// How far a stage gets in a box of `n` planes if what it reads is there up to `f`.
fn next_front(f: usize, n: usize) -> usize {
    match f {
        _ if f == n => n,
        _ if f < LOW_FACE => 0,
        _ => f - HALO,
    }
}

/// `total` planes in nearly equal parts of at most `thick`, each with the fronts of the four stages behind it.
fn sweep(total: usize, thick: usize, first: [usize; 4], fronts: impl Fn(usize) -> [usize; 4]) -> Vec<Window> {
    let parts = total.div_ceil(thick.max(1)).max(1);
    let (mut windows, mut done, mut before, mut kept) = (Vec::with_capacity(parts), first, 0, 0);
    for w in 1..=parts {
        let b = total * w / parts;
        let reached = fronts(b);
        let stages = std::array::from_fn(|k| Planes::new(done[k], reached[k]));
        windows.push(Window { load: Planes::new(before, b), stored: Planes::new(kept, b), stages });
        done = std::array::from_fn(|k| done[k].max(reached[k]));
        // the stage that is furthest behind still reads this far down (at the start of a periodic box that is the first one)
        kept = done.iter().min().unwrap_or(&0).saturating_sub(HALO);
        before = b;
    }
    windows
}

/// The sweep of a box of `n` planes with outer faces, in windows of at most `thick` new planes.
pub fn between_faces(n: usize, thick: usize) -> Vec<Window> {
    sweep(n, thick, [0; 4], |b| {
        let mut f = b;
        std::array::from_fn(|_| {
            f = next_front(f, n);
            f
        })
    })
}

/// Planes that a periodic box loads twice: what four stages reach on both sides.
pub const WRAP: usize = 2 * 4 * HALO;

/// The sweep of a periodic box of `n` planes: plane `x` holds the points `x mod n`, and the new state comes at the planes
/// `WRAP / 2 .. n + WRAP / 2`.
pub fn around(n: usize, thick: usize) -> Vec<Window> {
    let first = [3, 6, 9, 12];
    sweep(n + WRAP, thick, first, |b| std::array::from_fn(|k| b.saturating_sub(first[k]).max(first[k])))
}

/// What the arrays on the card must hold for a sweep, in planes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Room {
    pub stored: usize,
    /// The most that one stage computes, or that stays from window to window.
    pub launched: usize,
    pub load: usize,
    pub save: usize,
}

impl Room {
    pub fn of(windows: &[Window]) -> Self {
        windows.iter().fold(Self::default(), |r, w| Self {
            stored: r.stored.max(w.stored.len()),
            launched: w.stages.iter().map(Planes::len).fold(r.launched.max(w.kept().len()), usize::max),
            load: r.load.max(w.load.len()),
            save: r.save.max(w.save().len()),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Goes through a sweep with a time per plane and array, and refuses what is not there or is too old.
    fn go(windows: &[Window], total: usize, reads: impl Fn(usize) -> Vec<usize>, computed: impl Fn(usize) -> std::ops::Range<usize>) {
        // what the start, the arrays of stages 1 and 3, those of 2 and 4, and the sums hold: the stage, or nothing
        let mut hold = [vec![None; total], vec![None; total], vec![None; total], vec![None; total]];
        let mut saved = vec![0; total];
        for w in windows {
            for (x, _) in (0..total).map(|x| (x, ())).filter(|(x, _)| *x < w.stored.lo) {
                hold.iter_mut().for_each(|h| h[x] = None);
            }
            (w.load.lo..w.load.hi).for_each(|x| hold[0][x] = Some(0));
            for k in 0..4 {
                let (from, to) = if k == 0 { (0, 1) } else if k % 2 == 1 { (1, 2) } else { (2, 1) };
                let points = w.stages[k].lo..w.stages[k].hi;
                for x in points.clone() {
                    assert!(w.stored.lo <= x && x < w.stored.hi);
                    assert_eq!(hold[0][x], Some(0), "the start at {x}");
                    if k > 0 {
                        assert_eq!(hold[3][x], Some(k), "the sums at {x} for stage {k}");
                    }
                    for r in reads(x) {
                        assert_eq!(hold[from][r], Some(k), "stage {k} at {x} reads {r}");
                    }
                }
                for x in points {
                    hold[to][x] = Some(k + 1);
                    hold[3][x] = Some(k + 1);
                }
            }
            (w.save().lo..w.save().hi).for_each(|x| saved[x] += 1);
            // in place: nothing is saved that has not been loaded
            assert!(w.save().is_empty() || w.save().hi <= w.load.hi);
        }
        for (x, s) in saved.iter().enumerate() {
            assert_eq!(*s, computed(3).contains(&x) as usize, "plane {x}");
        }
        let loaded: usize = windows.iter().map(|w| w.load.len()).sum();
        assert_eq!(loaded, total);
    }

    #[test]
    fn every_stage_finds_what_it_reads() {
        for n in 7..60 {
            let reads = |x: usize| {
                let near = |x: usize| (x.saturating_sub(3)..(x + 4).min(n)).collect::<Vec<_>>();
                if x >= 3 && x < n - 3 {
                    return near(x);
                }
                let lo = x.saturating_sub(2).min(n - 5);
                (lo..(x + 3).max(5).min(n)).chain(near(x.clamp(3, n - 4))).collect()
            };
            for thick in 1..n + 3 {
                go(&between_faces(n, thick), n, reads, |_| 0..n);
            }
        }
        for n in 3..40 {
            for thick in 1..n + WRAP + 2 {
                go(&around(n, thick), n + WRAP, |x| (x - 3..x + 4).collect(), |k| 3 * (k + 1)..n + WRAP - 3 * (k + 1));
            }
        }
    }

    #[test]
    fn a_sweep_needs_fifteen_planes_beside_the_new_ones() {
        for (n, thick) in [(65, 16), (193, 32), (577, 32)] {
            let room = Room::of(&between_faces(n, thick));
            assert!(room.stored <= thick + 15 && room.launched <= thick + 12 && room.load <= thick, "{n}: {room:?}");
        }
        assert!(Room::of(&around(512, 32)).stored <= 32 + 15);
        // whole, it is the box
        assert_eq!(Room::of(&between_faces(65, 65)), Room { stored: 65, launched: 65, load: 65, save: 65 });
    }
}
