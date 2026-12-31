//! The bytes that a star's boxes in main memory take to the card and back in a step: the uses of every array, as `roemer-gpu` has them
//! (`fluid_tree/step.rs`), gone through without a card.

use super::{cut_cells, cut_points, sums_of_faces, BoxBytes, FluidPhysics, F64, FIELDS, MSZ, VMSZ};
use crate::hydro::fluid_cells::Kept;

/// The arrays of a box that can wait in main memory, by their place in [`Arrays`].
const ZU: usize = 0;
const ZOLDER: usize = 1;
const FU: usize = 2;
const FQ: usize = 3;
const MET: usize = 4;
const VM: usize = 5;
const MAG: usize = 6;
const DYE: usize = 7;
const YE: usize = 8;
const LT: usize = 9;
const TAU: usize = 10;
const RAD: usize = 11;
const CHI: usize = 12;
/// The parent's spacetime before its step, and all else that a box keeps of its parent's step.
const ZOLD: usize = 13;
const PARENTS: usize = 14;
/// The sums of the fluxes: the parent's own, and the box's.
const OWN: usize = 15;
const UP: usize = 16;
const COUNT: usize = 17;

/// Bytes of each.
pub type Arrays = [u64; COUNT];

/// Those of a box as [`super::fluid_box`] counts it.
pub(super) fn arrays(n: usize, refined: bool, ph: &FluidPhysics) -> Arrays {
    let (p, c) = (n.pow(3) as u64, (n - 1).pow(3) as u64);
    let (cp, cc, cn) = (cut_points(n).pow(3) as u64, cut_cells(n).pow(3) as u64, (cut_cells(n) + 1).pow(3) as u64);
    let (space, up) = (!ph.cowling as u64, refined as u64);
    let (table, m1, field) = (ph.table as u64, ph.m1 as u64, ph.mhd as u64);
    let mut a = [0; COUNT];
    a[ZU] = space * FIELDS * p;
    a[ZOLDER] = up * space * FIELDS * cp;
    for k in ph.kept() {
        let at = match k {
            Kept::U => FU,
            Kept::Q => FQ,
            Kept::Mag => MAG,
            Kept::Dye => DYE,
            Kept::Ye => YE,
            Kept::Temp => LT,
            Kept::Tau => TAU,
            Kept::Rad => RAD,
            Kept::Chi => CHI,
        };
        a[at] = k.values(n) as u64;
    }
    a[MET] = MSZ * c;
    a[VM] = (ph.mhd || ph.fourth) as u64 * VMSZ * p;
    a[ZOLD] = up * space * FIELDS * cp;
    a[PARENTS] = 2 * a[ZOLD] + up * ((10 + 2 * table + 30 * m1) * cc + 8 * field * cn);
    let ((of_parent, of_box), fluxes) = (sums_of_faces(n), up * ph.reflux as u64 * (5 + table + 15 * m1));
    (a[OWN], a[UP]) = (fluxes * of_parent as u64, fluxes * of_box as u64);
    a.map(|v| v * F64)
}

/// How a step uses an array.
#[derive(Clone, Copy, PartialEq)]
enum Use {
    Read,
    Write,
    Both,
}
use Use::{Both, Read, Write};

/// Where an array is: on the card; its values mean something; main memory has them.
#[derive(Clone, Copy, Default)]
struct At {
    card: bool,
    live: bool,
    ram: bool,
}

/// The boxes in main memory during a step of the coarsest level.
struct Books<'a> {
    boxes: &'a [Vec<BoxBytes>],
    /// Of every box; none for those that stay on the card.
    at: Vec<Vec<Option<[At; COUNT]>>>,
    /// The fluid on a fixed spacetime.
    fixed: bool,
    to_card: u64,
    to_host: u64,
}

impl Books<'_> {
    fn bring(&mut self, l: usize, i: usize, uses: &[(usize, Use)]) {
        let Some(at) = &mut self.at[l][i] else { return };
        for &(k, how) in uses {
            let (a, bytes) = (&mut at[k], self.boxes[l][i].arrays[k]);
            if !a.card && a.live && how != Write {
                self.to_card += bytes;
            }
            a.card = true;
            if how != Read {
                (a.live, a.ram) = (true, false);
            }
        }
    }

    /// The box leaves the card: what has changed goes to main memory.
    fn release(&mut self, l: usize, i: usize) {
        for (a, bytes) in self.at[l][i].iter_mut().flatten().zip(self.boxes[l][i].arrays) {
            if a.card && a.live && !a.ram {
                self.to_host += bytes;
                a.ram = true;
            }
            a.card = false;
        }
    }

    /// The values are not needed any more.
    fn forget(&mut self, l: usize, i: usize, ks: &[usize]) {
        if let Some(at) = &mut self.at[l][i] {
            ks.iter().for_each(|k| at[*k] = At::default());
        }
    }

    fn step(&mut self, l: usize, i: usize) {
        let boxes = self.boxes;
        let children: Vec<usize> = boxes.get(l + 1).map_or(Vec::new(), |next| (0..next.len()).filter(|c| next[*c].parent == i).collect());
        let parent = boxes[l][i].parent;
        // the box's own step
        let metric = if self.fixed { Read } else { Write };
        self.bring(l, i, &[ZU, FU, FQ, MAG, DYE, YE, LT, TAU, RAD, CHI].map(|k| (k, Both)));
        self.bring(l, i, &[(MET, metric), (VM, metric), (ZOLDER, Read), (PARENTS, Read), (UP, Both)]);
        children.iter().for_each(|c| self.bring(l + 1, *c, &[(PARENTS, Write), (OWN, Write)]));
        if l > 0 {
            self.bring(l - 1, parent, &[(TAU, Read)]);
            self.release(l - 1, parent);
        }
        children.iter().for_each(|c| self.release(l + 1, *c));
        if !self.fixed && children.is_empty() {
            self.forget(l, i, &[MET, VM]);
        }
        self.release(l, i);
        for &c in &children {
            self.bring(l + 1, c, &[(UP, Write)]);
            self.step(l + 1, c);
            self.step(l + 1, c);
            // the parent takes from the child
            self.bring(l, i, &[ZU, FU, MAG, DYE, TAU, RAD, CHI].map(|k| (k, Both)));
            self.bring(l + 1, c, &[ZU, FU, MAG, DYE, TAU, RAD, CHI, UP, OWN].map(|k| (k, Read)));
            // (of what the child keeps, only the spacetime before the parent's step comes back)
            if self.at[l + 1][c].is_some() {
                self.to_card += boxes[l + 1][c].arrays[ZOLD];
            }
            self.bring(l + 1, c, &[(ZOLDER, Write)]);
            self.forget(l + 1, c, &[UP, OWN, PARENTS]);
            self.release(l + 1, c);
            self.release(l, i);
        }
        if !children.is_empty() {
            self.bring(l, i, &[(FU, Both), (FQ, Both), (MET, Read), (MAG, Read), (DYE, Both), (YE, Both), (LT, Both)]);
            self.release(l, i);
            if !self.fixed {
                self.forget(l, i, &[MET, VM]);
            }
        }
    }
}

/// The bytes to the card and back in a step of the coarsest level with the boxes of `resident` on the card. The first step of a run moves
/// less: there is no earlier state of the parents yet. [`BoxBytes::before`] is not counted: it is copied without RAM expansion too.
pub fn streamed(boxes: &[Vec<BoxBytes>], resident: &[Vec<bool>]) -> (u64, u64) {
    // (a spacetime that is evolved is an array of the box)
    let fixed = boxes.iter().flatten().all(|b| b.arrays[ZU] == 0);
    let waits = |k: usize| k < ZOLD && (fixed || !matches!(k, MET | VM));
    let start: [At; COUNT] = std::array::from_fn(|k| At { card: false, live: waits(k), ram: waits(k) });
    let at = resident.iter().map(|level| level.iter().map(|on| (!on).then_some(start)).collect()).collect();
    let mut books = Books { boxes, at, fixed, to_card: 0, to_host: 0 };
    (0..boxes.first().map_or(0, Vec::len)).for_each(|i| books.step(0, i));
    (books.to_card, books.to_host)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run::residency::{fluid_box, fluid_bytes};

    fn every_physics() -> impl Iterator<Item = FluidPhysics> {
        (0..128).map(|k| {
            let on = |bit: usize| k >> bit & 1 == 1;
            FluidPhysics { cowling: on(0), reflux: on(1), mhd: on(2), table: on(3), leakage: on(4), m1: on(5), fourth: on(6) }
        })
    }

    /// The arrays are those that the plan counts.
    #[test]
    fn the_arrays_are_what_a_box_keeps() {
        for ph in every_physics() {
            for refined in [false, true] {
                let (a, b) = (arrays(17, refined, &ph), fluid_box(17, refined, true, &ph));
                let all: u64 = a.iter().sum::<u64>() - a[ZOLD];
                assert_eq!(all, b.persistent + b.window, "{ph:?}");
                assert_eq!((a[ZOLDER], a[PARENTS] + a[OWN], a[UP]), (b.older, b.from_parent, b.sums), "{ph:?}");
            }
        }
    }

    /// Nothing moves with every box on the card, and more with every box that leaves it.
    #[test]
    fn each_box_in_main_memory_adds_to_what_moves() {
        let layout = vec![vec![(65, 0)], vec![(65, 0)], vec![(33, 0), (33, 0)], vec![(33, 0), (33, 1)]];
        for ph in every_physics() {
            let (boxes, _) = fluid_bytes(&layout, &ph);
            let mut resident: Vec<Vec<bool>> = boxes.iter().map(|l| vec![true; l.len()]).collect();
            let mut last = streamed(&boxes, &resident);
            assert_eq!(last, (0, 0));
            for (l, i) in [(0, 0), (1, 0), (2, 1), (2, 0), (3, 1), (3, 0)] {
                resident[l][i] = false;
                let now = streamed(&boxes, &resident);
                assert!(now.0 > last.0 && now.1 > last.1, "{ph:?}");
                last = now;
            }
        }
    }
}
