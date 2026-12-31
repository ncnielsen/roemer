//! What all boxes share on the card: the arrays of a window, and the streams that load, compute and save.

use super::super::bricks::{self, Place};
use super::super::cuts::Brick;
use super::super::{err, Card};
use super::windows::{Planes, Window};
use super::{Fault, Moved};
use crate::device::{self, CudaEvent, CudaSlice, CudaStream, CudaView, CudaViewMut};
use std::sync::Arc;

const WHAT: &str = "the windows of RAM expansion";

/// Values of each array.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Sizes {
    /// The start of the step, two states between stages and the sums of the rates: this many values each.
    pub stored: usize,
    /// One stage's sums alone; between windows, the planes that stay.
    pub dense: usize,
    /// Planes that arrive, and that leave: two of each.
    pub load: usize,
    pub save: usize,
    /// Points restricted from a box on the card into one in main memory.
    pub restricted: usize,
}

impl Sizes {
    pub fn most(self, o: Self) -> Self {
        Self { stored: self.stored.max(o.stored), dense: self.dense.max(o.dense), load: self.load.max(o.load), save: self.save.max(o.save), restricted: self.restricted.max(o.restricted) }
    }

    pub fn bytes(&self) -> u64 {
        // (an array that is not needed holds one value)
        let one = |v: usize| v.max(1) as u64;
        8 * (4 * one(self.stored) + one(self.dense) + 2 * one(self.load) + 2 * one(self.save) + one(self.restricted))
    }
}

/// Arrays of the stored planes, by their place in [`Lane::arrays`].
pub(super) const START: usize = 0;
/// The states after the stages 1 and 3, and after 2 and 4.
pub(super) const ODD: usize = 1;
pub(super) const EVEN: usize = 2;
const SUMS: usize = 3;

pub(super) struct Lane {
    pub arrays: [CudaSlice<f64>; 4],
    pub dense: CudaSlice<f64>,
    load: [CudaSlice<f64>; 2],
    save: [CudaSlice<f64>; 2],
    pub restricted: CudaSlice<f64>,
    up: Arc<CudaStream>,
    down: Arc<CudaStream>,
    /// When the buffers may be filled again.
    load_free: [Option<CudaEvent>; 2],
    save_free: [Option<CudaEvent>; 2],
    /// The last planes that left: the next box may be loaded from there.
    saved: Option<CudaEvent>,
    pub moved: Moved,
    pub fault: Fault,
}

impl Lane {
    pub fn new(card: &Card, sizes: Sizes) -> Result<Self, String> {
        let zeros = |len: usize| card.zeros(len.max(1), WHAT);
        let stream = || device::copy_stream(&card.gpu.ctx).map_err(err);
        Ok(Self {
            arrays: [zeros(sizes.stored)?, zeros(sizes.stored)?, zeros(sizes.stored)?, zeros(sizes.stored)?],
            dense: zeros(sizes.dense)?,
            load: [zeros(sizes.load)?, zeros(sizes.load)?],
            save: [zeros(sizes.save)?, zeros(sizes.save)?],
            restricted: zeros(sizes.restricted)?,
            up: stream()?,
            down: stream()?,
            load_free: [None, None],
            save_free: [None, None],
            saved: None,
            moved: Moved::default(),
            fault: Fault::None,
        })
    }

    /// Wait until everything has been computed and copied.
    pub fn synchronize(&self, card: &Card) -> Result<(), String> {
        card.synchronize()?;
        self.up.synchronize().and_then(|_| self.down.synchronize()).map_err(err)
    }

    /// The planes that stay move to the front of the arrays; `width`: points per side of a plane.
    pub fn shift(&mut self, card: &Card, before: &Window, now: &Window, width: usize, nf: usize) -> Result<(), String> {
        let kept = now.kept();
        if kept.is_empty() || before.stored == now.stored {
            return Ok(());
        }
        let left_out = (self.fault == Fault::KeptPlane) as usize;
        let planes = Planes::new(kept.lo + left_out, kept.hi);
        let (from, to, size) = (slab(before.stored, width), slab(now.stored, width), [planes.len(), width, width]);
        let at = [planes.lo, 0, 0];
        for a in &mut self.arrays {
            bricks::launch(card, &mut self.dense.as_view_mut(), Place::dense(size), &a.as_view(), Place::stored(&from, at), size, nf)?;
            bricks::launch(card, &mut a.as_view_mut(), Place::stored(&to, at), &self.dense.as_view(), Place::dense(size), size, nf)?;
        }
        Ok(())
    }

    /// Bring the planes `parts`, one after another, from main memory. `w`: the window's number; `n`: points per side of a plane.
    pub fn bring(&mut self, card: &Card, w: usize, parts: &[Part], n: usize, nf: usize) -> Result<(), String> {
        let b = w % 2;
        for e in self.load_free[b].iter().chain(&self.saved) {
            self.up.wait(e).map_err(err)?;
        }
        let (plane, all) = (n * n, parts.iter().map(|p| p.count).sum::<usize>());
        for f in 0..nf {
            let mut to = f * all * plane;
            for p in parts {
                let (from, len) = ((f * p.of + p.first) * plane, p.count * plane);
                self.up.memcpy_htod(&p.home[from..from + len], &mut self.load[b].slice_mut(to..to + len)).map_err(err)?;
                to += len;
            }
        }
        let there = self.up.record_event(None).map_err(err)?;
        card.gpu.stream.wait(&there).map_err(err)?;
        self.moved.to_card += (8 * nf * plane * all) as u64;
        Ok(())
    }

    /// What [`Lane::bring`] brought, to the points `load` of the start, on the stored brick `stored`.
    pub fn unpack(&mut self, card: &Card, w: usize, stored: &Brick, load: Brick, nf: usize) -> Result<(), String> {
        let size = load.size();
        bricks::launch(card, &mut self.arrays[START].as_view_mut(), Place::stored(stored, load.lo), &self.load[w % 2].as_view(), Place::dense(size), size, nf)
    }

    /// The planes that arrived have been read.
    pub fn taken(&mut self, card: &Card, w: usize) -> Result<(), String> {
        self.load_free[w % 2] = Some(card.gpu.stream.record_event(None).map_err(err)?);
        Ok(())
    }

    /// The brick `points` of the new state, on the stored brick `stored`, to main memory: its planes go to `parts` (first plane, how many)
    /// of a state of `n`³ points.
    #[allow(clippy::too_many_arguments)]
    pub fn send(&mut self, card: &Card, w: usize, stored: &Brick, points: Brick, home: &mut [f64], parts: &[(usize, usize)], n: usize, nf: usize) -> Result<(), String> {
        let (b, size, plane) = (w % 2, points.size(), n * n);
        if let Some(e) = &self.save_free[b] {
            card.gpu.stream.wait(e).map_err(err)?;
        }
        bricks::launch(card, &mut self.save[b].as_view_mut(), Place::dense(size), &self.arrays[EVEN].as_view(), Place::stored(stored, points.lo), size, nf)?;
        if self.fault != Fault::SavedEarly {
            self.down.wait(&card.gpu.stream.record_event(None).map_err(err)?).map_err(err)?;
        }
        for f in 0..nf {
            let mut from = f * size[0] * plane;
            for &(first, count) in parts {
                let (to, len) = ((f * n + first) * plane, count * plane);
                self.down.memcpy_dtoh(&self.save[b].slice(from..from + len), &mut home[to..to + len]).map_err(err)?;
                from += len;
            }
        }
        self.save_free[b] = Some(self.down.record_event(None).map_err(err)?);
        self.moved.to_host += (8 * nf * plane * size[0]) as u64;
        Ok(())
    }

    /// The box is through: what is loaded from now on may be what it saved.
    pub fn through(&mut self) -> Result<(), String> {
        self.saved = Some(self.down.record_event(None).map_err(err)?);
        Ok(())
    }

    /// The sums of the rates at `points`, alone in [`Lane::dense`] for a launch, and (`back`) into the stored array again.
    pub fn sums(&mut self, card: &Card, stored: &Brick, points: &Brick, nf: usize, back: bool) -> Result<(), String> {
        let (size, there) = (points.size(), Place::stored(stored, points.lo));
        let [.., sums] = &mut self.arrays;
        if back {
            bricks::launch(card, &mut sums.as_view_mut(), there, &self.dense.as_view(), Place::dense(size), size, nf)
        } else {
            bricks::launch(card, &mut self.dense.as_view_mut(), Place::dense(size), &sums.as_view(), there, size, nf)
        }
    }

    /// What stage `k` reads, the start of the step, what it writes, and its sums.
    pub fn of_stage(&mut self, k: usize) -> (CudaView<'_, f64>, CudaView<'_, f64>, CudaViewMut<'_, f64>, CudaViewMut<'_, f64>) {
        let [start, odd, even, _] = &mut self.arrays;
        let (read, out) = if k.is_multiple_of(2) { (&*even, odd) } else { (&*odd, even) };
        let read = if k == 0 { &*start } else { read };
        (read.as_view(), start.as_view(), out.as_view_mut(), self.dense.as_view_mut())
    }

    /// Bytes of all arrays.
    pub fn held(&self) -> u64 {
        let all = self.arrays.iter().chain([&self.dense, &self.restricted]).chain(&self.load).chain(&self.save);
        all.map(super::super::bytes).sum()
    }
}

/// `count` planes from `first` on of a state in main memory that has `of` planes per field.
pub(super) struct Part<'a> {
    pub home: &'a [f64],
    pub of: usize,
    pub first: usize,
    pub count: usize,
}

/// Whole planes of `width`² points.
pub(super) fn slab(planes: Planes, width: usize) -> Brick {
    Brick { lo: [planes.lo, 0, 0], hi: [planes.hi, width, width] }
}

const _: () = assert!(START == 0 && ODD == 1 && EVEN == 2 && SUMS == 3);
