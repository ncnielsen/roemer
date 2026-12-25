//! The failure ring of a star in blocks: the finest boxes after each of their last steps, kept on the cards, as
//! [`crate::fluid_tree::GpuFluidTree::set_failure_ring`].

use super::super::cuts::Brick;
use super::super::err;
use super::super::layout::Spot;
use super::{whole, BlockedFluidTree, FLUID};
use crate::device::CudaSlice;
use numerical_relativity::hydro::failure::BoxState;
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;
use std::collections::VecDeque;

/// One block's part of a copy: its spacetime (unless it is fixed) and its u.
struct Piece {
    spot: Spot,
    cells: Brick,
    z: Option<CudaSlice<f64>>,
    u: CudaSlice<f64>,
}

/// A box after one of its steps, and when one card would have made this copy: in which step of level 0, and where in it
/// ([`BlockedFluidTree::when`]).
struct BoxCopy {
    l: usize,
    i: usize,
    t: f64,
    origin: [f64; 3],
    h: f64,
    n: usize,
    when: (u64, Vec<usize>),
    pieces: Vec<Piece>,
}

#[derive(Default)]
pub(super) struct Ring {
    /// Copies of each box (0: the ring is off).
    depth: usize,
    copies: VecDeque<BoxCopy>,
    /// Which step of level 0 this is, and the steps of the finest level in it so far.
    step: u64,
    fine_steps: usize,
    /// Where one card stopped with a failure.
    stop: Option<(u64, Vec<usize>)>,
    note: Option<String>,
}

impl Ring {
    pub fn next_step(&mut self) {
        (self.step, self.fine_steps, self.stop) = (self.step + 1, 0, None);
    }

    /// One card fails at `when` in this step.
    pub fn stopped(&mut self, when: &[usize]) {
        self.stop = Some((self.step, when.to_vec()));
    }

    pub fn take_note(&mut self) -> Option<String> {
        self.note.take()
    }
}

impl BlockedFluidTree {
    /// Keep the finest boxes' states after each of their last `depth` steps on the cards (0: none), as `FluidTree::ring`.
    pub fn set_failure_ring(&mut self, depth: usize) {
        self.ring.depth = depth;
        if depth == 0 {
            self.ring.copies.clear();
        }
    }

    /// The boxes of the finest level `l` after a step of `dt`. A copy for which a card has no memory switches the ring off; the run
    /// goes on.
    pub(super) fn keep_in_ring(&mut self, l: usize, dt: f64, halves: &[usize]) {
        self.ring.fine_steps += 1;
        for i in 0..self.levels[l].plan.points.boxes.len() {
            if self.ring.depth == 0 {
                return;
            }
            if let Err(e) = self.copy_into_ring(l, i, dt, halves) {
                let kept = self.ring.copies.len();
                self.set_failure_ring(0);
                self.ring.note = Some(format!("the failure ring is switched off: a copy of box ({l}, {i}) could not be made on the GPU ({e}); {kept} copies freed, the run goes on without the last fine steps in a failure snapshot"));
            }
        }
    }

    fn copy_into_ring(&mut self, l: usize, i: usize, dt: f64, halves: &[usize]) -> Result<(), String> {
        let when = (self.ring.step, self.when(l, i, false, halves));
        let (ring, level) = (&mut self.ring, &self.levels[l]);
        let mine = |c: &BoxCopy| (c.l, c.i) == (l, i);
        let full = ring.copies.iter().filter(|c| mine(c)).count() >= ring.depth;
        // the arrays of the oldest copy serve again if the blocks are the same
        let mut old = match ring.copies.iter().position(mine) {
            Some(k) if full => ring.copies.remove(k).expect("a copy").pieces,
            _ => Vec::new(),
        };
        let blocks: Vec<_> = level.blocks.iter().filter(|b| b.spot.bx == i).collect();
        if old.len() != blocks.len() || old.iter().zip(&blocks).any(|(p, b)| p.spot != b.spot) {
            old.clear();
        }
        let (mut old, mut pieces) = (old.into_iter(), Vec::new());
        for b in blocks {
            let card = &self.cards[b.spot.card];
            let copy = |from: &CudaSlice<f64>, to: Option<CudaSlice<f64>>| -> Result<CudaSlice<f64>, String> {
                let mut to = match to {
                    Some(to) => to,
                    None => card.zeros(from.len(), "the failure ring")?,
                };
                card.gpu.stream.memcpy_dtod(from, &mut to).map_err(err)?;
                Ok(to)
            };
            let (z, u) = old.next().map_or((None, None), |p| (p.z, Some(p.u)));
            let z = if self.problem.fixed { None } else { Some(copy(&b.z[0], z)?) };
            pieces.push(Piece { spot: b.spot, cells: b.cells, z, u: copy(&b.u[0], u)? });
        }
        let bx = &level.plan.points.boxes[i];
        ring.copies.push_back(BoxCopy { l, i, t: self.t + ring.fine_steps as f64 * dt, origin: bx.origin, h: bx.h, n: bx.n, when, pieces });
        Ok(())
    }

    /// The ring's states in the order in which one card makes them, as [`crate::fluid_tree::GpuFluidTree::failure_ring`]; after a
    /// failure without those that one card had not reached.
    pub fn failure_ring(&self) -> Result<Vec<BoxState>, String> {
        let mut copies: Vec<&BoxCopy> = self.ring.copies.iter().filter(|c| self.ring.stop.as_ref().is_none_or(|stop| c.when < *stop)).collect();
        copies.sort_by(|a, b| a.when.cmp(&b.when));
        let state = |c: &BoxCopy| {
            let nc = c.n - 1;
            let (mut z, mut u) = (vec![f64::NAN; Z4C_FIELDS * c.n.pow(3)], vec![[0.0; FLUID]; nc.pow(3)]);
            for p in &c.pieces {
                if let Some(from) = &p.z {
                    self.points_of(&p.spot, from, &mut z)?;
                }
                let from = self.cards[p.spot.card].gpu.stream.clone_dtoh(&p.u).map_err(err)?;
                for i in p.spot.own.iter().filter(|i| i.iter().all(|&v| v < nc)) {
                    let at = FLUID * p.cells.index(i);
                    u[whole(i, nc)].copy_from_slice(&from[at..at + FLUID]);
                }
            }
            Ok(BoxState { level: c.l, index: c.i, t: c.t, origin: c.origin, h: c.h, n: c.n, z, nc, u, q: Vec::new() })
        };
        copies.into_iter().map(state).collect()
    }
}
