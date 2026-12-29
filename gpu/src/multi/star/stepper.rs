//! [`BlockedFluidTree`] as the stepper of a run file.

use super::super::err;
use super::super::link::{Tag, What};
use super::super::pair::{Order, Shared};
use super::plan::cells;
use super::{whole, BlockedFluidTree, Given, DENSITY};
use crate::blocks;
use crate::device::PushKernelArg;
use roemer_core::hydro::failure::BoxState;
use roemer_core::hydro::fluid_budget::FluidBudget;
use roemer_core::hydro::fluid_tree::FluidTree;
use roemer_core::run::runner::RefinedFluidStepper;
use roemer_core::Result;

impl BlockedFluidTree {
    /// Copy D and ρ of every cell into `ft` (`u[·][0]`, `q[·][0]`; nothing else).
    pub fn download_density(&mut self, ft: &mut FluidTree) -> std::result::Result<(), String> {
        self.both(|| Order::GiveStars(Given::Density), |me| me.bring_density(Some(ft)))
    }

    /// Those of every block into `ft`; on the second computer (none) to the first.
    pub(super) fn bring_density(&mut self, mut ft: Option<&mut FluidTree>) -> std::result::Result<(), String> {
        for l in 0..self.levels.len() {
            for spot in self.levels[l].plan.spots().to_vec() {
                let (c, stored) = (spot.card, cells(&spot.stored));
                let here = self.cards.has(c);
                if here {
                    let b = self.levels[l].blocks.iter().find(|b| b.spot == spot).expect("a block here");
                    let (w, count) = (&mut self.work[c], stored.points() as i64);
                    let mut launch = self.cards[c].gpu.stream.launch_builder(&self.kernels[c].density);
                    launch.arg(&b.u[0]).arg(&b.q).arg(&mut w.k).arg(&count);
                    unsafe { launch.launch(blocks(stored.points())) }.map_err(err)?;
                }
                let len = 2 * stored.points();
                let v = self.fetched(c, Tag::new(What::State, l, DENSITY), len, here.then(|| self.work[c].k.slice(0..len)))?;
                let (Some(v), Some(ft)) = (v, &mut ft) else { continue };
                let f = &mut ft.fluids[l][spot.bx];
                for i in self.levels[l].plan.own_cells(&spot).iter() {
                    let (p, at) = (whole(i, f.nc), 2 * stored.index(i));
                    (f.u[p][0], f.q[p][0]) = (v[at], v[at + 1]);
                }
            }
        }
        Ok(())
    }
}

impl RefinedFluidStepper for BlockedFluidTree {
    fn describe(&self) -> Option<String> {
        Some(BlockedFluidTree::describe(self))
    }
    fn step(&mut self, dt: f64) -> Result<()> {
        BlockedFluidTree::step(self, dt)
    }
    fn download_into(&mut self, ft: &mut FluidTree) -> Result<()> {
        BlockedFluidTree::download_into(self, ft).map_err(Into::into)
    }
    fn download_density(&mut self, ft: &mut FluidTree) -> Result<()> {
        BlockedFluidTree::download_density(self, ft).map_err(Into::into)
    }
    fn upload_from(&mut self, ft: &FluidTree) -> Result<()> {
        BlockedFluidTree::upload_from(self, ft).map_err(Into::into)
    }
    fn excised(&self) -> bool {
        self.excised
    }
    fn covered_resets(&self) -> u64 {
        self.resets[0]
    }
    fn strong_field_resets(&self) -> u64 {
        self.resets[1]
    }
    fn budget(&self) -> FluidBudget {
        self.budget.clone()
    }
    fn take_note(&mut self) -> Option<String> {
        self.ring.take_note()
    }
    fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]) {
        let done = BlockedFluidTree::set_excision(self, lapse, radius, centre);
        self.fault = self.fault.take().or(done.err());
    }
    fn set_failure_ring(&mut self, depth: usize) {
        BlockedFluidTree::set_failure_ring(self, depth);
    }
    fn failure_ring(&mut self) -> Result<Vec<BoxState>> {
        BlockedFluidTree::failure_ring(self).map_err(Into::into)
    }
}
