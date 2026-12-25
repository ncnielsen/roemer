//! [`BlockedFluidTree`] as the stepper of a run file.

use super::super::err;
use super::{whole, BlockedFluidTree};
use crate::blocks;
use crate::device::PushKernelArg;
use numerical_relativity::hydro::failure::BoxState;
use numerical_relativity::hydro::fluid_budget::FluidBudget;
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::run::runner::RefinedFluidStepper;
use numerical_relativity::Result;

impl BlockedFluidTree {
    /// Copy D and ρ of every cell into `ft` (`u[·][0]`, `q[·][0]`; nothing else).
    pub fn download_density(&mut self, ft: &mut FluidTree) -> std::result::Result<(), String> {
        for (l, level) in self.levels.iter().enumerate() {
            for b in &level.blocks {
                let (c, cells) = (b.spot.card, b.cells.points());
                let ncells = cells as i64;
                let (s, w) = (&self.cards[c].gpu.stream, &mut self.work[c]);
                let mut launch = s.launch_builder(&self.kernels[c].density);
                launch.arg(&b.u[0]).arg(&b.q).arg(&mut w.k).arg(&ncells);
                unsafe { launch.launch(blocks(cells)) }.map_err(err)?;
                let v = s.clone_dtoh(&w.k.slice(0..2 * cells)).map_err(err)?;
                let f = &mut ft.fluids[l][b.spot.bx];
                for i in b.own.iter() {
                    let (p, at) = (whole(i, f.nc), 2 * b.cells.index(i));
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
        BlockedFluidTree::set_excision(self, lapse, radius, centre).expect("upload of the fluid's parameters");
    }
    fn set_failure_ring(&mut self, depth: usize) {
        BlockedFluidTree::set_failure_ring(self, depth);
    }
    fn failure_ring(&mut self) -> Result<Vec<BoxState>> {
        BlockedFluidTree::failure_ring(self).map_err(Into::into)
    }
}
