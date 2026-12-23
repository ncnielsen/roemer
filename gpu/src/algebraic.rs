//! det γ̃ = 1 and tr Ã = 0 imposed after each step on the card, as `numerical_relativity::spacetime::algebraic` does on the
//! processor, to the same bits: one kernel for a whole grid, a slab of one and a block. It reads and writes one point at a
//! time, so blocks need no exchange for it.

use crate::device::{self, CudaFunction, CudaStream, CudaViewMut, PushKernelArg};
use crate::GpuZ4c;
use numerical_relativity::spacetime::z4c::Z4cParams;
use std::sync::Arc;

/// Compiled with the Z4c kernels ([`crate::z4c_source`]).
pub(crate) const ALGEBRAIC_SRC: &str = include_str!("algebraic.cu");
pub(crate) const KERNEL: &str = "z4c_impose_algebraic";

/// A brick of `size` points in field-major storage: the index of its first point, the storage's points on the last two axes, and
/// its points per field.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Region {
    pub first: usize,
    pub across: [usize; 2],
    pub points: usize,
    pub size: [usize; 3],
}

impl Region {
    /// `planes` x-planes of n² points, alone in their storage.
    pub fn planes(planes: usize, n: usize) -> Self {
        Self { first: 0, across: [n; 2], points: planes * n * n, size: [planes, n, n] }
    }
}

/// Impose both constraints on region `r` of the state `u`.
pub(crate) fn impose(s: &Arc<CudaStream>, f: &CudaFunction, u: &mut CudaViewMut<f64>, r: Region) -> Result<(), String> {
    let (first, points) = (r.first as i64, r.points as i64);
    let ([my, mz], [px, py, pz]) = (r.across.map(|v| v as i32), r.size.map(|v| v as i32));
    let mut k = s.launch_builder(f);
    k.arg(u).arg(&first).arg(&my).arg(&mz).arg(&points).arg(&px).arg(&py).arg(&pz);
    unsafe { k.launch(crate::blocks(r.size.iter().product())) }.map(|_| ()).map_err(|e: device::DriverError| format!("{e:?}"))
}

impl GpuZ4c {
    /// `Z4cGrid::end_step`: at the end of a step, both constraints at every point, if `p` asks for it.
    pub(crate) fn end_step(&mut self, p: &Z4cParams) -> Result<(), String> {
        self.end_step_in(p, Region::planes(self.n, self.n))
    }

    /// The same at the points of `r` only.
    pub(crate) fn end_step_in(&mut self, p: &Z4cParams, r: Region) -> Result<(), String> {
        if !p.impose_algebraic_constraints {
            return Ok(());
        }
        impose(&self.gpu.stream, &self.impose_fn, &mut self.u.as_view_mut(), r)
    }
}

#[cfg(test)]
#[path = "algebraic_tests.rs"]
mod tests;
