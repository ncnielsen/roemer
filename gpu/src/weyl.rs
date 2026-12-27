//! The kernels of the Weyl fields: a small program of their own, compiled when a grid is first asked for them.

use crate::device::{self, CudaContext, CudaFunction};
use std::sync::{Arc, Mutex};

/// The program; `slab`: for slabs of a grid that the host keeps.
pub(crate) fn program(slab: bool) -> String {
    let define = if slab { "#define WEYL_SLAB\n" } else { "" };
    format!("{define}{}\n{}", include_str!("weyl.cu"), numerical_relativity::spacetime::card::weyl_functions())
}

/// Its two kernels, K_ij and then E_ij and B_ij, for one card; clones share what is compiled.
#[derive(Clone)]
pub(crate) struct Weyl {
    ctx: Arc<CudaContext>,
    slab: bool,
    compiled: Arc<Mutex<Option<[CudaFunction; 2]>>>,
}

impl Weyl {
    pub fn new(ctx: &Arc<CudaContext>, slab: bool) -> Self {
        Self { ctx: ctx.clone(), slab, compiled: Default::default() }
    }

    pub fn kernels(&self) -> Result<[CudaFunction; 2], String> {
        let mut compiled = self.compiled.lock().unwrap_or_else(|e| e.into_inner());
        if compiled.is_none() {
            *compiled = Some(self.compile(&program(self.slab))?);
        }
        Ok(compiled.clone().expect("just compiled"))
    }

    fn compile(&self, source: &str) -> Result<[CudaFunction; 2], String> {
        let names = if self.slab { ["kphys_slab", "weyl_slab"] } else { ["kphys_kernel", "weyl_kernel"] };
        let f = device::compile(&self.ctx, source, &names)?;
        Ok([f[0].clone(), f[1].clone()])
    }
}

#[cfg(test)]
#[path = "weyl_tests.rs"]
mod tests;
