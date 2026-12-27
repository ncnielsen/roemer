//! The kernels with the spacetime's rates at a point: one program for each kernel and each set of options (formulation, gauge, damping,
//! dissipation, matter), compiled when a run first asks for it and kept with the grid, its siblings or the card.
//!
//! The rates are printed from the equations as they are written once ([`numerical_relativity::spacetime::card`]); the options are fixed in the text.

use crate::device::{self, CudaContext, CudaFunction};
use numerical_relativity::spacetime::card::{Options, Order, PointFunction};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use std::sync::{Arc, Mutex};

/// The kernels of `z4c.cu`, `multi/block.cu`, `multi/periodic.cu` and `multi/star.cu` that need the rates: each stands there behind
/// `#ifdef STAGE_<its name>`.
#[cfg(test)]
pub(crate) const NAMES: [&str; 8] =
    ["z4c_rhs_interior", "z4c_rk4_interior", "z4c_lsrk_stage", "z4c_lsrk_stage_slab", "z4c_rk4_block", "z4c_rk4_block_inner", "cosmo_block_stage", "star_block_stage"];

/// The program of kernel `name` for these options and `nf` fields per point. `source`: the program of the other kernels, with the matter's functions.
pub(crate) fn program(source: &str, name: &str, p: &Z4cParams, eps_ko: f64, nf: usize) -> String {
    let point = PointFunction::new(&Options::new(p, eps_ko, nf > Z4C_FIELDS, nf - Z4C_FIELDS), Order::FewAlive { read_again_after: 30 });
    format!("#define Z4C_STAGES\n#define STAGE_{name}\n{source}\n{}", point.source)
}

struct Compiled {
    name: &'static str,
    options: Options,
    kernel: CudaFunction,
}

/// The kernels of one card for one kind of matter; clones share what is compiled.
#[derive(Clone)]
pub(crate) struct Stages {
    ctx: Arc<CudaContext>,
    source: Arc<str>,
    compiled: Arc<Mutex<Vec<Compiled>>>,
    #[cfg(test)]
    by_hand: bool,
}

impl Stages {
    /// `source`: as in [`program`].
    pub fn new(ctx: &Arc<CudaContext>, source: &str) -> Self {
        Self {
            ctx: ctx.clone(),
            source: source.into(),
            compiled: Default::default(),
            #[cfg(test)]
            by_hand: false,
        }
    }

    /// The same with the function written by hand, for the comparison.
    #[cfg(test)]
    pub fn by_hand(&self) -> Self {
        Self { by_hand: true, compiled: Default::default(), ..self.clone() }
    }

    /// Kernel `name` for these options and `nf` fields per point: compiled now if it is asked for the first time.
    pub fn get(&self, name: &'static str, p: &Z4cParams, eps_ko: f64, nf: usize) -> Result<CudaFunction, String> {
        let options = Options::new(p, eps_ko, nf > Z4C_FIELDS, nf - Z4C_FIELDS);
        let mut compiled = self.compiled.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(c) = compiled.iter().find(|c| c.name == name && c.options == options) {
            return Ok(c.kernel.clone());
        }
        let program = program(&self.source, name, p, eps_ko, nf);
        #[cfg(test)]
        let program = if self.by_hand { format!("#define Z4C_BY_HAND\n#define Z4C_STAGES\n#define STAGE_{name}\n{}", self.source) } else { program };
        let kernel = device::compile(&self.ctx, &program, &[name])?.remove(0);
        compiled.push(Compiled { name, options, kernel: kernel.clone() });
        Ok(kernel)
    }
}
