//! The kernels with the spacetime's rates at a point: one program for each kernel and each set of options (formulation, gauge, damping,
//! dissipation, matter), compiled when a run first asks for it and kept with the grid, its siblings or the card.
//!
//! The rates are printed from the equations as they are written once ([`numerical_relativity::spacetime::card`]); the options are fixed in the text.

use crate::device::{self, CudaContext, CudaFunction};
use numerical_relativity::spacetime::card::{Options, PointFunction};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use std::sync::{Arc, Mutex};

/// The kernels of `z4c.cu`, `multi/block.cu`, `multi/periodic.cu` and `multi/star.cu` that need the rates: each stands there behind
/// `#ifdef STAGE_<its name>`.
#[cfg(test)]
pub(crate) const NAMES: [&str; 7] =
    ["z4c_rhs_interior", "z4c_rk4_interior", "z4c_lsrk_stage", "z4c_lsrk_stage_slab", "z4c_rk4_block", "cosmo_block_stage", "star_block_stage"];

/// The line in the program of a star's spacetime, whose stress-energy is an array of its own.
pub(crate) const STRESS_GIVEN: &str = "#define STRESS_GIVEN\n";

fn options(source: &str, p: &Z4cParams, eps_ko: f64, nf: usize) -> Options {
    Options::new(p, eps_ko, nf > Z4C_FIELDS || source.contains(STRESS_GIVEN), nf - Z4C_FIELDS)
}

/// The program of kernel `name` for these options and `nf` fields per point. `source`: the program of the other kernels, with the matter's functions.
pub(crate) fn program(source: &str, name: &str, p: &Z4cParams, eps_ko: f64, nf: usize) -> String {
    let point = PointFunction::new(&options(source, p, eps_ko, nf));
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
}

impl Stages {
    /// `source`: as in [`program`].
    pub fn new(ctx: &Arc<CudaContext>, source: &str) -> Self {
        Self { ctx: ctx.clone(), source: source.into(), compiled: Default::default() }
    }

    /// Whether the kernels take a star's stress-energy as an array of its own.
    pub fn stress_given(&self) -> bool {
        self.source.contains(STRESS_GIVEN)
    }

    /// The same with the text that AMD's compiler is given.
    #[cfg(test)]
    pub fn in_pieces(&self) -> Self {
        Self::new(&self.ctx, &format!("#define IN_PIECES\n{}", self.source))
    }

    /// Bytes of stack per thread of each kernel compiled so far, as the driver says.
    #[cfg(all(test, not(any(feature = "hip", feature = "emulate"))))]
    pub fn stack(&self) -> Vec<(&'static str, Option<usize>)> {
        self.compiled.lock().unwrap().iter().map(|c| (c.name, c.kernel.local_size_bytes().ok().map(|b| b as usize))).collect()
    }

    /// Kernel `name` for these options and `nf` fields per point: compiled now if it is asked for the first time.
    pub fn get(&self, name: &'static str, p: &Z4cParams, eps_ko: f64, nf: usize) -> Result<CudaFunction, String> {
        let options = options(&self.source, p, eps_ko, nf);
        let mut compiled = self.compiled.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(c) = compiled.iter().find(|c| c.name == name && c.options == options) {
            return Ok(c.kernel.clone());
        }
        let kernel = device::compile(&self.ctx, &program(&self.source, name, p, eps_ko, nf), &[name])?.remove(0);
        compiled.push(Compiled { name, options, kernel: kernel.clone() });
        Ok(kernel)
    }
}
