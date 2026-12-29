//! The kernels with the spacetime's rates at a point: one program for each kernel and each set of options (formulation, gauge, damping,
//! dissipation, matter), compiled when a run first asks for it and kept with the grid, its siblings or the card.
//!
//! The rates are printed from the equations as they are written once ([`roemer_core::spacetime::card`]); the options are fixed in the text.

use crate::device::{self, CudaContext, CudaFunction};
use roemer_core::spacetime::card::{Options, PointFunction, Written};
use roemer_core::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use std::sync::{Arc, Mutex};

/// The kernels of `z4c.cu`, `multi/block.cu`, `multi/periodic.cu` and `multi/star.cu` that need the rates: each stands there behind
/// `#ifdef STAGE_<its name>`.
#[cfg(test)]
pub(crate) const NAMES: [&str; 7] =
    ["z4c_rhs_interior", "z4c_rk4_interior", "z4c_lsrk_stage", "z4c_lsrk_stage_slab", "z4c_rk4_block", "cosmo_block_stage", "star_block_stage"];

/// The line in the program of a star's spacetime, whose stress-energy is an array of its own.
pub(crate) const STRESS_GIVEN: &str = "#define STRESS_GIVEN\n";

/// So begins the line of a source that names its matter model ([`crate::matter_source`]).
pub(crate) const MATTER: &str = "#define MATTER_WRITTEN ";

/// So begins a program that is to have the text for AMD's compiler on another card, for the tests.
const IN_PIECES: &str = "#define IN_PIECES\n";

/// The model that `source` names.
fn matter_of(source: &str) -> Option<Written> {
    source.lines().find_map(|l| Written::from_line(l.strip_prefix(MATTER)?))
}

/// The options that decide the text for `nf` fields per point; `stress`: a star's stress-energy is given; `matter` is printed only if they are its fields: else its functions are asked at each point.
fn options(p: &Z4cParams, eps_ko: f64, nf: usize, matter: Option<Written>, stress: bool) -> Options {
    let others = nf - Z4C_FIELDS;
    let matter = matter.filter(|m| m.fields() == others);
    Options::new(p, eps_ko, stress || others > 0 && matter.is_none(), others, matter)
}

/// The program of kernel `name` for these options and `nf` fields per point. `source`: the program of the other kernels, with the matter's functions.
pub(crate) fn program(source: &str, name: &str, p: &Z4cParams, eps_ko: f64, nf: usize) -> String {
    // (AMD's text has every model in it; the tests ask for that text elsewhere with this first line)
    program_for(cfg!(feature = "hip") || source.starts_with(IN_PIECES), source, name, p, eps_ko, nf)
}

/// The texts of [`program`] for NVIDIA's and for AMD's compiler, whichever this build is for: what two computers with cards of different
/// makers must have in common.
pub(crate) fn programs_of_both(source: &str, name: &str, p: &Z4cParams, eps_ko: f64, nf: usize) -> [String; 2] {
    [false, true].map(|amd| program_for(amd, source, name, p, eps_ko, nf))
}

fn program_for(amd: bool, source: &str, name: &str, p: &Z4cParams, eps_ko: f64, nf: usize) -> String {
    let point = PointFunction::new(&options(p, eps_ko, nf, matter_of(source), source.contains(STRESS_GIVEN)), amd);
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
    /// The model that it names.
    matter: Option<Written>,
    /// Whether a star's stress-energy is given.
    stress: bool,
    compiled: Arc<Mutex<Vec<Compiled>>>,
}

impl Stages {
    /// `source`: as in [`program`].
    pub fn new(ctx: &Arc<CudaContext>, source: &str) -> Self {
        Self { ctx: ctx.clone(), source: source.into(), matter: matter_of(source), stress: source.contains(STRESS_GIVEN), compiled: Default::default() }
    }

    /// Whether the kernels take a star's stress-energy as an array of its own.
    pub fn stress_given(&self) -> bool {
        self.stress
    }

    /// The same with the text that AMD's compiler is given; `None` on an NVIDIA card, which never gets that text and has no definition of its macros.
    #[cfg(test)]
    pub fn in_pieces(&self) -> Option<Self> {
        cfg!(any(feature = "hip", feature = "emulate")).then(|| Self::new(&self.ctx, &format!("{IN_PIECES}{}", self.source)))
    }

    /// Bytes of stack per thread of each kernel compiled so far, as the driver says.
    #[cfg(all(test, not(any(feature = "hip", feature = "emulate"))))]
    pub fn stack(&self) -> Vec<(&'static str, Option<usize>)> {
        self.compiled.lock().unwrap().iter().map(|c| (c.name, c.kernel.local_size_bytes().ok().map(|b| b as usize))).collect()
    }

    /// How many programs of kernel `name` there are so far.
    #[cfg(test)]
    pub fn count(&self, name: &str) -> usize {
        self.compiled.lock().unwrap().iter().filter(|c| c.name == name).count()
    }

    /// From now on this text for kernel `name` with these options.
    #[cfg(test)]
    pub fn put(&self, name: &'static str, p: &Z4cParams, eps_ko: f64, nf: usize, text: &str) {
        let (options, kernel) = (options(p, eps_ko, nf, self.matter, self.stress), device::compile(&self.ctx, text, &[name]).unwrap().remove(0));
        let mut compiled = self.compiled.lock().unwrap();
        compiled.retain(|c| c.name != name || c.options != options);
        compiled.push(Compiled { name, options, kernel });
    }

    /// Kernel `name` for these options and `nf` fields per point: compiled now if it is asked for the first time.
    pub fn get(&self, name: &'static str, p: &Z4cParams, eps_ko: f64, nf: usize) -> Result<CudaFunction, String> {
        let options = options(p, eps_ko, nf, self.matter, self.stress);
        let mut compiled = self.compiled.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(c) = compiled.iter().find(|c| c.name == name && c.options == options) {
            return Ok(c.kernel.clone());
        }
        let kernel = device::compile(&self.ctx, &program(&self.source, name, p, eps_ko, nf), &[name])?.remove(0);
        compiled.push(Compiled { name, options, kernel: kernel.clone() });
        Ok(kernel)
    }
}
