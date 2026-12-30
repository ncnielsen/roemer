//! Initial data that are asked point by point ([`InitialData::at`]), and how the program fills the boxes from them.

use super::{InitialDataEntry, Start};
use crate::hydro::eos::Eos;
use crate::initial_data::punctures::InitialLapse;
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::runfile::{InitialDataSpec, RunFile};
use crate::spacetime::matter::Matter;
use crate::spacetime::z4c_grid::AdmPoint;
use std::path::PathBuf;
use std::sync::Arc;

/// What initial data may know of the run before they are asked for the first point ([`InitialData::prepare`]).
#[non_exhaustive]
pub struct RunInfo<'a> {
    /// The run file as it was read.
    pub rf: &'a RunFile,
}

impl<'a> RunInfo<'a> {
    pub(crate) fn new(rf: &'a RunFile) -> Self {
        Self { rf }
    }
    /// The fluid's equation of state, `[fluid.eos]`; `None` without a fluid.
    pub fn eos(&self) -> Option<Eos> {
        self.rf.initial_data.fluid_eos()
    }
    /// The density of the atmosphere, `[fluid.atmosphere] rho_atm`; `None` without a fluid.
    pub fn atmosphere_density(&self) -> Option<f64> {
        match &self.rf.initial_data {
            InitialDataSpec::Fluid(f) => Some(f.rho_atm),
            _ => None,
        }
    }
}

/// The state at one point, which [`InitialData::at`] sets. It begins as flat space without matter, so that only what differs has to be set.
#[derive(Debug)]
#[non_exhaustive]
pub struct PointState<'a> {
    /// The spatial metric γ_ij: xx, xy, xz, yy, yz, zz.
    pub gamma: [f64; 6],
    /// The extrinsic curvature K_ij, in the same order, with ∂_t γ_ij = −2αK_ij + … .
    pub k: [f64; 6],
    /// The lapse α. It is used if the entry's [`Start`] says that the data have one.
    pub lapse: f64,
    /// The shift β^i, used as the lapse is.
    pub shift: [f64; 3],
    /// The fields of the matter that the boxes carry, in the order of its [`Matter::field_names`]; 0 to begin with, empty without matter.
    pub matter: &'a mut [f64],
    /// The fluid's rest-mass density. Below that of the atmosphere the program puts the atmosphere.
    pub density: f64,
    /// The fluid's pressure.
    pub pressure: f64,
    /// The fluid's velocity v^i as an observer at rest on the grid's slice sees it.
    pub velocity: [f64; 3],
}

impl<'a> PointState<'a> {
    /// Flat space at rest, without a fluid, over the fields `matter`, which are set to 0. A program needs it to ask initial data by itself.
    pub fn new(matter: &'a mut [f64]) -> Self {
        matter.fill(0.0);
        Self { gamma: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], k: [0.0; 6], lapse: 1.0, shift: [0.0; 3], matter, density: 0.0, pressure: 0.0, velocity: [0.0; 3] }
    }

    fn check(&self) -> Result<(), String> {
        let named = [("gamma", &self.gamma[..]), ("k", &self.k), ("lapse", std::slice::from_ref(&self.lapse)), ("shift", &self.shift), ("matter", self.matter), ("density", std::slice::from_ref(&self.density)), ("pressure", std::slice::from_ref(&self.pressure)), ("velocity", &self.velocity)];
        if let Some((name, v)) = named.iter().find(|(_, v)| v.iter().any(|v| !v.is_finite())) {
            return Err(format!("{name} = {v:?} is not finite"));
        }
        let det = determinant(&self.gamma);
        if det <= 0.0 {
            return Err(format!("the metric gamma = {:?} has the determinant {det:e}, and it must be positive", self.gamma));
        }
        if self.density < 0.0 || self.pressure < 0.0 {
            return Err(format!("density = {:e} and pressure = {:e} must not be negative", self.density, self.pressure));
        }
        let ([x, y, z], g) = (self.velocity, &self.gamma);
        if g[0] * x * x + g[3] * y * y + g[5] * z * z + 2.0 * (g[1] * x * y + g[2] * x * z + g[4] * y * z) >= 1.0 {
            return Err(format!("the velocity {:?} is not below that of light", self.velocity));
        }
        Ok(())
    }
}

fn determinant(g: &[f64; 6]) -> f64 {
    g[0] * (g[3] * g[5] - g[4] * g[4]) - g[1] * (g[1] * g[5] - g[4] * g[2]) + g[2] * (g[1] * g[4] - g[3] * g[2])
}

/// An extension's initial data, built from its `[initial_data]` table by [`InitialDataEntry::build`]. Building checks the table only: it runs
/// whenever the file is read. What takes time belongs in [`Self::prepare`]. The program asks the data for the state of each point of every
/// box, wherever the box is computed, so that they need to know nothing of boxes, cards and computers.
pub trait InitialData: Send + Sync {
    /// One line for `roemer check`: what the data are. It is asked before [`Self::prepare`].
    fn describe(&self) -> String;
    /// The files that the data read besides those that a key of type [`File`](super::KeyType::File) names, for example those that such a file
    /// names. Their content belongs to what the run is: a checkpoint continues with the same content only.
    fn inputs(&self) -> Vec<PathBuf> {
        Vec::new()
    }
    /// Once in a run, before the first point: solve equations, read files, check the data against the run file.
    fn prepare(&mut self, _run: &RunInfo) -> crate::Result<()> {
        Ok(())
    }
    /// The state at `x`, in the coordinates of the run. It is asked in any order and from many threads, and the answer must depend on `x`
    /// alone. A state that is not finite is refused with its place.
    fn at(&self, x: [f64; 3], p: &mut PointState) -> crate::Result<()>;
    /// The matter that every box carries, whose fields [`Self::at`] sets; `None`: none, or that of a table.
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        None
    }
    /// The bodies' positions, for boxes that follow them (`[grid.chains]`, `[grid.follow]`); empty when there are none.
    fn positions(&self) -> Vec<[f64; 3]> {
        Vec::new()
    }
    /// For bodies made of a field: the density whose centroid tracks them, from a point's matter fields, so that boxes follow them; `None`: not
    /// tracked, and the boxes stay where they were built. (A fluid's stars are followed by their rest mass.)
    fn tracking_density(&self, _matter: &[f64]) -> Option<f64> {
        None
    }
    /// The constant that the spatial metric tends to far away (xx, xy, xz, yy, yz, zz), when it is not δ: the `adm` observer then writes the
    /// mass with respect to it too, `M_ADM_f`.
    fn far_metric(&self) -> Option<[f64; 6]> {
        None
    }
    /// The data as `Any`, for an observer that needs their concrete type ([`ObserverArgs::initial_data`](super::ObserverArgs::initial_data)).
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        None
    }
    /// For data of the program's own that need the boxes as a whole: fill them all, in place of [`Self::at`].
    #[doc(hidden)]
    fn fill_tree(&self, _r: &mut RefinedTree, _cx: &FillCx) -> Option<crate::Result<()>> {
        None
    }
}

/// What [`InitialData::fill_tree`] gets of the run.
#[doc(hidden)]
#[non_exhaustive]
pub struct FillCx<'a> {
    pub rf: &'a RunFile,
    /// `[gauge] initial`: one, or pre-collapsed.
    pub lapse: InitialLapse,
}

/// Whose lapse and shift a run starts with.
#[derive(Clone, Copy, Debug)]
enum FirstGauge {
    OfData,
    /// The run file's lapse and no shift; `refuse`: the data must not have set others.
    OfFile { lapse: InitialLapse, refuse: bool },
}

/// Initial data ready to be asked: prepared for a run, with the lapse and shift that it starts with.
pub(crate) struct Prepared {
    pub data: Arc<dyn InitialData>,
    gauge: FirstGauge,
}

impl Prepared {
    pub fn new(mut data: Box<dyn InitialData>, entry: &InitialDataEntry, rf: &RunFile) -> crate::Result<Self> {
        data.prepare(&RunInfo::new(rf))?;
        let lapse = if rf.gauge.pre_collapsed_lapse { InitialLapse::PreCollapsed } else { InitialLapse::One };
        let gauge = match entry.start {
            Start::Own => FirstGauge::OfData,
            Start::Data if rf.gauge.from_data => FirstGauge::OfData,
            start => FirstGauge::OfFile { lapse, refuse: start == Start::Chosen },
        };
        Ok(Self { data: Arc::from(data), gauge })
    }

    /// The state at `x`, checked, with the lapse and shift of the start.
    pub fn at<'a>(&self, x: [f64; 3], matter: &'a mut [f64]) -> crate::Result<PointState<'a>> {
        let mut p = PointState::new(matter);
        self.data.at(x, &mut p)?;
        p.check()?;
        if let FirstGauge::OfFile { lapse, refuse } = self.gauge {
            if refuse && (p.lapse != 1.0 || p.shift != [0.0; 3]) {
                return Err("the data set a lapse or a shift, and their entry does not say that they have one: add .start(Start::Own) to it, or Start::Data to let the run file choose".into());
            }
            p.shift = [0.0; 3];
            p.lapse = match lapse {
                InitialLapse::One => 1.0,
                InitialLapse::PreCollapsed => determinant(&p.gamma).powf(-1.0 / 6.0),
            };
        }
        Ok(p)
    }

    /// Fill every box of `r`. An error names the first place, whatever the number of threads.
    pub fn fill(&self, r: &mut RefinedTree, rf: &RunFile) -> crate::Result<()> {
        let lapse = if rf.gauge.pre_collapsed_lapse { InitialLapse::PreCollapsed } else { InitialLapse::One };
        if let Some(done) = self.data.fill_tree(r, &FillCx { rf, lapse }) {
            return done;
        }
        for (l, node) in r.levels.iter_mut().enumerate().flat_map(|(l, boxes)| boxes.iter_mut().map(move |b| (l, b))) {
            let o = node.origin;
            node.grid.fill_points(|x, matter| {
                let x = [x[0] + o[0], x[1] + o[1], x[2] + o[2]];
                let p = self.at(x, matter).map_err(|e| e.prefixed(format!("level {}, x = {x:?}", l + 1)))?;
                Ok::<AdmPoint, crate::Error>((p.gamma, p.k, p.lapse, p.shift))
            })?;
        }
        Ok(())
    }
}
