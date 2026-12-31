//! The observers of the systems of Z4c with moving punctures or stars, each written once: black holes on refinement boxes, a star on one
//! level, stars on refinement boxes. [`KINDS`] lists them with their columns; [`make`] makes those of a run file. An observer reads the
//! system through its [`Sampler`] and never asks which system it is.
//!
//! What a system adds is told by a few facts of the sampler: whether there is a fluid (the constraints' source, the rest mass), and how
//! it looks for a horizon ([`holes`]: one puncture's or the common one, with spin and multipoles; [`stars`]: a collapse, with the rest mass outside).

mod fields;
pub(crate) mod holes;
mod psi4;
mod rows;
mod stars;
mod tracers;

use crate::analysis::sampler::Sampler;
use crate::hydro::fluid_budget;
use crate::run::observer::{StepObserver, ObserverSlot, SlotLayout};
use crate::run::output::RunOutput;
use crate::run::registry::BuiltObserver;
use crate::run::runfile::{ObserveSpec, RunFile};
use crate::run::runner::refined_fluid::FLUID_INTERVENTIONS;
use crate::run::system::SystemKind;
use std::path::Path;

pub(crate) use psi4::note_vectors;
pub(crate) use rows::waves_columns;

/// The run whose observers are made: its file, its name and folder, its boxes as they are at the start and how many objects it tracks.
pub(crate) struct Start<'a> {
    pub rf: &'a RunFile,
    pub name: &'a str,
    pub out_dir: &'a Path,
    pub system: SystemKind,
    pub boxes: Sampler<'a>,
    pub tracked: usize,
}

impl Start<'_> {
    fn holes(&self) -> bool {
        self.system == SystemKind::VacuumTree
    }

    fn dt(&self) -> f64 {
        self.rf.evolution.courant * self.rf.grid.spacing
    }
}

/// A kind of observer: the columns of its series and the observer itself.
struct Kind {
    kind: &'static str,
    columns: fn(&ObserveSpec, &Start) -> Vec<String>,
    make: fn(&ObserveSpec, &Start) -> Box<dyn StepObserver>,
}

/// The kinds with a series of rows; `fields` ([`fields`]) and `tracers` ([`crate::hydro::tracers`]) declare series of their own.
const KINDS: &[Kind] = &[
    Kind { kind: "constraints", columns: |_, _| names(&["t", "H_rms", "M_rms"]), make: |o, s| rows::boxed(o, s, rows::constraints_of(s)) },
    Kind { kind: "adm", columns: |_, s| rows::adm_columns(s), make: |o, s| rows::boxed(o, s, rows::adm) },
    Kind { kind: "waves", columns: |o, s| waves_columns(o, &s.boxes), make: |o, s| rows::boxed(o, s, rows::waves) },
    Kind { kind: "track", columns: |_, s| rows::track_columns(s.tracked), make: |o, s| rows::boxed(o, s, rows::track) },
    Kind { kind: "magnetic", columns: |_, _| names(&["t", "E_mag", "divB_max", "divB_L2", "B_max"]), make: |o, s| rows::boxed(o, s, rows::magnetic) },
    Kind { kind: "fluid", columns: |_, _| names(&["t", "rho_c", "rho_max", "rest_mass", "alpha_c"]), make: |o, s| rows::boxed(o, s, if has_budget(s, o) { rows::fluid_and_budget } else { rows::fluid }) },
    Kind { kind: "psi4", columns: |_, _| names(&["t", "abs_psi4_20", "abs_psi4_22", "E_rad"]), make: |o, s| Box::new(psi4::Psi4::new(o, &s.boxes)) },
    Kind {
        kind: "horizon",
        columns: |_, s| names(if s.holes() { holes::COLUMNS } else { stars::COLUMNS }),
        make: |o, s| if s.holes() { Box::new(holes::Horizon::new(o)) } else { Box::new(stars::Horizon::new(o, s.system == SystemKind::FluidTree, s.dt())) },
    },
];

fn names(n: &[&str]) -> Vec<String> {
    n.iter().map(|c| c.to_string()).collect()
}

/// Whether `o` writes the rest-mass budget's rows beside its own: the first `fluid` observer of stars on refinement boxes.
fn has_budget(s: &Start, o: &ObserveSpec) -> bool {
    s.system == SystemKind::FluidTree && s.rf.observe.iter().find(|x| x.kind == "fluid").is_some_and(|x| x.name == o.name)
}

/// The observers of the run, with their series declared in `out`; `ext`: those that extensions build, by their place in the run file.
/// The series of the 3D output come last for black holes and first for stars, whose tracers declare theirs when they are placed; the rest-mass
/// budget's is the last.
pub(crate) fn make(s: &Start, out: &mut RunOutput, ext: Vec<Option<BuiltObserver>>) -> Result<Vec<ObserverSlot<'static>>, String> {
    let observe = &s.rf.observe;
    let mut ext = if ext.is_empty() { observe.iter().map(|_| None).collect() } else { ext };
    let written = observe.iter().map(|o| (o.kind == "fields").then(|| fields::Fields::new(o, s)).transpose()).collect::<Result<Vec<_>, _>>()?;
    let declare_fields = |out: &mut RunOutput| written.iter().flatten().for_each(|f| f.declare(out));
    let tracers = match s.holes() {
        true => observe.iter().map(|_| None).collect(),
        false => {
            declare_fields(out);
            let series: Vec<String> = observe.iter().map(|o| o.name.clone()).collect();
            tracers::observers(observe, &series, s.dt())?
        }
    };
    let mut kinds = Vec::new();
    for ((o, x), t) in observe.iter().zip(&ext).zip(&tracers) {
        let kind = KINDS.iter().find(|k| k.kind == o.kind);
        let columns = match (x, kind) {
            (Some(x), _) => Some(x.columns.clone()),
            (None, Some(k)) => Some((k.columns)(o, s)),
            (None, None) if o.kind == "fields" || t.is_some() => None,
            (None, None) if o.kind == "tracers" => return Err("observer tracers: tracers ride on a fluid (initial_data kind = \"tov\", \"stars\" or \"xcts\" with a star)".into()),
            (None, None) => return Err(format!("observer {}", o.kind)),
        };
        if let Some(c) = columns {
            out.declare(&o.name, &c.iter().map(|c| c.as_str()).collect::<Vec<_>>());
        }
        kinds.push(kind);
    }
    if s.holes() {
        declare_fields(out);
    }
    if observe.iter().any(|o| has_budget(s, o)) {
        out.declare(FLUID_INTERVENTIONS, &fluid_budget::columns().iter().map(|c| c.as_str()).collect::<Vec<_>>());
    }
    let layout = if s.holes() { SlotLayout::Next } else { SlotLayout::NextRadius };
    let made = observe.iter().zip(kinds).zip(ext.iter_mut().zip(written.into_iter().zip(tracers)));
    Ok(made
        .map(|((o, kind), (x, (fields, tracers)))| {
            let obs: Box<dyn StepObserver> = match (x.take(), fields, tracers, kind) {
                (Some(b), ..) => b.observer,
                (None, Some(f), ..) => Box::new(f),
                (None, None, Some(t), _) => Box::new(crate::run::systems::point_star::Tracers(t)),
                (None, None, None, k) => (k.expect("found above").make)(o, s),
            };
            ObserverSlot { kind: o.kind.clone(), series: o.name.clone(), every: o.every, from: 0.0, next: 0.0, layout, obs }
        })
        .collect())
}
