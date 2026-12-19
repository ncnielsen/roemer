//! The study as a `roemer` extension: pieces of ordinary format-2 run files (`cargo install roemer --features
//! light`, or [`Light`] in a program's extension list).

use crate::{light, observers as obs, pulse};
use numerical_relativity::run::extension::Extension;
use numerical_relativity::run::registry::{InitialDataEntry, ObserverEntry, Registry, SectionEntry, SystemKind};

const TREE: &[SystemKind] = &[SystemKind::VacuumTree];

/// The extension.
pub struct Light;

impl Extension for Light {
    fn name(&self) -> &'static str {
        "light"
    }
    fn about(&self) -> &'static str {
        "rotating light that collapses to a spinning black hole: the light pulse, [light], light budgets, trapped surfaces, stop conditions"
    }
    fn register(&self, r: &mut Registry) -> numerical_relativity::Result<()> {
        r.section(SectionEntry { table: "light", keys: light::KEYS, systems: TREE, gpu: true, doc: "electromagnetic fields on every box (Maxwell, or with damped divergence cleaning)", build: Some(light::build) })?;
        r.initial_data(InitialDataEntry {
            kind: "light_pulse",
            keys: pulse::KEYS,
            systems: TREE,
            gpu: true,
            doc: "the focusing light pulse with one knob κ for its rotation, constraints solved (needs [light])",
            build: Some(pulse::build),
        })?;
        let entries = [
            ("light_budget", obs::BUDGET_KEYS, "energy and J of the light inside spheres and on the grid, and their outflow (every step)", obs::build_budget as numerical_relativity::run::registry::ObserverBuild),
            ("light_centre", obs::CENTRE_KEYS, "energy density, E² − B², lapse and proper time at the centre; largest density, smallest lapse", obs::build_centre),
            ("trapped", obs::TRAPPED_KEYS, "the direct test for trapped surfaces about a box's centre", obs::build_trapped),
            ("em_constraints", obs::EM_KEYS, "div E and div B in a ball against |E|/σ (limit 1e-2)", obs::build_em),
            ("negative_lapse", obs::LAPSE_KEYS, "ends the run when the lapse falls below zero outside every horizon (checked every step)", obs::build_lapse),
        ];
        for (kind, keys, doc, build) in entries {
            r.observer(ObserverEntry { kind, keys, systems: TREE, requires: &[], doc, build: Some(build) })?;
        }
        Ok(())
    }
}
