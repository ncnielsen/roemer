//! The `tracers` observer: its keys, and its work at a step of the run. The tracers themselves are in [`crate::hydro::tracers`].

use crate::hydro::tracers::{FluidField, Placement, TracerObserver, TracerSpec, UnboundCriterion};
use crate::run::observer::next_time;
use crate::run::output::RunOutput;
use crate::run::registry::{keys::Keys, table::TRACERS};
use crate::run::runfile::ObserveSpec;

impl TracerSpec {
    /// The settings from the observer's keys.
    pub fn parse(o: &ObserveSpec) -> Result<Self, String> {
        let t: toml::Table = o.keys.clone().into_iter().collect();
        let t = Keys::read(&t, "", TRACERS).map_err(|e| format!("tracers: {e}"))?;
        let rho_min = t.opt_num("rho_min");
        let vec3 = |v: &toml::Value| std::array::from_fn(|i| v.get(i).and_then(|x| x.as_float().or(x.as_integer().map(|i| i as f64))).unwrap_or(f64::NAN));
        let placement = match (t.opt_int("count"), o.keys.get("points"), o.keys.get("positions").and_then(|v| v.as_array())) {
            (Some(count), None, None) => Placement::Mass { count, rho_min },
            (None, Some(points), None) => {
                let corner = |k: &str| t.opt_vec3(k).ok_or(format!("tracers: a lattice needs {k}"));
                Placement::Lattice { min: corner("box_min")?, max: corner("box_max")?, points: vec3(points).map(|x| x as usize), rho_min }
            }
            (None, None, Some(a)) if a.is_empty() => return Err("tracers: positions is empty".into()),
            (None, None, Some(a)) => Placement::Positions(a.iter().map(vec3).collect()),
            _ => return Err("tracers: give one of count (placed by rest mass), points with box_min and box_max (a lattice) or positions".into()),
        };
        let criterion = if t.word("unbound") == "geodesic" { UnboundCriterion::Geodesic } else { UnboundCriterion::Bernoulli };
        Ok(Self { placement, integrate_every: t.int("integrate_every_steps"), criterion })
    }
}

impl TracerObserver {
    /// The observer `o`, its series named `name`, on an evolution with (coarse) time step `dt`.
    pub fn new(o: &ObserveSpec, name: &str, dt: f64) -> Result<Self, String> {
        Ok(Self { name: name.to_string(), spec: TracerSpec::parse(o)?, tracers: Vec::new(), mass_per_tracer: f64::NAN, dt, placed: false })
    }

    /// The observer's work at coarse step `s` (time `t`): place the tracers at the first tracer step (step 0, or
    /// the first of a run branched from a checkpoint with new tracers), advance them at
    /// every tracer step, and write them when their output (`next`, then every `every` counted from `from`) is due.
    pub fn at_step(&mut self, field: &dyn FluidField, s: usize, t: f64, next: &mut f64, every: f64, from: f64, out: &mut RunOutput) -> Result<(), String> {
        if !self.is_step(s) {
            return Ok(());
        }
        if !self.placed {
            self.place(field, out)?;
        } else {
            self.advance(field, self.spec.integrate_every as f64 * self.dt);
            self.check_excision(field);
        }
        if t + 1e-9 >= *next {
            *next = next_time(*next, every, from);
            self.write(t, out);
        }
        Ok(())
    }
}

/// The tracer observers of a run (None for the other observers), named as their series.
pub(super) fn observers(observe: &[ObserveSpec], names: &[String], dt: f64) -> Result<Vec<Option<TracerObserver>>, String> {
    observe
        .iter()
        .zip(names)
        .enumerate()
        .map(|(i, (o, n))| (o.kind == "tracers").then(|| TracerObserver::new(o, n, dt).map_err(|e| format!("[[observe {}]] {e}", i + 1))).transpose())
        .collect()
}
