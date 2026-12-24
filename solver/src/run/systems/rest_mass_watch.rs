//! Watches the rest mass of a star on one level and says once in the log when it has changed by more than [`LIMIT`].
//!
//! A refined run writes a rest-mass budget (`fluid_interventions`); a run on one level has none, so a loss through the reset to the
//! atmosphere (cells with D ≤ `threshold` ρ_atm at the end of a step) or through the edge of the grid would go unnoticed. The
//! watch only reads the rows of the first `fluid` observer: no number, no output and no checkpoint changes, and the processor's and
//! the card's runs are watched alike. Nothing is said without that observer, nor once the fluid is excised in a black hole.

use super::point_star::PointStar;
use crate::run::controller::Controller;
use crate::run::output::RunOutput;
use crate::run::runfile::ObserveSpec;
use crate::run::system::StepFailure;
use crate::run::Env;

/// The relative change of the rest mass that is reported.
pub const LIMIT: f64 = 5e-4;

/// The controller of [`PointStar`].
pub struct RestMassWatch {
    /// The series of the first `fluid` observer.
    series: Option<String>,
    /// How many of its rows have been looked at.
    seen: usize,
}

impl RestMassWatch {
    pub fn new(observe: &[ObserveSpec]) -> Self {
        let names = crate::run::observer::series_names(observe);
        let series = observe.iter().zip(names).find(|(o, _)| o.kind == "fluid").map(|(_, n)| n);
        Self { series, seen: 0 }
    }

    /// The new rows of `out`: the time of the first row of all, the time and the relative change of the first row beyond
    /// [`LIMIT`] if it is among the new ones. (The rows of a resumed run come back with its output, so what was said before
    /// the resume is not said again.)
    fn first_beyond(&mut self, out: &RunOutput) -> Option<(f64, f64, f64)> {
        let rows = &out.series(self.series.as_deref()?)?.rows;
        let from = std::mem::replace(&mut self.seen, rows.len());
        if rows.len() <= from {
            return None;
        }
        let (t0, m0) = (rows[0][0], rows[0][3]);
        let change = |r: &Vec<f64>| r[3] / m0 - 1.0;
        let i = rows.iter().position(|r| change(r).abs() > LIMIT)?;
        (i >= from).then(|| (t0, rows[i][0], change(&rows[i])))
    }
}

impl Controller<PointStar> for RestMassWatch {
    fn name(&self) -> &'static str {
        "rest_mass_watch"
    }
    fn start(&mut self, _sys: &mut PointStar, env: &mut Env) -> Result<(), String> {
        self.seen = self.series.as_deref().and_then(|n| env.out.series(n)).map_or(0, |s| s.rows.len());
        Ok(())
    }
    fn after_observe(&mut self, sys: &mut PointStar, env: &mut Env) -> Result<(), StepFailure> {
        let Some((t0, t, change)) = self.first_beyond(&env.out) else { return Ok(()) };
        if env.out.attr("fluid_excision").is_some() {
            return Ok(()); // (matter falls into the hole)
        }
        let f = &sys.fz.fluid;
        let line = format!(
            "{}: t = {t}: warning: the star's rest mass has changed by {:+.3} % since t = {t0}. The equations conserve it. On one level it changes where a cell with D at or below threshold × rho_atm = {:.1e} is reset to the atmosphere, \
             which can wear away the star's edge at every step, and where matter crosses the edge of the grid. Compare a run with a smaller [fluid.atmosphere] threshold or rho_atm (said once; the series {} has the rest mass)",
            env.name,
            100.0 * change,
            f.atm.threshold * f.rho_atm,
            self.series.as_deref().unwrap_or_default()
        );
        env.log(&line);
        Ok(())
    }
}
