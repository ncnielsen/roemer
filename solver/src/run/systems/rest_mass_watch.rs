//! Watches the rest mass of a star and says once in the log when it has changed by more than [`LIMIT`] without a physical reason.
//!
//! The usual reason is the reset to the atmosphere: matter that a step carries from the star's edge into cells with
//! D ≤ `threshold` ρ_atm is deleted at its end. The watch only reads the rows that the first `fluid` observer writes: no number, no
//! output and no checkpoint changes, and the processor's and the card's runs are watched alike. Without that observer it is silent.
//!
//! **On one level** only the rest mass is known (the series `fluid`): any change counts, the outflow through the edge of the grid too, and the
//! line names both; silent once the fluid is excised in a black hole. **On refined levels** the budget ([`crate::hydro::fluid_budget`], the
//! series `fluid_interventions`) tells them apart: what left through the outer boundary and what the excision took do not count,
//! nor, from the first excised cell on, the resets in the strong field about the hole; every other path, the regrids and the remainder do.

use super::fluid_tree::FluidTreeSystem;
use super::point_star::PointStar;
use crate::hydro::fluid_budget::Path;
use crate::run::controller::Controller;
use crate::run::output::{RunOutput, Series};
use crate::run::runfile::ObserveSpec;
use crate::run::runner::refined_fluid::FLUID_INTERVENTIONS;
use crate::run::system::StepFailure;
use crate::run::Env;

/// The relative change of the rest mass that is reported.
pub const LIMIT: f64 = 5e-4;

/// The controller of [`PointStar`] and [`FluidTreeSystem`].
pub struct RestMassWatch {
    /// The series it reads: the first `fluid` observer's, or the budget's.
    series: Option<String>,
    /// How many of its rows have been looked at.
    seen: usize,
}

/// The first row beyond [`LIMIT`].
#[derive(Debug, PartialEq)]
struct Beyond {
    row: usize,
    /// The times of the first row and of this one.
    t0: f64,
    t: f64,
    /// The relative change that counts.
    change: f64,
    /// What it is made of (relative to the first rest mass; empty on one level).
    parts: Vec<(&'static str, f64)>,
    /// What left through the outer boundary (relative).
    outflow: f64,
}

/// The first row of the `fluid` series whose rest mass is beyond [`LIMIT`].
fn in_rest_mass(s: &Series) -> Option<Beyond> {
    let (t0, m0) = (s.rows.first()?[0], s.rows[0][3]);
    let change = |r: &Vec<f64>| r[3] / m0 - 1.0;
    let row = s.rows.iter().position(|r| change(r).abs() > LIMIT)?;
    Some(Beyond { row, t0, t: s.rows[row][0], change: change(&s.rows[row]), parts: Vec::new(), outflow: 0.0 })
}

/// The first row of the budget's series up to which the changes that count add up to more than [`LIMIT`].
fn in_budget(s: &Series) -> Option<Beyond> {
    let col = |n: &str| s.columns.iter().position(|c| c == n);
    let paths: Vec<(Path, usize)> = Path::ALL.iter().filter_map(|p| Some((*p, col(&format!("{}_mass", p.name()))?))).collect();
    let (mass, out, regrid, rest, excised) = (col("rest_mass")?, col("outflow")?, col("regrid")?, col("remainder")?, col("excised_cells")?);
    let (t0, m0) = (s.rows.first()?[0], s.rows[0][mass]);
    let mut parts: Vec<(&'static str, f64)> = paths.iter().map(|(p, _)| (p.name(), 0.0)).chain([("regrid", 0.0), ("no path known", 0.0)]).collect();
    let (mut outflow, mut hole) = (0.0, false);
    for (row, r) in s.rows.iter().enumerate() {
        hole |= r[excised] > 0.0;
        for (k, (p, c)) in paths.iter().enumerate() {
            let physical = *p == Path::Excised || hole && matches!(p, Path::Strong | Path::Covered);
            if !physical {
                parts[k].1 += r[*c] / m0;
            }
        }
        let n = paths.len();
        parts[n].1 += r[regrid] / m0;
        parts[n + 1].1 += r[rest] / m0;
        outflow += r[out] / m0;
        let change: f64 = parts.iter().map(|p| p.1).sum();
        if change.abs() > LIMIT {
            parts.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
            let largest = parts[0].1.abs();
            parts.retain(|p| p.1.abs() >= 0.1 * largest);
            return Some(Beyond { row, t0, t: r[0], change, parts, outflow });
        }
    }
    None
}

impl Beyond {
    /// The line of the log; `cut`: `threshold` × ρ_atm; `series`: where the numbers are.
    fn text(&self, cut: f64, series: &str) -> String {
        let (t0, percent) = (self.t0, 100.0 * self.change);
        let reset = format!("a cell with D at or below threshold × rho_atm = {cut:.1e} is reset to the atmosphere, which can wear away the star's edge at every step");
        let less = "Compare a run with a smaller [fluid.atmosphere] threshold or rho_atm";
        let head = format!("warning: the rest mass has changed by {percent:+.3} % since t = {t0}");
        let said = format!("(said once; the series {series} has the numbers)");
        if self.parts.is_empty() {
            return format!("{head}. The equations conserve it. On one level it changes where {reset}, and where matter crosses the edge of the grid. {less} {said}");
        }
        let parts: Vec<String> = self.parts.iter().map(|(n, m)| format!("{n} ({:.0} %)", 100.0 * m / self.change)).collect();
        let left = if self.outflow.abs() > LIMIT { format!("; besides, {:.3} % left through the outer boundary", 100.0 * self.outflow) } else { String::new() };
        let why = if self.parts.iter().any(|p| p.0 == Path::Floor.name()) { format!(" At the floor {reset}. {less}") } else { String::new() };
        format!("{head}, not counting what left the grid or was excised in a black hole. The equations conserve it. By the budget: {}{left}.{why} {said}", parts.join(", "))
    }
}

impl RestMassWatch {
    /// For a star on one level.
    pub fn one_level(observe: &[ObserveSpec]) -> Self {
        let names = crate::run::observer::series_names(observe);
        let series = observe.iter().zip(names).find(|(o, _)| o.kind == "fluid").map(|(_, n)| n);
        Self { series, seen: 0 }
    }

    /// For a fluid on refined levels (its budget has rows if there is a `fluid` observer).
    pub fn refined() -> Self {
        Self { series: Some(FLUID_INTERVENTIONS.to_string()), seen: 0 }
    }

    fn rows(&self, out: &RunOutput) -> usize {
        self.series.as_deref().and_then(|n| out.series(n)).map_or(0, |s| s.rows.len())
    }

    /// The first row beyond the limit, if it is new. (The rows of a resumed run come back with its output, so what was said
    /// before the resume is not said again.)
    fn news(&mut self, out: &RunOutput, first: fn(&Series) -> Option<Beyond>) -> Option<Beyond> {
        let n = self.rows(out);
        let from = std::mem::replace(&mut self.seen, n);
        if n <= from {
            return None;
        }
        first(out.series(self.series.as_deref()?)?).filter(|b| b.row >= from)
    }

    fn say(&self, env: &mut Env, b: &Beyond, cut: f64) {
        let line = format!("{}: t = {}: {}", env.name, b.t, b.text(cut, self.series.as_deref().unwrap_or_default()));
        env.log(&line);
    }
}

impl Controller<PointStar> for RestMassWatch {
    fn name(&self) -> &'static str {
        "rest_mass_watch"
    }
    fn start(&mut self, _sys: &mut PointStar, env: &mut Env) -> Result<(), String> {
        self.seen = self.rows(&env.out);
        Ok(())
    }
    fn after_observe(&mut self, sys: &mut PointStar, env: &mut Env) -> Result<(), StepFailure> {
        if let Some(b) = self.news(&env.out, in_rest_mass)
            && env.out.attr("fluid_excision").is_none()
        {
            self.say(env, &b, sys.fz.fluid.atm.threshold * sys.fz.fluid.rho_atm);
        }
        Ok(())
    }
}

impl Controller<FluidTreeSystem> for RestMassWatch {
    fn name(&self) -> &'static str {
        "rest_mass_watch"
    }
    fn start(&mut self, _sys: &mut FluidTreeSystem, env: &mut Env) -> Result<(), String> {
        self.seen = self.rows(&env.out);
        Ok(())
    }
    fn after_observe(&mut self, sys: &mut FluidTreeSystem, env: &mut Env) -> Result<(), StepFailure> {
        if let Some(b) = self.news(&env.out, in_budget) {
            let (threshold, rho_atm) = sys.floor();
            self.say(env, &b, threshold * rho_atm);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hydro::fluid_budget::{columns, row, FluidBudget};

    /// A budget's series from intervals; the rest mass starts at 1 and changes as they say, plus `lost` that no term has.
    fn series(intervals: &[(FluidBudget, f64)]) -> Series {
        let mut out = RunOutput::new();
        let c = columns();
        out.declare("b", &c.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        out.push("b", &row(0.0, 1.0, 1.0, &FluidBudget::default()));
        let mut m = 1.0;
        for (i, (d, lost)) in intervals.iter().enumerate() {
            let next = m - d.outflow + d.interventions() + d.regrid - lost;
            out.push("b", &row(i as f64 + 1.0, next, m, d));
            m = next;
        }
        out.series("b").unwrap().clone()
    }

    fn path(p: Path, mass: f64) -> FluidBudget {
        let mut b = FluidBudget::default();
        (b.cells[p as usize], b.mass[p as usize]) = (1, mass);
        b
    }

    /// The table of `verification/soft-checks/lost_mass/WARNING_PLAN.md`.
    #[test]
    fn what_leaves_the_grid_or_falls_into_a_hole_is_silent_and_the_rest_is_not() {
        let quiet = |d: FluidBudget| in_budget(&series(&[(d.clone(), 0.0), (d, 0.0)]));
        assert_eq!(quiet(FluidBudget { outflow: 0.1, ..Default::default() }), None);
        assert_eq!(quiet(path(Path::Excised, -0.1)), None);
        assert_eq!(quiet(path(Path::Floor, -2.4e-4)), None, "below the limit");
        // (at the second row: together beyond the limit)
        for (d, name) in [(path(Path::Floor, -3e-4), "floor"), (path(Path::TauNonPositive, -3e-4), "tau_nonpositive"), (path(Path::ResetBelow, 3e-4), "reset_below"), (path(Path::Strong, -3e-4), "strong_field"), (FluidBudget { regrid: 3e-4, ..Default::default() }, "regrid")] {
            let b = quiet(d).unwrap_or_else(|| panic!("{name} is silent"));
            assert_eq!((b.row, b.t, b.parts.len(), b.parts[0].0), (2, 2.0, 1, name));
        }
        let b = in_budget(&series(&[(FluidBudget::default(), 1e-3)])).unwrap();
        assert!((b.change + 1e-3).abs() < 1e-12 && b.parts[0].0 == "no path known", "{b:?}");
        // the strong field about a hole: silent from the first excised cell on, the floor outside it is not
        let hole = (path(Path::Excised, -0.1), 0.0);
        assert_eq!(in_budget(&series(&[hole.clone(), (path(Path::Strong, -0.1), 0.0)])), None);
        assert_eq!(in_budget(&series(&[hole, (path(Path::Floor, -0.1), 0.0)])).unwrap().parts[0].0, "floor");
    }

    #[test]
    fn the_line_names_the_paths_with_their_shares_and_the_outflow() {
        let mut d = path(Path::Floor, -9e-4);
        (d.cells[Path::TauNonPositive as usize], d.mass[Path::TauNonPositive as usize]) = (1, -1e-4);
        d.outflow = 0.02;
        let text = in_budget(&series(&[(d, 0.0)])).unwrap().text(1e-8, "fluid_interventions");
        assert!(text.contains("changed by -0.100 % since t = 0,") && text.contains("floor (90 %), tau_nonpositive (10 %); besides, 2.000 % left"), "{text}");
        assert!(text.contains("rho_atm = 1.0e-8"), "{text}");
        let text = in_budget(&series(&[(path(Path::TauNonPositive, -1e-3), 0.0)])).unwrap().text(1e-8, "fluid_interventions");
        assert!(!text.contains("rho_atm"), "no advice about the floor: {text}");
    }
}
