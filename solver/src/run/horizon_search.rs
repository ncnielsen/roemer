//! From where a `horizon` observer searches, and what is said when it finds nothing.
//!
//! Every search starts from a sphere somewhat larger than the horizon found last ([`find`]). Where that sphere does not fit the box, a
//! smaller one is taken, and then the last surface itself; after an output without a horizon the observer's first start is tried too. The
//! observer's level is never changed. When nothing is found the log gives the reason once, and for a box that is too small the level that
//! would do ([`report`]); such rows are counted in the attributes `<series>_left_box` and `<series>_not_found`
//! ([`super::horizon_marks::Marks`]).

use super::horizon_marks::mark;
use super::observer::ObserveCx;
use crate::analysis::horizon::{search_horizon, search_horizon_from, Horizon, HorizonSettings, NoHorizon};
use crate::spacetime::z4c_grid::Z4cGrid;

/// A start never lies nearer to the horizon found last than this many of its radii.
const LEAST_START: f64 = 1.05;

/// A box to search: its level (from 0, the coarsest), its middle, and its grid.
pub(crate) struct Place<'a> {
    pub level: usize,
    pub origin: [f64; 3],
    pub grid: &'a Z4cGrid,
}

impl Place<'_> {
    pub fn local(&self, x: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|a| x[a] - self.origin[a])
    }

    pub fn half_width(&self) -> f64 {
        (self.grid.n() - 1) as f64 / 2.0 * self.grid.h()
    }

    /// The radius of the largest sphere about `x` on which the expansion can be read: three cells from the faces, for the
    /// interpolation of the derivatives.
    pub fn room(&self, x: [f64; 3]) -> f64 {
        self.half_width() - 3.0 * self.grid.h() - self.local(x).iter().fold(0.0f64, |m, v| m.max(v.abs()))
    }
}

/// What an observer has found before.
#[derive(Default)]
pub(crate) struct Before<'a> {
    /// The mean radius of the last horizon.
    pub radius: Option<f64>,
    /// Its surface, about the centre of the search.
    pub surface: Option<&'a [f64]>,
    /// The time of its row, if the output has one.
    pub at: Option<f64>,
    /// Whether the row before this one is without a horizon.
    pub missed: bool,
}

impl<'a> Before<'a> {
    /// From the observer's rows (column 1 is the irreducible mass, or 1 for "found"; NaN or 0 where there was none), the radius and the
    /// surface it has kept.
    pub fn of(cx: &ObserveCx, radius: f64, surface: Option<&'a [f64]>) -> Self {
        let rows = cx.out.series(cx.series).map_or(&[][..], |s| &s.rows);
        let found = |r: &&Vec<f64>| r[1].is_finite() && r[1] > 0.0;
        let at = rows.iter().rev().find(found).map(|r| r[0]);
        Self { radius: at.map(|_| radius), surface: at.and(surface), at, missed: rows.last().is_some_and(|r| !found(&r)) }
    }
}

/// Search `place` about `centre` from a sphere of radius `start`. If it does not fit: from the largest that does, unless that is nearer to the last
/// horizon than [`LEAST_START`]; then by Newton's method from the last surface. After a row without a horizon also from `first`, the radius
/// the observer began with.
pub(crate) fn find(place: &Place, centre: [f64; 3], (start, first): (f64, f64), before: &Before, s: &HorizonSettings) -> Result<Horizon, NoHorizon> {
    let (grid, local, room) = (place.grid, place.local(centre), 0.98 * place.room(centre));
    let from = |start: f64, least: f64| match search_horizon(grid, local, start, s) {
        Err(NoHorizon::StartOutside) if room < start && room > least => search_horizon(grid, local, room, s),
        found => found,
    };
    let mut found = from(start, before.radius.map_or(0.0, |r| LEAST_START * r));
    if found.is_err()
        && room < start
        && let Some(c) = before.surface.filter(|c| c.len() == (s.l_max + 1) * (s.l_max + 1))
    {
        found = match (search_horizon_from(grid, local, c.to_vec(), s), found) {
            (Err(why @ (NoHorizon::LeftGrid | NoHorizon::StartOutside)), _) => Err(why),
            (Err(_), first) => first,
            (h, _) => h,
        };
    }
    if before.missed && before.radius.is_some() {
        found = found.or_else(|why| from(first, 0.0).map_err(|_| why));
    }
    found
}

/// Whether the next search, from a sphere of radius `start`, needs the surface found last because the sphere does not fit.
pub(crate) fn keeps_surface(place: &Place, centre: [f64; 3], start: f64) -> bool {
    start > 0.98 * place.room(centre)
}

/// Say and count that observer `cx.index`'s search found nothing because of `why`, before its row is written. `places`: the
/// box searched, then those of the coarser levels, where `search` tries once whether the horizon is there. `size`: the radius expected.
/// `expected`: whether there should be a horizon although none has been found yet.
pub(crate) fn report(cx: &mut ObserveCx, places: &[Place], why: NoHorizon, before: &Before, size: f64, expected: bool, search: impl Fn(&Place) -> Option<Horizon>) {
    let series = cx.series;
    let name = |p: &Place| format!("level {} (half-width {})", p.level + 1, (p.half_width() * 1e4).round() / 1e4);
    let since = before.at.map_or(String::new(), |t| format!(", though there was one at t = {t}"));
    let here = name(&places[0]);
    if matches!(why, NoHorizon::LeftGrid | NoHorizon::StartOutside) {
        if mark(cx, &format!("{series}_left_box"), "no horizon: the start of the search or the surface did not fit the box", size, |a, b| a > b) {
            let remedy = match places[1..].iter().find_map(|p| search(p).map(|h| (p, h))) {
                Some((p, h)) => format!("On {} it is found, with mean radius {:.4}: give the observer level = {}, or make the box of level {} larger", name(p), h.mean_radius, p.level + 1, places[0].level + 1),
                None if places.len() > 1 => "None is found on the coarser levels either".into(),
                None => "Make the box larger".into(),
            };
            cx.shared.notes.push(format!("warning: observer {series}: no horizon found on {here}{since}: {why}. {remedy}. The output's attribute {series}_left_box counts such rows"));
        }
    } else if (expected || before.at.is_some()) && mark(cx, &format!("{series}_not_found"), "no horizon found where one was expected", size, |a, b| a > b) {
        cx.shared.notes.push(format!("warning: observer {series}: no horizon found on {here}{since}: {why}. The output's attribute {series}_not_found counts such rows"));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run::observer::Shared;
    use crate::run::output::RunOutput;
    use crate::run::system::SystemView;
    use crate::spacetime::z4c_grid::Z4cBoundary;

    /// A box in which no start outside the horizon (radius 0.5) fits: Newton's method from the last surface finds it; without that surface nothing
    /// does, until after a row without a horizon the first start is tried again.
    #[test]
    fn the_last_surface_and_the_first_start_are_tried() {
        use crate::initial_data::punctures::{brill_lindquist, InitialLapse, Puncture};
        let mut grid = Z4cGrid::new(33, 0.0396, Z4cBoundary::Sommerfeld);
        grid.fill_from_adm(brill_lindquist(vec![Puncture { mass: 1.0, position: [0.003, 0.002, 0.004] }], InitialLapse::PreCollapsed));
        let place = Place { level: 0, origin: [0.0; 3], grid: &grid };
        let (centre, s) = ([0.003, 0.002, 0.004], HorizonSettings { l_max: 4, n_theta: 10, tol: 1e-7, ..Default::default() });
        assert!(place.room(centre) > 0.5 && 0.98 * place.room(centre) < LEAST_START * 0.5 && keeps_surface(&place, centre, 0.65));
        let mut surface = vec![0.0; 25];
        surface[0] = 0.5 * (4.0 * std::f64::consts::PI).sqrt();
        let search = |surface: Option<&[f64]>, missed: bool| find(&place, centre, (0.65, 0.39), &Before { radius: Some(0.5), surface, at: Some(0.0), missed }, &s);
        assert_eq!(search(None, false).unwrap_err(), NoHorizon::StartOutside);
        for (how, found) in [("from the last surface", search(Some(&surface), false)), ("from the first start", search(None, true))] {
            let h = found.unwrap();
            println!("{how}: mass {}, radius {}", h.irreducible_mass, h.mean_radius);
            assert!((h.irreducible_mass - 1.0).abs() < 2e-3);
        }
    }

    /// A horizon that was found and is not any more is said once, with the reason, and counted; before the first one only where one is expected.
    #[test]
    fn a_horizon_that_is_not_found_is_said_once() {
        let grid = Z4cGrid::new(9, 0.5, Z4cBoundary::Sommerfeld);
        let places = [Place { level: 1, origin: [0.0; 3], grid: &grid }];
        for (expected, notes) in [(false, [0, 0, 1, 1]), (true, [1, 1, 1, 1])] {
            let (mut out, mut shared) = (RunOutput::default(), Shared::default());
            out.declare("horizon", &["t", "M_irr"]);
            let mut said = Vec::new();
            for (t, mass) in [(0.0, f64::NAN), (1.0, 1.0), (2.0, f64::NAN), (3.0, f64::NAN)] {
                let mut cx = ObserveCx { view: SystemView::Ext(&()), t, s: 0, dt: 0.1, out: &mut out, shared: &mut shared, from: 0.0, series: "horizon", index: 0 };
                let before = Before::of(&cx, 0.5, None);
                assert_eq!((before.at, before.missed, before.radius), [(None, false, None), (None, true, None), (Some(1.0), false, Some(0.5)), (Some(1.0), true, Some(0.5))][t as usize]);
                if mass.is_nan() {
                    report(&mut cx, &places, NoHorizon::Collapsed, &before, 0.5, expected, |_| None);
                }
                out.push("horizon", &[t, mass]);
                said.push(shared.notes.len());
            }
            println!("{:?}", shared.notes);
            assert_eq!(said, notes);
            assert!(out.attr("horizon_left_box").is_none());
            if !expected {
                assert!(shared.notes[0].contains("on level 2 (half-width 2), though there was one at t = 1: the surface shrank to nothing"));
                assert!(out.attr("horizon_not_found").unwrap().contains("; rows: 2; first at t = 2.0; last at t = 3.0; "));
            }
        }
    }
}
