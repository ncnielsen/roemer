//! The `horizon` observer of black holes: one puncture's horizon, or the common one of all of them, with its spin and multipoles.
//!
//! The common horizon is searched from the last surface found, else from ellipsoids along the punctures' axis, and only once the punctures
//! are close enough ([`CommonSearch`]). Stars that never were punctures (boson stars) have no mass to size those ellipsoids: one search from
//! `r0`, as for a single hole.

use super::rows::level_of;
use super::Start;
use crate::analysis::horizon::{find_horizon_from, horizon_akv, horizon_spin, search_common_horizon, Horizon as Surface, HorizonSettings, NoHorizon};
use crate::analysis::sampler::Place;
use crate::run::horizon_marks::{look_at, ReadFrom};
use crate::run::horizon_search::{find, keeps_surface, report, Before};
use crate::run::observer::{ObserveCx, StepObserver};
use crate::run::runfile::ObserveSpec;
use crate::run::runner::{key_f64, key_usize};
use crate::run::system::Restore;

pub(super) const COLUMNS: &[&str] = &["t", "M_irr", "mean_radius", "residual", "J_x", "J_y", "J_z", "M_H", "chi", "J_akv", "lambda_akv", "M_2", "M_3", "M_4", "J_2", "J_3", "J_4"];

/// When a common-horizon observer searches. A search that finds nothing tries five starting
/// surfaces and costs as much as tens of successful ones, and before the common horizon forms every search
/// fails. So after a failed search the next one waits until the punctures have come closer: their separation
/// below `retry_shrink` times the separation at the failed search (observer key, off by default: every output
/// searches, so the first common horizon is found as early as possible). Once a common horizon has been found,
/// every output searches again (from the last surface), as before.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum CommonSearch {
    /// No search has failed yet: search (once the punctures are within `max_separation`).
    Open,
    /// The last search failed: search again once the separation is below this.
    Below(f64),
    /// A common horizon has been found: search at every output.
    Found,
}

impl CommonSearch {
    /// Whether to search at puncture separation `sep`.
    pub fn due(self, sep: f64) -> bool {
        match self {
            CommonSearch::Below(s) => sep < s,
            CommonSearch::Open | CommonSearch::Found => true,
        }
    }

    /// The state after a search at separation `sep` that found a horizon or not.
    pub fn after(self, found: bool, sep: f64, retry_shrink: f64) -> Self {
        match (found, self) {
            (true, _) | (false, CommonSearch::Found) => CommonSearch::Found,
            (false, _) => CommonSearch::Below(retry_shrink * sep),
        }
    }
}

/// What every observer of black holes has in its checkpoint section, whether it uses it or not: the horizon's mean radius to search from, the
/// integrals of Ψ₄ with the radiated energy (`psi4`), the last surface's coefficients, the state of the common search.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Kept {
    pub guess: f64,
    pub flux: Option<(Vec<f64>, f64)>,
    pub coefs: Option<Vec<f64>>,
    pub search: CommonSearch,
}

impl Default for Kept {
    fn default() -> Self {
        Self { guess: 1.0, flux: None, coefs: None, search: CommonSearch::Open }
    }
}

impl Kept {
    /// `guess, f, [m, flux (m values), energy if f = 1], c, [k, coefficients (k values) if c = 1], search, separation`.
    pub fn encode(&self) -> Vec<f64> {
        let mut v = vec![self.guess];
        match &self.flux {
            Some((f, e)) => {
                v.extend([1.0, f.len() as f64]);
                v.extend(f);
                v.push(*e);
            }
            None => v.push(0.0),
        }
        match &self.coefs {
            Some(c) => {
                v.extend([1.0, c.len() as f64]);
                v.extend(c);
            }
            None => v.push(0.0),
        }
        match self.search {
            CommonSearch::Open => v.extend([0.0, 0.0]),
            CommonSearch::Below(s) => v.extend([1.0, s]),
            CommonSearch::Found => v.extend([2.0, 0.0]),
        }
        v
    }

    pub fn decode(v: &[f64]) -> Result<Self, String> {
        let bad = || "checkpoint: a vacuum observer's state is damaged".to_string();
        let mut at = 0usize;
        let mut take = |n: usize| -> Result<&[f64], String> {
            let s = v.get(at..at + n).ok_or_else(bad)?;
            at += n;
            Ok(s)
        };
        let guess = take(1)?[0];
        let flux = if take(1)?[0] == 1.0 {
            let m = take(1)?[0] as usize;
            let f = take(m)?.to_vec();
            Some((f, take(1)?[0]))
        } else {
            None
        };
        let coefs = if take(1)?[0] == 1.0 {
            let k = take(1)?[0] as usize;
            Some(take(k)?.to_vec())
        } else {
            None
        };
        let s = take(2)?;
        let search = match s[0] as u64 {
            0 => CommonSearch::Open,
            1 => CommonSearch::Below(s[1]),
            _ => CommonSearch::Found,
        };
        Ok(Self { guess, flux, coefs, search })
    }
}

/// [`Kept`] of an observer that does not use it; nothing for stars.
pub(super) struct Unused(Option<Kept>);

impl Unused {
    pub fn of(s: &Start) -> Self {
        Self(s.holes().then(Kept::default))
    }

    pub fn save(&self) -> Vec<f64> {
        self.0.as_ref().map_or(Vec::new(), Kept::encode)
    }

    pub fn restore(&mut self, v: &[f64]) -> crate::Result<()> {
        if let Some(k) = &mut self.0 {
            *k = Kept { flux: None, ..Kept::decode(v)? };
        }
        Ok(())
    }
}

pub(crate) struct Horizon {
    spec: ObserveSpec,
    kept: Kept,
}

impl Horizon {
    pub fn new(o: &ObserveSpec) -> Self {
        Self { spec: o.clone(), kept: Kept { guess: o.number_or_default("r0"), ..Kept::default() } }
    }
}

impl StepObserver for Horizon {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let (o, boxes, tracked) = (&self.spec, cx.view.boxes(), cx.shared.tracked.clone());
        let mut row = vec![f64::NAN; COLUMNS.len()];
        row[0] = cx.t;
        let l = level_of(o, &boxes);
        let centre = match o.body() {
            Some(k) if k >= 1 && k <= tracked.len() => tracked[k - 1],
            _ => boxes.centre,
        };
        // the box of this level holding the puncture; for a common horizon the box holding all punctures (once
        // the chains have merged), else the one at the centre
        let place = |l: usize| {
            let holds_all = |b: &&Place| tracked.iter().all(|p| b.contains(*p));
            let common = (o.body().is_none() && tracked.len() >= 2).then(|| boxes.level(l).iter().find(holds_all)).flatten();
            *common.unwrap_or_else(|| boxes.at(l, centre))
        };
        // (this level's, and the coarser ones to say which would do for a horizon that does not fit)
        let places: Vec<Place> = (0..=l).rev().map(place).collect();
        let l_max = key_usize(o, "l_max", 6);
        let hs = HorizonSettings { l_max, n_theta: 2 * l_max + 2, tol: 1e-7, ..Default::default() };
        // only once the punctures are within `max_separation` (default 3 total masses) of each other: a common horizon forms well inside
        // that, and a failing search is expensive; and after a failed search only once they have come closer
        let mass = boxes.hole_mass;
        let sep = tracked.iter().flat_map(|a| tracked.iter().map(move |b| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt())).fold(0.0f64, f64::max);
        let near = sep <= key_f64(o, "max_separation", 3.0 * mass);
        let common = o.body().is_none() && tracked.len() >= 2 && mass > 0.0;
        if common && !(near && self.kept.search.due(sep)) {
            return Ok(Some(row));
        }
        let (guess, first, coefs) = (self.kept.guess, o.number_or_default("r0"), self.kept.coefs.clone());
        let before = Before::of(cx, guess, coefs.as_deref());
        let search = |p: &Place, before: &Before| -> Result<Surface, NoHorizon> {
            let start = (1.3 * guess, 1.3 * first);
            if !common {
                return find(p, centre, start, before, &hs);
            }
            let (grid, local) = (p.grid, p.local(centre));
            let warm = coefs.clone().filter(|c| c.len() == (l_max + 1) * (l_max + 1)).and_then(|c| find_horizon_from(grid, local, c, &hs));
            if let Some(h) = warm {
                return Ok(h);
            }
            let punctures: Vec<_> = tracked.iter().map(|x| p.local(*x)).collect();
            search_common_horizon(grid, local, &punctures, mass, &hs).or_else(|why| match before.radius {
                // (there was one: search as for a single hole)
                Some(_) => find(p, centre, start, before, &hs),
                // (where a common horizon would fit well, a surface that leaves the box means that there is none yet)
                None if matches!(why, NoHorizon::LeftGrid | NoHorizon::StartOutside) && p.room(centre) >= 0.5 * sep + 2.0 * mass => Err(NoHorizon::NotConverged),
                None => Err(why),
            })
        };
        let found = search(&places[0], &before);
        if let Err(why) = found {
            let size = if common { guess.max(0.5 * sep) } else { guess };
            // (on other levels the box is larger: an ordinary start)
            report(cx, &places, why, &before, size, !common && mass > 0.0, |p| search(p, &Before::default()).ok());
        }
        let (found, grid) = (found.ok(), places[0].grid);
        if common {
            self.kept.coefs = found.as_ref().map(|h| h.coefficients.clone());
            // without `retry_shrink` every output searches (no search is skipped, so the first common horizon is
            // found as early as before); with it, failed searches are retried only once the punctures came closer
            self.kept.search = match o.number("retry_shrink") {
                Some(shrink) => self.kept.search.after(found.is_some(), sep, shrink),
                None if found.is_some() => CommonSearch::Found,
                None => self.kept.search,
            };
        }
        let Some(h) = found else { return Ok(Some(row)) };
        self.kept.guess = h.mean_radius;
        if !common {
            self.kept.coefs = keeps_surface(&places[0], centre, 1.3 * h.mean_radius).then(|| h.coefficients.clone());
        }
        look_at(cx, &h, &ReadFrom { level: l + 1, finest: boxes.levels(), spacing: grid.h() });
        // for other observers (an extension's light budget or stop condition): the last horizon found
        if let Some(r) = cx.shared.horizon_r.get_mut(cx.index) {
            *r = h.mean_radius;
        }
        if let Some(c) = cx.shared.horizon_centre.get_mut(cx.index) {
            *c = centre;
        }
        row[1..4].copy_from_slice(&[h.irreducible_mass, h.mean_radius, h.max_expansion]);
        if let Some(s) = horizon_spin(grid, &h, hs.n_theta) {
            row[4..7].copy_from_slice(&s.angular_momentum);
            (row[7], row[8]) = (s.mass, s.chi);
        }
        // the approximate Killing vector's spin and the multipoles (basis up to the surface's l_max)
        if let Some(a) = horizon_akv(grid, &h, hs.n_theta, l_max, 4) {
            let (m, j) = (&a.mass_multipoles, &a.spin_multipoles);
            row[9..].copy_from_slice(&[a.angular_momentum, a.lambda[0], m[2], m[3], m[4], j[2], j[3], j[4]]);
        }
        Ok(Some(row))
    }
    fn save(&self) -> Vec<f64> {
        self.kept.encode()
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> crate::Result<()> {
        self.kept = Kept { flux: None, ..Kept::decode(v)? };
        Ok(())
    }
}

#[cfg(test)]
#[path = "holes_tests.rs"]
mod tests;
