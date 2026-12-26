//! `VacuumTree`: vacuum spacetime on refinement boxes (black holes; the vacuum branch of
//! [`crate::run::runner::run_with`]), on the processor or through a GPU [`RefinedStepper`].
//!
//! Observers ([`crate::run::runner`]'s table): `constraints`, `adm`, `horizon` (one puncture's, or the common horizon
//! with its search state, [`CommonSearch`]), `track`, `psi4` (Ψ₄ accumulated at every step for the radiated
//! energy), `waves`, `fields`. Controllers, in order: [`TrackPunctures`] (the shift moves the punctures; a puncture
//! leaving every box ends the run), [`FollowPunctures`] (the boxes follow them, chains merge), [`Regrid`] (adaptive
//! refinement). Phase timing is on ([`Policy::timing`]).
//!
//! Checkpoint sections: the tree's ([`super::tree`]); `controller/tracking` (x y z per puncture);
//! `observer/<i>/<kind>`: `next, guess, f, [m, flux (m values), energy if f = 1], c, [k, coefficients (k values) if
//! c = 1], search, separation` (the layout of NRCKPT05, read by [`crate::run::checkpoint::legacy`]).

use super::tree;
use crate::run::checkpoint::{Checkpoint, Section};
use crate::analysis::horizon::{HorizonSettings, NoHorizon};
use crate::mesh::refinement::predicted;
use crate::mesh::refinement_tree::{FollowTarget, RefinedTree};
use crate::run::controller::Controller;
use crate::run::horizon_marks::{look_at, ReadFrom};
use crate::run::horizon_search::{find, keeps_surface, report, Before, Place};
use crate::run::observer::{ObserveCx, Observer, ObserverSlot, SlotLayout};
use crate::run::system::{NanAtCheckpoint, Need, Policy, Progress, Restore, StepFailure, System, SystemKind, SystemView};
use crate::run::Env;
use crate::run::runfile::{ObserveSpec, RunFile};
use crate::spacetime::chi_floor::FloorCount;
use crate::spacetime::damping::{DampingLimit, DampingLoad};
use crate::run::runner::{box_at, half_width, key_f64, key_usize, waves_columns, waves_row, Backend, RefinedStepper, SharedTagger};
use std::time::Instant;

/// The system.
pub struct VacuumTree {
    pub r: RefinedTree,
    gpu: Option<Box<dyn RefinedStepper>>,
    make_gpu: Option<(std::sync::Arc<dyn Backend>, RunFile)>,
    params: crate::spacetime::z4c::Z4cParams,
    eps_ko: f64,
    /// Punctures are tracked: every step reads the shift at them before and after (from the GPU: the points around them).
    track_shift: bool,
    /// The shift at each tracked puncture at the start of the last step; None outside every box.
    start_shift: Vec<Option<[f64; 3]>>,
    first: usize,
    /// `[grid] centre`, the punctures' total mass (for the observers).
    pub grid_centre: [f64; 3],
    pub total_mass: f64,
    /// The constant the metric tends to far away, when it is not δ (for the `adm` observer).
    pub far_metric: Option<[f64; 6]>,
    name: String,
}

impl VacuumTree {
    /// The system of `rf` with the tree `r` (built and filled); `make_gpu` for `[device] kind = "gpu"`.
    pub fn new(rf: &RunFile, r: RefinedTree, make_gpu: Option<(std::sync::Arc<dyn Backend>, RunFile)>, name: &str) -> Self {
        Self {
            r,
            gpu: None,
            make_gpu,
            params: rf.gauge.params,
            eps_ko: rf.evolution.dissipation,
            track_shift: !rf.initial_data.puncture_positions().is_empty(),
            start_shift: Vec::new(),
            first: 0,
            grid_centre: rf.grid.centre,
            total_mass: rf.initial_data.puncture_mass(),
            far_metric: None,
            name: name.to_string(),
        }
    }

    fn levels(&self) -> Vec<usize> {
        self.r.levels.iter().map(|l| l.len()).collect()
    }

    /// Bring level `l` of the processor's tree up to date (on the GPU a download; on the processor it is current).
    pub(crate) fn fresh_level(&mut self, l: usize) -> Result<(), String> {
        match self.gpu.as_mut() {
            Some(g) => g.download_level(l, &mut self.r).map_err(|e| e.to_string()),
            None => Ok(()),
        }
    }
}

/// The largest lapse on the boxes of `r`.
pub(crate) fn largest_lapse(r: &RefinedTree) -> f64 {
    r.levels.iter().flatten().fold(f64::NEG_INFINITY, |m, b| m.max(b.grid.largest_lapse()))
}

/// The points of the boxes of `r` at which the floor of χ acts.
pub(crate) fn chi_floor(r: &RefinedTree) -> FloorCount {
    r.levels.iter().flatten().fold(FloorCount::NONE, |c, b| c.and(b.grid.chi_floor()))
}

impl System for VacuumTree {
    fn kind(&self) -> SystemKind {
        SystemKind::VacuumTree
    }
    fn policy(&self) -> Policy {
        Policy { nan_at_checkpoint: NanAtCheckpoint::Skip, progress: Progress::Runner(10), timing: true, scan_observers: false, finish: true, closing_lines: true }
    }
    fn on_device(&self) -> bool {
        self.gpu.is_some()
    }
    fn start(&mut self, env: &mut Env) -> Result<(), String> {
        self.first = env.clock.first;
        // on the GPU the processor hierarchy is brought up to date only where the run reads it: the shift around the
        // punctures before and after every step (tracking), level 0 at every step when a flux is accumulated, all of it for observers and
        // checkpoints; the steps are the same, so the output is the same bit for bit
        if let Some((b, rf)) = self.make_gpu.take() {
            env.log(&format!("{}: evolving on the GPU", self.name));
            let stepper = b.tree(&self.r, &rf)?;
            for line in stepper.describe().iter().flat_map(|d| d.lines()) {
                env.log(&format!("{}: {line}", self.name));
            }
            self.gpu = Some(stepper);
        }
        Ok(())
    }
    fn sync(&mut self, s: usize, fresh: bool, need: Need) -> Result<(), String> {
        if let Some(g) = self.gpu.as_mut()
            && s > self.first
        {
            // `Need::All` on a step without observations: per-step observers that read several levels (two
            // observers on different levels combine to it)
            match (fresh, need) {
                (true, _) | (false, Need::All) => g.download_state(&mut self.r)?,
                (false, Need::Level(l)) => g.download_level(l, &mut self.r)?,
                _ => {}
            }
        }
        Ok(())
    }
    fn before_checkpoint(&mut self, s: usize) -> Result<(), String> {
        if let Some(g) = self.gpu.as_mut()
            && s > self.first
        {
            g.download_history(&mut self.r)?;
        }
        Ok(())
    }
    fn quick_finite(&self) -> bool {
        self.r.levels.iter().flatten().all(|n| n.grid.raw().iter().all(|v| v.is_finite()))
    }
    fn damping_load(&self, dt: f64) -> Option<DampingLoad> {
        DampingLoad::of(self.params.damping, dt, DampingLimit::Rk4, || largest_lapse(&self.r))
    }
    fn chi_floor(&self) -> Option<FloorCount> {
        Some(chi_floor(&self.r))
    }
    fn non_finite(&self) -> Option<String> {
        let older_ok = (0..self.r.levels.len()).all(|l| (0..self.r.levels[l].len()).all(|i| self.r.older(l, i).is_none_or(|o| o.iter().all(|v| v.is_finite()))));
        (!self.quick_finite() || !older_ok).then(String::new)
    }
    fn save(&mut self) -> Result<Vec<Section>, String> {
        Ok(tree::save(&self.r))
    }
    fn restore(&mut self, ck: &Checkpoint, mode: Restore) -> crate::Result<()> {
        let clock = crate::run::clock::SavedClock::of(&ck.header)?;
        let fmt = ck.header.get("legacy").and_then(|l| l.get("format")).and_then(|v| v.as_str());
        tree::restore(ck, &mut self.r, clock.t, matches!(fmt, Some("NRCKPT02" | "NRCKPT03")))?;
        if mode == (Restore::Branch { same_step: false }) {
            // a branch with another time step: the parents' earlier states are a step of the original apart;
            // interpolate linearly in time at the first step, as after a regrid
            for l in 0..self.r.levels.len() {
                for i in 0..self.r.levels[l].len() {
                    self.r.set_older(l, i, None);
                }
            }
        }
        Ok(())
    }
    fn view(&self) -> SystemView<'_> {
        SystemView::Tree(self)
    }
    fn step(&mut self, env: &mut Env) -> Result<(), StepFailure> {
        let dt = env.clock.dt;
        let tracked = if self.track_shift { env.shared.tracked.as_slice() } else { &[] };
        // the shift at the step's start, from the state itself: a resumed run finds the same
        if let Some(g) = self.gpu.as_mut()
            && !tracked.is_empty()
        {
            g.download_shift_near(&mut self.r, tracked)?;
        }
        self.start_shift = tracked.iter().map(|&x| self.r.shift_at(x)).collect();
        match self.gpu.as_mut() {
            Some(g) => {
                g.step(dt, &self.params, self.eps_ko)?;
                // ... and at its end, where `RefinedTree::track_from` reads it
                let ends: Vec<[f64; 3]> = tracked.iter().zip(&self.start_shift).filter_map(|(&x, b)| b.map(|b| predicted(x, b, dt))).collect();
                if !ends.is_empty() {
                    g.download_shift_near(&mut self.r, &ends)?;
                }
            }
            None => self.r.step(dt, &self.params, self.eps_ko),
        }
        Ok(())
    }
}

fn tree_of<'a>(cx: &ObserveCx<'a>) -> &'a VacuumTree {
    match cx.view {
        SystemView::Tree(v) => v,
        _ => unreachable!("a vacuum observer on another system"),
    }
}

/// When a common-horizon observer searches. A search that finds nothing tries five starting
/// surfaces and costs as much as tens of successful ones, and before the common horizon forms every search
/// fails. So after a failed search the next one waits until the punctures have come closer: their separation
/// below `retry_shrink` times the separation at the failed search (observer key, off by default: every output
/// searches, so the first common horizon is found as early as possible). Once a common horizon has been found,
/// every output searches again (from the last surface), as before.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CommonSearch {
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

/// The state every vacuum observer keeps in a checkpoint (the fields of NRCKPT05; only `horizon` and `psi4` use
/// theirs): the horizon search's radius guess, the Ψ₄ flux and radiated energy, the last common horizon's
/// coefficients, the common search's state.
#[derive(Clone, Debug, PartialEq)]
pub struct VacState {
    pub guess: f64,
    pub flux: Option<(Vec<f64>, f64)>,
    pub coefs: Option<Vec<f64>>,
    pub search: CommonSearch,
}

impl VacState {
    fn new(o: &ObserveSpec) -> Self {
        Self { guess: key_f64(o, "r0", 1.0), flux: None, coefs: None, search: CommonSearch::Open }
    }

    fn encode(&self) -> Vec<f64> {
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

    fn decode(v: &[f64]) -> Result<Self, String> {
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

/// A vacuum observer: its kind's measurement and the common state.
struct VacObserver {
    spec: ObserveSpec,
    st: VacState,
    /// `psi4`: the sphere and the flux accumulator.
    flux: Option<(crate::analysis::sphere::SphereQuadrature, crate::analysis::psi4::Psi4Flux)>,
    /// `fields`: the 3D output.
    fields: Option<crate::analysis::fields_output::FieldsObserver>,
}

impl VacObserver {
    fn horizon(&mut self, v: &VacuumTree, cx: &mut ObserveCx) -> Vec<f64> {
        let (o, r, t) = (&self.spec, &v.r, cx.t);
        let tracked = &cx.shared.tracked.clone();
        let fine = r.levels.len() - 1;
        let l = key_usize(o, "level", fine + 1).clamp(1, fine + 1) - 1;
        let centre = match o.integer("puncture") {
            Some(k) if k >= 1 && k <= tracked.len() => tracked[k - 1],
            _ => v.grid_centre,
        };
        // the box of this level holding the puncture; for a common horizon the box holding all punctures (once
        // the chains have merged), else the one at the centre
        let place = |l: usize| {
            let common_box = (tracked.len() >= 2).then(|| r.levels[l].iter().position(|n| tracked.iter().all(|p| n.contains(*p)))).flatten();
            let bi = match (o.keys.contains_key("puncture"), common_box) {
                (false, Some(b)) => b,
                _ => box_at(r, l, centre),
            };
            Place { level: l, origin: r.levels[l][bi].origin, grid: &r.levels[l][bi].grid }
        };
        // (this level's, and the coarser ones to say which would do for a horizon that does not fit)
        let places: Vec<Place> = (0..=l).rev().map(place).collect();
        let hs = HorizonSettings { l_max: key_usize(o, "l_max", 6), n_theta: 2 * key_usize(o, "l_max", 6) + 2, tol: 1e-7, ..Default::default() };
        // the common horizon of several punctures (no `puncture` key): from the last surface found, else from
        // ellipsoids along the punctures' axis, and only once the punctures are within `max_separation` (default
        // 3 total masses) of each other: a common horizon forms well inside that, and a failing search is expensive
        let sep = tracked.iter().flat_map(|a| tracked.iter().map(move |b| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt())).fold(0.0f64, f64::max);
        let near = sep <= key_f64(o, "max_separation", 3.0 * v.total_mass);
        // (tracked stars without punctures, boson stars, have no total mass to size those ellipsoids: one search from
        // `r0` at the grid's centre, or at a star with the key `puncture`)
        let common = !o.keys.contains_key("puncture") && tracked.len() >= 2 && v.total_mass > 0.0;
        // ... and after a failed search only once they have come closer (CommonSearch)
        if common && !(near && self.st.search.due(sep)) {
            let mut row = vec![f64::NAN; 17];
            row[0] = t;
            return row;
        }
        let (guess, first) = (self.st.guess, key_f64(o, "r0", 1.0));
        let coefs = self.st.coefs.clone();
        let before = Before::of(cx, guess, coefs.as_deref());
        let search = |p: &Place, before: &Before| {
            let start = (1.3 * guess, 1.3 * first);
            if !common {
                return find(p, centre, start, before, &hs);
            }
            let (grid, local) = (p.grid, p.local(centre));
            let warm = coefs.clone().filter(|c| c.len() == (hs.l_max + 1) * (hs.l_max + 1)).and_then(|c| crate::analysis::horizon::find_horizon_from(grid, local, c, &hs));
            if let Some(h) = warm {
                return Ok(h);
            }
            let punctures: Vec<_> = tracked.iter().map(|x| p.local(*x)).collect();
            crate::analysis::horizon::search_common_horizon(grid, local, &punctures, v.total_mass, &hs).or_else(|why| match before.radius {
                // (there was one: search as for a single hole)
                Some(_) => find(p, centre, start, before, &hs),
                // (where a common horizon would fit well, a surface that leaves the box means that there is none yet)
                None if matches!(why, NoHorizon::LeftGrid | NoHorizon::StartOutside) && p.room(centre) >= 0.5 * sep + 2.0 * v.total_mass => Err(NoHorizon::NotConverged),
                None => Err(why),
            })
        };
        let found = search(&places[0], &before);
        if let Err(why) = found {
            let size = if common { guess.max(0.5 * sep) } else { guess };
            // (on other levels the box is larger: an ordinary start)
            report(cx, &places, why, &before, size, !common && v.total_mass > 0.0, |p| search(p, &Before::default()).ok());
        }
        let (found, grid_l) = (found.ok(), places[0].grid);
        if common {
            self.st.coefs = found.as_ref().map(|h| h.coefficients.clone());
            // without `retry_shrink` every output searches (no search is skipped, so the first common horizon is
            // found as early as before); with it, failed searches are retried only once the punctures came closer
            self.st.search = match o.number("retry_shrink") {
                Some(shrink) => self.st.search.after(found.is_some(), sep, shrink),
                None if found.is_some() => CommonSearch::Found,
                None => self.st.search,
            };
        }
        match found {
            Some(h) => {
                self.st.guess = h.mean_radius;
                if !common {
                    self.st.coefs = keeps_surface(&places[0], centre, 1.3 * h.mean_radius).then(|| h.coefficients.clone());
                }
                look_at(cx, &h, &ReadFrom { level: l + 1, finest: fine + 1, spacing: grid_l.h() });
                // for other observers (an extension's light budget or stop condition): the last horizon found
                if let Some(r) = cx.shared.horizon_r.get_mut(cx.index) {
                    *r = h.mean_radius;
                }
                if let Some(c) = cx.shared.horizon_centre.get_mut(cx.index) {
                    *c = centre;
                }
                let sp = crate::analysis::horizon::horizon_spin(grid_l, &h, hs.n_theta);
                let (j, mh, chi) = sp.map_or(([f64::NAN; 3], f64::NAN, f64::NAN), |s| (s.angular_momentum, s.mass, s.chi));
                let mut row = vec![t, h.irreducible_mass, h.mean_radius, h.max_expansion, j[0], j[1], j[2], mh, chi];
                // the approximate Killing vector's spin and the multipoles (basis up to the surface's l_max)
                match crate::analysis::horizon::horizon_akv(grid_l, &h, hs.n_theta, hs.l_max, 4) {
                    Some(ak) => row.extend([ak.angular_momentum, ak.lambda[0], ak.mass_multipoles[2], ak.mass_multipoles[3], ak.mass_multipoles[4], ak.spin_multipoles[2], ak.spin_multipoles[3], ak.spin_multipoles[4]]),
                    None => row.extend([f64::NAN; 8]),
                }
                row
            }
            None => {
                let mut row = vec![f64::NAN; 17];
                row[0] = t;
                row
            }
        }
    }
}

impl Observer for VacObserver {
    fn needs(&self) -> Need {
        if self.flux.is_some() { Need::Level(0) } else { Need::Nothing }
    }
    fn has_every_step(&self) -> bool {
        self.flux.is_some()
    }
    fn every_step(&mut self, cx: &mut ObserveCx) -> crate::Result<()> {
        // Ψ₄ is accumulated every step for the energy integral
        let v = tree_of(cx);
        if let (Some((sphere, flux)), Some((_, e))) = (self.flux.as_mut(), self.st.flux.as_mut()) {
            let c = &v.r.levels[0][0].grid;
            let psi4 = crate::analysis::psi4::sample_psi4(&c.weyl_fields(), c.metric_fields(), c.n(), c.h(), sphere);
            let (de, _) = flux.add(&psi4, cx.dt);
            *e += de * cx.dt;
        }
        Ok(())
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let v = tree_of(cx);
        let (o, r, t) = (&self.spec, &v.r, cx.t);
        let fine = r.levels.len() - 1;
        Ok(Some(match o.kind.as_str() {
            "constraints" => {
                let l = key_usize(o, "level", fine + 1).clamp(1, fine + 1) - 1;
                if r.levels[l][0].grid.boundary() == crate::spacetime::z4c_grid::Z4cBoundary::Periodic {
                    // (every point, across the faces: a periodic box has no middle and no edge)
                    let c = r.levels[l][0].grid.periodic_constraints();
                    return Ok(Some(vec![t, c.hamiltonian_l2, c.momentum_l2]));
                }
                let hw = half_width(r, l);
                let c = r.levels[l][0].grid.constraints_in_shell([0.0; 3], key_f64(o, "r_in", 0.0), key_f64(o, "r_out", 0.8 * hw));
                vec![t, c.hamiltonian_rms, c.momentum_rms]
            }
            "adm" => {
                let (rad, nt) = (crate::run::runner::reach::adm_radius(o, half_width(r, 0), r.levels[0][0].grid.h()), crate::run::wave_marks::adm_rings(cx, o));
                let mut row = vec![t, r.levels[0][0].grid.adm_mass(rad, nt), r.levels[0][0].grid.adm_angular_momentum_z(rad, nt)];
                // (a run resumed from a checkpoint written before this column existed goes on without it)
                if let Some(far) = v.far_metric.filter(|_| cx.out.series(cx.series).is_some_and(|s| s.columns.len() == 4)) {
                    row.push(r.levels[0][0].grid.adm_mass_far(rad, nt, &far));
                }
                row
            }
            "horizon" => self.horizon(v, cx),
            "track" => std::iter::once(t).chain(cx.shared.tracked.iter().flat_map(|p| *p)).collect(),
            "fields" => {
                // every box of every level (the observer keeps the levels it was asked for)
                let views: Vec<crate::analysis::fields_output::BoxView> = r
                    .levels
                    .iter()
                    .enumerate()
                    .flat_map(|(l, level)| level.iter().enumerate().map(move |(b, node)| crate::analysis::fields_output::BoxView { level: l, index: b, grid: &node.grid, origin: node.origin, fluid: None, source: None, rad: None, magnetic: None }))
                    .collect();
                self.fields.as_ref().expect("a fields observer").observe(cx.out, t, &views)?;
                return Ok(None);
            }
            "waves" => waves_row(o, r, cx),
            "psi4" => {
                let (sphere, _) = self.flux.as_ref().expect("a psi4 observer");
                let c = &r.levels[0][0].grid;
                let psi4 = crate::analysis::psi4::sample_psi4(&c.weyl_fields(), c.metric_fields(), c.n(), c.h(), sphere);
                crate::run::wave_marks::keep(cx, sphere.n_theta);
                // (the orders up to 4, as many as `waves` reads where nothing is given)
                let modes = crate::analysis::waveforms::modes(sphere, &psi4, 4);
                // (an earlier row holds |ψ₄₂₀| and |ψ₄₂₂|; (2,−2) is taken as (2,2))
                crate::run::wave_marks::look_at(cx, &[crate::run::wave_marks::carried(sphere, &psi4, &modes)], sphere.n_theta, 4, |r, _| (r[1] * r[1] + 2.0 * r[2] * r[2]).sqrt());
                let m = |l: i64, mm: i64| {
                    let v = crate::analysis::psi4::psi4_mode(sphere, &psi4, l, mm);
                    (v[0] * v[0] + v[1] * v[1]).sqrt()
                };
                vec![t, m(2, 0), m(2, 2), self.st.flux.as_ref().map_or(0.0, |f| f.1)]
            }
            k => unreachable!("observer {k} on a vacuum run"),
        }))
    }
    fn save(&self) -> Vec<f64> {
        let mut st = self.st.clone();
        if let (Some((_, flux)), Some(f)) = (self.flux.as_ref(), st.flux.as_mut()) {
            f.0 = flux.checkpoint_state();
        }
        st.encode()
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> crate::Result<()> {
        let st = VacState::decode(v)?;
        if let (Some((sphere, flux)), Some((f, _))) = (self.flux.as_mut(), st.flux.as_ref()) {
            // (a run begun with another default goes on with its rings: its integrals are kept at their points)
            let rings = crate::analysis::psi4::Psi4Flux::rings_of_state(f).ok_or_else(|| crate::Error::checkpoint("a psi4 observer's integrals have a length that no sphere has"))?;
            if rings != sphere.n_theta {
                *sphere = crate::analysis::sphere::SphereQuadrature::new(sphere.radius, rings);
                *flux = crate::analysis::psi4::Psi4Flux::new(sphere.clone());
            }
            flux.restore_state(f);
        }
        // (an observer without a flux keeps none: as 0.9, which restored a flux only into a psi4 observer)
        self.st = VacState { flux: if self.flux.is_some() { st.flux.or(self.st.flux.take()) } else { None }, ..st };
        Ok(())
    }
}

/// The observers of a vacuum run, with their series declared in `out` (the 3D output's last); `ext`: the extensions'
/// observers ([`crate::run::registry::Registry::ext_observers`]; none: only built-in kinds).
pub fn observers(rf: &RunFile, r: &RefinedTree, name: &str, out_dir: &std::path::Path, out: &mut crate::run::output::RunOutput, ext: Vec<Option<crate::run::registry::BuiltObserver>>, n_tracked: usize, far_metric: bool) -> Result<Vec<ObserverSlot<'static>>, String> {
    let names = crate::run::observer::series_names(&rf.observe);
    let mut ext = if ext.is_empty() { rf.observe.iter().map(|_| None).collect() } else { ext };
    // 3D output (`fields`): one HDF5 file per output and an XDMF file, described by two series in `out`
    let fobs: Vec<Option<crate::analysis::fields_output::FieldsObserver>> = rf
        .observe
        .iter()
        .zip(&names)
        .map(|(o, n)| (o.kind == "fields").then(|| crate::analysis::fields_output::FieldsObserver::new(o, n, name, out_dir, r.levels.len(), false, rf.grid.centre)).transpose())
        .collect::<Result<_, _>>()?;
    for ((o, n), x) in rf.observe.iter().zip(&names).zip(&ext) {
        if o.kind == "fields" {
            continue;
        }
        let cols: Vec<String> = match o.kind.as_str() {
            _ if x.is_some() => x.as_ref().map(|b| b.columns.clone()).unwrap_or_default(),
            "constraints" => vec!["t".into(), "H_rms".into(), "M_rms".into()],
            "adm" if far_metric => vec!["t".into(), "M_ADM".into(), "J_z".into(), "M_ADM_f".into()],
            "adm" => vec!["t".into(), "M_ADM".into(), "J_z".into()],
            "horizon" => ["t", "M_irr", "mean_radius", "residual", "J_x", "J_y", "J_z", "M_H", "chi", "J_akv", "lambda_akv", "M_2", "M_3", "M_4", "J_2", "J_3", "J_4"].map(String::from).to_vec(),
            "track" => std::iter::once("t".to_string()).chain((1..=n_tracked).flat_map(|i| [format!("x{i}"), format!("y{i}"), format!("z{i}")])).collect(),
            "psi4" => vec!["t".into(), "abs_psi4_20".into(), "abs_psi4_22".into(), "E_rad".into()],
            "waves" => waves_columns(o, r),
            "tracers" => return Err("observer tracers: tracers ride on a fluid (initial_data kind = \"tov\", \"stars\" or \"xcts\" with a star)".into()),
            k => return Err(format!("observer {k}")),
        };
        let refs: Vec<&str> = cols.iter().map(|c| c.as_str()).collect();
        out.declare(n, &refs);
    }
    for f in fobs.iter().flatten() {
        f.declare(out);
    }
    Ok(rf
        .observe
        .iter()
        .zip(names)
        .zip(fobs)
        .zip(ext.iter_mut())
        .map(|(((o, series), fields), x)| {
            if let Some(b) = x.take() {
                return ObserverSlot { kind: o.kind.clone(), series, every: o.every, next: 0.0, layout: SlotLayout::Next, obs: b.observer };
            }
            let mut st = VacState::new(o);
            let flux = (o.kind == "psi4").then(|| {
                let s = crate::analysis::sphere::SphereQuadrature::new(key_f64(o, "radius", crate::run::runner::reach::psi4_radius(half_width(r, 0), r.levels[0][0].grid.h())), key_usize(o, "n_theta", crate::analysis::waveforms::RINGS));
                st.flux = Some((Vec::new(), 0.0));
                (s.clone(), crate::analysis::psi4::Psi4Flux::new(s))
            });
            ObserverSlot { kind: o.kind.clone(), series, every: o.every, next: 0.0, layout: SlotLayout::Next, obs: Box::new(VacObserver { spec: o.clone(), st, flux, fields }) as Box<dyn Observer> }
        })
        .collect())
}

/// The punctures move with the shift ([`RefinedTree::track_from`]: the mean of its values at the step's start and end). A puncture that leaves every box, or whose position is no longer finite,
/// means the shift has blown up (e.g. a puncture very close to a grid point): the run ends with a plain message
/// and its output. Section `controller/tracking`: x y z per puncture.
pub struct TrackPunctures;

impl Controller<VacuumTree> for TrackPunctures {
    fn name(&self) -> &'static str {
        "tracking"
    }
    fn after_step(&mut self, sys: &mut VacuumTree, env: &mut Env) -> Result<(), StepFailure> {
        let t0 = Instant::now();
        let (dt, s) = (env.clock.dt, env.s);
        for (k, p) in env.shared.tracked.iter_mut().enumerate() {
            match sys.start_shift.get(k).copied().flatten().and_then(|b| sys.r.track_from(*p, b, dt)) {
                Some(x) if x.iter().all(|v| v.is_finite()) && sys.r.levels[0].iter().any(|n| n.contains(x)) => *p = x,
                _ if sys.r.levels[0][0].grid.boundary() == crate::spacetime::z4c_grid::Z4cBoundary::Periodic && p.iter().all(|v| v.is_finite()) => {
                    let e = format!("puncture {} at {p:?} has reached the face of the periodic box at t = {}: it is not followed across it; make the box larger", k + 1, env.clock.t(s + 1));
                    return Err(StepFailure::raw(crate::Error::numerics(e)));
                }
                x => {
                    let t_now = env.clock.t(s + 1);
                    let e = format!(
                        "puncture {} moved from {:?} to {} at t = {t_now}: the shift has blown up (the run is unstable; check the puncture's place relative to the grid points, the gauge and the resolution)",
                        k + 1,
                        p,
                        x.map_or("outside every box".to_string(), |x| format!("{x:?}"))
                    );
                    return Err(StepFailure::raw(crate::Error::numerics(e)));
                }
            }
        }
        env.times.add("tracking and moving boxes", t0);
        Ok(())
    }
    fn save(&self, env: &Env) -> Vec<Section> {
        vec![Section::f64("controller/tracking", 1, env.shared.tracked.iter().flatten().copied().collect())]
    }
    fn restore(&mut self, ck: &Checkpoint, _sys: &mut VacuumTree, env: &mut Env, _mode: Restore) -> Result<(), String> {
        let v = ck.section("controller/tracking").and_then(|s| s.as_f64()).ok_or("checkpoint: no section controller/tracking")?;
        env.shared.tracked = v.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        Ok(())
    }
}

/// Moving boxes: the refined levels follow their target (`[grid] follow`), or with chains (`chains_from`) each box
/// its punctures (whole parent cells at a time, merged when they meet). On the GPU the stepper moves its data
/// ([`RefinedStepper::follow`]) and the processor tree keeps only the layout current.
pub struct FollowPunctures {
    pub chains_from: Option<usize>,
    pub follow: Option<crate::run::runfile::Follow>,
    pub follow_from: usize,
}

impl Controller<VacuumTree> for FollowPunctures {
    fn name(&self) -> &'static str {
        "follow"
    }
    fn after_step(&mut self, sys: &mut VacuumTree, env: &mut Env) -> Result<(), StepFailure> {
        let t0 = Instant::now();
        let t_now = env.clock.t(env.s + 1);
        let tracked = &env.shared.tracked;
        let follow = if let Some(from) = self.chains_from {
            Some((from, FollowTarget::Punctures(tracked)))
        } else if let Some(f) = self.follow {
            let point = match f {
                crate::run::runfile::Follow::Puncture(k) => tracked[k - 1],
                crate::run::runfile::Follow::Mean => {
                    let k = tracked.len() as f64;
                    std::array::from_fn(|a| tracked.iter().map(|p| p[a]).sum::<f64>() / k)
                }
            };
            Some((self.follow_from, FollowTarget::Point(point)))
        } else {
            None
        };
        if let Some((from, target)) = follow
            && sys.r.needs_follow_to(from, target)
        {
            let before = sys.levels();
            match sys.gpu.as_mut() {
                Some(g) => g.follow(&mut sys.r, from, target),
                None => sys.r.follow_to(from, target).map_err(crate::Error::from),
            }
            .map_err(|e| StepFailure::raw(e.prefixed(format!("t = {t_now}"))))?;
            let after = sys.levels();
            if after != before {
                env.log(&format!("{}: t = {t_now:.3}: boxes merged, now {after:?} per level", env.name));
            }
        }
        env.times.add("tracking and moving boxes", t0);
        Ok(())
    }
}

/// Adaptive refinement: every `regrid_every` coarse steps the finer boxes are rebuilt from the criterion and the
/// tags (on the GPU through the processor: download, regrid, upload if changed).
pub struct Regrid {
    pub spec: crate::run::runfile::AdaptiveSpec,
    pub tagger: Option<SharedTagger>,
}

impl Controller<VacuumTree> for Regrid {
    fn name(&self) -> &'static str {
        "regrid"
    }
    fn after_step(&mut self, sys: &mut VacuumTree, env: &mut Env) -> Result<(), StepFailure> {
        if (env.s + 1) % self.spec.regrid_every != 0 {
            return Ok(());
        }
        let t0 = Instant::now();
        let t_now = env.clock.t(env.s + 1);
        let before = sys.levels();
        let tracked = &env.shared.tracked;
        let tagger = self.tagger.as_ref().map(|t| &*t.0);
        let spec = &self.spec;
        let mut regrid = |r: &mut RefinedTree| crate::run::runner::regrid_run(spec, r, tracked, tagger);
        let report = match sys.gpu.as_mut() {
            Some(g) => g.regrid(&mut sys.r, &mut regrid),
            None => regrid(&mut sys.r),
        }
        .map_err(|e| StepFailure::raw(e.prefixed(format!("t = {t_now}"))))?;
        if report.changed {
            let what = if report.boxes != before { "boxes per level now" } else { "boxes moved or resized," };
            env.log(&format!("{}: t = {t_now:.3}: regridded, {what} {:?}{}", env.name, report.boxes, if report.clipped > 0 { format!(" ({} clipped to fit the fixed levels)", report.clipped) } else { String::new() }));
        }
        // (0.9 added this time twice)
        env.times.add("regridding", t0);
        Ok(())
    }
}

/// Run the vacuum run file `rf` (the vacuum branch of [`crate::run::runner::run_with`]).
pub fn run(rf: &RunFile, name: &str, out_dir: &std::path::Path, attrs: &[(&str, &str)], opts: &crate::run::runner::RunOptions, log: &mut dyn FnMut(&str)) -> crate::Result<()> {
    use crate::error::ResultExt;
    use crate::run::resume;
    use crate::run::{CkSpec, Clock, DriveSpec};
    let reg = opts.pieces();
    crate::run::runner::validate_in(rf, reg).or_kind(crate::Error::run_file)?;
    std::fs::create_dir_all(out_dir).map_err(|e| crate::Error::io(out_dir.display(), &e))?;
    let path = out_dir.join(format!("{name}.h5"));
    let ck_dir = out_dir.join("checkpoints");
    std::fs::create_dir_all(&ck_dir).map_err(|e| crate::Error::checkpoint(format!("{}: {e}", ck_dir.display())))?;
    let ck_path = ck_dir.join(format!("{name}.ckpt"));
    let identity = crate::run::checkpoint::identity::Identity::of(rf)?;
    let tagger: Option<&dyn crate::mesh::refinement_tree::RefinementTagger> = opts.tagger.as_ref().map(|t| &*t.0);
    let (mut r, masses) = crate::run::runner::build_with_masses(rf, tagger, reg).or_kind(crate::Error::initial_data)?;
    crate::run::runner::punctures_placed(rf, &r).or_kind(crate::Error::initial_data)?;
    let mut out = crate::run::output::RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
    }
    crate::analysis::psi4::note_vectors(rf, &mut out);
    // the extensions' tables set up their physics on the filled boxes (a checkpoint, if any, is restored later)
    for (table, p) in reg.physics_of(rf)? {
        if let Some(note) = p.setup_tree(&mut r, rf).map_err(|e| e.or_kind(crate::Error::initial_data).map_message(|m| format!("[{table}] {m}")))? {
            log(&format!("{name}: [{table}] {note}"));
            out.set_attr(&table, &note);
        }
    }
    let idata = reg.initial_data_of(rf)?;
    let ext = reg.ext_observers(rf, SystemKind::VacuumTree, name, out_dir, idata.as_deref()).or_kind(crate::Error::run_file)?;
    // stars of a field (no punctures) with chains: tracked by their density's centroid on the common region (the
    // probe asks the initial data whether they have a tracking density at all)
    let stars = match (rf.initial_data.puncture_positions().is_empty(), rf.grid.chains_from, &idata) {
        (true, Some(c), Some(d)) if c >= 1 && !d.positions().is_empty() && d.tracking_density(&[0.0; 64]).is_some() => Some((c - 1, d.positions())),
        _ => None,
    };
    let tracked = stars.as_ref().map_or_else(|| rf.initial_data.puncture_positions(), |s| s.1.clone());
    let far_metric = if rf.observe.iter().any(|o| o.kind == "adm") { idata.as_ref().and_then(|d| d.far_metric()) } else { None };
    let mut slots = observers(rf, &r, name, out_dir, &mut out, ext, tracked.len(), far_metric.is_some())?;
    let mut sys = VacuumTree::new(rf, r, None, name);
    sys.far_metric = far_metric;
    let track: Box<dyn Controller<VacuumTree>> = match (stars, reg.initial_data_of(rf)?) {
        (Some((level, _)), Some(data)) => Box::new(super::star_tracking::TrackStars { level, data, lost: Default::default() }),
        _ => Box::new(TrackPunctures),
    };
    let mut ctrls: Vec<Box<dyn Controller<VacuumTree>>> = vec![track, Box::new(FollowPunctures { chains_from: rf.grid.chains_from, follow: rf.grid.follow, follow_from: rf.grid.follow_from })];
    if let Some(a) = &rf.grid.adaptive {
        ctrls.push(Box::new(Regrid { spec: a.clone(), tagger: opts.tagger.clone() }));
    }
    let dt = rf.evolution.courant * rf.grid.spacing;
    let steps = (rf.evolution.t_end / dt).round() as usize;
    let mut env = Env::new(name, Some(out_dir.to_path_buf()), Clock { t0: 0.0, dt, first: 0, steps }, log);
    env.out = out;
    env.shared.tracked = tracked;
    // the last horizon each `horizon` observer found (radius 0: none yet), for other observers; not in checkpoints
    env.shared.horizon_r = vec![0.0; rf.observe.len()];
    env.shared.horizon_centre = vec![[0.0; 3]; rf.observe.len()];
    let mut lineage = resume::started(attrs);
    let own = ck_path.exists() || crate::run::checkpoint::prev_path(&ck_path).exists();
    match (own, &opts.branch_from) {
        (false, Some(from)) => {
            // a branch (`roemer run --from`): the steps count from the checkpoint's time when the time step differs
            let (t0, first, l) = resume::branch(SystemKind::VacuumTree, rf, from, &identity, &mut sys, &mut slots, &mut ctrls, &mut env, attrs)?;
            env.clock = Clock { t0, dt, first, steps: ((rf.evolution.t_end - t0) / dt).round() as usize };
            lineage = l;
        }
        _ => {
            if let Some(op) = resume::open(&ck_path, Some(rf), true, env.logger())? {
                op.check_system(SystemKind::VacuumTree)?;
                resume::check_resume(&op, rf, &identity)?;
                resume::restore_all(&op, &mut sys, &mut slots, &mut ctrls, &mut env, Restore::Resume)?;
                let (first, t0) = (op.clock.step, op.clock.t0.unwrap_or(0.0));
                env.log(&format!("{name}: resuming at step {first} (t = {})", t0 + first as f64 * dt));
                env.out = op.output()?;
                crate::run::note_resume(&mut env.out, attrs, t0 + first as f64 * dt);
                crate::analysis::psi4::note_vectors_resumed(rf, &mut env.out, t0 + first as f64 * dt);
                env.clock = Clock { t0, dt, first, steps: ((rf.evolution.t_end - t0) / dt).round() as usize };
                lineage = resume::resumed(&op, attrs, t0 + first as f64 * dt);
            } else {
                env.log_masses(&masses);
            }
        }
    }
    if rf.device.is_gpu() {
        opts.gpu()?;
        sys.make_gpu = opts.backend.clone().map(|b| (b, rf.clone()));
    }
    let spec = DriveSpec {
        checkpoint: Some(CkSpec { path: ck_path, minutes: opts.checkpoint_minutes, header: resume::run_file_header(SystemKind::VacuumTree, &identity, Some(crate::run::checkpoint::identity_v1::forms(rf)[0].clone()), lineage, attrs), keep_last: rf.evolution.keep_last_checkpoint }),
        stop_after: opts.stop_after_steps,
        output: Some(path),
        t_end: rf.evolution.t_end,
    };
    crate::run::drive::launch(&mut sys, &mut slots, &mut ctrls, &mut env, &spec)?;
    Ok(())
}

#[cfg(test)]
#[path = "star_horizon_tests.rs"]
mod star_horizon_tests;
