//! `FluidTree`: stars on refinement boxes (the cell-centred fluid on every box, [`FluidTree`]), coupled to
//! Z4c or on the fixed spacetime, on the processor or through a GPU [`RefinedFluidStepper`].
//!
//! Observers: `constraints`, `adm`, `fluid` (the first one also writes the rest-mass budget's rows,
//! [`crate::hydro::fluid_budget`]), `horizon` (about its `centre` until it finds a horizon, then about the centroid of the
//! last one found; a faster cadence in a collapse, [`horizon_cadence`]), `track`, `fields`, `waves`, `tracers`.
//! Controllers, after the observations: [`FailureRingOn`] (once a horizon exists the finest boxes' last fine steps
//! are kept for a failure snapshot), [`ExcisionLargest`] (the fluid is excised inside the largest horizon radius
//! *ever* found, about the latest centroid), [`Resets`] (failed recoveries reset to the atmosphere, counted); after
//! the step: [`TrackStars`] (centres of rest mass), [`FollowStars`] (the boxes follow the stars, or the horizon once
//! there is one). A failure (a step that fails, a state that is not finite) writes a failure snapshot.
//!
//! Checkpoint sections: the tree's ([`super::tree`]); `fluid.u`, `fluid.q` (box by box); `fluid.budget` (bytes: the
//! budget's counters, [`crate::hydro::fluid_budget::FluidBudget::to_text`]); `fluid.fall_back_told` (bytes: the time and counters
//! of the log's last line of fall-backs, once there is one); `fluid.fall_back_uncounted` (until when they were not counted,
//! after a time on several cards); `controller/tracking` (x y z per star);
//! `controller/excision` (version 2: the radius and the centre; version 1, from a 0.9 file: the radius);
//! `controller/horizon_centres` (x y z per observer); `controller/budget` (bytes: the counters and rest mass of the
//! budget's last row); `observer/<i>/<kind>`: `next, horizon radius`, then a tracer observer's state.
//! The control state that 0.9 checkpoints keep in output attributes (`horizon_centres`, `excision_radius`, `branch_t0`,
//! `fluid_budget_pending`) is read from there; the attributes `horizon_centres` and
//! `excision_radius` are written as well, for people.

use super::point_star::Tracers;
use super::star_tracking::Lost;
use super::tree;
use super::vacuum_tree::{chi_floor, largest_lapse};
use crate::run::checkpoint::{Checkpoint, Payload, Section};
use crate::run::state::{self, boxes, Saved};
use crate::hydro::fluid_budget::FluidBudget;
use crate::hydro::fluid_cells::{CellFluid, Kept};
use crate::hydro::fluid_tree::stars::TrackedStar;
use crate::hydro::fluid_tree::FluidTree;
use crate::analysis::horizon::HorizonSettings;
use crate::mesh::refinement_tree::FollowTarget;
use crate::run::controller::Controller;
use crate::run::horizon_marks::{look_at, ReadFrom};
use crate::run::horizon_search::{find, report, Before, Place};
use crate::run::observer::{ObserveCx, Observer, ObserverSlot, SlotLayout};
use crate::run::system::{NanAtCheckpoint, Need, Policy, Progress, Restore, StepFailure, System, SystemKind, SystemView};
use crate::run::Env;
use crate::run::runfile::{ObserveSpec, RunFile};
use crate::run::runner::refined_fluid::{first_non_finite_at, follow_targets, horizon_cadence, parse_pending, point_source, resumed_excision_radius, BUDGET_PENDING, EXCISION_RADIUS, FLUID_INTERVENTIONS, HORIZON_CENTRES};
use crate::run::runner::{box_at, key_f64, key_usize, waves_columns, waves_row, Backend, RefinedFluidStepper};
use crate::spacetime::chi_floor::FloorCount;
use crate::spacetime::damping::{DampingLimit, DampingLoad};
use std::path::{Path, PathBuf};

/// The checkpoint section that says until when a run was on several cards, whose ghost cells that fell back are not
/// counted: the time, or nothing (until the checkpoint).
const UNCOUNTED: &str = "fluid.fall_back_uncounted";

/// The system.
pub struct FluidTreeSystem {
    pub ft: FluidTree,
    gpu: Option<Box<dyn RefinedFluidStepper>>,
    make_gpu: Option<(std::sync::Arc<dyn Backend>, RunFile)>,
    first: usize,
    /// `[grid] centre`.
    pub centre: [f64; 3],
    excision_lapse: f64,
    /// The excised radius now ([`ExcisionLargest`]).
    r_exc: f64,
    /// The budget's paths already named in the log, the first zero flux logged.
    path_logged: Vec<bool>,
    zero_logged: bool,
    /// The time and counters at the log's last line of fall-backs and resets ([`FluidTreeSystem::log_fall_back`]).
    fall_back_told: Option<(f64, FluidBudget)>,
    /// Until this time the run was on several cards, which do not count the ghost cells that fall back.
    fall_back_uncounted: Option<f64>,
    /// With RAM expansion on the GPU: the plan last named in the log (it changes when boxes merge).
    memory_logged: Option<String>,
    t_end: f64,
    name: String,
    out_dir: PathBuf,
    /// The run's physics from registry tables (`[neutrinos]`; [`crate::run::registry::Physics`]): switched on in the tree
    /// after the initial data, their state in named checkpoint sections.
    physics: Vec<(String, Box<dyn crate::run::registry::Physics>)>,
}

impl FluidTreeSystem {
    /// The system of `rf` at its start: the stars on their boxes, `physics` switched on in them.
    pub(crate) fn new(rf: &RunFile, ft: FluidTree, physics: Vec<(String, Box<dyn crate::run::registry::Physics>)>, name: &str, out_dir: &Path) -> Self {
        Self {
            ft,
            gpu: None,
            make_gpu: None,
            first: 0,
            centre: rf.grid.centre,
            excision_lapse: rf.evolution.fluid_excision_lapse.unwrap_or(crate::hydro::fluid3d::DEFAULT_EXCISION_LAPSE),
            r_exc: 0.0,
            path_logged: Vec::new(),
            zero_logged: false,
            fall_back_told: None,
            fall_back_uncounted: None,
            memory_logged: None,
            t_end: rf.evolution.t_end,
            name: name.to_string(),
            out_dir: out_dir.to_path_buf(),
            physics,
        }
    }

    /// As after a line of fall-backs at time `t`, on several cards until then.
    #[cfg(test)]
    pub(crate) fn tell_fall_back(&mut self, t: f64) {
        self.fall_back_told = Some((t, self.ft.budget.clone()));
        self.fall_back_uncounted = Some(t);
    }

    /// With RAM expansion on the GPU (`[device] ram_expansion`): the plan in the log at the start and whenever it changes
    /// (boxes merged), at time `t`.
    fn log_memory(&mut self, env: &mut Env, t: Option<f64>) {
        let Some(m) = self.gpu.as_ref().and_then(|g| g.memory_report(false)) else { return };
        if self.memory_logged.as_ref() != Some(&m) {
            let at = t.map_or(String::new(), |t| format!("t = {t:.3}: "));
            env.log(&format!("{}: {at}{m}", self.name));
            self.memory_logged = Some(m);
        }
    }

    /// Whether the stars evolve on the GPU (the processor objects are then brought up to date when the loop
    /// synchronises).
    pub fn on_gpu(&self) -> bool {
        self.gpu.is_some()
    }

    /// The physics of registry tables in this run ([`crate::run::registry::Physics`]).
    pub fn physics(&self) -> impl Iterator<Item = (&str, &dyn crate::run::registry::Physics)> {
        self.physics.iter().map(|(n, p)| (n.as_str(), &**p))
    }

    /// The rest-mass budget since the start of the run (on the GPU, the stepper's).
    pub fn budget(&self) -> FluidBudget {
        self.gpu.as_ref().map_or_else(|| self.ft.budget.clone(), |g| g.budget())
    }

    /// Every tenth coarse step (as the run's progress), a line with the cells that fell back or were reset since the line
    /// before, if any; `end`: the interval still open, then the whole run's line (always, with the `mc` prolongation on refined levels).
    fn log_fall_back(&mut self, env: &mut Env, t: f64, end: bool) {
        let mc = self.ft.fluids.len() > 1 && self.ft.fluids[0][0].prolongation == crate::hydro::fluid_cells::Prolongation::Mc;
        let counted = self.gpu.as_ref().is_none_or(|g| g.counts_fall_back());
        let (cur, resets) = (self.budget(), !self.ft.mhd());
        let (t0, last) = self.fall_back_told.get_or_insert_with(|| (env.clock.t0, FluidBudget::default()));
        if let Some(what) = crate::hydro::fluid_budget::interval(&cur, last).fall_back_text(resets) {
            env.log(&format!("{}: t = {t:.3}: since t = {t0:.3}: {what}", self.name));
        }
        (*t0, *last) = (t, cur.clone());
        if end && mc {
            let what = if counted { cur.fall_back_text(resets).unwrap_or_else(|| if resets { "no ghost cell fell back, no recovery reset" } else { "no ghost cell fell back" }.into()) } else { "the ghost cells that fell back are not counted in a run of this kind".into() };
            let part = self.fall_back_uncounted.filter(|_| counted).map_or(String::new(), |u| format!(" since t = {u:.3} (before, on several cards, the ghost cells were not counted)"));
            env.log(&format!("{}: fall-back to t = {t:.3}: {what}{part}{}", self.name, if resets { "" } else { " (resets are not counted with a magnetic field)" }));
        }
    }

    /// Set the hydro-excision of every box (on the GPU too).
    pub fn set_excision(&mut self, radius: f64, centre: [f64; 3]) {
        self.r_exc = radius;
        self.ft.set_excision(self.excision_lapse, radius, centre);
        if let Some(g) = self.gpu.as_mut() {
            g.set_excision(self.excision_lapse, radius, centre);
        }
    }

    fn levels(&self) -> Vec<usize> {
        self.ft.tree.levels.iter().map(|l| l.len()).collect()
    }

    /// The failure ring's states (on the GPU, the stepper's).
    fn ring(&mut self) -> crate::Result<Vec<crate::hydro::failure::BoxState>> {
        match self.gpu.as_mut() {
            Some(g) => g.failure_ring(),
            None => Ok(self.ft.ring.as_ref().map_or(Vec::new(), |r| r.entries.iter().cloned().collect())),
        }
    }

    /// The failure snapshot ([`crate::hydro::failure::snapshot_failure`]) of a run that stopped at `t` with `message` in the
    /// box `named` (if known); its
    /// file is named in the output's `failure_snapshot` attribute. A snapshot that cannot be written is logged, not
    /// an error (the failure is reported either way).
    fn snapshot(&mut self, env: &mut Env, message: &str, named: Option<(usize, usize)>) {
        let (t, name) = (env.t, self.name.clone());
        let ring = self.ring().unwrap_or_else(|e| {
            env.log(&format!("{name}: the last steps before the failure could not be fetched from the card, so the snapshot holds the last state only: {e}"));
            Vec::new()
        });
        let r = crate::hydro::failure::snapshot_failure(&self.out_dir, &name, t, message, named, &self.ft, &ring, env.logger());
        match r {
            Ok(Some(p)) => env.out.set_attr("failure_snapshot", &p.display().to_string()),
            Ok(None) => env.log(&format!("{name}: no box named by the failure and none non-finite: no failure snapshot")),
            Err(e) => env.log(&format!("{name}: the failure snapshot could not be written: {e}")),
        }
    }
}

/// The arrays `kept` of every box as pieces of the state.
pub(crate) fn saved_arrays(kept: Vec<Kept>) -> Vec<Saved<FluidTree>> {
    kept.into_iter()
        .map(|k| {
            Saved::values(
                k.section(),
                move |t: &FluidTree| boxes(&t.fluids).map(|(at, f)| (at, f.kept(k))).collect(),
                move |t: &mut FluidTree| t.fluids.iter_mut().flatten().map(|f| f.kept_mut(k)).collect(),
            )
        })
        .collect()
}

/// A line of text as a section: None when there is none.
fn text(t: Option<String>) -> Option<Payload> {
    t.map(|t| Payload::Bytes(t.into_bytes()))
}

impl FluidTreeSystem {
    fn saved_fluid(&self) -> Vec<Saved<FluidTree>> {
        saved_arrays(Kept::of_matter(self.ft.mhd(), self.ft.has_ye()))
    }

    /// The counters of the run's log lines and budget: a resumed run goes on with them, a branch begins its own.
    fn saved_counters() -> Vec<Saved<Self>> {
        vec![
            Saved::note(
                "fluid.budget",
                |s: &Self| text(Some(s.budget().to_text())),
                |s, p| {
                    if let Some(Payload::Bytes(b)) = p {
                        s.ft.budget = FluidBudget::parse(std::str::from_utf8(b).unwrap_or_default()).ok_or("checkpoint: the budget's counters cannot be read")?;
                    }
                    Ok(())
                },
            ),
            // (without the section, before 0.14 or before the first line: from the start of the run)
            Saved::note(
                "fluid.fall_back_told",
                |s: &Self| text(s.fall_back_told.as_ref().map(|(t, b)| format!("{} | {}", t.to_bits(), b.to_text()))),
                |s, p| {
                    s.fall_back_told = match p {
                        Some(Payload::Bytes(b)) => {
                            let read = |v: &str| v.split_once('|').and_then(|(t, b)| Some((f64::from_bits(t.trim().parse().ok()?), FluidBudget::parse(b)?)));
                            Some(read(std::str::from_utf8(b).unwrap_or_default()).ok_or("checkpoint: fluid.fall_back_told cannot be read")?)
                        }
                        _ => None,
                    };
                    Ok(())
                },
            ),
            // (on several cards: uncounted until this checkpoint, whose time the resumed run knows: an empty section, in
            // whose place [`System::restore`] has put that time)
            Saved::note(
                UNCOUNTED,
                |s: &Self| match s.gpu.as_ref().is_some_and(|g| !g.counts_fall_back()) {
                    true => Some(Payload::F64(Vec::new())),
                    false => s.fall_back_uncounted.map(|t| Payload::F64(vec![t])),
                },
                |s, p| {
                    s.fall_back_uncounted = match p {
                        Some(Payload::F64(v)) => v.first().copied().or(s.fall_back_uncounted),
                        _ => None,
                    };
                    Ok(())
                },
            ),
        ]
    }
}

impl System for FluidTreeSystem {
    fn kind(&self) -> SystemKind {
        SystemKind::FluidTree
    }
    fn policy(&self) -> Policy {
        Policy { nan_at_checkpoint: NanAtCheckpoint::Skip, progress: Progress::Runner(10), timing: false, scan_observers: false, finish: true, closing_lines: true }
    }
    fn on_device(&self) -> bool {
        self.gpu.is_some()
    }
    fn start(&mut self, env: &mut Env) -> Result<(), String> {
        self.first = env.clock.first;
        // the paths of the budget already named in the log (a resumed run: those counted before)
        self.path_logged = self.ft.budget.cells.iter().map(|c| *c > 0).collect();
        self.zero_logged = self.ft.budget.zero_fluxes > 0;
        // on the GPU, the processor objects are brought up to date only when an observer, a tracer step or a
        // checkpoint needs them (or at the end), and D and ρ after every step when the stars are tracked; the steps
        // are the same, so the output is the same bit for bit
        if let Some((b, rf)) = self.make_gpu.take() {
            env.log(&format!("{}: evolving the stars on the GPU", self.name));
            let stepper = b.fluid_tree(&self.ft, &rf)?;
            if let Some(d) = stepper.describe() {
                env.log(&format!("{}: {d}", self.name));
            }
            self.gpu = Some(stepper);
            self.log_memory(env, None);
        }
        Ok(())
    }
    fn sync(&mut self, s: usize, fresh: bool, need: Need) -> Result<(), String> {
        if let Some(g) = self.gpu.as_mut() {
            match need {
                Need::Density => g.download_density(&mut self.ft)?,
                _ if fresh && s > self.first => g.download_into(&mut self.ft)?,
                _ => {}
            }
        }
        Ok(())
    }
    fn quick_finite(&self) -> bool {
        self.ft.tree.levels.iter().flatten().all(|nd| nd.grid.raw().iter().all(|v| v.is_finite())) && self.ft.fluids.iter().flatten().all(|f| f.u.iter().flatten().all(|v| v.is_finite()))
    }
    fn damping_load(&self, dt: f64) -> Option<DampingLoad> {
        let damping = if self.ft.cowling { return None } else { self.ft.params.damping };
        DampingLoad::of(damping, dt, DampingLimit::Rk3, || largest_lapse(&self.ft.tree))
    }
    fn chi_floor(&self) -> Option<FloorCount> {
        Some(chi_floor(&self.ft.tree))
    }
    fn non_finite(&self) -> Option<String> {
        // the whole state: one that is not finite is never written
        let finite = |s: &Section| s.as_f64().is_none_or(|v| v.iter().all(|v| v.is_finite()));
        let named = state::non_finite(&self.ft.tree, &tree::saved())
            .or_else(|| state::non_finite(&self.ft, &self.saved_fluid()))
            .or_else(|| self.physics.iter().flat_map(|(_, p)| p.save_fluid(&self.ft)).find(|s| !finite(s)).map(|s| s.name))?;
        // (of the evolved fields the place and the values there)
        Some(if self.quick_finite() { named } else { first_non_finite_at(&self.ft).0 })
    }
    fn on_non_finite(&mut self, env: &mut Env) -> crate::Error {
        let (wh, named) = first_non_finite_at(&self.ft);
        self.snapshot(env, &wh, named);
        let message = format!("non-finite state at t = {}: {wh}", env.t);
        match named {
            Some((l, i)) => crate::Error::numerics_in(l, i, message),
            None => crate::Error::numerics(message),
        }
    }
    fn save(&mut self) -> Result<Vec<Section>, String> {
        let mut v = tree::save(&self.ft.tree);
        v.extend(state::save(&self.ft, &self.saved_fluid()));
        v.extend(state::save(self, &Self::saved_counters()));
        for (_, p) in &self.physics {
            v.extend(p.save_fluid(&self.ft));
        }
        Ok(v)
    }
    fn restore(&mut self, ck: &Checkpoint, mode: Restore) -> crate::Result<()> {
        let clock = crate::run::clock::SavedClock::of(&ck.header)?;
        tree::restore(ck, &mut self.ft.tree, clock.t, false)?;
        let template = self.ft.fluids[0][0].clone();
        let atm = template.atmosphere();
        let new_box = |nd: &crate::mesh::refinement_tree::Node| {
            // (with the run's scheme and atmosphere: its ghost cells, 4 with the higher-order reconstructions,
            // decide which cells are active)
            let mut f = CellFluid::new(&nd.grid, nd.origin, template.options(), |_| atm);
            f.excision_lapse = template.excision_lapse;
            f.excision_centre = template.excision_centre;
            if let Some(params) = template.mhd {
                f.enable_mhd(params, &nd.grid, |_, _| [0.0; 3]);
            }
            f
        };
        self.ft.fluids = self.ft.tree.levels.iter().map(|lv| lv.iter().map(new_box).collect()).collect();
        let fluid = self.saved_fluid();
        state::restore(&mut self.ft, &fluid, ck)?;
        if self.ft.mhd() {
            // the cells' fields of the magnetic state (the recovery needs them)
            self.ft.fluids.iter_mut().flatten().for_each(CellFluid::refresh_fields);
        }
        for (_, p) in &self.physics {
            p.restore_fluid(&mut self.ft, ck)?;
        }
        match mode {
            Restore::Resume => {
                self.fall_back_uncounted = clock.t;
                state::restore(self, &Self::saved_counters(), ck)?;
            }
            Restore::Branch { same_step: false } => tree::forget_older(&mut self.ft.tree),
            Restore::Branch { same_step: true } => {}
        }
        Ok(())
    }
    fn view(&self) -> SystemView<'_> {
        SystemView::FluidTree(self)
    }
    fn step(&mut self, env: &mut Env) -> Result<(), StepFailure> {
        let (t, name) = (env.t, self.name.clone());
        let r = match self.gpu.as_mut() {
            Some(g) => g.step(env.clock.dt),
            None => self.ft.step(env.clock.dt),
        };
        if let Err(e) = r {
            // the state where the step stopped (on the GPU downloaded; boxes stepped part of the way)
            if let Some(g) = self.gpu.as_mut()
                && let Err(d) = g.download_into(&mut self.ft)
            {
                env.log(&format!("{name}: the state at the failure could not be downloaded: {d}"));
            }
            self.snapshot(env, &e.to_string(), e.offending_box());
            for (_, p) in &self.physics {
                p.note_fluid(&self.ft, &mut env.out);
            }
            let fin = self.budget();
            env.out.set_attr(FLUID_INTERVENTIONS, &fin.summary());
            env.log(&format!("{name}: rest-mass budget to t = {t}: {}", fin.summary()));
            self.log_fall_back(env, t, true);
            let result = format!("failed at t = {t}: {e}");
            return Err(StepFailure::recorded(e.or_kind(crate::Error::numerics).prefixed(format!("t = {t}")), result));
        }
        if let Some(n) = self.gpu.as_mut().and_then(|g| g.take_note()) {
            env.log(&format!("{name}: t = {t:.3}: {n}"));
            env.out.set_attr("failure_ring", &format!("{n} (t = {t})"));
        }
        self.log_memory(env, Some(t));
        // the budget's paths, each named in the log the first time it acts (fluid_budget)
        let cur = self.budget();
        for p in crate::hydro::fluid_budget::Path::ALL {
            let k = p as usize;
            if !self.path_logged[k] && cur.cells[k] > 0 {
                self.path_logged[k] = true;
                env.log(&format!("{name}: t = {t:.3}: first {} ({} cells, rest mass {:+.3e}); counted in {FLUID_INTERVENTIONS}", p.describe(), cur.cells[k], cur.mass[k]));
            }
        }
        if !self.zero_logged && cur.zero_fluxes > 0 {
            self.zero_logged = true;
            let at = cur.first_zero_flux.map_or(String::new(), |f| format!(" at ({:.3}, {:.3}, {:.3})", f[1], f[2], f[3]));
            env.log(&format!("{name}: t = {t:.3}: first face flux set to zero (not finite){at}; counted in {FLUID_INTERVENTIONS}"));
        }
        if env.out.attr("fluid_excision").is_none() && self.gpu.as_ref().map_or(self.ft.excised(), |g| g.excised()) {
            let note = format!("fluid held at the atmosphere where α < {} inside the apparent horizon (r < {:.3}; there also where its recovery fails), from t = {t}", self.excision_lapse, self.r_exc);
            env.log(&format!("{name}: {note}"));
            env.out.set_attr("fluid_excision", &note);
        }
        if (env.s + 1).is_multiple_of(10) {
            self.log_fall_back(env, env.clock.t(env.s + 1), false);
        }
        Ok(())
    }
    fn finish(&mut self, env: &mut Env) {
        if let Some(m) = self.gpu.as_ref().and_then(|g| g.memory_report(true)) {
            env.log(&format!("{}: {m}", self.name));
        }
        for (_, p) in &self.physics {
            p.note_fluid(&self.ft, &mut env.out);
        }
        let fin = self.budget();
        env.out.set_attr(FLUID_INTERVENTIONS, &fin.summary());
        env.log(&format!("{}: rest-mass budget to t = {}: {}", self.name, self.t_end, fin.summary()));
        self.log_fall_back(env, env.t, true);
    }
}

fn tree_of<'a>(cx: &ObserveCx<'a>) -> &'a FluidTreeSystem {
    match cx.view {
        SystemView::FluidTree(v) => v,
        _ => unreachable!("a refined fluid observer on another system"),
    }
}

/// An observer of stars on refinement boxes.
struct FluidTreeObserver {
    spec: ObserveSpec,
    fields: Option<crate::analysis::fields_output::FieldsObserver>,
    /// The first `fluid` observer writes the budget's rows (its last row in [`crate::run::Shared::budget_rows`]).
    budget: bool,
    /// The shell of `constraints` lies about the first box of its level ([`crate::run::runner::reach::about_a_star`]),
    /// not about the grid's centre.
    about_a_star: bool,
    dt: f64,
}

impl Observer for FluidTreeObserver {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let v = tree_of(cx);
        let (o, ft, t, centre) = (&self.spec, &v.ft, cx.t, v.centre);
        Ok(Some(match o.kind.as_str() {
            "constraints" => {
                let l = key_usize(o, "level", ft.tree.levels.len()).clamp(1, ft.tree.levels.len()) - 1;
                let bi = if self.about_a_star { 0 } else { box_at(&ft.tree, l, centre) };
                let nd = &ft.tree.levels[l][bi];
                let centre = if self.about_a_star { nd.origin } else { centre };
                let src_pts = point_source(&ft.fluids[l][bi]);
                let n = nd.grid.n();
                let src = move |ix: usize, iy: usize, iz: usize, sg: f64| {
                    let w = src_pts[(ix * n + iy) * n + iz];
                    ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
                };
                let local: [f64; 3] = std::array::from_fn(|a| centre[a] - nd.origin[a]);
                let hw = nd.half_width();
                let cs = nd.grid.constraints_in_shell_with(local, o.number_or_default("r_in"), key_f64(o, "r_out", 0.8 * hw), Some(&src));
                vec![t, cs.hamiltonian_rms, cs.momentum_rms]
            }
            "adm" => {
                let g0 = &ft.tree.levels[0][0];
                let (rad, nt) = (crate::run::runner::reach::adm_radius(o, g0.half_width(), g0.grid.h()), crate::run::wave_marks::adm_rings(cx, o));
                vec![t, g0.grid.adm_mass(rad, nt), g0.grid.adm_angular_momentum_z(rad, nt)]
            }
            "fields" => {
                let mut prims = Vec::new();
                let mut srcs = Vec::new();
                let mut rads = Vec::new();
                let mut mags = Vec::new();
                for (l, lv) in ft.fluids.iter().enumerate() {
                    for (b, f) in lv.iter().enumerate() {
                        prims.push((l, b, f.at_points(&f.q)));
                        srcs.push(point_source(f));
                        // the M1 radiation at the points (empty without it), the magnetic field's
                        rads.push(f.rad_points());
                        mags.push(f.mhd.is_some().then(|| f.at_points(&f.magnetic_cells())));
                    }
                }
                let closures: Vec<Box<crate::spacetime::z4c_grid::ExternalSource>> = srcs
                    .iter()
                    .zip(&prims)
                    .map(|(sp, (l, b, _))| {
                        let n = ft.tree.levels[*l][*b].grid.n();
                        Box::new(move |ix: usize, iy: usize, iz: usize, sg: f64| {
                            let w = sp[(ix * n + iy) * n + iz];
                            ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
                        }) as Box<crate::spacetime::z4c_grid::ExternalSource>
                    })
                    .collect();
                let views: Vec<crate::analysis::fields_output::BoxView> = prims
                    .iter()
                    .zip(&closures)
                    .zip(&rads)
                    .zip(&mags)
                    .map(|((((l, b, q), src), r), mg)| {
                        let nd = &ft.tree.levels[*l][*b];
                        crate::analysis::fields_output::BoxView { level: *l, index: *b, grid: &nd.grid, origin: nd.origin, fluid: Some(q), source: Some(&**src), rad: (!r.is_empty()).then_some(r.as_slice()), magnetic: mg.as_deref() }
                    })
                    .collect();
                self.fields.as_ref().expect("a fields observer").observe(cx.out, t, &views)?;
                return Ok(None);
            }
            "horizon" => {
                let i = cx.index;
                let hc = cx.shared.horizon_centre[i];
                let (l, bi) = match o.integer("level") {
                    Some(k) => {
                        let l = k.clamp(1, ft.tree.levels.len()) - 1;
                        (l, box_at(&ft.tree, l, hc))
                    }
                    None => ft.finest_at(hc),
                };
                let place = |l: usize, b: usize| Place { level: l, origin: ft.tree.levels[l][b].origin, grid: &ft.tree.levels[l][b].grid };
                // (this box, and the coarser levels' to say which would do for a horizon that does not fit)
                let places: Vec<Place> = std::iter::once(place(l, bi)).chain((0..l).rev().map(|c| place(c, box_at(&ft.tree, c, hc)))).collect();
                let hs = HorizonSettings { l_max: key_usize(o, "l_max", 4), n_theta: 2 * key_usize(o, "l_max", 4) + 2, tol: 1e-7, ..Default::default() };
                let hr = cx.shared.horizon_r[i];
                let r0 = if hr > 0.0 { hr } else { o.number_or_default("r0") };
                let (before, start) = (Before::of(cx, hr, None), (r0, o.number_or_default("r0")));
                let found = find(&places[0], hc, start, &before, &hs);
                if let Err(why) = found {
                    report(cx, &places, why, &before, r0, false, |p| find(p, hc, start, &Before::default(), &hs).ok());
                }
                let nd = &places[0];
                match found.ok() {
                    Some(h) => {
                        look_at(cx, &h, &ReadFrom { level: nd.level + 1, finest: ft.tree.levels.len(), spacing: nd.grid.h() });
                        cx.shared.horizon_r[i] = h.mean_radius;
                        let c = h.centroid();
                        cx.shared.horizon_centre[i] = std::array::from_fn(|a| nd.origin[a] + c[a]);
                        let hcen = &cx.shared.horizon_centre;
                        cx.out.set_attr(HORIZON_CENTRES, &hcen.iter().map(|c| format!("{:?} {:?} {:?}", c[0], c[1], c[2])).collect::<Vec<_>>().join("; "));
                        vec![t, h.irreducible_mass, h.mean_radius, h.max_expansion, ft.rest_mass_outside(hcen[i], h.mean_radius)]
                    }
                    None => vec![t, f64::NAN, f64::NAN, f64::NAN, f64::NAN],
                }
            }
            "track" => std::iter::once(t).chain(cx.shared.tracked.iter().flatten().copied()).collect(),
            "waves" => waves_row(o, &ft.tree, cx),
            "magnetic" => {
                let (e, dmax, dl2, bmax) = ft.magnetic_diagnostics();
                vec![t, e, dmax, dl2, bmax]
            }
            _ => {
                let m = ft.rest_mass();
                if self.budget {
                    let (last, m_last) = cx.shared.budget_rows.get_or_insert_with(Default::default);
                    let cur = v.budget();
                    let d = crate::hydro::fluid_budget::interval(&cur, last);
                    cx.out.push(FLUID_INTERVENTIONS, &crate::hydro::fluid_budget::row(t, m, m_last.unwrap_or(m), &d));
                    *last = cur;
                    *m_last = Some(m);
                }
                vec![t, ft.density_at(centre), ft.max_density(), m, ft.lapse_at(centre)]
            }
        }))
    }
    fn next_after(&self, next: f64, cx: &ObserveCx) -> f64 {
        // a collapse under way (the lapse at the centre below `fast_below_lapse`): the next search after
        // `fast_every` instead of `every`, so that the horizon is found, and the fluid inside it excised, soon after
        // it forms
        if self.spec.kind != "horizon" {
            return next;
        }
        let (fast_lapse, fast_every) = horizon_cadence(&self.spec, self.dt);
        if fast_lapse > 0.0 && tree_of(cx).ft.lapse_at(cx.shared.horizon_centre[cx.index]) < fast_lapse { next.min(cx.t + fast_every) } else { next }
    }
    fn carry_key(&self) -> Option<String> {
        (self.spec.kind == "horizon").then(|| "horizon".to_string())
    }
}

/// The horizon observer's centre key, else `centre`.
fn horizon_centre(o: &ObserveSpec, centre: [f64; 3]) -> [f64; 3] {
    o.keys.get("centre").and_then(|v| v.as_array()).map_or(centre, |a| {
        let v: Vec<f64> = a.iter().map(|x| x.as_float().or(x.as_integer().map(|i| i as f64)).expect("centre: three numbers, checked when the run file was read")).collect();
        [v[0], v[1], v[2]]
    })
}

/// The observers of stars on refinement boxes, with their series declared in `out` (the 3D output's first, the
/// tracers' when they are placed, the budget's last).
pub fn observers(rf: &RunFile, name: &str, out_dir: &Path, n_tracked: usize, ft: &FluidTree, out: &mut crate::run::output::RunOutput, ext: Vec<Option<crate::run::registry::BuiltObserver>>) -> Result<Vec<ObserverSlot<'static>>, String> {
    let names = crate::run::observer::series_names(&rf.observe);
    let mut ext = if ext.is_empty() { rf.observe.iter().map(|_| None).collect() } else { ext };
    let fobs: Vec<Option<crate::analysis::fields_output::FieldsObserver>> = rf
        .observe
        .iter()
        .zip(&names)
        .map(|(o, n)| (o.kind == "fields").then(|| crate::analysis::fields_output::FieldsObserver::new(o, n, name, out_dir, rf.grid.levels, true, rf.grid.centre)).transpose())
        .collect::<Result<_, _>>()?;
    for f in fobs.iter().flatten() {
        f.declare(out);
    }
    let dt = rf.evolution.courant * rf.grid.spacing;
    let tobs = crate::hydro::tracers::observers(&rf.observe, &names, dt)?;
    for ((o, n), x) in rf.observe.iter().zip(&names).zip(&ext) {
        let cols: Vec<String> = match o.kind.as_str() {
            _ if x.is_some() => x.as_ref().map(|b| b.columns.clone()).unwrap_or_default(),
            "fields" | "tracers" => continue,
            "constraints" => vec!["t".into(), "H_rms".into(), "M_rms".into()],
            "adm" => vec!["t".into(), "M_ADM".into(), "J_z".into()],
            "horizon" => ["t", "M_irr", "mean_radius", "residual", "rest_mass_outside"].map(String::from).to_vec(),
            "waves" => waves_columns(o, &ft.tree),
            "track" => std::iter::once("t".to_string()).chain((1..=n_tracked).flat_map(|i| [format!("x{i}"), format!("y{i}"), format!("z{i}")])).collect(),
            "magnetic" => ["t", "E_mag", "divB_max", "divB_L2", "B_max"].map(String::from).to_vec(),
            _ => ["t", "rho_c", "rho_max", "rest_mass", "alpha_c"].map(String::from).to_vec(),
        };
        let refs: Vec<&str> = cols.iter().map(|c| c.as_str()).collect();
        out.declare(n, &refs);
    }
    // the rest-mass budget (fluid_budget): a row at each output of the first `fluid` observer
    let budget_obs = rf.observe.iter().position(|o| o.kind == "fluid");
    if budget_obs.is_some() {
        let cols = crate::hydro::fluid_budget::columns();
        out.declare(FLUID_INTERVENTIONS, &cols.iter().map(|c| c.as_str()).collect::<Vec<_>>());
    }
    Ok(rf
        .observe
        .iter()
        .enumerate()
        .zip(names)
        .zip(fobs.into_iter().zip(tobs))
        .zip(ext.iter_mut())
        .map(|((((i, o), series), (fields, tracers)), x)| {
            let obs: Box<dyn Observer> = match (x.take(), tracers) {
                (Some(b), _) => b.observer,
                (None, Some(tb)) => Box::new(Tracers(tb)),
                (None, None) => Box::new(FluidTreeObserver { spec: o.clone(), fields, budget: budget_obs == Some(i), about_a_star: crate::run::runner::reach::about_a_star(rf), dt }),
            };
            ObserverSlot { kind: o.kind.clone(), series, every: o.every, next: 0.0, layout: SlotLayout::NextRadius, obs }
        })
        .collect())
}

/// The budget's last row (counters, rest mass), kept in [`crate::run::Shared::budget_rows`] by the first `fluid`
/// observer: section `controller/budget`, bytes `<counters> | <bits of the mass, or ->`. From a 0.9 checkpoint: the
/// output's `fluid_budget_pending`, whose run counters also go to the system. A branch counts from its start.
pub struct BudgetRows;

/// The budget's last row as text (`controller/budget`).
fn budget_text(last: &FluidBudget, m_last: Option<f64>) -> String {
    format!("{} | {}", last.to_text(), m_last.map_or("-".to_string(), |m| m.to_bits().to_string()))
}

fn parse_budget_text(v: &str) -> Option<(FluidBudget, Option<f64>)> {
    let (a, b) = v.split_once('|')?;
    let m = match b.trim() {
        "-" => None,
        b => Some(f64::from_bits(b.parse().ok()?)),
    };
    Some((FluidBudget::parse(a.trim())?, m))
}

impl Controller<FluidTreeSystem> for BudgetRows {
    fn name(&self) -> &'static str {
        "budget"
    }
    fn save(&self, env: &Env) -> Vec<Section> {
        let (l, m) = env.shared.budget_rows.clone().unwrap_or_default();
        vec![Section::bytes("controller/budget", 1, budget_text(&l, m).into_bytes())]
    }
    fn restore(&mut self, ck: &Checkpoint, sys: &mut FluidTreeSystem, env: &mut Env, mode: Restore) -> Result<(), String> {
        if mode != Restore::Resume {
            return Ok(());
        }
        if let Some(b) = ck.section("controller/budget").and_then(|s| s.as_bytes()) {
            env.shared.budget_rows = Some(parse_budget_text(std::str::from_utf8(b).unwrap_or_default()).ok_or("checkpoint: controller/budget cannot be read")?);
            return Ok(());
        }
        // a 0.9 checkpoint: the budget's state at the checkpoint (the run's counters, those of the last row and its
        // rest mass) in the output's `fluid_budget_pending` (older ones lack it: their runs count from the resume)
        let out = ck.section("output").and_then(|s| s.as_bytes()).map(|b| crate::run::output::RunOutput::from_bytes(b.to_vec())).transpose()?;
        if let Some((cur, last, m)) = out.as_ref().and_then(|o| o.attr(BUDGET_PENDING)).and_then(parse_pending) {
            sys.ft.budget = cur;
            env.shared.budget_rows = Some((last, m));
        }
        Ok(())
    }
}

/// Once a horizon exists, the finest boxes' last fine steps are kept for the failure snapshot.
pub struct FailureRingOn {
    on: bool,
}

impl Controller<FluidTreeSystem> for FailureRingOn {
    fn name(&self) -> &'static str {
        "failure_ring"
    }
    fn after_observe(&mut self, sys: &mut FluidTreeSystem, env: &mut Env) -> Result<(), StepFailure> {
        if !self.on && env.shared.horizon_r.iter().any(|r| *r > 0.0) {
            self.on = true;
            sys.ft.ring = Some(crate::hydro::failure::FailureRing::new(crate::hydro::failure::FAILURE_RING_STEPS));
            if let Some(g) = sys.gpu.as_mut() {
                g.set_failure_ring(crate::hydro::failure::FAILURE_RING_STEPS);
            }
            env.log(&format!("{}: t = {:.3}: a horizon exists: the finest boxes' last {} fine steps are kept for a failure snapshot", env.name, env.t, crate::hydro::failure::FAILURE_RING_STEPS));
        }
        Ok(())
    }
}

/// The excised region: inside the largest horizon radius found so far (it never shrinks: the black hole only grows),
/// about the latest horizon's centroid; none when the excision is off. Sections `controller/excision` (radius and
/// centre) and `controller/horizon_centres` (each observer's horizon centre).
pub struct ExcisionLargest {
    pub excision_lapse: f64,
    pub centre: [f64; 3],
    /// The horizon observers (by index).
    pub horizons: Vec<bool>,
    pub r: f64,
    pub c: [f64; 3],
}

impl ExcisionLargest {
    /// Inside the largest of the horizons last found, about its centroid.
    fn of(&self, hr: &[f64], hcen: &[[f64; 3]]) -> (f64, [f64; 3]) {
        if self.excision_lapse <= 0.0 {
            return (0.0, self.centre);
        }
        let mut best = (0.0f64, self.centre);
        for (i, h) in self.horizons.iter().enumerate() {
            if *h && hr[i] > best.0 {
                best = (hr[i], hcen[i]);
            }
        }
        best
    }

    /// The radius and centre from the horizons (and, for a 0.9 checkpoint, its kept radius `kept`).
    pub fn from_horizons(&mut self, env: &Env, kept: Option<f64>) {
        let (r, c) = self.of(&env.shared.horizon_r, &env.shared.horizon_centre);
        self.r = resumed_excision_radius(r, kept);
        self.c = c;
    }
}

impl Controller<FluidTreeSystem> for ExcisionLargest {
    fn name(&self) -> &'static str {
        "excision"
    }
    fn start(&mut self, sys: &mut FluidTreeSystem, _env: &mut Env) -> Result<(), String> {
        sys.set_excision(self.r, self.c);
        Ok(())
    }
    fn after_observe(&mut self, sys: &mut FluidTreeSystem, env: &mut Env) -> Result<(), StepFailure> {
        // a horizon found (or grown) moves the edge of the excised region outwards; never inwards (a later search
        // that finds a smaller horizon or none leaves it); its centre follows the latest horizon's centroid
        let (r_new, c_new) = self.of(&env.shared.horizon_r, &env.shared.horizon_centre);
        let (r_exc, c_exc) = (self.r, self.c);
        if r_new > r_exc || (r_exc > 0.0 && r_new > 0.0 && c_new != c_exc) {
            let moved = (0..3).map(|a| (c_new[a] - c_exc[a]).powi(2)).sum::<f64>().sqrt();
            if r_new > r_exc || moved > 0.05 * r_exc {
                env.log(&format!(
                    "{}: t = {:.3}: the excised region now r < {:.3} about ({:.3}, {:.3}, {:.3}) (the latest horizon); failed recoveries reset within r < {:.3} or where √γ > {}",
                    env.name,
                    env.t,
                    r_new.max(r_exc),
                    c_new[0],
                    c_new[1],
                    c_new[2],
                    crate::hydro::fluid_cells::NEAR_HORIZON * r_new.max(r_exc),
                    crate::hydro::fluid_cells::STRONG_FIELD_SQRT_GAMMA
                ));
            }
            self.r = r_new.max(r_exc);
            self.c = c_new;
            env.out.set_attr(EXCISION_RADIUS, &format!("{:?}", self.r));
            sys.set_excision(self.r, self.c);
        }
        Ok(())
    }
    fn save(&self, env: &Env) -> Vec<Section> {
        vec![
            Section::f64("controller/excision", 2, vec![self.r, self.c[0], self.c[1], self.c[2]]),
            Section::f64("controller/horizon_centres", 1, env.shared.horizon_centre.iter().flatten().copied().collect()),
        ]
    }
    fn restore(&mut self, ck: &Checkpoint, _sys: &mut FluidTreeSystem, env: &mut Env, mode: Restore) -> Result<(), String> {
        // (a branch takes the centres of the observers it continues, see branch(); the excised region always)
        if mode == Restore::Resume
            && let Some(v) = ck.section("controller/horizon_centres").and_then(|s| s.as_f64())
            && v.len() == 3 * env.shared.horizon_centre.len()
        {
            env.shared.horizon_centre = v.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        }
        const DAMAGED: &str = "checkpoint: controller/excision is damaged (the radius that is excised cannot be read)";
        match ck.section("controller/excision") {
            Some(s) if s.version == 2 => {
                let v = s.as_f64().filter(|v| v.len() == 4 && v.iter().all(|v| v.is_finite())).ok_or(DAMAGED)?;
                (self.r, self.c) = (v[0], [v[1], v[2], v[3]]);
            }
            // a 0.9 checkpoint: the largest radius it kept (none before 0.9: the last radius found, as 0.9 did)
            None => self.from_horizons(env, None),
            Some(s) => {
                let kept = s.as_f64().and_then(|v| v.first().copied()).filter(|r| r.is_finite()).ok_or(DAMAGED)?;
                self.from_horizons(env, Some(kept));
            }
        }
        if self.excision_lapse <= 0.0 {
            // (the excision is off in this run: nothing excised, as a run straight through)
            (self.r, self.c) = (0.0, self.centre);
        }
        Ok(())
    }
}

/// Failed recoveries reset to the atmosphere: in cells covered by a finer box (the restriction replaces them), and in
/// the strong field near a horizon; counted in the output's attributes and the progress line (since the run or its
/// resume started).
#[derive(Default)]
pub struct Resets {
    covered: u64,
    strong: u64,
}

impl Controller<FluidTreeSystem> for Resets {
    fn name(&self) -> &'static str {
        "resets"
    }
    fn after_observe(&mut self, sys: &mut FluidTreeSystem, env: &mut Env) -> Result<(), StepFailure> {
        let (t, name) = (env.t, env.name.clone());
        let resets = sys.gpu.as_ref().map_or(sys.ft.covered_resets(), |g| g.covered_resets());
        if resets > self.covered {
            if self.covered == 0 {
                env.log(&format!("{name}: t = {t:.3}: a failed recovery in cells covered by a finer box, reset to the atmosphere (the restriction replaces them); counted from here"));
            }
            env.out.set_attr("covered_resets", &format!("{resets} failed recoveries in covered cells reset to the atmosphere (to t = {t}, counted since the run or its resume started)"));
        }
        let strong = sys.gpu.as_ref().map_or(sys.ft.strong_field_resets(), |g| g.strong_field_resets());
        if strong > self.strong {
            if self.strong == 0 {
                let r_exc = sys.r_exc;
                let where_ = if r_exc > 0.0 {
                    format!("√γ > {} or r < {:.3}, 1.2 horizon radii", crate::hydro::fluid_cells::STRONG_FIELD_SQRT_GAMMA, crate::hydro::fluid_cells::NEAR_HORIZON * r_exc)
                } else {
                    format!("√γ > {}; no horizon yet", crate::hydro::fluid_cells::STRONG_FIELD_SQRT_GAMMA)
                };
                env.log(&format!("{name}: t = {t:.3}: a failed recovery in the strong field ({where_}), reset to the atmosphere; counted from here"));
            }
            env.out.set_attr("strong_field_resets", &format!("{strong} failed recoveries in the strong field (√γ > {}, or within {} horizon radii) reset to the atmosphere (to t = {t}, counted since the run or its resume started)", crate::hydro::fluid_cells::STRONG_FIELD_SQRT_GAMMA, crate::hydro::fluid_cells::NEAR_HORIZON));
        }
        self.covered = resets;
        self.strong = strong;
        Ok(())
    }
    fn progress_note(&self) -> String {
        let mut note = if self.covered > 0 { format!(", {} covered cells reset", self.covered) } else { String::new() };
        if self.strong > 0 {
            note += &format!(", {} strong-field cells reset", self.strong);
        }
        note
    }
}

/// The stars' centres of rest mass (the matter above 10⁻³ of each star's central density within its radius of the
/// last centre), after every step when they are needed; otherwise only when a checkpoint is written, found in its state alone
/// ([`FluidTree::find_stars`]), so that both devices write the same and a branch can begin to track. Section `controller/tracking`: x y z per star.
pub struct TrackStars {
    pub followed: Vec<TrackedStar>,
    pub rho_atm: f64,
    /// The centres are needed: by boxes following them or by a `track` observer.
    pub tracking: bool,
    pub lost: Lost,
}

impl Controller<FluidTreeSystem> for TrackStars {
    fn name(&self) -> &'static str {
        "tracking"
    }
    fn after_step(&mut self, sys: &mut FluidTreeSystem, env: &mut Env) -> Result<(), StepFailure> {
        if self.tracking {
            if sys.gpu.is_some() {
                sys.sync(env.s + 1, false, Need::Density)?;
            }
            for (k, st) in self.followed.iter().enumerate() {
                let rho_min = (1e-3 * st.rho_c).max(100.0 * self.rho_atm);
                let Some(p) = env.shared.tracked.get(k).copied() else { break };
                let c = sys.ft.centre_of_mass(p, st.radius, rho_min);
                env.shared.tracked[k] = c.unwrap_or(p);
                self.lost.note(env, k, c.is_some(), &format!("no matter above {rho_min:.1e} lies within {:.3} of", st.radius));
            }
        }
        Ok(())
    }
    fn save(&self, env: &Env) -> Vec<Section> {
        vec![Section::f64("controller/tracking", 1, env.shared.tracked.iter().flatten().copied().collect())]
    }
    fn save_with(&self, sys: &FluidTreeSystem, env: &Env) -> Vec<Section> {
        if self.tracking {
            return self.save(env);
        }
        vec![Section::f64("controller/tracking", 1, sys.ft.find_stars(&self.followed, self.rho_atm).into_iter().flatten().collect())]
    }
    fn restore(&mut self, ck: &Checkpoint, _sys: &mut FluidTreeSystem, env: &mut Env, _mode: Restore) -> Result<(), String> {
        let v = ck.section("controller/tracking").and_then(|s| s.as_f64()).ok_or("checkpoint: no section controller/tracking")?;
        env.shared.tracked = v.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        Ok(())
    }
}

/// The boxes follow the stars (`follow`, or one chain per star with `chains_from`), merging when they meet; once a
/// horizon exists they follow its centroid (of the largest horizon last found) instead of the centre of rest mass of
/// the matter left (review 1.12): the star nearest to it is replaced by it.
pub struct FollowStars {
    pub from: usize,
    pub chains_from: Option<usize>,
    pub follow: Option<crate::run::runfile::Follow>,
    pub horizons: Vec<bool>,
    pub horizon_followed: bool,
}

impl Controller<FluidTreeSystem> for FollowStars {
    fn name(&self) -> &'static str {
        "follow"
    }
    fn after_step(&mut self, sys: &mut FluidTreeSystem, env: &mut Env) -> Result<(), StepFailure> {
        let t_now = env.clock.t(env.s + 1);
        let (hr, hcen) = (&env.shared.horizon_r, &env.shared.horizon_centre);
        let horizon = (0..hr.len()).filter(|&i| self.horizons[i] && hr[i] > 0.0).max_by(|&a, &b| hr[a].total_cmp(&hr[b])).map(|i| hcen[i]);
        let targets = follow_targets(&env.shared.tracked, horizon);
        if horizon.is_some() && !self.horizon_followed {
            self.horizon_followed = true;
            env.log(&format!("{}: t = {t_now:.3}: the finest boxes follow the horizon's centroid from here", env.name));
        }
        let target = match (self.chains_from, self.follow, horizon) {
            (Some(_), _, _) => FollowTarget::Punctures(&targets),
            (None, _, Some(c)) => FollowTarget::Point(c),
            (None, Some(crate::run::runfile::Follow::Puncture(k)), None) => FollowTarget::Point(targets[k - 1]),
            _ => {
                let k = targets.len() as f64;
                FollowTarget::Point(std::array::from_fn(|a| targets.iter().map(|p| p[a]).sum::<f64>() / k))
            }
        };
        let before = sys.levels();
        match sys.gpu.as_mut() {
            Some(g) => g.follow(&mut sys.ft, self.from, target),
            None => sys.ft.follow_to(self.from, target).map_err(crate::Error::from),
        }
        .map_err(|e| StepFailure::raw(e.prefixed(format!("t = {t_now}"))))?;
        let after = sys.levels();
        if after != before {
            env.log(&format!("{}: t = {t_now:.3}: boxes merged, now {after:?} per level", env.name));
        }
        Ok(())
    }
}

/// Run the stars on refinement boxes of `rf` (the refined fluid branch of [`crate::run::runner::run_with`]).
pub fn run(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &crate::run::runner::RunOptions, log: &mut dyn FnMut(&str)) -> crate::Result<()> {
    use crate::error::ResultExt;
    use crate::run::resume;
    use crate::run::{CkSpec, Clock, DriveSpec};
    use crate::run::runner::refined_fluid as rfl;
    let reg = opts.pieces();
    for o in &rf.observe {
        let ext = reg.observer_entry(&o.kind).is_some_and(|e| e.build.is_some());
        if !ext && !["constraints", "adm", "fluid", "horizon", "fields", "track", "tracers", "waves", "magnetic"].contains(&o.kind.as_str()) {
            return Err(crate::Error::other(format!("observer '{}' is not available for stars (constraints, adm, fluid, horizon, fields, track, tracers, waves, magnetic)", o.kind)));
        }
        if o.kind == "magnetic" && rf.evolution.mhd.is_none() {
            return Err(crate::Error::other("observer 'magnetic' needs the magnetic field ([fluid] mhd = true)"));
        }
    }
    crate::run::runner::validate_in(rf, reg).or_kind(crate::Error::run_file)?;
    rfl::check_stars(rf)?;
    std::fs::create_dir_all(out_dir).map_err(|e| crate::Error::io(out_dir.display(), &e))?;
    let path = out_dir.join(format!("{name}.h5"));
    let ck_dir = out_dir.join("checkpoints");
    std::fs::create_dir_all(&ck_dir).map_err(|e| crate::Error::checkpoint(format!("{}: {e}", ck_dir.display())))?;
    let ck_path = ck_dir.join(format!("{name}.ckpt"));
    // (the identity reads the input files: their sizes, hashes and LORENE's Γ and K, finding 1.14)
    let identity = crate::run::checkpoint::identity::Identity::of(rf)?;
    let lorene = rfl::lorene_of(rf).or_kind(crate::Error::initial_data)?;
    let (_, rho_atm, stars, _, _) = rfl::stars_of(rf, lorene.as_ref()).or_kind(crate::Error::initial_data)?;
    let followed = rfl::tracked_stars(rf, lorene.as_ref(), &stars).or_kind(crate::Error::initial_data)?;
    let mut ft = rfl::build_fluid_tree_with(rf, lorene.as_ref()).or_kind(crate::Error::initial_data)?;
    let masses = rfl::masses_of(&ft, lorene.as_ref(), &stars);
    // the physics of registry tables (`[neutrinos]`), switched on in the tree before a checkpoint is restored
    let physics = reg.physics_of(rf)?;
    // the `fields` observer's names that only a table's physics provides (the M1 radiation)
    for o in rf.observe.iter().filter(|o| o.kind == "fields") {
        let names = o.keys.get("fields").and_then(|v| v.as_array()).map(|a| a.iter().filter_map(|f| f.as_str()).collect::<Vec<_>>()).unwrap_or_default();
        if let Some(f) = names.iter().find(|f| crate::analysis::fields_output::PHYSICS_FIELDS.iter().any(|(n, _)| n == *f) && !physics.iter().any(|(_, p)| p.fields().contains(*f))) {
            let by = crate::analysis::fields_output::PHYSICS_FIELDS.iter().find(|(n, _)| n == f).map_or("", |(_, b)| *b);
            return Err(crate::Error::other(format!("fields observer: {f} needs {by}")));
        }
    }
    let mut notes = Vec::new();
    for (table, p) in &physics {
        if let Some(note) = p.setup_fluid(&mut ft, rf).map_err(|e| e.or_kind(crate::Error::initial_data).map_message(|m| format!("[{table}] {m}")))? {
            log(&format!("{name}: {note}"));
            notes.push((table.clone(), note));
        }
    }
    let excision_lapse = rf.evolution.fluid_excision_lapse.unwrap_or(crate::hydro::fluid3d::DEFAULT_EXCISION_LAPSE);
    let centre = rf.grid.centre;
    let mut out = crate::run::output::RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
    }
    crate::analysis::psi4::note_vectors(rf, &mut out);
    for (table, note) in &notes {
        out.set_attr(table, note);
    }
    let mut desc: Vec<String> = stars
        .iter()
        .map(|s| format!("TOV {}, rho_c: M = {:.6}, R = {:.4} (areal) at {:?} moving with {:?}", s.tov.describe_eos(), s.tov.mass, s.tov.radius, s.position, s.velocity))
        .collect();
    if let Some(d) = &lorene {
        // the imported stars on the grid against the data set's own masses (roadmap 5g), as on one level: the
        // conformally flat ADM mass on level 0
        let g0 = &ft.tree.levels[0][0].grid;
        // (0.9 of the half-width as on one level, but at least four points inside: the derivatives of ψ are not
        // taken at the outer two)
        let half0 = (g0.n() - 1) as f64 / 2.0 * g0.h();
        let r_m = (0.9 * half0).min(half0 - 4.0 * g0.h());
        let m_adm = crate::initial_data::lorene::adm_mass_conformally_flat(g0, r_m, 24);
        let note = format!(
            "{}; on this grid: baryon mass {:.5} (data set {:.5}), ADM mass {m_adm:.5} (conformally flat, level 0, r = {r_m:.2}; data set {:.5})",
            d.describe(),
            ft.rest_mass(),
            d.info.baryon_masses[0] + d.info.baryon_masses[1],
            d.info.adm_mass
        );
        log(&format!("{name}: {note}"));
        desc.push(note);
    }
    out.set_attr("star", &format!("{}; {} levels, cell-centred fluid with refluxing; {}", desc.join("; "), rf.grid.levels, if rf.evolution.cowling { "Cowling" } else { "coupled to Z4c" }));
    let ext = reg.ext_observers(rf, SystemKind::FluidTree, name, out_dir, None).or_kind(crate::Error::run_file)?;
    let mut slots = observers(rf, name, out_dir, followed.len(), &ft, &mut out, ext)?;
    let dt = rf.evolution.courant * rf.grid.spacing;
    ft.set_excision(excision_lapse, 0.0, centre);
    let follow_from = rf.grid.chains_from.or(rf.grid.follow.map(|_| rf.grid.follow_from));
    let horizons: Vec<bool> = rf.observe.iter().map(|o| o.kind == "horizon").collect();
    let mut sys = FluidTreeSystem::new(rf, ft, physics, name, out_dir);
    // the stars' centres are needed by the boxes following them and by the `track` observer
    let tracking = follow_from.is_some() || rf.observe.iter().any(|o| o.kind == "track");
    let mut ctrls: Vec<Box<dyn Controller<FluidTreeSystem>>> = vec![
        Box::new(FailureRingOn { on: false }),
        Box::new(ExcisionLargest { excision_lapse, centre, horizons: horizons.clone(), r: 0.0, c: centre }),
        Box::new(Resets::default()),
        Box::new(TrackStars { followed: followed.clone(), rho_atm, tracking, lost: Lost::default() }),
        Box::new(BudgetRows),
    ];
    if let Some(from) = follow_from {
        ctrls.push(Box::new(FollowStars { from, chains_from: rf.grid.chains_from, follow: rf.grid.follow, horizons, horizon_followed: false }));
    }
    let mut env = Env::new(name, Some(out_dir.to_path_buf()), Clock { t0: 0.0, dt, first: 0, steps: 0 }, log);
    env.out = out;
    env.shared.tracked = followed.iter().map(|s| s.position).collect();
    env.shared.horizon_r = vec![0.0; rf.observe.len()];
    // each horizon observer's centre: its `centre` key (else the grid centre) until it finds a horizon, then the
    // centroid of the horizon it found last, so that the search and the excision follow a black hole that drifts
    env.shared.horizon_centre = rf.observe.iter().map(|o| horizon_centre(o, centre)).collect();
    let mut lineage = resume::started(attrs);
    // the time of step 0: 0, except in a run branched from a checkpoint with another time step, whose steps count
    // from the checkpoint's time
    let (mut t0, mut first) = (0.0, 0usize);
    let own = ck_path.exists() || crate::run::checkpoint::prev_path(&ck_path).exists();
    match (own, &opts.branch_from) {
        (false, Some(from)) => {
            (t0, first, lineage) = resume::branch(SystemKind::FluidTree, rf, from, &identity, &mut sys, &mut slots, &mut ctrls, &mut env, attrs)?;
        }
        _ => {
            if let Some(op) = resume::open(&ck_path, Some(rf), true, env.logger())? {
                op.check_system(SystemKind::FluidTree)?;
                resume::check_resume(&op, rf, &identity)?;
                resume::restore_all(&op, &mut sys, &mut slots, &mut ctrls, &mut env, Restore::Resume)?;
                first = op.clock.step;
                t0 = op.clock.t0.unwrap_or(0.0);
                env.out = op.output()?;
                crate::run::note_resume(&mut env.out, attrs, t0 + first as f64 * dt);
                crate::analysis::psi4::note_vectors_resumed(rf, &mut env.out, t0 + first as f64 * dt);
                env.log(&format!("{name}: resuming at step {first} (t = {})", t0 + first as f64 * dt));
                lineage = resume::resumed(&op, attrs, t0 + first as f64 * dt);
            } else {
                env.log_masses(&masses);
            }
        }
    }
    let steps = ((rf.evolution.t_end - t0) / dt).round() as usize;
    env.clock = Clock { t0, dt, first, steps };
    if rf.device.is_gpu() {
        opts.backend.as_ref().ok_or("[device] kind = \"gpu\": this program has no GPU stepper for stars on refined levels (use roemer)")?;
        sys.make_gpu = opts.backend.clone().map(|b| (b, rf.clone()));
    }
    let spec = DriveSpec {
        checkpoint: Some(CkSpec { path: ck_path, minutes: opts.checkpoint_minutes, header: resume::run_file_header(SystemKind::FluidTree, &identity, Some(crate::run::checkpoint::identity_v1::forms(rf)[0].clone()), lineage, attrs), keep_last: rf.evolution.keep_last_checkpoint }),
        stop_after: opts.stop_after_steps,
        output: Some(path),
        t_end: rf.evolution.t_end,
    };
    crate::run::drive::launch(&mut sys, &mut slots, &mut ctrls, &mut env, &spec)?;
    Ok(())
}
