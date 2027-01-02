//! `VacuumTree`: vacuum spacetime on refinement boxes (black holes; the vacuum branch of
//! [`crate::run::runner::run_with`]), on the processor or through a GPU [`RefinedStepper`].
//!
//! Observers ([`crate::run::observers`]): `constraints`, `adm`, `horizon` (one puncture's, or the common horizon),
//! `track`, `psi4`, `waves`, `fields`. Controllers, in order: [`TrackPunctures`] (the shift moves the punctures; a puncture
//! leaving every box ends the run), [`FollowPunctures`] (the boxes follow them, chains merge), [`Regrid`] (adaptive
//! refinement). Phase timing is on ([`Policy::timing`]).
//!
//! Checkpoint sections: the tree's ([`super::tree`]); `controller/tracking` (x y z per puncture);
//! `observer/<i>/<kind>`: `next`, then [`crate::run::observers::holes::Kept`].

use super::lost_levels::{LostLevels, LARGER_BOXES};
use super::tree;
use crate::run::checkpoint::{Checkpoint, Section};
use crate::mesh::refinement::predicted;
use crate::mesh::refinement_tree::{FollowTarget, RefinedTree};
use crate::run::controller::Controller;
use crate::analysis::sampler::Sampler;
use crate::run::system::{NanAtCheckpoint, Need, Policy, Progress, Restore, StepFailure, System, SystemKind, SystemView};
use crate::run::Env;
use crate::run::observers;
use crate::run::runfile::RunFile;
use crate::spacetime::chi_floor::FloorCount;
use crate::spacetime::damping::{DampingLimit, DampingLoad};
use crate::run::runner::{Backend, RefinedStepper, SharedTagger};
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
        crate::run::state::non_finite(&self.r, &tree::saved())
    }
    fn save(&mut self) -> Result<Vec<Section>, String> {
        Ok(tree::save(&self.r))
    }
    fn restore(&mut self, ck: &Checkpoint, mode: Restore) -> crate::Result<()> {
        tree::restore(ck, &mut self.r)?;
        if mode == (Restore::Branch { same_step: false }) {
            tree::forget_older(&mut self.r);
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

/// Moving boxes: the refined levels follow their target (`[grid.follow]`), or with chains (`[grid.chains]`) each box
/// its punctures (whole parent cells at a time, merged when they meet). On the GPU the stepper moves its data
/// ([`RefinedStepper::follow`]) and the processor tree keeps only the layout current.
pub struct FollowPunctures {
    pub chains_from: Option<usize>,
    pub follow: Option<crate::run::runfile::Follow>,
    pub follow_from: usize,
    /// With chains that are not built anew by `[grid.adaptive]`: what was said of the bodies that lost their fine levels.
    lost: Option<LostLevels>,
}

impl FollowPunctures {
    /// `rebuilt`: a [`Regrid`] makes the boxes anew.
    pub fn new(chains_from: Option<usize>, follow: Option<crate::run::runfile::Follow>, follow_from: usize, rebuilt: bool) -> Self {
        Self { chains_from, follow, follow_from, lost: (chains_from.is_some() && !rebuilt).then(LostLevels::default) }
    }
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
        if let Some(lost) = &mut self.lost {
            let (what, cure) = if sys.track_shift { ("black hole", "With [grid.adaptive], criterion = \"none\", the boxes are built anew around each hole") } else { ("star", LARGER_BOXES) };
            for w in lost.look(&sys.r, &env.shared.tracked, what, cure) {
                env.log(&format!("{}: t = {t_now:.3}: {w}", env.name));
            }
        }
        env.times.add("tracking and moving boxes", t0);
        Ok(())
    }
}

/// Adaptive refinement: every `every_steps` coarse steps the finer boxes are rebuilt from the criterion and the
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
    use crate::run::begin::{self, Begin, Files};
    use crate::run::Clock;
    let reg = opts.pieces();
    crate::run::runner::validate_in(rf, reg).or_kind(crate::Error::run_file)?;
    let files = Files::in_folder(out_dir, name)?;
    let identity = crate::run::checkpoint::identity::Identity::of(rf)?;
    let tagger: Option<&dyn crate::mesh::refinement_tree::RefinementTagger> = opts.tagger.as_ref().map(|t| &*t.0);
    let (mut r, masses, data) = crate::run::runner::build_with_masses(rf, tagger, reg).or_kind(crate::Error::initial_data)?;
    crate::run::runner::punctures_placed(rf, &r).or_kind(crate::Error::initial_data)?;
    let mut out = begin::output_with(attrs);
    crate::run::observers::note_vectors(rf, &mut out);
    // the extensions' tables set up their physics on the filled boxes (a checkpoint, if any, is restored later)
    for (table, p) in reg.physics_of(rf)? {
        if let Some(note) = p.setup_tree(&mut r, rf).map_err(|e| e.or_kind(crate::Error::initial_data).map_message(|m| format!("[{table}] {m}")))? {
            log(&format!("{name}: [{table}] {note}"));
            out.set_attr(&table, &note);
        }
    }
    let idata = data.map(|d| d.data);
    let ext = reg.ext_observers(rf, SystemKind::VacuumTree, name, out_dir, idata.as_deref()).or_kind(crate::Error::run_file)?;
    // stars of a field (no punctures) with chains: tracked by their density's centroid on the common region (the
    // probe asks the initial data whether they have a tracking density at all)
    let stars = match (rf.initial_data.puncture_positions().is_empty(), rf.grid.chains_from, &idata) {
        (true, Some(c), Some(d)) if c >= 1 && !d.positions().is_empty() && d.tracking_density(&[0.0; 64]).is_some() => Some((c - 1, d.positions())),
        _ => None,
    };
    let tracked = stars.as_ref().map_or_else(|| rf.initial_data.puncture_positions(), |s| s.1.clone());
    let far_metric = if rf.observe.iter().any(|o| o.kind == "adm") { idata.as_ref().and_then(|d| d.far_metric()) } else { None };
    let boxes = Sampler::of_tree(&r, rf.grid.centre).with_holes(rf.initial_data.puncture_mass(), far_metric);
    let mut slots = observers::make(&observers::Start { rf, name, out_dir, system: SystemKind::VacuumTree, boxes, tracked: tracked.len() }, &mut out, ext)?;
    let mut sys = VacuumTree::new(rf, r, None, name);
    sys.far_metric = far_metric;
    let track: Box<dyn Controller<VacuumTree>> = match (stars, idata) {
        (Some((level, _)), Some(data)) => Box::new(super::star_tracking::TrackStars { level, data, lost: Default::default() }),
        _ => Box::new(TrackPunctures),
    };
    let mut ctrls: Vec<Box<dyn Controller<VacuumTree>>> = vec![track, Box::new(FollowPunctures::new(rf.grid.chains_from, rf.grid.follow, rf.grid.follow_from, rf.grid.adaptive.is_some()))];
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
    if rf.device.is_gpu() {
        opts.gpu()?;
        sys.make_gpu = opts.backend.clone().map(|b| (b, rf.clone()));
    }
    Begin::of_file(rf, &identity, files, attrs, opts, &masses).run(&mut sys, &mut slots, &mut ctrls, &mut env)?;
    Ok(())
}
