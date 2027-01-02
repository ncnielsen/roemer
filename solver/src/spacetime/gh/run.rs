//! Running a GH run file ([`super::runfile`]) through **the** run loop ([`crate::run::drive`]): the GH tree as a
//! [`System`] (checkpoints, resumes, the output, the progress lines and the finiteness checks of every other system),
//! its observers (`constraints`, `horizon`) and one controller (the boxes follow the black hole; the excision follows
//! the horizon).
//!
//! On the GPU (`[device] kind = "gpu"`) the steps run on the card through a [`GhDevice`] (the GPU crate's
//! `GhGpu`); the processor's tree is brought up to date when an observer, a checkpoint or the controller needs it.

use super::equations::GhParams;
use super::excision::Excision;
use super::grid::{GhBoundary, GhGrid};
use super::runfile::{ExcisionSpec, GhData, GhRunFile, Shell};
use super::tree::{GhNode, GhTree};
use crate::run::checkpoint::{Checkpoint, Payload, Section};
use crate::run::state::{self, Saved};
use crate::run::horizon_marks::{look_at, ReadFrom};
use crate::analysis::sampler::Place;
use crate::run::horizon_search::{find, report, Before};
use crate::run::observer::{ObserveCx, StepObserver, ObserverSlot, SlotLayout};
use crate::run::system::{NanAtCheckpoint, Need, Policy, Progress, Restore, StepFailure, System, SystemKind, SystemView};
use crate::run::runner::RunOptions;
use crate::run::{Controller, Env};
use std::sync::Arc;

/// A GH tree stepped elsewhere (the GPU).
pub trait GhStepper {
    fn step(&mut self, dt: f64) -> Result<(), String>;
    /// Copy the device's state into `tree` (same layout).
    fn download(&mut self, tree: &mut GhTree) -> Result<(), String>;
    /// Take `tree` over (after a change of layout or excision on the processor).
    fn upload(&mut self, tree: &GhTree) -> Result<(), String>;
}

/// Makes [`GhStepper`]s (the GPU crate provides one).
pub trait GhDevice: Send + Sync {
    fn stepper(&self, tree: &GhTree, params: &GhParams, eps_ko: f64) -> Result<Box<dyn GhStepper>, String>;
}

/// The system's kind (checkpoint headers: `system = "ext:gh"`).
pub const KIND: SystemKind = SystemKind::Ext("gh");

/// The GH tree as a system of the run loop.
pub struct GhSystem {
    pub tree: GhTree,
    pub params: GhParams,
    pub eps_ko: f64,
    pub dt: f64,
    pub rf: GhRunFile,
    device: Option<Arc<dyn GhDevice>>,
    stepper: Option<Box<dyn GhStepper>>,
    /// The processor's tree holds the current state.
    synced: bool,
}

/// The tree of a run file with its initial data and excision.
pub fn build(rf: &GhRunFile) -> Result<GhTree, String> {
    let st = rf.data.spacetime();
    let mut tree = GhTree::nested(rf.points, rf.spacing, rf.levels, rf.centre, rf.boundary)?;
    if rf.join_order != tree.join_order() {
        tree.set_join_order(rf.join_order)?;
    }
    if rf.sixth_order {
        tree.set_sixth_order(true).map_err(of_sixth_order)?;
    }
    if let Some(ks) = rf.data.black_hole() {
        if rf.follow {
            tree.follow_target(1, ks.centre(0.0))?;
        }
    }
    let harmonic = rf.gauge_source == "harmonic";
    tree.fill(|x| {
        let mut u = super::data::fields(st.as_ref(), 0.0, x);
        if harmonic {
            u[super::equations::H..].fill(0.0);
        }
        if rf.fit_start {
            let [_, dx, dy, dz] = super::data::metric_derivatives(st.as_ref(), 0.0, x);
            super::equations::fit_start(&mut u, &[dx, dy, dz], &rf.params);
        }
        u
    });
    tree.set_shift_term(rf.shift_term);
    if let (Some(e), Some(ks)) = (rf.excision, rf.data.black_hole()) {
        tree.set_copy_rhs(e.copy)?;
        if rf.shift_term {
            tree.set_copy_reach(3)?;
        }
        tree.set_excision(Some(Excision::sphere(ks.centre(0.0), e.radius)))?;
    }
    if rf.boundary == GhBoundary::ConstraintPreserving && rf.data.black_hole().is_some() {
        tree.levels[0][0].grid.hold_edge();
    }
    refuse_edge(&tree)?;
    refuse_copies(&tree, rf.data.horizon_radius())?;
    Ok(tree)
}

fn of_sixth_order(e: String) -> String {
    format!("[evolution] difference_order = 6: {e}")
}

/// An error if, with differences of sixth order, a point with copied time derivatives lies at `horizon` or beyond.
pub(super) fn refuse_copies(tree: &GhTree, horizon: Option<f64>) -> Result<(), String> {
    match horizon {
        Some(r) if tree.sixth_order() => tree.check_copied_radius(r).map_err(of_sixth_order),
        _ => Ok(()),
    }
}

/// An error if the shift at a constraint-preserving edge is above its limit.
pub(super) fn refuse_edge(tree: &GhTree) -> Result<(), String> {
    let g = &tree.levels[0][0].grid;
    if g.boundary() != GhBoundary::ConstraintPreserving {
        return Ok(());
    }
    super::edge::refuse_shift(g.edge_shift()).map_or(Ok(()), Err)
}

impl GhSystem {
    pub fn new(rf: &GhRunFile, tree: GhTree, device: Option<Arc<dyn GhDevice>>) -> Self {
        Self { tree, params: rf.params, eps_ko: rf.dissipation, dt: rf.courant * rf.spacing, rf: rf.clone(), device, stepper: None, synced: true }
    }

    /// Change the processor's tree (layout, excision) with the device kept in step.
    pub fn modify<R>(&mut self, f: impl FnOnce(&mut GhTree) -> Result<R, String>) -> Result<R, String> {
        self.bring_back()?;
        let r = f(&mut self.tree)?;
        if let Some(s) = self.stepper.as_mut() {
            s.upload(&self.tree)?;
        }
        Ok(r)
    }

    fn bring_back(&mut self) -> Result<(), String> {
        if !self.synced {
            if let Some(s) = self.stepper.as_mut() {
                s.download(&mut self.tree)?;
            }
            self.synced = true;
        }
        Ok(())
    }

    /// The box observed around the black hole (the finest containing its excision centre, else level 0).
    pub fn observed_box(&self) -> &GhGrid {
        let (l, i) = self.observed();
        &self.tree.levels[l][i].grid
    }

    /// Its level and its number there.
    fn observed(&self) -> (usize, usize) {
        self.tree.finest_at(self.tree.excision().map_or(self.rf.centre, |e| e.centre))
    }
}

/// The pieces of `tree` in the order of the checkpoint: every box and its earlier state, if it has one now; the layout;
/// the excision.
fn saved(tree: &GhTree) -> Vec<Saved<GhTree>> {
    let mut all = Vec::new();
    for (l, level) in tree.levels.iter().enumerate() {
        for (i, n) in level.iter().enumerate() {
            all.push(Saved::values(format!("gh.box/{l}/{i}"), move |t: &GhTree| vec![(Some((l, i)), t.levels[l][i].grid.raw())], move |t: &mut GhTree| vec![t.levels[l][i].grid.raw_mut()]));
            if n.older().is_some() {
                all.push(Saved::values(
                    format!("gh.older/{l}/{i}"),
                    move |t: &GhTree| t.levels[l][i].older().map(|o| (Some((l, i)), o)).into_iter().collect(),
                    move |t: &mut GhTree| t.levels[l][i].older_mut().into_iter().collect(),
                ));
            }
        }
    }
    // (these two give the tree its shape: read before the rest, by `restore_tree`)
    let layout = |t: &GhTree| {
        let row = |(at, n): (state::Place, &GhNode)| {
            let ((l, i), o) = (at.expect("a box"), n.grid.origin);
            [l as f64, i as f64, o[0], o[1], o[2], n.older().is_some() as u8 as f64]
        };
        Some(Payload::F64(state::boxes(&t.levels).flat_map(row).collect()))
    };
    all.push(Saved::note(LAYOUT, layout, |_, _| Ok(())));
    all.push(Saved::note(EXCISION, |t: &GhTree| Some(Payload::F64(t.excision().map_or(vec![0.0; 6], |e| vec![1.0, e.centre[0], e.centre[1], e.centre[2], e.radius, e.spin]))), |_, _| Ok(())));
    all
}

const LAYOUT: &str = "gh.layout";
const EXCISION: &str = "gh.excision";

/// A tree's boxes, older states and excision as checkpoint sections.
pub(crate) fn tree_sections(tree: &GhTree) -> Vec<Section> {
    state::save(tree, &saved(tree))
}

/// The inverse of [`tree_sections`], into a tree of the same layout.
pub(crate) fn restore_tree(tree: &mut GhTree, ck: &Checkpoint) -> Result<(), String> {
    let numbers = |name: &str| ck.section(name).and_then(|s| s.as_f64()).ok_or(format!("checkpoint: no section {name}"));
    // the boxes' places, room for the earlier states there are, and the excision
    for row in numbers(LAYOUT)?.chunks(6) {
        let (l, i) = (row[0] as usize, row[1] as usize);
        tree.put(l, i, [row[2], row[3], row[4]])?;
        let node = &mut tree.levels[l][i];
        let len = ck.section(&format!("gh.older/{l}/{i}")).and_then(|s| s.as_f64()).map_or(0, <[f64]>::len);
        node.set_older((row[5] != 0.0).then(|| vec![0.0; len]));
    }
    let ex = numbers(EXCISION)?;
    tree.set_excision(if ex[0] != 0.0 { Some(Excision { centre: [ex[1], ex[2], ex[3]], radius: ex[4], spin: ex.get(5).copied().unwrap_or(0.0) }) } else { None })?;
    // (so may the boxes need more room, where they are now)
    tree.set_join_order(tree.join_order())?;
    let all = saved(tree);
    state::restore(tree, &all, ck)
}

/// These boxes hold earlier states at the original's times, so a branch keeps its time step.
pub(crate) fn one_step(mode: Restore) -> Result<(), String> {
    match mode {
        Restore::Branch { same_step: false } => Err("a branch of this system keeps the time step: leave [evolution] courant as in the checkpoint's run".into()),
        _ => Ok(()),
    }
}

/// Where a tree is not finite.
pub(crate) fn non_finite(tree: &GhTree) -> Option<String> {
    state::non_finite(tree, &saved(tree))
}

impl System for GhSystem {
    fn kind(&self) -> SystemKind {
        KIND
    }
    fn policy(&self) -> Policy {
        Policy { nan_at_checkpoint: NanAtCheckpoint::Skip, progress: Progress::Runner(10), timing: false, scan_observers: false, finish: true, closing_lines: true }
    }
    fn on_device(&self) -> bool {
        self.stepper.is_some()
    }
    fn start(&mut self, _env: &mut Env) -> Result<(), String> {
        if let Some(d) = &self.device {
            self.stepper = Some(d.stepper(&self.tree, &self.params, self.eps_ko)?);
            self.synced = true;
        }
        Ok(())
    }
    fn sync(&mut self, _s: usize, fresh: bool, need: Need) -> Result<(), String> {
        if fresh || need != Need::Nothing {
            self.bring_back()?;
        }
        Ok(())
    }
    fn quick_finite(&self) -> bool {
        !self.synced || self.tree.finite()
    }
    fn non_finite(&self) -> Option<String> {
        non_finite(&self.tree)
    }
    fn refused_state(&self) -> Option<String> {
        self.tree.wrong_determinant()
    }
    fn save(&mut self) -> Result<Vec<Section>, String> {
        self.bring_back()?;
        Ok(tree_sections(&self.tree))
    }
    fn restore(&mut self, ck: &Checkpoint, mode: Restore) -> crate::Result<()> {
        one_step(mode)?;
        restore_tree(&mut self.tree, ck)?;
        // (a branch may have a wider layer at the sphere than the run it comes from)
        refuse_copies(&self.tree, self.rf.data.horizon_radius())?;
        self.synced = true;
        Ok(())
    }
    fn goes_on_at(&mut self, _s: usize, t: f64) {
        self.tree.t = t;
    }
    fn view(&self) -> SystemView<'_> {
        SystemView::Ext(self)
    }
    fn step(&mut self, env: &mut Env) -> Result<(), StepFailure> {
        match self.stepper.as_mut() {
            Some(s) => {
                s.step(self.dt).map_err(StepFailure::raw)?;
                self.synced = false;
            }
            None => self.tree.step(self.dt, &self.params, self.eps_ko),
        }
        self.tree.t = env.t + self.dt;
        refuse_edge(&self.tree).map_err(StepFailure::raw)
    }
}

fn sys_of<'a>(cx: &ObserveCx<'a>) -> &'a GhSystem {
    match cx.view {
        SystemView::Ext(a) => a.downcast_ref::<GhSystem>().expect("a GH observer on another system"),
        _ => unreachable!("a GH observer on another system"),
    }
}

/// `constraints`: on the box around the black hole, outside the horizon (r > 2M, in harmonic coordinates r > M, or r > the excision radius + 4h
/// when larger) and inside the box (4 points from its faces): the RMS of |C_a|, and the Hamiltonian and momentum
/// constraints of its ADM data (computed by the Z4c measurement on the same spacetime).
struct Constraints;

impl StepObserver for Constraints {
    fn needs(&self) -> Need {
        Need::All
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let sys = sys_of(cx);
        let g = sys.observed_box();
        let (centre, r_in) = match (sys.tree.excision(), sys.rf.data.horizon_radius()) {
            (Some(e), Some(horizon)) => (e.centre, horizon.max(e.radius + 4.0 * g.h())),
            _ => (g.origin, 0.0),
        };
        let r_out = (g.n() as f64 - 1.0) / 2.0 * g.h() - 4.0 * g.h();
        let local = [centre[0] - g.origin[0], centre[1] - g.origin[1], centre[2] - g.origin[2]];
        let keep = |x: [f64; 3]| {
            let r2 = (0..3).map(|a| (x[a] - centre[a]).powi(2)).sum::<f64>();
            r2 > r_in * r_in && (0..3).all(|a| (x[a] - g.origin[a]).abs() <= r_out)
        };
        let c = g.constraint_rms(&sys.params, keep);
        let z = g.to_z4c().constraints_in_shell(local, r_in, r_out);
        Ok(Some(vec![cx.t, c, z.hamiltonian_rms, z.momentum_rms]))
    }
}

/// `horizon`: the apparent horizon on the box around the black hole (flow and Newton of [`crate::analysis::horizon`], started
/// from a sphere of 1.5 times the horizon's radius in the data's coordinates or 1.2 × the last mean radius, inside the box); found, area, irreducible mass, mean radius, centroid.
struct HorizonObs {
    last_r: f64,
}

impl StepObserver for HorizonObs {
    fn needs(&self) -> Need {
        Need::All
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let sys = sys_of(cx);
        let (Some(ks), Some(horizon)) = (sys.rf.data.black_hole(), sys.rf.data.horizon_radius()) else { return Ok(Some(vec![cx.t, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])) };
        // (3M in Kerr–Schild coordinates)
        let first = 1.5 * horizon;
        let g = sys.observed_box();
        let centre = sys.tree.excision().map_or(ks.centre(cx.t), |e| e.centre);
        // the starting sphere must fit the box (interpolation stencils 2h from its faces)
        let fit = 0.9 * ((g.n() as f64 - 1.0) / 2.0 * g.h() - 2.0 * g.h());
        let r0 = (if self.last_r > 0.0 { 1.2 * self.last_r } else { first }).min(fit);
        let z = g.to_z4c();
        // (the box is the excision's own: no other could be read)
        let only = [Place { level: sys.observed().0, index: 0, origin: g.origin, grid: &z, fluid: None }];
        let (before, hs) = (Before::of(cx, self.last_r, None), crate::analysis::horizon::HorizonSettings::default());
        let found = find(&only[0], centre, (r0, first.min(fit)), &before, &hs);
        if let Err(why) = found {
            report(cx, &only, why, &before, r0, true, |_| None);
        }
        Ok(Some(match found.ok() {
            Some(h) => {
                self.last_r = h.mean_radius;
                let finest = sys.tree.levels.len();
                look_at(cx, &h, &ReadFrom { level: sys.observed().0 + 1, finest, spacing: g.h() });
                let c = h.centroid();
                let cg = [c[0] + g.origin[0], c[1] + g.origin[1], c[2] + g.origin[2]];
                if let (Some(r), Some(cc)) = (cx.shared.horizon_r.get_mut(cx.index), cx.shared.horizon_centre.get_mut(cx.index)) {
                    *r = h.mean_radius;
                    *cc = cg;
                }
                vec![cx.t, 1.0, h.area, h.irreducible_mass, h.mean_radius, cg[0], cg[1], cg[2]]
            }
            None => vec![cx.t, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        }))
    }
    fn save(&self) -> Vec<f64> {
        vec![self.last_r]
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> crate::Result<()> {
        self.last_r = v.first().copied().unwrap_or(0.0);
        Ok(())
    }
}

/// `metric_error`: the evolved metric against the exact solution of the data at the same time and place, over the shell `r_min` ≤ r ≤ `r_max`
/// about the hole's exact centre: (⟨Σ (g_ab − exact)²⟩)^½ over the ten components, ⟨…⟩ the mean over the volume; the same of Q_ab = ∂_t g_ab; and the
/// number of points. Each point counts with h³, on the finest box that evolves its place.
struct MetricError(Shell);

/// (the error of g_ab, that of Q_ab, the points) of `tree` at time t.
pub(super) fn metric_error(tree: &GhTree, data: &GhData, shell: Shell, t: f64) -> (f64, f64, usize) {
    use super::equations::{G, NF, Q};
    let centre = data.black_hole().map_or([0.0; 3], |k| k.centre(t));
    let st = data.spacetime();
    // the evolved cube of a box (its outer band is not evolved)
    let holds = |g: &GhGrid, x: [f64; 3]| {
        let half = (0.5 * (g.n() as f64 - 1.0) - g.band() as f64 + 1e-6) * g.h();
        (0..3).all(|a| (x[a] - g.origin[a]).abs() <= half)
    };
    let (mut of_g, mut of_q, mut volume, mut points) = (0.0, 0.0, 0.0, 0);
    for (l, level) in tree.levels.iter().enumerate() {
        for g in level.iter().map(|n| &n.grid) {
            let [_, ny, nz] = g.dims();
            let weight = g.h().powi(3);
            for p in (0..g.npts()).filter(|&p| g.active(p)) {
                let x = g.point(p / (ny * nz), (p / nz) % ny, p % nz);
                let r2 = (0..3).map(|a| (x[a] - centre[a]).powi(2)).sum::<f64>();
                let inside = r2 >= shell.r_min * shell.r_min && r2 <= shell.r_max * shell.r_max;
                if !inside || !holds(g, x) || tree.levels.get(l + 1).is_some_and(|finer| finer.iter().any(|b| holds(&b.grid, x))) {
                    continue;
                }
                let (u, exact) = (&g.raw()[p * NF..][..NF], super::data::fields(st.as_ref(), t, x));
                let apart = |from: usize| (from..from + 10).map(|f| (u[f] - exact[f]).powi(2)).sum::<f64>();
                of_g += weight * apart(G);
                of_q += weight * apart(Q);
                volume += weight;
                points += 1;
            }
        }
    }
    ((of_g / volume).sqrt(), (of_q / volume).sqrt(), points)
}

impl StepObserver for MetricError {
    fn needs(&self) -> Need {
        Need::All
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let sys = sys_of(cx);
        let (g, q, points) = metric_error(&sys.tree, &sys.rf.data, self.0, cx.t);
        Ok(Some(vec![cx.t, g, q, points as f64]))
    }
}

/// The controller: after each step, the black hole's centre (the last horizon's centroid when the excision follows
/// the horizon, else the initial data's uniform motion) moves the excised sphere and, with `[grid.follow]`, the
/// boxes; with `from_horizon` a new horizon also sets the radius (buffer × its mean radius).
struct Follow {
    spec: ExcisionSpec,
    seen_r: f64,
}

impl Controller<GhSystem> for Follow {
    fn name(&self) -> &'static str {
        "gh_follow"
    }
    fn after_step(&mut self, sys: &mut GhSystem, env: &mut Env) -> Result<(), StepFailure> {
        let Some(ks) = sys.rf.data.black_hole() else { return Ok(()) };
        let Some(ex) = sys.tree.excision() else { return Ok(()) };
        let t = env.t + env.clock.dt;
        let mut target = ks.centre(t);
        let mut radius = ex.radius;
        let mut horizon = sys.rf.data.horizon_radius();
        if self.spec.from_horizon {
            let found = env.shared.horizon_r.iter().zip(&env.shared.horizon_centre).find(|(r, _)| **r > 0.0);
            match found {
                Some((r, c)) => {
                    target = *c;
                    horizon = Some(*r);
                    if *r != self.seen_r {
                        self.seen_r = *r;
                        radius = self.spec.buffer * *r;
                    }
                }
                None => target = ex.centre,
            }
        }
        // move when the centre has gone a quarter of the finest spacing (or the radius changed)
        let h_fine = sys.tree.levels.last().map_or(1.0, |l| l[0].grid.h());
        let far = (0..3).any(|k| (target[k] - ex.centre[k]).abs() >= 0.25 * h_fine);
        if far || radius != ex.radius {
            let follow = sys.rf.follow;
            sys.modify(|tree| {
                if follow {
                    tree.follow_target(1, target)?;
                }
                tree.set_excision(Some(Excision { centre: target, radius, spin: ex.spin }))?;
                refuse_copies(tree, horizon)
            })
            .map_err(StepFailure::raw)?;
        }
        Ok(())
    }
    fn save(&self, _env: &Env) -> Vec<Section> {
        vec![Section::f64("controller/gh_follow", 1, vec![self.seen_r])]
    }
    fn restore(&mut self, ck: &Checkpoint, _sys: &mut GhSystem, _env: &mut Env, _mode: Restore) -> Result<(), String> {
        self.seen_r = ck.section("controller/gh_follow").and_then(|s| s.as_f64()).and_then(|v| v.first().copied()).unwrap_or(0.0);
        Ok(())
    }
}

/// Run the GH run file `text` as `name` in `out_dir`: output `<name>.h5`, checkpoint `checkpoints/<name>.ckpt` (resumed when it exists
/// and is of the same run, on either device). `device`: the GPU, when `[device] kind = "gpu"`. Of `opts` the checkpoints, the stop and
/// the branch count.
pub fn run(text: &str, name: &str, out_dir: &std::path::Path, attrs: &[(&str, &str)], device: Option<Arc<dyn GhDevice>>, opts: &RunOptions, log: &mut dyn FnMut(&str)) -> crate::Result<()> {
    use crate::run::begin::{self, Begin, Files, Whose};
    use crate::run::Clock;
    let rf = super::runfile::parse(text).map_err(crate::Error::run_file)?;
    rf.warnings().iter().for_each(|w| log(w));
    if rf.device == "gpu" && device.is_none() {
        return Err("[device] kind = \"gpu\": this program has no GPU backend for the GH system".into());
    }
    let device = if rf.device == "gpu" { device } else { None };
    let files = Files::in_folder(out_dir, name)?;
    let tree = build(&rf)?;
    let mut out = begin::output_with(attrs);
    out.set_attr("formulation", "gh");
    let mut slots: Vec<ObserverSlot> = Vec::new();
    for o in &rf.observe {
        let (obs, cols): (Box<dyn StepObserver>, &[&str]) = match o.kind.as_str() {
            "constraints" => (Box::new(Constraints), &["t", "gh_constraint", "hamiltonian", "momentum"]),
            "metric_error" => (Box::new(MetricError(Shell::of(o))), &["t", "metric_error", "rate_error", "points"]),
            _ => (Box::new(HorizonObs { last_r: 0.0 }), &["t", "found", "area", "irreducible_mass", "mean_radius", "x", "y", "z"]),
        };
        out.declare(&o.name, cols);
        slots.push(ObserverSlot { kind: o.kind.clone(), series: o.name.clone(), every: o.every, from: 0.0, next: 0.0, layout: SlotLayout::Next, obs });
    }
    let mut sys = GhSystem::new(&rf, tree, device);
    let mut ctrls: Vec<Box<dyn Controller<GhSystem>>> = Vec::new();
    if let Some(e) = rf.excision {
        ctrls.push(Box::new(Follow { spec: e, seen_r: 0.0 }));
    }
    let dt = sys.dt;
    let steps = (rf.t_end / dt).round() as usize;
    let mut env = Env::new(name, Some(out_dir.to_path_buf()), Clock { t0: 0.0, dt, first: 0, steps }, log);
    env.out = out;
    env.shared.horizon_r = vec![0.0; rf.observe.len()];
    env.shared.horizon_centre = vec![[0.0; 3]; rf.observe.len()];
    let solution = if matches!(rf.data, GhData::HarmonicSchwarzschild(_)) { "Schwarzschild solution in harmonic coordinates, exact" } else { "Kerr–Schild solution, exact" };
    let hole = rf.data.black_hole().map(|h| crate::run::masses::exact_hole(h.mass, solution));
    let run = Begin {
        whose: Whose::File { identity: &rf.identity, full_text: &rf.full_text, keep_last: rf.checkpoint.keep_last, branch_from: opts.branch_from.as_deref() },
        attrs,
        output: Some(files.output),
        checkpoint: Some(files.checkpoint),
        lock: Some(files.lock),
        checkpoint_minutes: opts.checkpoint_minutes.unwrap_or(rf.checkpoint.minutes),
        stop_after: opts.stop_after_steps,
        t_end: rf.t_end,
        masses: hole.as_slice(),
    };
    run.run(&mut sys, &mut slots, &mut ctrls, &mut env)?;
    Ok(())
}
