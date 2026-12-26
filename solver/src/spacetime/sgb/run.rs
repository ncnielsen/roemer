//! Running a scalar–Gauss–Bonnet run file ([`super::runfile`]) through **the** run loop ([`crate::run::drive`]), as the
//! generalized harmonic system does ([`crate::spacetime::gh::run`]): the tree of boxes as a [`System`], the observers `horizon` and
//! `constraint`. The hole is at rest, so nothing moves. On the GPU the steps run on the card through a [`SgbDevice`].

use super::grid::{self, SgbKernel};
use super::runfile::SgbRunFile;
use crate::run::checkpoint::{Checkpoint, Section};
use crate::spacetime::gh::run::{restore_tree, same_run, tree_sections, GhStepper};
use crate::spacetime::gh::tree::GhTree;
use crate::spacetime::gh::{Excision, GhBoundary};
use crate::run::horizon_marks::{look_at, ReadFrom};
use crate::run::horizon_search::{find, report, Before, Place};
use crate::run::observer::{ObserveCx, Observer, ObserverSlot, SlotLayout};
use crate::run::system::{NanAtCheckpoint, Need, Policy, Progress, Restore, StepFailure, System, SystemKind, SystemView};
use crate::run::{Controller, Env};
use std::sync::Arc;

/// Makes the steppers of a device (the GPU crate provides one).
pub trait SgbDevice: Send + Sync {
    fn stepper(&self, tree: &GhTree, kernel: &SgbKernel, eps_ko: f64) -> Result<Box<dyn GhStepper>, String>;
}

/// The system's kind (checkpoint headers: `system = "ext:sgb"`).
pub const KIND: SystemKind = SystemKind::Ext("sgb");

/// The boxes as a system of the run loop.
pub struct SgbSystem {
    pub tree: GhTree,
    pub kernel: SgbKernel,
    pub eps_ko: f64,
    pub dt: f64,
    pub rf: SgbRunFile,
    device: Option<Arc<dyn SgbDevice>>,
    stepper: Option<Box<dyn GhStepper>>,
    /// The processor's tree holds the current state.
    synced: bool,
}

/// The Kerr–Schild radius R of a hole of spin a at the origin: (x² + y²)/(R² + a²) + z²/R² = 1, constant on the horizon.
pub fn kerr_schild_radius(spin: f64, x: [f64; 3]) -> f64 {
    let q = 0.5 * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] - spin * spin);
    (q + (q * q + (spin * x[2]).powi(2)).sqrt()).sqrt()
}

/// The boxes of a run file with the initial data, the excision and the coupling's factor.
pub fn build(rf: &SgbRunFile) -> Result<GhTree, String> {
    let mut tree = GhTree::nested_with(rf.points, rf.spacing, rf.levels, [0.0; 3], GhBoundary::Radiative, &grid::flat())?;
    // inside the excision nothing evolved reads the data: keep away from the ring
    let least = 0.5 * (rf.excision_radius + rf.hole.spin.abs());
    tree.fill_with(|x, row| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let y = if r > least { x } else if r > 0.0 { x.map(|v| v * least / r) } else { [least, 0.0, 0.0] };
        row.copy_from_slice(&grid::fields(&rf.hole, 0.0, y, [0.0; 2], rf.params.a_tilde));
        row[grid::W] = grid::switch_off(kerr_schild_radius(rf.hole.spin, x), rf.switch_off[0], rf.switch_off[1]);
    });
    tree.set_copy_reach(3)?;
    tree.set_shift_term(rf.shift_term);
    tree.set_excision(Some(Excision::sphere([0.0; 3], rf.excision_radius)))?;
    Ok(tree)
}

impl SgbSystem {
    pub fn new(rf: &SgbRunFile, tree: GhTree, device: Option<Arc<dyn SgbDevice>>) -> Self {
        let kernel = SgbKernel { lambda: rf.lambda, params: rf.params, velocity: [0.0; 3] };
        Self { tree, kernel, eps_ko: rf.dissipation, dt: rf.courant * rf.spacing, rf: rf.clone(), device, stepper: None, synced: true }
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

    fn finest(&self) -> &crate::spacetime::gh::GhGrid {
        &self.tree.levels[self.tree.levels.len() - 1][0].grid
    }
}

impl System for SgbSystem {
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
            self.stepper = Some(d.stepper(&self.tree, &self.kernel, self.eps_ko)?);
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
        self.tree.levels.iter().position(|l| !l[0].grid.finite()).map(|l| format!("the box of level {l}"))
    }
    fn save(&mut self) -> Result<Vec<Section>, String> {
        self.bring_back()?;
        Ok(tree_sections(&self.tree))
    }
    fn restore(&mut self, ck: &Checkpoint, _mode: Restore) -> crate::Result<()> {
        restore_tree(&mut self.tree, ck)?;
        self.synced = true;
        Ok(())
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
            None => self.tree.step_kernel_with(self.dt, &self.kernel, self.eps_ko, &|_, _| {}),
        }
        self.tree.t = env.t + self.dt;
        Ok(())
    }
}

fn sys_of<'a>(cx: &ObserveCx<'a>) -> &'a SgbSystem {
    match cx.view {
        SystemView::Ext(a) => a.downcast_ref::<SgbSystem>().expect("a scalar–Gauss–Bonnet observer on another system"),
        _ => unreachable!("a scalar–Gauss–Bonnet observer on another system"),
    }
}

/// `constraint`: the RMS of |C_a| on the finest box, outside r = 2M and four points from its faces.
struct ConstraintObs;

impl Observer for ConstraintObs {
    fn needs(&self) -> Need {
        Need::All
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let sys = sys_of(cx);
        let g = sys.finest();
        let n = g.n();
        let (mut s, mut count) = (0.0, 0usize);
        for ix in 4..n - 4 {
            for iy in 4..n - 4 {
                for iz in 4..n - 4 {
                    let x = g.point(ix, iy, iz);
                    let p = g.index(ix, iy, iz);
                    if !g.active(p) || x.iter().map(|v| v * v).sum::<f64>() <= (2.0 * sys.rf.hole.mass).powi(2) {
                        continue;
                    }
                    let c = sys.kernel.constraint(&g.raw()[p * grid::NF..(p + 1) * grid::NF], &g.point_derivs(ix, iy, iz, grid::PHI + 1));
                    s += c.iter().map(|v| v * v).sum::<f64>();
                    count += 1;
                }
            }
        }
        Ok(Some(vec![cx.t, (s / count as f64).sqrt()]))
    }
}

/// `horizon`: the apparent horizon on the finest box: found, ⟨φ⟩ over its area, the area, M_irr = √(A/16π), J (along z,
/// from the approximate rotational symmetry), M² = M_irr² + J²/4M_irr², the mean coordinate radius.
struct HorizonObs {
    last_r: f64,
}

impl Observer for HorizonObs {
    fn needs(&self) -> Need {
        Need::All
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let sys = sys_of(cx);
        let g = sys.finest();
        let z = grid::gh_view(g)?.to_z4c();
        let fit = 0.9 * ((g.n() as f64 - 1.0) / 2.0 - 2.0) * g.h();
        let r0 = (if self.last_r > 0.0 { 1.2 * self.last_r } else { 2.6 * sys.rf.hole.mass }).min(fit);
        let nothing = vec![cx.t, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let only = [Place { level: sys.tree.levels.len() - 1, origin: [0.0; 3], grid: &z }];
        let (before, hs) = (Before::of(cx, self.last_r, None), crate::analysis::horizon::HorizonSettings::default());
        let found = find(&only[0], [0.0; 3], (r0, (2.6 * sys.rf.hole.mass).min(fit)), &before, &hs);
        if let Err(why) = found {
            report(cx, &only, why, &before, r0, true, |_| None);
        }
        let Ok(h) = found else { return Ok(Some(nothing)) };
        let Some((phi, _)) = super::horizon::average_scalar(g, &h, 24) else { return Ok(Some(nothing)) };
        self.last_r = h.mean_radius;
        let levels = sys.tree.levels.len();
        look_at(cx, &h, &ReadFrom { level: levels, finest: levels, spacing: g.h() });
        let j = if sys.rf.hole.spin == 0.0 { 0.0 } else { crate::analysis::horizon::horizon_spin(&z, &h, 24).map_or(f64::NAN, |s| s.angular_momentum[2]) };
        let mi = h.irreducible_mass;
        Ok(Some(vec![cx.t, 1.0, phi, h.area, mi, j, (mi * mi + j * j / (4.0 * mi * mi)).sqrt(), h.mean_radius]))
    }
    fn save(&self) -> Vec<f64> {
        vec![self.last_r]
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> crate::Result<()> {
        self.last_r = v.first().copied().unwrap_or(0.0);
        Ok(())
    }
}

/// Run the file `text` as `name` in `out_dir`: output `<name>.h5`, checkpoint `checkpoints/<name>.ckpt` (resumed when it
/// exists and was written for the same run file, on either device). `device`: the GPU, when `[device] kind = "gpu"`.
pub fn run(text: &str, name: &str, out_dir: &std::path::Path, attrs: &[(&str, &str)], device: Option<Arc<dyn SgbDevice>>, checkpoint_minutes: f64, log: &mut dyn FnMut(&str)) -> crate::Result<()> {
    run_until(text, name, out_dir, attrs, device, checkpoint_minutes, None, log).map_err(Into::into)
}

/// [`run`], stopped with a checkpoint before step `stop_after` when given (for the tests of the resume).
#[doc(hidden)]
#[allow(clippy::too_many_arguments)]
pub fn run_until(text: &str, name: &str, out_dir: &std::path::Path, attrs: &[(&str, &str)], device: Option<Arc<dyn SgbDevice>>, checkpoint_minutes: f64, stop_after: Option<usize>, log: &mut dyn FnMut(&str)) -> Result<(), String> {
    use crate::run::resume;
    use crate::run::{CkSpec, Clock, DriveSpec};
    let rf = super::runfile::parse(text)?;
    if rf.device == "gpu" && device.is_none() {
        return Err("[device] kind = \"gpu\": this program has no GPU backend for scalar–Gauss–Bonnet gravity".into());
    }
    let device = if rf.device == "gpu" { device } else { None };
    std::fs::create_dir_all(out_dir).map_err(|e| format!("{}: {e}", out_dir.display()))?;
    let path = out_dir.join(format!("{name}.h5"));
    let ck_dir = out_dir.join("checkpoints");
    std::fs::create_dir_all(&ck_dir).map_err(|e| format!("{}: {e}", ck_dir.display()))?;
    let ck_path = ck_dir.join(format!("{name}.ckpt"));
    let tree = build(&rf)?;
    let mut out = crate::run::output::RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
    }
    out.set_attr("formulation", "sgb");
    let mut slots: Vec<ObserverSlot> = Vec::new();
    for o in &rf.observe {
        let (obs, cols): (Box<dyn Observer>, &[&str]) = match o.kind.as_str() {
            "constraint" => (Box::new(ConstraintObs), &["t", "constraint"]),
            _ => (Box::new(HorizonObs { last_r: 0.0 }), &["t", "found", "phi", "area", "irreducible_mass", "angular_momentum", "mass", "mean_radius"]),
        };
        out.declare(&o.kind, cols);
        slots.push(ObserverSlot { kind: o.kind.clone(), series: o.kind.clone(), every: o.every, next: 0.0, layout: SlotLayout::Next, obs });
    }
    // the visualisations' planes: series `fields`, or `fields_1`, `fields_2`, … when there are several
    for (i, o) in rf.fields.iter().enumerate() {
        let series = if rf.fields.len() == 1 { "fields".to_string() } else { format!("fields_{}", i + 1) };
        let f = super::fields::Fields::new(o, rf.levels, &series, name, out_dir)?;
        f.declare(&mut out);
        slots.push(ObserverSlot { kind: "fields".into(), series, every: o.every, next: 0.0, layout: SlotLayout::Next, obs: Box::new(f) });
    }
    let mut sys = SgbSystem::new(&rf, tree, device);
    let mut ctrls: Vec<Box<dyn Controller<SgbSystem>>> = Vec::new();
    let dt = sys.dt;
    let steps = (rf.t_end / dt).round() as usize;
    let mut env = Env::new(name, Some(out_dir.to_path_buf()), Clock { t0: 0.0, dt, first: 0, steps }, log);
    env.out = out;
    let mut lineage = resume::started(attrs);
    if let Some(op) = resume::open(&ck_path, None, false, env.logger())? {
        op.check_system(KIND)?;
        if !same_run(&op.ck, text) {
            return Err(format!("{}: a checkpoint of another run file (remove it to start again)", ck_path.display()));
        }
        resume::restore_all(&op, &mut sys, &mut slots, &mut ctrls, &mut env, Restore::Resume)?;
        let (first, t0) = (op.clock.step, op.clock.t0.unwrap_or(0.0));
        env.log(&format!("{name}: resuming at step {first} (t = {})", t0 + first as f64 * dt));
        env.out = op.output()?;
        crate::run::note_resume(&mut env.out, attrs, t0 + first as f64 * dt);
        env.clock = Clock { t0, dt, first, steps };
        sys.tree.t = t0 + first as f64 * dt;
        lineage = resume::resumed(&op, attrs, t0 + first as f64 * dt);
    } else {
        env.log_masses(Some(crate::run::masses::kerr_schild(&rf.hole)).as_slice());
    }
    let spec = DriveSpec {
        checkpoint: Some(CkSpec { path: ck_path, minutes: checkpoint_minutes, header: resume::header(KIND, crate::spacetime::gh::run::identity(text), None, lineage, attrs), keep_last: false }),
        stop_after,
        output: Some(path),
        t_end: rf.t_end,
    };
    crate::run::drive::launch(&mut sys, &mut slots, &mut ctrls, &mut env, &spec)?;
    Ok(())
}
