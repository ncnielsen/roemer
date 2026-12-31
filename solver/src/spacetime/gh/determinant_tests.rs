//! A determinant of the spatial metric that is not positive ends a run (plan_harmonic_determinant_0.18.md, H1 to H4 and H6).
//! The runs on a card are in `gpu/tests/run_files_on_both_devices.rs`.

use super::equations::{spatial_determinant, split, GhParams, G};
use super::run::{build, GhDevice, GhStepper, GhSystem};
use super::runfile::parse;
use super::tree::GhTree;
use crate::run::checkpoint::Checkpoint;
use crate::run::controller::Controller;
use crate::run::drive::{drive, CkSpec, DriveSpec};
use crate::run::output::RunOutput;
use crate::run::runner::RunOptions;
use crate::run::system::StepFailure;
use crate::run::{Clock, Env};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Schwarzschild on two levels, ten steps of 0.1.
const HOLE: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\npoints = 29\nspacing = 0.4\nlevels = 2\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nposition = [0.0, 0.0, 0.0]\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\ncourant = 0.25\n[[excision]]\nbody = 1\nradius = 1.4\n";
const OBSERVED: &str = "[[observe]]\nkind = \"constraints\"\nevery = 0.5\n[[observe]]\nkind = \"horizon\"\nevery = 0.5\n";

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("gh_determinant_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Give point `p` of a box the determinant −(what it was), or 0. Its lapse stays real: the shift is 0 there.
fn spoil(t: &mut GhTree, l: usize, p: usize, factor: f64) {
    let g = &mut t.levels[l][0].grid;
    let u = &mut g.raw_mut()[p * super::NF..];
    u[G..G + 10].copy_from_slice(&[-1.0, 0.0, 0.0, 0.0, factor, 0.0, 0.0, 1.0, 0.0, 1.0]);
}

/// Spoils the state after a step, on the processor.
struct After<F: FnMut(&mut GhTree)>(usize, F);
impl<F: FnMut(&mut GhTree)> Controller<GhSystem> for After<F> {
    fn name(&self) -> &'static str {
        "after"
    }
    fn after_step(&mut self, sys: &mut GhSystem, env: &mut Env) -> Result<(), StepFailure> {
        if env.s + 1 == self.0 {
            self.1(&mut sys.tree);
        }
        Ok(())
    }
}

/// The steps of `text` with the state spoiled after step `at`, a checkpoint before every step.
fn on_the_processor(text: &str, dir: &Path, at: usize, spoil: impl FnMut(&mut GhTree)) -> crate::Result<()> {
    let rf = parse(text).unwrap();
    let mut sys = GhSystem::new(&rf, build(&rf).unwrap(), None);
    let (mut log, dt) = (|_: &str| {}, sys.dt);
    let mut env = Env::new("x", None, Clock { t0: 0.0, dt, first: 0, steps: (rf.t_end / dt).round() as usize }, &mut log);
    let spec = DriveSpec { checkpoint: Some(CkSpec { path: dir.join("x.ckpt"), minutes: 0.0, header: toml::Table::new(), keep_last: true }), stop_after: None, output: Some(dir.join("x.h5")), t_end: rf.t_end };
    drive(&mut sys, &mut [], &mut [Box::new(After(at, spoil))], &mut env, &spec).map(|_| ())
}

/// The processor's steps in the place of a card's, for a run file whose boxes stay where they are: the loop sees the state only where it asks
/// for it. The state is spoiled after step `.1`.
struct Elsewhere<F>(String, usize, F);
struct Stepper<F> {
    tree: GhTree,
    params: GhParams,
    eps_ko: f64,
    steps: usize,
    at: usize,
    spoil: F,
}
impl<F: Fn(&mut GhTree) + Clone + Send + Sync + 'static> GhDevice for Elsewhere<F> {
    fn stepper(&self, _tree: &GhTree, params: &GhParams, eps_ko: f64) -> Result<Box<dyn GhStepper>, String> {
        Ok(Box::new(Stepper { tree: build(&parse(&self.0)?)?, params: *params, eps_ko, steps: 0, at: self.1, spoil: self.2.clone() }))
    }
}
impl<F: Fn(&mut GhTree)> GhStepper for Stepper<F> {
    fn step(&mut self, dt: f64) -> Result<(), String> {
        self.tree.step(dt, &self.params, self.eps_ko);
        self.steps += 1;
        if self.steps == self.at {
            (self.spoil)(&mut self.tree);
        }
        Ok(())
    }
    fn download(&mut self, tree: &mut GhTree) -> Result<(), String> {
        for (to, from) in tree.levels.iter_mut().flatten().zip(self.tree.levels.iter().flatten()) {
            to.grid.raw_mut().copy_from_slice(from.grid.raw());
        }
        Ok(())
    }
    fn upload(&mut self, _tree: &GhTree) -> Result<(), String> {
        Err("nothing moves in these runs".into())
    }
}

/// The determinant asked for is that of the equations, in every bit.
#[test]
fn the_determinant_is_that_of_the_equations() {
    let mut x = 0.37f64;
    for _ in 0..10_000 {
        let psi: [f64; 10] = std::array::from_fn(|_| {
            x = (x * 3.99 * (1.0 - x)).clamp(1e-9, 1.0 - 1e-9);
            4.0 * x - 2.0
        });
        assert_eq!(spatial_determinant(&psi).to_bits(), split(&psi).det.to_bits(), "{psi:?}");
    }
}

/// H1 and H3 on the processor: one point of the finer level, negative or zero. The error and the output's `result` name level, place and time,
/// and the last checkpoint is that of the step before.
#[test]
fn one_point_ends_the_run() {
    let at = |t: &GhTree| t.levels[1][0].grid.index(24, 14, 5);
    let x = build(&parse(HOLE).unwrap()).unwrap().levels[1][0].grid.point(24, 14, 5);
    for (factor, value) in [(-0.25, "-2.5e-1"), (0.0, "0e0")] {
        let dir = scratch(&format!("one{factor}"));
        let e = on_the_processor(HOLE, &dir, 4, |t| {
            let p = at(t);
            spoil(t, 1, p, factor)
        })
        .unwrap_err();
        println!("{e}");
        assert!(matches!(e, crate::Error::Numerics { .. }), "{e:?}");
        let said = format!("t = 0.4: the determinant of the spatial metric is {value} at ({}, {}, {}) on level 2. It must be positive", x[0], x[1], x[2]);
        assert!(e.message().starts_with(&said), "{e}\n{said}");
        assert_eq!(RunOutput::read(&dir.join("x.h5")).unwrap().attr("result"), Some(format!("failed at {}", e.message()).as_str()));
        let ck: Checkpoint = crate::run::checkpoint::read(&dir.join("x.ckpt"), &|_| true).unwrap();
        assert_eq!(ck.header["clock"]["step"].as_integer(), Some(3), "{:?}", ck.header);
        let kept = ck.section("gh.box/1/0").unwrap().as_f64().unwrap();
        assert!(kept.iter().all(|v| v.is_finite()) && kept[at(&build(&parse(HOLE).unwrap()).unwrap()) * super::NF + G + 4] > 0.0);
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// H1 where the steps are taken elsewhere, with the observers of a run file: the loop looks when they are due.
#[test]
fn one_point_ends_a_run_stepped_elsewhere() {
    let text = format!("{HOLE}{OBSERVED}[device]\nkind = \"gpu\"\n");
    for factor in [-0.25, 0.0] {
        let dir = scratch(&format!("elsewhere{factor}"));
        let device = Elsewhere(HOLE.into(), 5, move |t: &mut GhTree| {
            let p = t.levels[1][0].grid.index(24, 14, 5);
            spoil(t, 1, p, factor)
        });
        let e = super::run::run(&text, "x", &dir, &[], Some(Arc::new(device)), &RunOptions::default(), &mut |_| {}).unwrap_err();
        println!("{e}");
        assert!(e.message().starts_with("t = 0.5: the determinant of the spatial metric is ") && e.message().contains("on level 2"), "{e}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// H2: the flat metric diag(−1, −1, 1, 1), which stays as it is in every gauge. All its numbers are finite to the end, and only the determinant
/// tells that it is no spacetime.
#[test]
fn a_negative_determinant_everywhere_ends_the_run_in_every_gauge() {
    let gauges = [("without damped wave", ""), ("shift part", "[gauge]\nmu_s = 0.3\n"), ("logarithm", "[gauge]\nmu_l = 0.3\nmu_s = 0.3\n")];
    for (name, gauge) in gauges {
        let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\npoints = 17\nspacing = 0.5\nlevels = 1\n[boundary]\nkind = \"fixed\"\n[initial_data]\nkind = \"flat\"\n{gauge}[evolution]\nformulation = \"gh\"\nt_end = 1.0\ncourant = 0.25\ndissipation = 0.1\n");
        let turn = |t: &mut GhTree| (0..t.levels[0][0].grid.npts()).for_each(|p| spoil(t, 0, p, -1.0));
        let rf = parse(&text).unwrap();
        let mut t = build(&rf).unwrap();
        turn(&mut t);
        for _ in 0..8 {
            t.step(0.125, &rf.params, rf.dissipation);
        }
        assert!(t.finite(), "{name}: not finite");
        assert!(t.wrong_determinant().is_some_and(|w| w.contains("on level 1, the first of 4913 such points")), "{name}: {:?}", t.wrong_determinant());
        let dir = scratch(&name.replace(' ', "_"));
        let on_card = format!("{text}[device]\nkind = \"gpu\"\n");
        let e = super::run::run(&on_card, "x", &dir, &[], Some(Arc::new(Elsewhere(text.clone(), 3, turn))), &RunOptions::default(), &mut |_| {}).unwrap_err();
        println!("{name}: {e}");
        assert!(e.message().starts_with("t = 1: the determinant of the spatial metric is -1e0"), "{name}: {e}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// H4: what an excised point holds does not end a run.
#[test]
fn an_excised_point_does_not_count() {
    let dir = scratch("excised");
    let mut looked = 0;
    on_the_processor(HOLE, &dir, 4, |t| {
        let p = t.levels[1][0].grid.index(14, 14, 14);
        assert!(!t.levels[1][0].grid.active(p));
        spoil(t, 1, p, -0.25);
        assert!(spatial_determinant(&t.levels[1][0].grid.raw()[p * super::NF..]) < 0.0);
        assert_eq!(t.wrong_determinant(), None);
        looked += 1;
    })
    .unwrap();
    assert_eq!(looked, 1);
    let _ = std::fs::remove_dir_all(&dir);
}

/// H6: the time of the check beside that of a step (`cargo test --release -p roemer-core determinant_time -- --ignored --nocapture`).
#[test]
#[ignore = "a measurement"]
fn determinant_time() {
    let rf = parse(&HOLE.replace("points = 29", "points = 65").replace("spacing = 0.4", "spacing = 0.2")).unwrap();
    let mut t = build(&rf).unwrap();
    let median = |mut v: Vec<f64>| {
        v.sort_by(f64::total_cmp);
        v[v.len() / 2]
    };
    let (mut step, mut check) = (Vec::new(), Vec::new());
    for _ in 0..7 {
        let a = std::time::Instant::now();
        t.step(0.05, &rf.params, rf.dissipation);
        let b = std::time::Instant::now();
        assert_eq!(std::hint::black_box(&t).wrong_determinant(), None);
        step.push((b - a).as_secs_f64());
        check.push(b.elapsed().as_secs_f64());
    }
    let (s, c) = (median(step), median(check));
    println!("a step {:.1} ms, the check {:.3} ms: {:.3} %", 1e3 * s, 1e3 * c, 100.0 * c / s);
}
