//! The guide's extension (`examples/scalar_field.rs`: matter as functions of a point, and its initial data) in ordinary run files: checked; run on the
//! processor and, where there is a card or an emulated one, on one card and on two; stopped on one device and resumed on the other. Every row of every series and the whole
//! state at the end have the same bits. And what is refused.
//!
//! `cargo test --release -p roemer -p roemer-gpu --features roemer-gpu/emulate --test scalar_field_extension`
#![cfg(feature = "cli")]

#[path = "../../solver/tests/common/equality.rs"]
mod equality;
#[path = "../examples/scalar_field.rs"]
#[allow(dead_code)]
mod example;

use equality::{assert_same, checkpoint_path, on_gpu, scratch, Ended, NAME};
use example::ScalarField;
use roemer::extension::*;
use roemer::run::runfile::parse_with;
use roemer::run::runner::{run_with, RunOptions};
use std::path::Path;
use std::sync::Arc;

const FILE: &str = r#"format = 4
defaults = "0.17"
system = "vacuum"
[grid]
spacing = 0.5
points = 25
levels = 2
centre = [0.5, 0.0, -0.25]
[extension.scalar]
mass = 0.5
[initial_data]
kind = "scalar:pulse"
amplitude = 1e-2
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
[checkpoint]
keep_last = true
[[observe]]
kind = "constraints"
every = 0.25
r_out = 5.0
"#;

fn registry(exts: &[&dyn Extension]) -> Arc<Registry> {
    Arc::new(Registry::with(exts).unwrap())
}

/// The log of the run.
fn run(text: &str, dir: &Path, stop: Option<usize>) -> Vec<String> {
    let reg = registry(&[&ScalarField]);
    let rf = parse_with(text, &reg).unwrap();
    let mut log = Vec::new();
    let options = if rf.device.is_gpu() { roemer_gpu::gpu_options() } else { RunOptions::default() };
    run_with(&rf, NAME, dir, &[], &options.registry(reg).stop_after_steps(stop), |l| log.push(l.to_string())).unwrap();
    log
}

#[test]
fn it_runs_on_every_device_with_the_same_bits() {
    let reg = registry(&[&ScalarField]);
    let described = reg.describe(&parse_with(FILE, &reg).unwrap());
    assert!(described.contains("a pulse of the scalar field, A = 0.01") && described.contains("[extension.scalar]: the matter massive-scalar (2 fields)"), "{described}");

    let dir = scratch("scalar_field");
    let cpu = dir.join("cpu");
    run(FILE, &cpu, None);
    let expected = Ended::read(&cpu);
    let rows = expected.rows("constraints");
    assert!(rows.len() == 5 && rows.iter().flatten().all(|v| v.is_finite()), "{rows:?}");

    let mut files = vec![("cpu".to_string(), FILE.to_string())];
    if roemer_gpu::gpu_available() {
        files.push(("one card".into(), on_gpu(FILE)));
        if roemer_gpu::device::card_count() >= 2 {
            files.push(("two cards".into(), on_gpu(FILE) + "gpus = 2\nblock_points = 8\n"));
        }
    } else {
        println!("only the processor: no GPU device");
    }
    for (device, text) in &files {
        let whole = dir.join(format!("whole {device}"));
        run(text, &whole, None);
        println!("{device}: {:?}", assert_same(device, &expected, &Ended::read(&whole)));
        for (then, rest) in &files {
            let parts = dir.join(format!("{device} then {then}"));
            run(text, &parts, Some(3));
            assert!(checkpoint_path(&parts).exists());
            run(rest, &parts, None);
            assert_same(&format!("{device}, then {then}"), &expected, &Ended::read(&parts));
        }
    }
    std::fs::remove_dir_all(dir).unwrap();
}

/// `roemer assist` of the ordinary program, which does not have the extension: run after run, until it is dropped.
struct Assisting(std::process::Child);

impl Assisting {
    fn at(address: &str) -> Self {
        let mut assist = std::process::Command::new(env!("CARGO_BIN_EXE_roemer"));
        Self(assist.args(["assist", "--listen", address, "--from", "127.0.0.1", "--gpus", "1", "--again"]).spawn().unwrap())
    }
}

impl Drop for Assisting {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

/// The extension's matter on two computers, whole and resumed on the way to and from two: the second one learns the model from the first.
#[test]
fn it_runs_on_two_computers_with_the_same_bits() {
    if !roemer_gpu::gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let dir = scratch("scalar_field_computers");
    run(&on_gpu(FILE), &dir.join("one"), None);
    let expected = Ended::read(&dir.join("one"));
    // (a port that is free now)
    let address = std::net::TcpListener::bind("127.0.0.1:0").unwrap().local_addr().unwrap().to_string();
    let _second = Assisting::at(&address);
    // (two equal cards and a quick cable, so that both get blocks whatever else this machine does)
    let card = "[[device.machine.card]]\nfree_memory_gb = 24\nlaunch_us = 83\npoint_ns = 13.7\nhalo_point_ns = 2.2\nband_point_ns = 20.6\nouter_point_ns = 25.8\n";
    let two = on_gpu(FILE) + &format!("gpus = 1\nblock_points = 8\ncomputers = [\"{address}\"]\n{card}{card}[[device.machine.link]]\nbetween = \"computers\"\ndelay_us = 1\ngb_per_s = 100\n");
    let one = on_gpu(FILE);
    let on = |text: &str, out: &str, stop: Option<usize>| {
        let log = run(text, &dir.join(out), stop);
        if text.contains("computers") {
            let blocks = log.iter().find(|l| l.contains("blocks (on each card)")).unwrap_or_else(|| panic!("{log:?}"));
            assert!(blocks.contains("(the other computer)") && !blocks.contains("+ 0)"), "{blocks}");
        }
    };
    on(&two, "two", None);
    println!("two computers: {:?}", assert_same("two computers", &expected, &Ended::read(&dir.join("two"))));
    for (name, first, then) in [("two, then two", &two, &two), ("one, then two", &one, &two), ("two, then one", &two, &one)] {
        on(first, name, Some(3));
        on(then, name, None);
        assert_same(name, &expected, &Ended::read(&dir.join(name)));
    }
    std::fs::remove_dir_all(dir).unwrap();
}

/// 33 fields, or one with functions of its own.
struct Refused<const MANY: bool>;

impl<const MANY: bool> Matter for Refused<MANY> {
    fn name(&self) -> &str {
        "own-functions"
    }
    fn field_names(&self) -> &[&'static str] {
        &["f"; 33][..if MANY { 33 } else { 1 }]
    }
    fn stress_energy(&self, _: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
        StressEnergy { rho: 0.0, s_i: [0.0; 3], s_ij: [0.0; 6], s: 0.0 }
    }
    fn rhs(&self, _: &MatterPoint, _: &MatterDerivs, _: &mut [f64]) {}
}

struct Others;

impl Extension for Others {
    fn name(&self) -> &'static str {
        "others"
    }
    fn about(&self) -> &'static str {
        ""
    }
    fn register(&self, r: &mut Registry) -> Result<()> {
        r.matter(MatterEntry::new("own", |_| Ok(Arc::new(Refused::<false>))))?;
        r.matter(MatterEntry::new("many", |_| Ok(Arc::new(Refused::<true>))))
    }
}

#[test]
fn what_cannot_run_is_refused_when_the_file_is_read() {
    let reg = registry(&[&ScalarField, &Others]);
    let flat = FILE.replace("kind = \"scalar:pulse\"\namplitude = 1e-2", "kind = \"flat\"");
    let other = |table: &str| flat.replace("[extension.scalar]\nmass = 0.5", &format!("[extension.others.{table}]"));
    parse_with(&other("own"), &reg).unwrap();
    for (text, says) in [
        (on_gpu(&other("own")), "[device] kind = \"gpu\": the matter \"own-functions\" of [extension.others.own] is a `Matter` with functions of its own, which run on the processor only. Write it as a `PointMatter`"),
        (other("many"), "[extension.others.many]: the matter \"own-functions\" has 33 fields, and at most 32 can be evolved"),
        (FILE.replace("[initial_data]", "[extension.others.own]\n[initial_data]"), "[extension.others.own] and [extension.scalar] both supply the boxes' matter"),
        (FILE.replace("mass = 0.5\n", ""), "mass"),
        (FILE.replace("mass = 0.5", "mass = -0.5"), "mass"),
    ] {
        let e = parse_with(&text, &reg).unwrap_err().to_string();
        assert!(e.contains(says), "{e}\n  expected: {says}");
    }
}

/// The guide shows the example as it is.
#[test]
fn the_guide_shows_this_example() {
    let guide = include_str!("../../docs/guide/src/extensions.md");
    assert!(guide.contains(include_str!("../examples/scalar_field.rs")), "docs/guide/src/extensions.md does not hold roemer/examples/scalar_field.rs word for word");
}
