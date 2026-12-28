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

fn run(text: &str, dir: &Path, stop: Option<usize>) {
    let reg = registry(&[&ScalarField]);
    let rf = parse_with(text, &reg).unwrap();
    let options = if rf.device.is_gpu() { numerical_relativity_gpu::gpu_options() } else { RunOptions::default() };
    run_with(&rf, NAME, dir, &[], &options.registry(reg).stop_after_steps(stop), |_| {}).unwrap();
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
    if numerical_relativity_gpu::gpu_available() {
        files.push(("one card".into(), on_gpu(FILE)));
        if numerical_relativity_gpu::device::card_count() >= 2 {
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

/// 33 fields, or one with functions of its own.
struct Refused<const MANY: bool>;

impl<const MANY: bool> Matter for Refused<MANY> {
    fn name(&self) -> &str {
        "own-functions"
    }
    fn field_names(&self) -> &[&'static str] {
        &["f"; 33][..if MANY { 33 } else { 1 }]
    }
    fn stress_energy(&self, _: &MatterPoint) -> StressEnergy {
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
